# Intercellular protein synthesis variability, preactivated sentinel epithelial subsets,
# basal interferon priming, lytic pore/ADAR1 checkpoints, and innate chemokine rerouting
# simulations (Results Section 2.6 and Supplementary Section S4.5; 124 conditions, 754 runs).
#
# Subprotocols (800 x 800 x 400 um^3 baseline mucosal sheet, 21,632 epithelial cells):
#   - 7A_mosaic_all     : Mean-preserving lognormal CV in {0, 10, 20, 30, 40}% truncated to [0.1, 8.0]
#                         across all 20 core IFN, receptor, and cell death proteins at 55 & 500 FFU (10 x 8 = 80 runs).
#   - 7A_mosaic_ifn     : CV in {10, 20, 30, 35, 40}% across the 8 IFN signaling/receptor proteins at 55 FFU (5 x 8 = 40 runs).
#   - 7A_mosaic_death   : CV in {10, 20, 30, 35, 40}% across the 12 cell death/TNFR1 proteins at 55 FFU (5 x 8 = 40 runs).
#   - 7A_sentinel       : Preactivated epithelial subsets (2%, 5%, 10% at 10x basal IFN with sustained IRF1)
#                         at 55 & 500 FFU (6 x 8 = 48 runs).
#   - 7B_stealth        : 6x6 counterfactual sensing grid (macrophage IFN-I x STING->CXCL10, excluding origin)
#                         at 55 FFU (35 x 6 = 210 runs).
#   - 7B_stealth_D1000  : Full 6x6 macrophage IFN-I x STING->CXCL10 molar-matched grid at 1,000 FFU (36 x 5 = 180 runs).
#   - 7B_stealth_D55    : 6-point STING->CXCL10 molar-matched rerouting sweep at 55 FFU (6 x 5 = 30 runs).
#   - 7C_tonic_ifn      : Uniform basal epithelial IFN secretion scaling {0, 0.2, 0.5, 2, 5, 10}x at 55 FFU (6 x 6 = 36 runs).
#   - 7C_sting_adar1    : STING-driven autophagic ADAR1 degradation scaling {0, 0.5, 2, 4}x at 55 FFU (4 x 6 = 24 runs).
#   - 7C_escrt_rep      : Membrane damage ionic recovery rate k_mem_rec scaling {0, 0.25, 0.5, 2, 4}x at 55 FFU (5 x 6 = 30 runs).
#   - 7C_pore_clear     : ESCRT-III plasma membrane mpMLKL/mGSDME pore removal scaling {0, 0.25, 0.5, 2, 4, 8}x
#                         at 55 FFU (6 x 6 = 36 runs).

include(joinpath(@__DIR__, "..", "common", "AnalysisCommon.jl"))
using Random: Xoshiro

const NTASKS_S7_DEFAULT = 64
const MAX_WALL_SEC_S7   = 11.6 * 3600.0
const DOMAIN_S7         = (800.0, 800.0, 400.0)
const STROMA_S7         = 270.0

struct HeterogeneityCond
    cond_id::Int
    substage::String      # "7A_mosaic_*" | "7A_sentinel" | "7B_stealth*" | "7C_*"
    cond_code::String
    dose_ffu::Float64
    mosaic_mode::String   # "none" | "all" | "ifn_only" | "death_only" | "receptors_only" | "sentinel"
    cv_frac::Float64
    sentinel_frac::Float64
    alpha_mac_ifn1::Float64
    beta_sting_cxcl10::Float64
    tonic_mult::Float64
    adar1_deg_mult::Float64
    mem_rec_mult::Float64
    n_seeds::Int
end

function build_heterogeneity_conditions()
    conds = HeterogeneityCond[]
    cid = 0

    # 7A.1: All-20-protein mosaicism CV in {0, 10, 20, 30, 40}% x {55, 500} FFU (10 conditions x 8 seeds = 80 runs)
    for dose in (55.0, 500.0)
        for cv in (0.0, 0.10, 0.20, 0.30, 0.40)
            cid += 1 # 1..10
            mode = cv == 0.0 ? "none" : "all"
            cname = "MOS_ALL_D$(round(Int, dose))_CV$(lpad(string(round(Int, 100 * cv)), 2, '0'))"
            push!(conds, HeterogeneityCond(cid, "7A_mosaic_all", cname, dose, mode, cv, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 8))
        end
    end

    # 7A.2: Pathway-separated mosaicism (IFN 8 proteins vs Death 12 proteins, CV in {20%, 35%}, cond_id 11..14)
    for (mode, sub, tag) in (("ifn_only", "7A_mosaic_ifn", "IFN"), ("death_only", "7A_mosaic_death", "DEATH"))
        for cv in (0.20, 0.35)
            cid += 1 # 11..14
            cname = "MOS_$(tag)_D55_CV$(lpad(string(round(Int, 100 * cv)), 2, '0'))"
            push!(conds, HeterogeneityCond(cid, sub, cname, 55.0, mode, cv, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 8))
        end
    end

    # 7A.3: Preactivated ISG-high sentinel subsets (2%, 5%, 10%) at 55 and 500 FFU (6 conditions x 8 seeds = 48 runs)
    for dose in (55.0, 500.0)
        for sf in (0.02, 0.05, 0.10)
            cid += 1 # 15..20
            cname = "SENTINEL_D$(round(Int, dose))_F$(lpad(string(round(Int, 100 * sf)), 2, '0'))"
            push!(conds, HeterogeneityCond(cid, "7A_sentinel", cname, dose, "sentinel", 0.0, sf, 0.0, 0.0, 1.0, 1.0, 1.0, 8))
        end
    end

    # 7B.1: 6x6 macrophage IFN-I x STING->CXCL10 grid at 55 FFU (excluding origin = MOS_ALL_D55_CV00; 35 x 6 = 210 runs)
    alphas = (0.0, 0.05, 0.15, 0.35, 0.70, 1.00)
    betas  = (0.0, 0.20, 0.40, 0.60, 0.80, 1.00)
    for al in alphas
        pa = lpad(string(round(Int, 100 * al)), 3, '0')
        for be in betas
            (al == 0.0 && be == 0.0) && continue
            pb = lpad(string(round(Int, 100 * be)), 3, '0')
            cid += 1 # 21..55
            cname = "STEALTH_A$(pa)_B$(pb)"
            push!(conds, HeterogeneityCond(cid, "7B_stealth", cname, 55.0, "none", 0.0, 0.0, al, be, 1.0, 1.0, 1.0, 6))
        end
    end

    # 7C.1: Uniform basal epithelial IFN secretion scaling (0x..10x, excluding 1x = WT; 6 x 6 = 36 runs)
    for tm in (0.0, 0.2, 0.5, 2.0, 5.0, 10.0)
        cid += 1 # 56..61
        cname = "TONIC_IFN_x$(replace(string(tm), "." => "p"))"
        push!(conds, HeterogeneityCond(cid, "7C_tonic_ifn", cname, 55.0, "none", 0.0, 0.0, 0.0, 0.0, tm, 1.0, 1.0, 6))
    end

    # 7C.2: STING-driven autophagic ADAR1 degradation rate scaling (0x..4x; 4 x 6 = 24 runs)
    for am in (0.0, 0.5, 2.0, 4.0)
        cid += 1 # 62..65
        cname = "STING_ADAR1_x$(replace(string(am), "." => "p"))"
        push!(conds, HeterogeneityCond(cid, "7C_sting_adar1", cname, 55.0, "none", 0.0, 0.0, 0.0, 0.0, 1.0, am, 1.0, 6))
    end

    # 7C.3: Membrane damage ionic recovery rate k_mem_rec scaling (0x..4x; 5 x 6 = 30 runs)
    for mm in (0.0, 0.25, 0.5, 2.0, 4.0)
        cid += 1 # 66..70
        cname = "ESCRT_REP_x$(replace(string(mm), "." => "p"))"
        push!(conds, HeterogeneityCond(cid, "7C_escrt_rep", cname, 55.0, "none", 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, mm, 6))
    end

    # 7A.2 (extended grid points): CV in {10%, 30%, 40%} for IFN-only and Death-only modules (6 x 8 = 48 runs, cond_id 201..206)
    cid_mod = 200
    for (mode, sub, tag) in (("ifn_only", "7A_mosaic_ifn", "IFN"), ("death_only", "7A_mosaic_death", "DEATH"))
        for cv in (0.10, 0.30, 0.40)
            cid_mod += 1 # 201..206
            cname = "MOS_$(tag)_D55_CV$(lpad(string(round(Int, 100 * cv)), 2, '0'))"
            push!(conds, HeterogeneityCond(cid_mod, sub, cname, 55.0, mode, cv, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 8))
        end
    end

    # 7C.4: Direct ESCRT-III plasma membrane mpMLKL/mGSDME pore removal scaling (0x..8x; 6 x 6 = 36 runs, cond_id 3001..3006)
    cid_tail = 3000
    for mm in (0.0, 0.25, 0.5, 2.0, 4.0, 8.0)
        cid_tail += 1 # 3001..3006
        cname = "PORE_CLR_x$(replace(string(mm), "." => "p"))"
        push!(conds, HeterogeneityCond(cid_tail, "7C_pore_clear", cname, 55.0, "none", 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, mm, 6))
    end

    # 7B.2: Full 6x6 macrophage IFN-I x STING->CXCL10 grid at high dose 1,000 FFU (36 x 5 = 180 runs, cond_id 3007..3042)
    for al in alphas
        pa = lpad(string(round(Int, 100 * al)), 3, '0')
        for be in betas
            pb = lpad(string(round(Int, 100 * be)), 3, '0')
            cid_tail += 1 # 3007..3042
            cname = "STEALTH_D1000_A$(pa)_B$(pb)"
            push!(conds, HeterogeneityCond(cid_tail, "7B_stealth_D1000", cname, 1000.0, "none", 0.0, 0.0, al, be, 1.0, 1.0, 1.0, 5))
        end
    end

    # 7B.3: 6-point STING->CXCL10 rerouting slice at 55 FFU (6 x 5 = 30 runs, cond_id 3043..3048)
    for be in betas
        pb = lpad(string(round(Int, 100 * be)), 3, '0')
        cid_tail += 1 # 3043..3048
        cname = "STEALTH_D55_A000_B$(pb)"
        push!(conds, HeterogeneityCond(cid_tail, "7B_stealth_D55", cname, 55.0, "none", 0.0, 0.0, 0.0, be, 1.0, 1.0, 1.0, 5))
    end

    @assert length(conds) == 124 "Expected 124 conditions, got $(length(conds))"
    @assert sum(c.n_seeds for c in conds) == 754 "Expected 754 total runs, got $(sum(c.n_seeds for c in conds))"
    return conds
end

const HETEROGENEITY_CONDS = build_heterogeneity_conditions()

# --- Cell-to-cell protein synthesis variability & sentinel initialization -----

"""Mean-preserving lognormal multiplier `E[xi] = 1` truncated strictly to `[0.10, 8.0]`."""
@inline function _lognorm_mean1(rng::Xoshiro, sigma::Float64)
    sigma <= 0.0 && return 1.0
    return clamp(exp(sigma * randn(rng) - 0.5 * sigma * sigma), 0.10, 8.0)
end

"""
    build_heterogeneity_cell_params!(model, c, p_base) -> NamedTuple{(:cell_ps, :exch_plan, :use_mosaic)}

Construct per-cell ODE parameter structs `cell_ps[1..n_epi]`, per-cell receptor-coupled PDE
exchange plan `exch_plan` (`s_src_by_slot` for `IFNAR`, `IFNLR`, `IFNGR`, `TNFR1`), and exact
analytical `t = 0` steady-state initial conditions across all 20 core synthesized proteins
(or preactivated sentinel subset states), leaving `abmrng(model.abm)` and `ACE2` pools untouched
so founder selection matches uniform wild type (`CV = 0%`) bit-for-bit on shared seeds.
"""
function build_heterogeneity_cell_params!(model::TissueModel, c::HeterogeneityCond, p_base)
    n_epi = model.n_epithelial
    PType = typeof(p_base)
    cell_ps = Vector{PType}(undef, n_epi)

    if c.mosaic_mode == "none"
        fill!(cell_ps, p_base)
        return (cell_ps = cell_ps, exch_plan = TSC.build_exchange_plan(p_base), use_mosaic = false)
    end

    base_r = p_base.rates
    if c.mosaic_mode == "sentinel"
        sent_pairs = Tuple{Symbol, Symbol, Float64}[
            (:signaling, :s_irf1_basal, Float64(base_r.signaling.s_irf1_basal) + 0.80),
        ]
        p_sent_tmp = make_params(rates = build_rates_patch([
            (:epithelium, :s_ifn_i_epi_basal,   Float64(base_r.epithelium.s_ifn_i_epi_basal)   * 10.0),
            (:epithelium, :s_ifn_iii_epi_basal, Float64(base_r.epithelium.s_ifn_iii_epi_basal) * 10.0),
            (:signaling,  :s_irf1_basal,        Float64(base_r.signaling.s_irf1_basal) + 0.80),
        ]); validate = false)
        u_sent = Vector{Float64}(resting_state(p_sent_tmp))
        p_sent = make_params(rates = build_rates_patch(sent_pairs); validate = false)

        i_ace2_f = state_index(p_base, "virus.ACE2_free")
        i_ace2_b = state_index(p_base, "virus.V_ACE2")
        i_ace2_i = state_index(p_base, "virus.ACE2_int")
        rng = Xoshiro(UInt64(model.seed) + 0x9e3779b97f4a7c15)
        for slot in 1:n_epi
            if rand(rng) < c.sentinel_frac
                cell_ps[slot] = p_sent
                af = model.ode_matrix[i_ace2_f, slot]
                ab = model.ode_matrix[i_ace2_b, slot]
                ai = model.ode_matrix[i_ace2_i, slot]
                model.ode_matrix[:, slot] .= u_sent
                model.ode_matrix[i_ace2_f, slot] = af
                model.ode_matrix[i_ace2_b, slot] = ab
                model.ode_matrix[i_ace2_i, slot] = ai
                model.epi_agents[slot].solve_ode = true
            else
                cell_ps[slot] = p_base
            end
        end
        return (cell_ps = cell_ps, exch_plan = TSC.build_exchange_plan(p_base), use_mosaic = true)
    end

    sigma      = sqrt(log(1.0 + c.cv_frac * c.cv_frac))
    do_ifn     = (c.mosaic_mode == "all" || c.mosaic_mode == "ifn_only")
    do_death   = (c.mosaic_mode == "all" || c.mosaic_mode == "death_only")
    rec_only   = (c.mosaic_mode == "receptors_only")

    sig      = base_r.signaling
    tnf      = base_r.tnf_nfkb
    cs       = base_r.caspase_switch
    nec      = base_r.necroptosis
    apo      = base_r.apoptosis
    pyr      = base_r.pyroptosis
    inp_rest = Intracellular.resting_inputs(base_r)
    ss_base  = Intracellular._uninfected_ifn_signaling_ss(sig, inp_rest)

    avp_b    = Float64(sig.k_avp_syn_isgf3)   * ss_base.aISGF3 + Float64(sig.k_avp_syn_irf1) * ss_base.IRF1
    mda5_b   = Float64(sig.k_mda5_syn_isgf3)  * ss_base.aISGF3
    adar1_b  = Float64(sig.s_adar1_basal)     + Float64(sig.k_adar1_syn_isgf3) * ss_base.aISGF3
    cyld_b   = Float64(tnf.s_cyld_basal)      + Float64(sig.k_cyld_syn_irf1)   * ss_base.IRF1
    pcasp8_b = Float64(cs.s_procasp8_basal)   + Float64(sig.k_procasp8_syn_irf1) * ss_base.IRF1
    zbp1_b   = Float64(sig.k_zbp1_syn_isgf3)  * ss_base.aISGF3 + Float64(sig.k_zbp1_syn_irf1) * ss_base.IRF1
    mlkl_b   = Float64(nec.s_mlkl_basal)      + Float64(sig.k_mlkl_syn_irf1)   * ss_base.IRF1
    gsdme_b  = Float64(pyr.s_gsdme_basal)     + Float64(sig.k_gsdme_syn_isgf3) * ss_base.aISGF3 + Float64(sig.k_gsdme_syn_irf1) * ss_base.IRF1

    idx_ifnarf  = state_index(p_base, "signaling.IFNAR_free")
    idx_aifnar  = state_index(p_base, "signaling.aIFNAR")
    idx_aifnari = state_index(p_base, "signaling.aIFNAR_int")
    idx_ifnari  = state_index(p_base, "signaling.IFNAR_int")

    idx_ifnlrf  = state_index(p_base, "signaling.IFNLR_free")
    idx_aifnlr  = state_index(p_base, "signaling.aIFNLR")
    idx_ifnlri  = state_index(p_base, "signaling.IFNLR_int")

    idx_ifngrf  = state_index(p_base, "signaling.IFNGR_free")
    idx_ifngri  = state_index(p_base, "signaling.IFNGR_int")

    idx_tnfrf   = state_index(p_base, "tnf_nfkb.TNFR1_free")
    idx_tnfri   = state_index(p_base, "tnf_nfkb.TNFR1_int")

    idx_stat1   = state_index(p_base, "signaling.STAT1")
    idx_pstat1  = state_index(p_base, "signaling.pSTAT1")
    idx_stat2   = state_index(p_base, "signaling.STAT2")
    idx_pstat2  = state_index(p_base, "signaling.pSTAT2")
    idx_aisgf3  = state_index(p_base, "signaling.aISGF3")
    idx_irf1    = state_index(p_base, "signaling.IRF1")
    idx_avp     = state_index(p_base, "signaling.AVP")
    idx_sting   = state_index(p_base, "signaling.STING")
    idx_mda5    = state_index(p_base, "signaling.MDA5")
    idx_adar1   = state_index(p_base, "signaling.ADAR1")

    idx_ciap    = state_index(p_base, "tnf_nfkb.cIAP")
    idx_cyld    = state_index(p_base, "tnf_nfkb.CYLD")
    idx_ripk1   = state_index(p_base, "core.RIPK1")
    idx_ripk3   = state_index(p_base, "core.RIPK3")
    idx_pcasp8  = state_index(p_base, "core.proCASP8")
    idx_casp3   = state_index(p_base, "core.CASP3")
    idx_flipl   = state_index(p_base, "caspase_switch.FLIPL")
    idx_zbp1    = state_index(p_base, "necroptosis.ZBP1")
    idx_mlkl    = state_index(p_base, "necroptosis.MLKL")
    idx_baxbak  = state_index(p_base, "apoptosis.BAXBAK")
    idx_xiap    = state_index(p_base, "apoptosis.XIAP")
    idx_gsdme   = state_index(p_base, "pyroptosis.GSDME")

    s_tnfr1_vec = (do_death || rec_only) ? Vector{Float64}(undef, n_epi) : nothing
    s_ifngr_vec = (do_ifn   || rec_only) ? Vector{Float64}(undef, n_epi) : nothing
    s_ifnar_vec = (do_ifn   || rec_only) ? Vector{Float64}(undef, n_epi) : nothing
    s_ifnlr_vec = (do_ifn   || rec_only) ? Vector{Float64}(undef, n_epi) : nothing

    pairs_buf = Tuple{Symbol, Symbol, Float64}[]
    sizehint!(pairs_buf, 28)

    for slot in 1:n_epi
        rng = Xoshiro(UInt64(model.seed) * 0x517cc1b727220a95 + UInt64(slot) * 0x9e3779b97f4a7c15)
        empty!(pairs_buf)

        if do_ifn || rec_only
            xi_ifnar = _lognorm_mean1(rng, sigma)
            xi_ifnlr = _lognorm_mean1(rng, sigma)
            xi_ifngr = _lognorm_mean1(rng, sigma)

            s_ifnar_s = Float64(sig.s_ifnar_basal) * xi_ifnar
            s_ifnlr_s = Float64(sig.s_ifnlr_basal) * xi_ifnlr
            s_ifngr_s = Float64(sig.s_ifngr_basal) * xi_ifngr
            s_ifnar_vec[slot] = s_ifnar_s
            s_ifnlr_vec[slot] = s_ifnlr_s
            s_ifngr_vec[slot] = s_ifngr_s

            push!(pairs_buf, (:signaling, :s_ifnar_basal, s_ifnar_s))
            push!(pairs_buf, (:signaling, :s_ifnlr_basal, s_ifnlr_s))
            push!(pairs_buf, (:signaling, :s_ifngr_basal, s_ifngr_s))

            model.ode_matrix[idx_ifnarf,  slot] *= xi_ifnar
            model.ode_matrix[idx_aifnar,  slot] *= xi_ifnar
            model.ode_matrix[idx_aifnari, slot] *= xi_ifnar
            model.ode_matrix[idx_ifnari,  slot] *= xi_ifnar

            model.ode_matrix[idx_ifnlrf,  slot] *= xi_ifnlr
            model.ode_matrix[idx_aifnlr,  slot] *= xi_ifnlr
            model.ode_matrix[idx_ifnlri,  slot] *= xi_ifnlr

            model.ode_matrix[idx_ifngrf,  slot] *= xi_ifngr
            model.ode_matrix[idx_ifngri,  slot] *= xi_ifngr

            if do_ifn
                xi_stat1 = _lognorm_mean1(rng, sigma)
                xi_stat2 = _lognorm_mean1(rng, sigma)
                xi_sting = _lognorm_mean1(rng, sigma)
                xi_mda5  = _lognorm_mean1(rng, sigma)
                xi_adar1 = _lognorm_mean1(rng, sigma)

                push!(pairs_buf, (:signaling, :s_stat1_basal,     Float64(sig.s_stat1_basal)     * xi_stat1))
                push!(pairs_buf, (:signaling, :s_stat2_basal,     Float64(sig.s_stat2_basal)     * xi_stat2))
                push!(pairs_buf, (:signaling, :s_sting_basal,     Float64(sig.s_sting_basal)     * xi_sting))
                push!(pairs_buf, (:signaling, :k_mda5_syn_isgf3,  Float64(sig.k_mda5_syn_isgf3)  * xi_mda5))
                push!(pairs_buf, (:signaling, :s_adar1_basal,     Float64(sig.s_adar1_basal)     * xi_adar1))
                push!(pairs_buf, (:signaling, :k_adar1_syn_isgf3, Float64(sig.k_adar1_syn_isgf3) * xi_adar1))

                model.ode_matrix[idx_sting, slot] *= xi_sting
            end
        end

        if do_death || rec_only
            xi_tnfr = _lognorm_mean1(rng, sigma)
            s_tnfr_s = Float64(tnf.s_tnfr1_basal) * xi_tnfr
            s_tnfr1_vec[slot] = s_tnfr_s
            push!(pairs_buf, (:tnf_nfkb, :s_tnfr1_basal, s_tnfr_s))
            model.ode_matrix[idx_tnfrf, slot] *= xi_tnfr
            model.ode_matrix[idx_tnfri, slot] *= xi_tnfr

            if do_death
                xi_ciap  = _lognorm_mean1(rng, sigma)
                xi_ripk1 = _lognorm_mean1(rng, sigma)
                xi_ripk3 = _lognorm_mean1(rng, sigma)
                xi_casp8 = _lognorm_mean1(rng, sigma)
                xi_flipl = _lognorm_mean1(rng, sigma)
                xi_zbp1  = _lognorm_mean1(rng, sigma)
                xi_mlkl  = _lognorm_mean1(rng, sigma)
                xi_bax   = _lognorm_mean1(rng, sigma)
                xi_casp3 = _lognorm_mean1(rng, sigma)
                xi_xiap  = _lognorm_mean1(rng, sigma)
                xi_gsdme = _lognorm_mean1(rng, sigma)

                push!(pairs_buf, (:tnf_nfkb,       :s_ciap_basal,        Float64(tnf.s_ciap_basal)        * xi_ciap))
                push!(pairs_buf, (:tnf_nfkb,       :s_ripk1_basal,       Float64(tnf.s_ripk1_basal)       * xi_ripk1))
                push!(pairs_buf, (:necroptosis,    :s_ripk3_basal,       Float64(nec.s_ripk3_basal)       * xi_ripk3))
                push!(pairs_buf, (:caspase_switch, :s_procasp8_basal,    Float64(cs.s_procasp8_basal)     * xi_casp8))
                push!(pairs_buf, (:signaling,      :k_procasp8_syn_irf1, Float64(sig.k_procasp8_syn_irf1) * xi_casp8))
                push!(pairs_buf, (:caspase_switch, :s_flipl_basal,       Float64(cs.s_flipl_basal)        * xi_flipl))
                push!(pairs_buf, (:signaling,      :k_zbp1_syn_isgf3,    Float64(sig.k_zbp1_syn_isgf3)    * xi_zbp1))
                push!(pairs_buf, (:signaling,      :k_zbp1_syn_irf1,     Float64(sig.k_zbp1_syn_irf1)     * xi_zbp1))
                push!(pairs_buf, (:necroptosis,    :s_mlkl_basal,        Float64(nec.s_mlkl_basal)        * xi_mlkl))
                push!(pairs_buf, (:signaling,      :k_mlkl_syn_irf1,     Float64(sig.k_mlkl_syn_irf1)     * xi_mlkl))
                push!(pairs_buf, (:apoptosis,      :s_baxbak_basal,      Float64(apo.s_baxbak_basal)      * xi_bax))
                push!(pairs_buf, (:apoptosis,      :s_casp3_basal,       Float64(apo.s_casp3_basal)       * xi_casp3))
                push!(pairs_buf, (:apoptosis,      :s_xiap_basal,        Float64(apo.s_xiap_basal)        * xi_xiap))
                push!(pairs_buf, (:pyroptosis,     :s_gsdme_basal,       Float64(pyr.s_gsdme_basal)       * xi_gsdme))
                push!(pairs_buf, (:signaling,      :k_gsdme_syn_isgf3,   Float64(sig.k_gsdme_syn_isgf3)   * xi_gsdme))
                push!(pairs_buf, (:signaling,      :k_gsdme_syn_irf1,    Float64(sig.k_gsdme_syn_irf1)    * xi_gsdme))

                model.ode_matrix[idx_ciap,   slot] *= xi_ciap
                model.ode_matrix[idx_ripk1,  slot] *= xi_ripk1
                model.ode_matrix[idx_ripk3,  slot] *= xi_ripk3
                model.ode_matrix[idx_flipl,  slot] *= xi_flipl
                model.ode_matrix[idx_baxbak, slot] *= xi_bax
                model.ode_matrix[idx_casp3,  slot] *= xi_casp3
                model.ode_matrix[idx_xiap,   slot] *= xi_xiap
            end
        end

        cp = make_params(rates = build_rates_patch(pairs_buf); validate = false)
        cell_ps[slot] = cp

        q_sig = cp.rates.signaling
        q_tnf = cp.rates.tnf_nfkb
        q_cs  = cp.rates.caspase_switch
        q_nec = cp.rates.necroptosis
        q_pyr = cp.rates.pyroptosis
        ss = Intracellular._uninfected_ifn_signaling_ss(q_sig, inp_rest)

        model.ode_matrix[idx_stat1,  slot] *= ss.STAT1  / ss_base.STAT1
        model.ode_matrix[idx_pstat1, slot] *= ss.pSTAT1 / ss_base.pSTAT1
        model.ode_matrix[idx_stat2,  slot] *= ss.STAT2  / ss_base.STAT2
        model.ode_matrix[idx_pstat2, slot] *= ss.pSTAT2 / ss_base.pSTAT2
        model.ode_matrix[idx_aisgf3, slot] *= ss.aISGF3 / ss_base.aISGF3
        model.ode_matrix[idx_irf1,   slot] *= ss.IRF1   / ss_base.IRF1
        model.ode_matrix[idx_avp,    slot] *= (Float64(q_sig.k_avp_syn_isgf3)   * ss.aISGF3 + Float64(q_sig.k_avp_syn_irf1)  * ss.IRF1) / avp_b
        model.ode_matrix[idx_mda5,   slot] *= (Float64(q_sig.k_mda5_syn_isgf3)  * ss.aISGF3) / mda5_b
        model.ode_matrix[idx_adar1,  slot] *= (Float64(q_sig.s_adar1_basal)     + Float64(q_sig.k_adar1_syn_isgf3) * ss.aISGF3) / adar1_b
        model.ode_matrix[idx_cyld,   slot] *= (Float64(q_tnf.s_cyld_basal)      + Float64(q_sig.k_cyld_syn_irf1)   * ss.IRF1)   / cyld_b
        model.ode_matrix[idx_pcasp8, slot] *= (Float64(q_cs.s_procasp8_basal)   + Float64(q_sig.k_procasp8_syn_irf1) * ss.IRF1) / pcasp8_b
        model.ode_matrix[idx_zbp1,   slot] *= (Float64(q_sig.k_zbp1_syn_isgf3)  * ss.aISGF3 + Float64(q_sig.k_zbp1_syn_irf1)  * ss.IRF1) / zbp1_b
        model.ode_matrix[idx_mlkl,   slot] *= (Float64(q_nec.s_mlkl_basal)      + Float64(q_sig.k_mlkl_syn_irf1)   * ss.IRF1)   / mlkl_b
        model.ode_matrix[idx_gsdme,  slot] *= (Float64(q_pyr.s_gsdme_basal)     + Float64(q_sig.k_gsdme_syn_isgf3) * ss.aISGF3 + Float64(q_sig.k_gsdme_syn_irf1) * ss.IRF1) / gsdme_b
    end

    exch_plan = TSC.build_exchange_plan(
        p_base;
        s_src_by_slot = (
            s_tnfr1_basal = s_tnfr1_vec,
            s_ifngr_basal = s_ifngr_vec,
            s_ifnar_basal = s_ifnar_vec,
            s_ifnlr_basal = s_ifnlr_vec,
        ),
    )
    return (cell_ps = cell_ps, exch_plan = exch_plan, use_mosaic = true)
end

"""Threaded batch ODE step for active epithelial cells carrying cell-specific parameters `cell_ps[slot]`."""
function step_active_odes_mosaic!(model::TissueModel, cell_ps::Vector{PType}, proto_p::PType; P_idx = nothing) where {PType}
    t_start = model.time
    t_end   = t_start + model.dt_abm
    tspan   = (t_start, t_end)

    mass_rescale = Float32(model.subvoxels_per_cell)
    dt_sub = Float64(model.dt_abm) / max(1, size(model.exch_traj, 4) - 1)
    k_vir_exp = Float64(proto_p.rates.virus.k_vir_exp)
    f_vir_inf = Float64(proto_p.rates.virus.f_vir_inf)
    cell_vol_um3 = Float32(Float64(model.voxel_volume) * model.subvoxels_per_cell)
    fno_V = findfirst(==(:V), keys(model.pde_fields))

    epi = model.epi_agents
    n_epi = length(epi)
    n_epi == 0 && return nothing

    proto_slot = Int(epi[1].ode_slot)
    @inbounds for i in 1:n_epi
        if epi[i].life == TSC.Alive
            proto_slot = Int(epi[i].ode_slot)
            break
        end
    end

    num = proto_p.rates.numerical
    theta_v    = Float64(num.theta_v_wake)
    theta_tnf  = Float64(num.theta_tnf_wake)
    theta_ifn1 = Float64(num.m_ifn_wake_tonic) * tonic_ifn1_nM(proto_p.rates)
    theta_ifn3 = Float64(num.m_ifn_wake_tonic) * tonic_ifn3_nM(proto_p.rates)
    theta_ifn2 = Float64(num.theta_ifn_ii_wake)
    theta_damp = Float64(num.theta_damp_wake)

    proto_local = with_inputs(
        with_traces(
            with_receptor(proto_p, 1.0, 1.0),
            TSC.cell_traces(model, proto_slot, dt_sub));
        cGAMP = 0.0,
        DAMP  = 0.0,
    )
    LType = typeof(proto_local)
    u_proto = @view model.ode_matrix[:, proto_slot]
    pool = TSC._get_integrator_pool(u_proto, tspan, proto_local, max(1, Threads.nthreads()))

    export_rate_of = zeros(Float64, n_epi)
    nworkers = min(length(pool), max(1, cld(n_epi, 16)))
    cursor = Threads.Atomic{Int}(1)
    fields = model.pde_fields
    fp_idx = model.epi_fp_idx
    fp_ptr = model.epi_fp_ptr

    @sync for w in 1:nworkers
        Threads.@spawn begin
            integ = pool[w]
            while true
                lo = Threads.atomic_add!(cursor, 16)
                lo > n_epi && break
                hi = min(lo + 15, n_epi)
                @inbounds for i in lo:hi
                    agent = epi[i]
                    slot = Int(agent.ode_slot)
                    fp_lo = fp_ptr[slot]
                    fp_hi = fp_ptr[slot + 1] - Int32(1)
                    TSC.maybe_wake_epithelial_csr!(agent, fields, fp_idx, fp_lo, fp_hi,
                                                   theta_v, theta_tnf, theta_ifn1, theta_ifn3,
                                                   theta_ifn2, theta_damp)
                    agent.solve_ode || continue

                    damp_ext = TSC.footprint_mean_csr(fields.DAMP, fp_idx, fp_lo, fp_hi)
                    u_slice = @view model.ode_matrix[:, slot]
                    ace2_scale = agent.ace2_positive ? 1.0 : 0.0
                    cp = cell_ps[slot]
                    local_p = with_inputs(
                        with_traces(
                            with_receptor(cp, ace2_scale, Float64(agent.momp_scale)),
                            TSC.cell_traces(model, slot, dt_sub));
                        cGAMP = 0.0,
                        DAMP  = damp_ext,
                    )

                    P_before = P_idx === nothing ? 0.0 : u_slice[P_idx]
                    retcode = if local_p isa LType
                        advance_cell_cached!(integ, u_slice, tspan, local_p)
                    else
                        advance_cell!(u_slice, tspan, local_p)
                    end
                    if TSC.SciMLBase.successful_retcode(retcode) && P_idx !== nothing && k_vir_exp > 0.0
                        export_rate_of[i] = 0.5 * k_vir_exp * f_vir_inf * (P_before + u_slice[P_idx])
                    end
                end
            end
        end
    end

    @inbounds for i in 1:n_epi
        r = export_rate_of[i]
        r > 0.0 || continue
        slot = Int(epi[i].ode_slot)
        rate_density = Float32(r) / cell_vol_um3 * mass_rescale
        TSC.deposit_rate_csr!(model, fno_V, fp_idx, fp_ptr[slot], fp_ptr[slot + 1] - Int32(1), rate_density)
    end
    return nothing
end

"""Counterfactual secretion fluxes for macrophage IFN-I (`alpha_mac_ifn1`) and direct `aSTING -> CXCL10` (`beta_sting_cxcl10`)."""
function deposit_stealth_counterfactuals!(
    model::TissueModel, ode_params,
    alpha_mac_ifn1::Float64, beta_sting_cxcl10::Float64,
    aSTING_idx::Int, aNFkB_idx::Int,
)
    fnames = keys(model.pde_fields)
    mass_rescale = Float32(model.subvoxels_per_cell)

    if alpha_mac_ifn1 > 0.0
        fno_ifn1 = findfirst(==(:IFN_I), fnames)
        q_mac    = ode_params.rates.macrophage
        V_mac64  = Float64(q_mac.V_mac)
        r_mac    = sphere_radius(V_mac64)
        V_site   = Float64(model.voxel_volume) * model.subvoxels_per_cell
        boost_m  = Float32(cell_to_interstitial(V_mac64, V_site, Float64(model.phi_porosity)))
        rate_ref = Float32(alpha_mac_ifn1 * Float64(q_mac.s_mac_sec_gain) * Float64(q_mac.m_mac_tnf_sec)) * boost_m * mass_rescale
        dx = model.pde_dx
        for ag in allagents(model.abm)
            ag.kind == TSC.MacrophageKind || continue
            ag.activity_timer > 0.0f0 || continue
            TSC.deposit_rate!(model, fno_ifn1, ag.pos, dx, rate_ref * ag.activity_timer, r_mac)
        end
    end

    if beta_sting_cxcl10 > 0.0
        fno_cxcl10 = findfirst(==(:CXCL10), fnames)
        q_epi = ode_params.rates.epithelium
        gain  = Float32(cytoplasm_to_interstitial(Float64(model.phi_porosity))) * mass_rescale
        k_st  = beta_sting_cxcl10 * Float64(q_epi.k_cxcl10_epi_sec_isgf3)
        k_co  = Float64(q_epi.k_cxcl10_coop_nfkb)
        fp_idx = model.epi_fp_idx
        fp_ptr = model.epi_fp_ptr
        @inbounds for ag in model.epi_agents
            (ag.life == TSC.Alive && ag.solve_ode) || continue
            slot = Int(ag.ode_slot)
            ast  = model.ode_matrix[aSTING_idx, slot]
            ast > 0.0 || continue
            anf  = model.ode_matrix[aNFkB_idx, slot]
            extra_isre = k_st * ast
            extra_prod = extra_isre + k_co * anf * extra_isre
            extra_prod > 0.0 && TSC.deposit_rate_csr!(model, fno_cxcl10, fp_idx, fp_ptr[slot], fp_ptr[slot + 1] - Int32(1), Float32(extra_prod) * gain)
        end
    end
    return nothing
end

"""Unified macrostep supporting per-cell receptor/synthesis mosaicism and macrophage/STING counterfactuals."""
function model_step_heterogeneity!(
    model::TissueModel, ode_params, cell_ps, exch_plan, use_mosaic::Bool,
    alpha_mac_ifn1::Float64, beta_sting_cxcl10::Float64,
)
    proteolysis_idx = state_index(ode_params, "apoptosis.proteolysis")
    mpMLKL_idx      = state_index(ode_params, "necroptosis.mpMLKL")
    mGSDME_idx      = state_index(ode_params, "pyroptosis.mGSDME")
    damage_idx      = state_index(ode_params, "stress.membrane_damage")
    V_int_idx       = state_index(ode_params, "virus.vRNA")
    V_asm_idx       = state_index(ode_params, "virus.V_assembled")
    cGAMP_idx       = state_index(ode_params, "signaling.cGAMP_int")
    aSTING_idx      = state_index(ode_params, "signaling.aSTING")
    aMDA5_idx       = state_index(ode_params, "signaling.aMDA5")
    aISGF3_idx      = state_index(ode_params, "signaling.aISGF3")
    aNFkB_idx       = state_index(ode_params, "tnf_nfkb.aNFkB")
    GZMB_idx        = state_index(ode_params, "stress.GZMB")
    ROS_idx         = state_index(ode_params, "stress.ROS")
    IRF1_idx        = state_index(ode_params, "signaling.IRF1")

    if model.time == 0.0 && isempty(model.uptake_fieldno)
        TSC._prime_initial_constitutive_fluxes!(model, ode_params)
    end

    TSC.step_pde_diffusion!(model, ode_params.rates.extracellular.k_apical_clear,
                            ode_params.rates.numerical.n_diffusion_substeps,
                            ode_params.rates.extracellular.k_basal_clear;
                            exch_plan = exch_plan,
                            extracellular = ode_params.rates.extracellular)

    if use_mosaic
        step_active_odes_mosaic!(model, cell_ps, ode_params; P_idx = V_asm_idx)
    else
        TSC.step_active_odes!(model, ode_params; P_idx = V_asm_idx)
    end

    TSC.transfer_juxtacrine_cgamp!(model, cGAMP_idx,
                                   ode_params.rates.epithelium.k_cgamp_gj,
                                   ode_params.rates.numerical.theta_cgamp_wake,
                                   ode_params.rates.numerical.gap_junction_contact_slack)
    TSC.secrete_epithelial_cytokines!(
        model,
        (aSTING = aSTING_idx, aMDA5 = aMDA5_idx, aISGF3 = aISGF3_idx,
         aNFkB = aNFkB_idx, IRF1 = IRF1_idx, V = V_int_idx, ROS = ROS_idx),
        ode_params.rates.epithelium,
        ode_params.rates.stress,
    )
    if alpha_mac_ifn1 > 0.0 || beta_sting_cxcl10 > 0.0
        deposit_stealth_counterfactuals!(model, ode_params, alpha_mac_ifn1, beta_sting_cxcl10, aSTING_idx, aNFkB_idx)
    end

    epi_r = ode_params.rates.epithelium
    mac_r = ode_params.rates.macrophage
    neu_r = ode_params.rates.neutrophil
    TSC.process_cell_fates_and_releases!(
        model, proteolysis_idx, mpMLKL_idx, mGSDME_idx, V_int_idx,
        epi_r.Q_epi_fms, epi_r.tau_epi_fms_rel,
        ode_params.rates.mechanics.k_rep_epi_apop,
        epi_r.tau_epi_sec_nec, epi_r.k_corpse_deg,
        mac_r.k_phago_uptake, mac_r.m_mac_spare_mem, neu_r.m_neu_spare_mem,
        mac_r.k_phago_digest, epi_r.Q_epi_damp, epi_r.tau_epi_damp_rel;
        V_asm_idx = V_asm_idx, damage_idx = damage_idx, rates = ode_params.rates,
        tau_epi_rupture_min = epi_r.tau_epi_rupture_min,
        tau_epi_rupture_max = epi_r.tau_epi_rupture_max,
        f_vir_inf = ode_params.rates.virus.f_vir_inf,
    )
    TSC.step_immune_lifecycle!(model,
        (m, a) -> TSC.neutrophil_death_trace!(m, a, neu_r.Q_neu_fms, Float64(neu_r.V_neu)))
    TSC.step_endothelial_activation!(model, ode_params.rates.extracellular)
    TSC.step_macrophages!(model, ode_params)
    TSC.step_nk!(model, ode_params, GZMB_idx, ROS_idx, IRF1_idx, aISGF3_idx)
    TSC.step_neutrophils!(model, ode_params)
    TSC.step_mechanics!(model, ode_params)
    model.time += model.dt_abm
    return nothing
end

function prepare_heterogeneity_base_params(c::HeterogeneityCond, base_r, p_wt, u_wt::Vector{Float64})
    pairs = Tuple{Symbol, Symbol, Float64}[]
    if c.tonic_mult != 1.0
        push!(pairs, (:epithelium, :s_ifn_i_epi_basal,   Float64(base_r.epithelium.s_ifn_i_epi_basal)   * c.tonic_mult))
        push!(pairs, (:epithelium, :s_ifn_iii_epi_basal, Float64(base_r.epithelium.s_ifn_iii_epi_basal) * c.tonic_mult))
    end
    if c.adar1_deg_mult != 1.0
        push!(pairs, (:signaling, :k_adar1_deg_asting, Float64(base_r.signaling.k_adar1_deg_asting) * c.adar1_deg_mult))
    end
    if c.mem_rec_mult != 1.0
        if c.substage == "7C_pore_clear"
            push!(pairs, (:necroptosis, :k_mpmlkl_deg, max(0.0, Float64(base_r.necroptosis.k_mpmlkl_deg) * c.mem_rec_mult)))
            push!(pairs, (:pyroptosis,  :k_mgsdme_deg, max(0.0, Float64(base_r.pyroptosis.k_mgsdme_deg)  * c.mem_rec_mult)))
        else
            push!(pairs, (:stress, :k_mem_rec, max(0.0, Float64(base_r.stress.k_mem_rec) * c.mem_rec_mult)))
        end
    end
    isempty(pairs) && return (p_base = p_wt, u_rest = u_wt)
    p_b = make_params(rates = build_rates_patch(pairs); validate = false)
    u_b = Vector{Float64}(resting_state(p_b))
    return (p_base = p_b, u_rest = u_b)
end

# --- Single-replicate 3D evaluation -------------------------------------------

function eval_heterogeneity_seed(
    c::HeterogeneityCond, prep, seed::Int;
    domain_um::NTuple{3, Float64} = DOMAIN_S7,
    stroma_h::Float64 = STROMA_S7,
    sim_hours::Float64 = 120.0,
)
    t0 = time()
    p_base = prep.p_base
    model  = initialize_model(prep.u_rest, p_base; domain = domain_um, stroma_height = stroma_h, seed = seed)
    mos    = build_heterogeneity_cell_params!(model, c, p_base)

    Lx, Ly, _ = model.domain
    cx, cy = 0.5 * Lx, 0.5 * Ly
    inoc = inoculate_aerosol_pellicle!(model, p_base;
                                       challenge_ffu = c.dose_ffu,
                                       center_xy = (cx, cy),
                                       spread_radius = c.dose_ffu >= 800.0 ? 55.0 : 25.0,
                                       condition_on_establishment = true)

    iv    = state_index(p_base, "virus.vRNA")
    v_min = Float64(p_base.rates.virus.K50_vrna_rep)
    n_epi = model.n_epithelial
    vox_v = Float64(model.voxel_volume)

    dx = Float64(model.pde_dx)
    nx_p, ny_p, nz_p = size(model.pde_fields.V)
    iz_stroma = 0
    while (iz_stroma + 0.5) * dx < model.stroma_height && iz_stroma < nz_p
        iz_stroma += 1
    end
    iz_str_top = max(1, iz_stroma)

    focus_xy = Tuple{Int, Int}[]
    for iy in 1:ny_p, ix in 1:nx_p
        hypot((ix - 0.5) * dx - cx, (iy - 0.5) * dx - cy) <= 150.0 && push!(focus_xy, (ix, iy))
    end

    fnames   = collect(Symbol, keys(model.pde_fields))
    peak_max = Dict{Symbol, Float64}(nm => 0.0 for nm in fnames)
    tot_peak = Dict{Symbol, Float64}(nm => 0.0 for nm in fnames)
    tot_auc  = Dict{Symbol, Float64}(nm => 0.0 for nm in fnames)

    focus_damp_p95_peak  = 0.0
    stroma_damp_p95_peak = 0.0
    endo_act_peak = Float64(maximum(model.endo_activation))

    neu_onset_h = NaN; neu_peak_n = 0; neu_net_peak_n = 0
    mac_onset_h = NaN; mac_peak_n = 0; mac_act_peak_n = 0
    nk_onset_h  = NaN; nk_peak_n  = 0; nk_lic_peak_n  = 0

    t_inf_of    = fill(NaN32, n_epi)
    t_commit_of = fill(NaN32, n_epi)
    @inbounds for a in model.epi_agents
        sl = Int(a.ode_slot)
        model.ode_matrix[iv, sl] >= 1.0 && (t_inf_of[sl] = 0.0f0)
    end

    r90_invaded_peak = 0.0
    r_buf    = Float64[]
    str_buf  = Float32[]
    foc_buf  = Float32[]
    alive_96 = n_epi

    n_steps = round(Int, sim_hours / model.dt_abm)
    dt = model.dt_abm

    for step in 1:n_steps
        model_step_heterogeneity!(
            model, p_base, mos.cell_ps, mos.exch_plan, mos.use_mosaic,
            c.alpha_mac_ifn1, c.beta_sting_cxcl10,
        )
        t = model.time
        tf32 = Float32(t)

        @inbounds for a in model.epi_agents
            sl = Int(a.ode_slot)
            isnan(t_inf_of[sl]) && model.ode_matrix[iv, sl] >= v_min && (t_inf_of[sl] = tf32)
            isnan(t_commit_of[sl]) && a.latch_triggered && (t_commit_of[sl] = tf32)
        end

        if step % 5 == 0 || step == n_steps
            dt_int = step == n_steps && (n_steps % 5 != 0) ? (n_steps % 5) * dt : 5.0 * dt
            for nm in fnames
                f = getfield(model.pde_fields, nm)
                mx = Float64(maximum(f))
                mx > peak_max[nm] && (peak_max[nm] = mx)
                scale_tot = nm === :V ? vox_v : (vox_v * Float64(model.phi_porosity) * 1.0e-9)
                tot_now = Float64(sum(f)) * scale_tot
                tot_now > tot_peak[nm] && (tot_peak[nm] = tot_now)
                tot_auc[nm] += tot_now * dt_int
            end

            _, d_p95 = _p95_stroma_field!(str_buf, model.pde_fields.DAMP, iz_str_top)
            d_p95 > stroma_damp_p95_peak && (stroma_damp_p95_peak = d_p95)

            if !isempty(focus_xy)
                fD = model.pde_fields.DAMP
                resize!(foc_buf, length(focus_xy) * iz_str_top)
                q = 0
                @inbounds for iz in 1:iz_str_top, (ix, iy) in focus_xy
                    q += 1
                    foc_buf[q] = fD[ix, iy, iz]
                end
                sort!(foc_buf)
                fp95 = Float64(foc_buf[clamp(ceil(Int, 0.95 * length(foc_buf)), 1, length(foc_buf))])
                fp95 > focus_damp_p95_peak && (focus_damp_p95_peak = fp95)
            end

            emx = Float64(maximum(model.endo_activation))
            emx > endo_act_peak && (endo_act_peak = emx)
        end

        if step % 20 == 0 || step == n_steps
            empty!(r_buf)
            @inbounds for a in model.epi_agents
                sl = Int(a.ode_slot)
                inv = (a.life == TSC.Alive && model.ode_matrix[iv, sl] >= v_min) ||
                      (a.life != TSC.Alive && isfinite(a.V_at_death) && Float64(a.V_at_death) >= v_min)
                inv && push!(r_buf, hypot(a.pos[1] - cx, a.pos[2] - cy))
            end
            if !isempty(r_buf)
                sort!(r_buf)
                rp = r_buf[clamp(ceil(Int, 0.90 * length(r_buf)), 1, length(r_buf))]
                rp > r90_invaded_peak && (r90_invaded_peak = rp)
            end
        end

        n_neu_rec = 0; n_neu_net = 0
        n_mac_rec = 0; n_mac_act = 0
        n_nk_rec  = 0; n_nk_lic  = 0
        for a in allagents(model.abm)
            a.kind == TSC.Epithelium && continue
            if a.kind == TSC.NeutrophilKind
                if a.life == TSC.Alive
                    a.is_recruited && (n_neu_rec += 1)
                else
                    n_neu_net += 1
                end
            elseif a.kind == TSC.MacrophageKind
                a.is_recruited && (n_mac_rec += 1)
                a.is_activated && (n_mac_act += 1)
            elseif a.kind == TSC.NKKind
                a.is_recruited && (n_nk_rec += 1)
                a.is_activated && (n_nk_lic += 1)
            end
        end
        isnan(neu_onset_h) && n_neu_rec >= 1 && (neu_onset_h = t)
        isnan(mac_onset_h) && n_mac_rec >= 1 && (mac_onset_h = t)
        isnan(nk_onset_h)  && n_nk_rec  >= 1 && (nk_onset_h  = t)
        n_neu_rec > neu_peak_n     && (neu_peak_n     = n_neu_rec)
        n_neu_net > neu_net_peak_n && (neu_net_peak_n = n_neu_net)
        n_mac_rec > mac_peak_n     && (mac_peak_n     = n_mac_rec)
        n_mac_act > mac_act_peak_n && (mac_act_peak_n = n_mac_act)
        n_nk_rec  > nk_peak_n      && (nk_peak_n      = n_nk_rec)
        n_nk_lic  > nk_lic_peak_n  && (nk_lic_peak_n  = n_nk_lic)

        if isapprox(t, 96.0; atol = 1.0e-5)
            alive_96 = count(a -> a.life == TSC.Alive, model.epi_agents)
        end
    end

    att = death_attribution(model, v_min)
    alive_120 = count(a -> a.life == TSC.Alive, model.epi_agents)
    n_sec_nec = count(a -> a.secondary_necrosis, model.epi_agents)
    n_cleared = count(a -> a.life == TSC.ClearedMatrix, model.epi_agents)

    commit_times = Float64[]
    inf_lts      = Float64[]
    n_ever_inf   = 0
    for a in model.epi_agents
        sl = Int(a.ode_slot)
        ti = t_inf_of[sl]
        tc = t_commit_of[sl]
        !isnan(tc) && push!(commit_times, Float64(tc))
        if !isnan(ti)
            n_ever_inf += 1
            lt = isnan(tc) ? (sim_hours - Float64(ti)) : max(0.0, Float64(tc) - Float64(ti))
            push!(inf_lts, lt)
        end
    end
    sort!(commit_times)
    sort!(inf_lts)
    commit_sd_h  = length(commit_times) >= 2 ? std(commit_times) : 0.0
    commit_iqr_h = length(commit_times) >= 2 ?
        (commit_times[clamp(ceil(Int, 0.75 * length(commit_times)), 1, length(commit_times))] -
         commit_times[clamp(ceil(Int, 0.25 * length(commit_times)), 1, length(commit_times))]) : 0.0
    inf_lt_med_h = isempty(inf_lts) ? NaN : inf_lts[clamp(ceil(Int, 0.50 * length(inf_lts)), 1, length(inf_lts))]

    return Pair{String, Any}[
        "cond_id"              => c.cond_id,
        "substage"             => c.substage,
        "cond_code"            => c.cond_code,
        "dose_ffu"             => c.dose_ffu,
        "mosaic_mode"          => c.mosaic_mode,
        "cv_frac"              => c.cv_frac,
        "sentinel_frac"        => c.sentinel_frac,
        "alpha_mac_ifn1"       => c.alpha_mac_ifn1,
        "beta_sting_cxcl10"    => c.beta_sting_cxcl10,
        "tonic_mult"           => c.tonic_mult,
        "adar1_deg_mult"       => c.adar1_deg_mult,
        "mem_rec_mult"         => c.mem_rec_mult,
        "seed"                 => seed,
        "n_founders"           => inoc.n_founders,
        "n_inoculated"         => inoc.n_infected_cells,
        "n_ever_infected"      => n_ever_inf,
        "n_epithelial"         => n_epi,
        "alive_96h"            => alive_96,
        "alive_120h"           => alive_120,
        "survival_frac_120h"   => alive_120 / max(1, n_epi),
        "n_deaths"             => att.n_total,
        "n_necroptosis"        => att.n_necroptosis,
        "n_apoptosis"          => att.n_apoptosis,
        "n_pyroptosis"         => att.n_pyroptosis,
        "n_secondary_necrosis" => n_sec_nec,
        "n_cleared_corpses"    => n_cleared,
        "n_necro_inf"          => att.counts[(TSC.NecroptosisMode, true)],
        "n_necro_byst"         => att.counts[(TSC.NecroptosisMode, false)],
        "n_apo_inf"            => att.counts[(TSC.ApoptosisMode, true)],
        "n_apo_byst"           => att.counts[(TSC.ApoptosisMode, false)],
        "n_pyro_inf"           => att.counts[(TSC.PyroptosisMode, true)],
        "n_pyro_byst"          => att.counts[(TSC.PyroptosisMode, false)],
        "r90_invaded_peak_um"  => r90_invaded_peak,
        "commit_time_sd_h"     => commit_sd_h,
        "commit_time_iqr_h"    => commit_iqr_h,
        "inf_lt_median_h"      => inf_lt_med_h,
        "v_tot_virions_peak"   => tot_peak[:V],
        "v_tot_virions_auc"    => tot_auc[:V],
        "ifn_iii_fmol_auc"     => tot_auc[:IFN_III],
        "ifn_i_fmol_auc"       => tot_auc[:IFN_I],
        "tnf_fmol_auc"         => tot_auc[:TNF],
        "damp_fmol_auc"        => tot_auc[:DAMP],
        "cxcl10_fmol_auc"      => tot_auc[:CXCL10],
        "peak_max_v"           => peak_max[:V],
        "peak_max_ifn_i"       => peak_max[:IFN_I],
        "peak_max_ifn_iii"     => peak_max[:IFN_III],
        "peak_max_cxcl10"      => peak_max[:CXCL10],
        "peak_max_tnf"         => peak_max[:TNF],
        "peak_max_damp"        => peak_max[:DAMP],
        "focus_damp_p95_peak"  => focus_damp_p95_peak,
        "stroma_damp_p95_peak" => stroma_damp_p95_peak,
        "endo_act_peak"        => endo_act_peak,
        "neu_onset_h"          => neu_onset_h,
        "neu_peak_n"           => neu_peak_n,
        "neu_net_peak_n"       => neu_net_peak_n,
        "mac_onset_h"          => mac_onset_h,
        "mac_peak_n"           => mac_peak_n,
        "mac_act_peak_n"       => mac_act_peak_n,
        "nk_onset_h"           => nk_onset_h,
        "nk_peak_n"            => nk_peak_n,
        "nk_lic_peak_n"        => nk_lic_peak_n,
        "wall_s"               => time() - t0,
    ]
end

# --- SLURM array scheduling & worker execution --------------------------------

function build_heterogeneity_units(conds::Vector{HeterogeneityCond})
    units = Tuple{Int, Int}[]
    for (idx, c) in enumerate(conds)
        for s in 1:c.n_seeds
            push!(units, (idx, s))
        end
    end
    return units
end

function run_worker_heterogeneity!(
    wrk_id::Int, n_wrk::Int, task_id::Int, n_tasks::Int, out_dir::AbstractString;
    sim_hours::Float64 = 120.0,
    cond_filter::AbstractString = "",
)
    t_start = time()
    all_u = build_heterogeneity_units(HETEROGENEITY_CONDS)
    task_u = [all_u[k] for k in task_id:n_tasks:length(all_u)]
    if !isempty(cond_filter)
        task_u = [u for u in task_u if HETEROGENEITY_CONDS[u[1]].cond_code == cond_filter]
    end
    my_u = [task_u[k] for k in wrk_id:n_wrk:length(task_u)]
    isempty(my_u) && return nothing

    base_r = default_rates()
    p_wt   = make_params()
    u_wt   = Vector{Float64}(resting_state(p_wt))
    prep_cache = Dict{Int, Any}()

    seed_path = joinpath(out_dir, "wrk_$(wrk_id)_s7_seeds.csv")
    open(seed_path, "w") do io_seed
        w_hdr = false
        for (u_run, (cidx, seed)) in enumerate(my_u)
            (time() - t_start) > MAX_WALL_SEC_S7 && break
            c = HETEROGENEITY_CONDS[cidx]
            prep = get!(prep_cache, cidx) do
                prepare_heterogeneity_base_params(c, base_r, p_wt, u_wt)
            end
            kvs = eval_heterogeneity_seed(c, prep, seed; sim_hours = sim_hours)
            if !w_hdr
                write_kv_header(io_seed, kvs; snake_case = true)
                w_hdr = true
            end
            write_kv_row(io_seed, kvs)
            flush(io_seed)
            GC.gc()
            println("[wrk $(wrk_id)] cond=$(c.cond_code) seed=$(seed) done $(u_run)/$(length(my_u)) (elapsed $(round((time() - t_start) / 60.0, digits = 1)) min)")
            flush(stdout)
        end
    end
    return nothing
end

function merge_s7_worker_csvs(out_dir::AbstractString, pattern_prefix::String, final_name::String, n_wrk::Int)
    final_path = joinpath(out_dir, final_name)
    wrote_header = false
    open(final_path, "w") do io_out
        for w in 1:n_wrk
            p = joinpath(out_dir, "wrk_$(w)_$(pattern_prefix).csv")
            isfile(p) || continue
            lines = readlines(p)
            isempty(lines) && (rm(p; force = true); continue)
            if !wrote_header
                println(io_out, lines[1])
                wrote_header = true
            end
            for k in 2:length(lines)
                isempty(lines[k]) || println(io_out, lines[k])
            end
            rm(p; force = true)
        end
    end
    return final_path
end

function print_heterogeneity_manifest()
    all_u = build_heterogeneity_units(HETEROGENEITY_CONDS)
    by_sub = Dict{String, Tuple{Int, Int}}()
    for c in HETEROGENEITY_CONDS
        prev = get(by_sub, c.substage, (0, 0))
        by_sub[c.substage] = (prev[1] + 1, prev[2] + c.n_seeds)
    end
    println("Section 2.6 intercellular protein variability & priming: $(length(HETEROGENEITY_CONDS)) conditions, $(length(all_u)) replicate runs")
    for sub in sort!(collect(keys(by_sub)))
        nc, nr = by_sub[sub]
        println("  $(rpad(sub, 18)) -> $(lpad(string(nc), 3)) conditions, $(lpad(string(nr), 3)) runs")
    end
    return nothing
end

function run_smoke_heterogeneity!()
    println("=== SMOKE VERIFICATION: SECTION 2.6 HETEROGENEITY & BASAL IFN PRIMING ===")
    print_heterogeneity_manifest()

    base_r = default_rates()
    p_wt   = make_params()
    u_wt   = Vector{Float64}(resting_state(p_wt))
    dom_tiny = (120.0, 120.0, 400.0)

    # Verify CRN founder equivalence between CV = 0% and CV = 40% across all mosaic modes
    m_c0  = initialize_model(u_wt, p_wt; domain = dom_tiny, stroma_height = STROMA_S7, seed = 3)
    in_c0 = inoculate_aerosol_pellicle!(m_c0, p_wt; challenge_ffu = 55.0, center_xy = (60.0, 60.0), spread_radius = 25.0, condition_on_establishment = true)
    for cname in ("MOS_ALL_D55_CV40", "MOS_IFN_D55_CV40", "MOS_DEATH_D55_CV40")
        c = HETEROGENEITY_CONDS[findfirst(x -> x.cond_code == cname, HETEROGENEITY_CONDS)]
        m_cm = initialize_model(u_wt, p_wt; domain = dom_tiny, stroma_height = STROMA_S7, seed = 3)
        build_heterogeneity_cell_params!(m_cm, c, p_wt)
        in_cm = inoculate_aerosol_pellicle!(m_cm, p_wt; challenge_ffu = 55.0, center_xy = (60.0, 60.0), spread_radius = 25.0, condition_on_establishment = true)
        @assert in_cm.n_founders == in_c0.n_founders && in_cm.infected_slots == in_c0.infected_slots
    end
    println("  CRN founder invariance verified across all mosaic modes (founders=$(in_c0.n_founders))")

    for cname in ("MOS_ALL_D55_CV40", "SENTINEL_D55_F10", "TONIC_IFN_x5p0", "PORE_CLR_x2p0", "STEALTH_D1000_A100_B100")
        c = HETEROGENEITY_CONDS[findfirst(x -> x.cond_code == cname, HETEROGENEITY_CONDS)]
        prep = prepare_heterogeneity_base_params(c, base_r, p_wt, u_wt)
        kvs  = eval_heterogeneity_seed(c, prep, 1; domain_um = dom_tiny, sim_hours = 0.2)
        d_map = Dict(kvs)
        println("  OK $(cname): n_epi=$(d_map["n_epithelial"]), founders=$(d_map["n_founders"]), wall=$(round(d_map["wall_s"], digits=2))s")
    end
    println("=== SECTION 2.6 SMOKE PASSED ===")
    return nothing
end

function _resolve_s7_num_tasks()
    cli_val = parse_cli_option(ARGS, "num-tasks")
    cli_val !== nothing && return max(1, parse(Int, strip(cli_val)))
    for env_key in ("CLUSTER_NUM_TASKS", "SLURM_ARRAY_TASK_COUNT", "SLURM_ARRAY_TASK_MAX")
        raw = strip(get(ENV, env_key, ""))
        !isempty(raw) && return max(1, parse(Int, raw))
    end
    if haskey(ENV, "CLUSTER_TASK_ID") || haskey(ENV, "SLURM_ARRAY_TASK_ID")
        return NTASKS_S7_DEFAULT
    end
    return 1
end

function run_master_heterogeneity!()
    mode = resolve_analysis_mode(; default = "run")
    if mode in ("list", "manifest") || "--list" in ARGS || "--manifest" in ARGS || "--dry-run" in ARGS
        print_heterogeneity_manifest()
        return nothing
    elseif mode == "smoke" || "--smoke" in ARGS
        run_smoke_heterogeneity!()
        return nothing
    end

    n_tasks = _resolve_s7_num_tasks()
    task_id = resolve_task_id(; default = 1)
    if isempty(parse_cli_option(ARGS, "task-id") === nothing ? "" : "1") &&
       !haskey(ENV, "CLUSTER_TASK_ID") && !haskey(ENV, "SLURM_ARRAY_TASK_ID") &&
       !isempty(ARGS) && all(isdigit, ARGS[1])
        task_id = parse(Int, ARGS[1])
    end
    (1 <= task_id <= n_tasks) || error("Expected task_id in 1..$(n_tasks), got $(task_id)")

    sim_h_str = parse_cli_option(ARGS, "sim-hours"; default = "120.0")
    sim_hours = parse(Float64, strip(sim_h_str))
    cond_flt  = something(parse_cli_option(ARGS, "cond-code"; default = ""), "")

    out_dir = resolve_output_dir("06_heterogeneity_and_priming")
    all_u   = build_heterogeneity_units(HETEROGENEITY_CONDS)
    task_u  = [all_u[k] for k in task_id:n_tasks:length(all_u)]
    if !isempty(cond_flt)
        task_u = [u for u in task_u if HETEROGENEITY_CONDS[u[1]].cond_code == cond_flt]
    end
    isempty(task_u) && return nothing

    n_wrk = min(4, max(1, length(task_u)), max(1, Threads.nthreads()))
    thr_w = max(1, fld(Threads.nthreads(), n_wrk))

    println("=== SECTION 2.6 HETEROGENEITY & BASAL IFN PRIMING (TASK $(task_id)/$(n_tasks)) ===")
    println("Units in task: $(length(task_u)) | workers: $(n_wrk) x $(thr_w) threads | out_dir: $(out_dir)")
    flush(stdout)

    if n_wrk == 1
        run_worker_heterogeneity!(1, 1, task_id, n_tasks, out_dir; sim_hours = sim_hours, cond_filter = cond_flt)
    else
        julia_bin = joinpath(Sys.BINDIR, Base.julia_exename())
        proj_dir  = normpath(joinpath(@__DIR__, "..", ".."))
        script_f  = @__FILE__
        procs = Base.Process[]
        for w in 1:n_wrk
            cmd_args = String[
                julia_bin,
                "--startup-file=no",
                "--project=$(proj_dir)",
                "--threads=$(thr_w)",
                script_f,
                "--worker",
                string(w),
                string(n_wrk),
                string(task_id),
                string(n_tasks),
                out_dir,
                string(sim_hours),
                cond_flt,
            ]
            cmd_env = addenv(Cmd(cmd_args),
                             "JULIA_NUM_THREADS" => string(thr_w),
                             "OPENBLAS_NUM_THREADS" => "1")
            push!(procs, run(pipeline(cmd_env, stdout = stdout, stderr = stderr); wait = false))
            sleep(0.40)
        end
        for p in procs
            wait(p)
        end
    end

    merge_s7_worker_csvs(out_dir, "s7_seeds", "heterogeneity_seeds.csv", n_wrk)
    println("=== SECTION 2.6 TASK $(task_id)/$(n_tasks) COMPLETED ===")
    flush(stdout)
    return nothing
end

if !isempty(ARGS) && ARGS[1] == "--worker"
    run_worker_heterogeneity!(
        parse(Int, ARGS[2]),
        parse(Int, ARGS[3]),
        parse(Int, ARGS[4]),
        parse(Int, ARGS[5]),
        ARGS[6];
        sim_hours = length(ARGS) >= 7 ? parse(Float64, ARGS[7]) : 120.0,
        cond_filter = length(ARGS) >= 8 ? ARGS[8] : "",
    )
elseif !isdefined(@__MODULE__, :HETEROGENEITY_LIBRARY_ONLY)
    run_master_heterogeneity!()
end
