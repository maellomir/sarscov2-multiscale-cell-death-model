# Core condition definitions, pathway/regimen perturbation mechanics, synchronized
# common-random-numbers (CRN) inoculation RNG, and 3D mucosal single-seed evaluation
# for Section 2.4 (Pathway perturbations, double-knockout epistasis, combination
# surfaces, and therapeutic timing; Supplementary Section S4.4).

if !isdefined(@__MODULE__, :RELEASE_SRC_DIR)
    include(joinpath(@__DIR__, "..", "common", "AnalysisCommon.jl"))
end

const K_SEEDS_INFECTED = 5
const K_SEEDS_STERILE  = 2
const MAX_WALL_SEC_24  = 11.6 * 3600.0
const DOMAIN_SEC24_UM  = (800.0, 800.0, 400.0)
const STROMA_SEC24_UM  = 270.0

const BRANCH_CODES_25 = (
    "MDA5", "cGAS", "GapJunc",
    "IFNAR", "IFNLR", "IFNGR", "ISGF3", "IRF1", "ADAR1",
    "TNFR1", "ZBP1", "CASP8", "BAXBAK", "MLKL", "GSDME", "ROS_DAMP",
    "dNeu", "NETosis", "dMac", "Effero", "Mac_TNF", "Mac_IL12", "dNK", "NK_GzmB", "NK_IFNg",
)

const STORM_GRADED_BRANCHES_13 = (
    "TNFR1", "CASP8", "MLKL", "GSDME", "ROS_DAMP",
    "dNeu", "NETosis", "dMac", "Effero", "Mac_TNF", "dNK", "NK_GzmB", "NK_IFNg",
)

const STORM_DKO_BRANCHES_8 = (
    "CASP8", "MLKL", "GSDME", "TNFR1", "NETosis", "Effero", "Mac_TNF", "dNK",
)

const COARSE_ETAS_5 = (0.0, 0.2, 0.4, 0.6, 0.8)

const FINE_ETAS_15 = (
    0.05, 0.10, 0.15,
    0.25, 0.30, 0.35,
    0.45, 0.50, 0.55,
    0.65, 0.70, 0.75,
    0.85, 0.90, 0.95,
)

const SURFACE_INNER_ETAS = (0.2, 0.4, 0.6, 0.8)

const COMBINATION_SURFACES_6 = (
    ("IFNLR",   "GapJunc", 55.0),
    ("CASP8",   "MLKL",    55.0),
    ("CASP8",   "GSDME",   55.0),
    ("ISGF3",   "IRF1",    55.0),
    ("Effero",  "Mac_TNF", 1000.0),
    ("NK_GzmB", "NK_IFNg", 1000.0),
)

const TIMED_REGIMENS_8 = (
    "Rx_IFNL_bolus", "Rx_JAKi_80", "Rx_JAKi_98", "Rx_antiTNF_90",
    "Rx_PAD4i_90", "Rx_DNase_HMGB1", "Rx_RIPK3i_90", "Rx_PanCasp_90",
)

const TIMED_START_HOURS_7 = (0.0, 12.0, 24.0, 36.0, 48.0, 60.0, 72.0)

const SURVIVAL_COHORT_CONDS = Set{String}([
    "WT_D55", "dAll_Immune_D55", "WT_D1000", "dAll_Immune_D1000",
    "KO_IFNLR_D55", "KO_IFNAR_D55", "KO_GapJunc_D55", "KO_ISGF3_D55", "KO_IRF1_D55",
    "KO_ADAR1_D55", "KO_ZBP1_D55", "KO_MLKL_D55", "KO_dNK_D55", "KO_NK_GzmB_D55", "KO_dMac_D55",
])

struct PerturbationCondition
    cond_id::Int
    substage::String
    cond_code::String
    dose_ffu::Float64
    branch_a::String
    eta_a::Float64
    branch_b::String
    eta_b::Float64
    rx_code::String
    t_start_h::Float64
    sterile::Bool
    n_seeds::Int
end

"""
    phago_spare_membrane(kind, orig_res, vol_um3, eta) -> Float64

Invert `phagocyte_capacity_um3` so scaling efferocytosis efficiency by `eta` scales
maximum geometric corpse engulfment capacity proportionally to `eta`.
"""
@inline function phago_spare_membrane(kind::TSC.CellKind, orig_res::Float64, vol_um3::Float64, eta::Float64)
    eta <= 0.0 && return 1.0
    cap0 = TSC.phagocyte_capacity_um3(kind, orig_res, vol_um3)
    x = (eta * cap0) / vol_um3
    return cbrt(x)^2 + cbrt(1.0 + x)^2
end

"""
    push_branch_eta!(pairs, bcode, eta, base_r)

Append rate overrides scaling pathway `bcode` to residual efficiency `eta in [0, 1]`
(inhibition `1 - eta`). Note that `"CASP8"` scales both homodimeric active caspase-8
and heterodimeric `CASP8:cFLIP_L` cleavage across RIPK1/3, BID, and procaspase-3.
"""
function push_branch_eta!(pairs::Vector{Tuple{Symbol, Symbol, Float64}}, bcode::String, eta::Float64, base_r)
    e = clamp(eta, 0.0, 1.0)
    if bcode == "MDA5"
        push!(pairs, (:signaling, :k_mda5_act_vrna, Float64(base_r.signaling.k_mda5_act_vrna) * e))
    elseif bcode == "cGAS"
        push!(pairs, (:signaling, :k_cgamp_syn_vrna, Float64(base_r.signaling.k_cgamp_syn_vrna) * e))
    elseif bcode == "GapJunc"
        push!(pairs, (:epithelium, :k_cgamp_gj, Float64(base_r.epithelium.k_cgamp_gj) * e))
    elseif bcode == "IFNAR"
        push!(pairs, (:signaling, :s_ifnar_basal, Float64(base_r.signaling.s_ifnar_basal) * e))
    elseif bcode == "IFNLR"
        push!(pairs, (:signaling, :s_ifnlr_basal, Float64(base_r.signaling.s_ifnlr_basal) * e))
    elseif bcode == "IFNGR"
        push!(pairs, (:signaling, :s_ifngr_basal, Float64(base_r.signaling.s_ifngr_basal) * e))
    elseif bcode == "ISGF3"
        push!(pairs, (:signaling, :s_stat2_basal, Float64(base_r.signaling.s_stat2_basal) * e))
    elseif bcode == "IRF1"
        push!(pairs, (:signaling, :s_irf1_basal,      Float64(base_r.signaling.s_irf1_basal)      * e))
        push!(pairs, (:signaling, :k_irf1_syn_pstat1, Float64(base_r.signaling.k_irf1_syn_pstat1) * e))
    elseif bcode == "ADAR1"
        push!(pairs, (:necroptosis, :k_zna_edit_adar1, Float64(base_r.necroptosis.k_zna_edit_adar1) * e))
    elseif bcode == "TNFR1"
        push!(pairs, (:tnf_nfkb, :s_tnfr1_basal, Float64(base_r.tnf_nfkb.s_tnfr1_basal) * e))
    elseif bcode == "ZBP1"
        push!(pairs, (:signaling, :k_zbp1_syn_isgf3, Float64(base_r.signaling.k_zbp1_syn_isgf3) * e))
        push!(pairs, (:signaling, :k_zbp1_syn_irf1,  Float64(base_r.signaling.k_zbp1_syn_irf1)  * e))
    elseif bcode == "CASP8"
        cs = base_r.caspase_switch
        ap = base_r.apoptosis
        push!(pairs, (:caspase_switch, :k_casp8_act,          Float64(cs.k_casp8_act)          * e))
        push!(pairs, (:caspase_switch, :k_ripk1_cleav_acasp8, Float64(cs.k_ripk1_cleav_acasp8) * e))
        push!(pairs, (:caspase_switch, :k_ripk3_cleav_acasp8, Float64(cs.k_ripk3_cleav_acasp8) * e))
        push!(pairs, (:caspase_switch, :k_ripk1_cleav_flipl,  Float64(cs.k_ripk1_cleav_flipl)  * e))
        push!(pairs, (:caspase_switch, :k_ripk3_cleav_flipl,  Float64(cs.k_ripk3_cleav_flipl)  * e))
        push!(pairs, (:apoptosis,      :k_bid_cleav_flipl,    Float64(ap.k_bid_cleav_flipl)    * e))
        push!(pairs, (:apoptosis,      :k_casp3_cleav_flipl,  Float64(ap.k_casp3_cleav_flipl)  * e))
    elseif bcode == "BAXBAK"
        push!(pairs, (:apoptosis, :s_baxbak_basal, Float64(base_r.apoptosis.s_baxbak_basal) * e))
    elseif bcode == "MLKL"
        push!(pairs, (:necroptosis, :s_mlkl_basal,    Float64(base_r.necroptosis.s_mlkl_basal)    * e))
        push!(pairs, (:signaling,   :k_mlkl_syn_irf1, Float64(base_r.signaling.k_mlkl_syn_irf1)   * e))
    elseif bcode == "GSDME"
        push!(pairs, (:pyroptosis, :s_gsdme_basal,     Float64(base_r.pyroptosis.s_gsdme_basal)     * e))
        push!(pairs, (:signaling,  :k_gsdme_syn_isgf3, Float64(base_r.signaling.k_gsdme_syn_isgf3)  * e))
        push!(pairs, (:signaling,  :k_gsdme_syn_irf1,  Float64(base_r.signaling.k_gsdme_syn_irf1)   * e))
    elseif bcode == "ROS_DAMP"
        push!(pairs, (:stress, :s_ros_damp, Float64(base_r.stress.s_ros_damp) * e))
    elseif bcode == "dNeu"
        push!(pairs, (:neutrophil, :J_neu_extrav, Float64(base_r.neutrophil.J_neu_extrav) * e))
    elseif bcode == "NETosis"
        neu = base_r.neutrophil
        if e <= 0.0
            push!(pairs, (:neutrophil, :K50_neu_net_damp,  1.0e12))
            push!(pairs, (:neutrophil, :tau_neu_net_scale, 1.0e9))
        else
            n_hill = Float64(neu.n_neu_net_damp)
            push!(pairs, (:neutrophil, :K50_neu_net_damp,  Float64(neu.K50_neu_net_damp) / (e^(1.0 / n_hill))))
            push!(pairs, (:neutrophil, :tau_neu_net_scale, Float64(neu.tau_neu_net_scale) / e))
        end
    elseif bcode == "dMac"
        push!(pairs, (:macrophage, :f_mac_res,    Float64(base_r.macrophage.f_mac_res)    * e))
        push!(pairs, (:macrophage, :J_mac_extrav, Float64(base_r.macrophage.J_mac_extrav) * e))
    elseif bcode == "Effero"
        mac = base_r.macrophage
        neu = base_r.neutrophil
        push!(pairs, (:macrophage, :k_phago_uptake,  Float64(mac.k_phago_uptake) * e))
        push!(pairs, (:macrophage, :k_phago_digest,  Float64(mac.k_phago_digest) * max(e, 1.0e-6)))
        push!(pairs, (:macrophage, :m_mac_spare_mem, phago_spare_membrane(TSC.MacrophageKind, Float64(mac.m_mac_spare_mem), Float64(mac.V_mac), e)))
        push!(pairs, (:neutrophil, :m_neu_spare_mem, phago_spare_membrane(TSC.NeutrophilKind, Float64(neu.m_neu_spare_mem), Float64(neu.V_neu), e)))
    elseif bcode == "Mac_TNF"
        push!(pairs, (:macrophage, :m_mac_tnf_sec, Float64(base_r.macrophage.m_mac_tnf_sec) * e))
    elseif bcode == "Mac_IL12"
        mac = base_r.macrophage
        push!(pairs, (:macrophage, :m_mac_il12_sec, Float64(mac.m_mac_il12_sec) * e))
        push!(pairs, (:macrophage, :m_mac_il18_sec, Float64(mac.m_mac_il18_sec) * e))
        push!(pairs, (:macrophage, :Q_mac_il18,     Float64(mac.Q_mac_il18)     * e))
    elseif bcode == "dNK"
        push!(pairs, (:nk, :f_nk_res,    Float64(base_r.nk.f_nk_res)    * e))
        push!(pairs, (:nk, :J_nk_extrav, Float64(base_r.nk.J_nk_extrav) * e))
    elseif bcode == "NK_GzmB"
        push!(pairs, (:nk, :Q_nk_gzmb, Float64(base_r.nk.Q_nk_gzmb) * e))
    elseif bcode == "NK_IFNg"
        push!(pairs, (:nk, :s_ifn_ii_nk_sec, Float64(base_r.nk.s_ifn_ii_nk_sec) * e))
    else
        error("Unknown perturbation branch code: $bcode")
    end
    return nothing
end

"""
    build_regimen_params(rx_code, base_r)

Construct the post-onset parameter structure for timed pharmacological regimen `rx_code`.
- `Rx_IFNL_bolus`: exogenous pegylated IFN-III is delivered dynamically into the mucosal
  PDE field in `evaluate_perturbation_seed` without altering `s_ifn_iii_epi_basal` (so the
  epithelial ODE wake threshold remains at its physiological baseline).
- `Rx_PanCasp_90`: uniform 90% catalytic blockade across all active caspase cleavage reactions
  (homodimeric CASP8, heterodimeric CASP8:cFLIP_L, CASP9, and CASP3) without double-scaling `k_casp8_act`.
"""
function build_regimen_params(rx_code::String, base_r)
    pairs = Tuple{Symbol, Symbol, Float64}[]
    sig = base_r.signaling
    if rx_code == "Rx_IFNL_bolus"
        return make_params(rates = base_r; validate = false)
    elseif rx_code == "Rx_JAKi_80" || rx_code == "Rx_JAKi_98"
        rem = rx_code == "Rx_JAKi_80" ? 0.20 : 0.02
        push!(pairs, (:signaling, :k_stat1_act_ifnar, Float64(sig.k_stat1_act_ifnar) * rem))
        push!(pairs, (:signaling, :k_stat2_act_ifnar, Float64(sig.k_stat2_act_ifnar) * rem))
        push!(pairs, (:signaling, :k_stat1_act_ifnlr, Float64(sig.k_stat1_act_ifnlr) * rem))
        push!(pairs, (:signaling, :k_stat2_act_ifnlr, Float64(sig.k_stat2_act_ifnlr) * rem))
        push!(pairs, (:signaling, :k_stat1_act_ifngr, Float64(sig.k_stat1_act_ifngr) * rem))
    elseif rx_code == "Rx_antiTNF_90"
        push!(pairs, (:tnf_nfkb,      :k_tnfr1_on,   Float64(base_r.tnf_nfkb.k_tnfr1_on) * 0.10))
        push!(pairs, (:extracellular, :K50_endo_tnf, Float64(base_r.extracellular.K50_endo_tnf) * 10.0))
    elseif rx_code == "Rx_PAD4i_90"
        push_branch_eta!(pairs, "NETosis", 0.10, base_r)
    elseif rx_code == "Rx_DNase_HMGB1"
        push!(pairs, (:neutrophil,    :Q_neu_damp, Float64(base_r.neutrophil.Q_neu_damp) * 0.15))
        push!(pairs, (:extracellular, :k_damp_deg, Float64(base_r.extracellular.k_damp_deg) * 3.0))
    elseif rx_code == "Rx_RIPK3i_90"
        push!(pairs, (:necroptosis, :k_mlkl_act_anec, Float64(base_r.necroptosis.k_mlkl_act_anec) * 0.10))
    elseif rx_code == "Rx_PanCasp_90"
        cs = base_r.caspase_switch
        ap = base_r.apoptosis
        py = base_r.pyroptosis
        rem = 0.10
        push!(pairs, (:caspase_switch, :k_ripk1_cleav_acasp8, Float64(cs.k_ripk1_cleav_acasp8) * rem))
        push!(pairs, (:caspase_switch, :k_ripk3_cleav_acasp8, Float64(cs.k_ripk3_cleav_acasp8) * rem))
        push!(pairs, (:caspase_switch, :k_ripk1_cleav_flipl,  Float64(cs.k_ripk1_cleav_flipl)  * rem))
        push!(pairs, (:caspase_switch, :k_ripk3_cleav_flipl,  Float64(cs.k_ripk3_cleav_flipl)  * rem))
        push!(pairs, (:apoptosis,      :k_bid_cleav_acasp8,   Float64(ap.k_bid_cleav_acasp8)   * rem))
        push!(pairs, (:apoptosis,      :k_bid_cleav_flipl,    Float64(ap.k_bid_cleav_flipl)    * rem))
        push!(pairs, (:apoptosis,      :k_casp3_cleav_acasp8, Float64(ap.k_casp3_cleav_acasp8) * rem))
        push!(pairs, (:apoptosis,      :k_casp3_cleav_flipl,  Float64(ap.k_casp3_cleav_flipl)  * rem))
        push!(pairs, (:apoptosis,      :k_casp3_act_acasp9,   Float64(ap.k_casp3_act_acasp9)   * rem))
        push!(pairs, (:apoptosis,      :k_prot_cleav_acasp3,  Float64(ap.k_prot_cleav_acasp3)  * rem))
        push!(pairs, (:apoptosis,      :k_parp_cleav_acasp3,  Float64(ap.k_parp_cleav_acasp3)  * rem))
        push!(pairs, (:pyroptosis,     :k_gsdme_cleav_acasp3, Float64(py.k_gsdme_cleav_acasp3) * rem))
    else
        error("Unknown timed regimen code: $rx_code")
    end
    return make_params(rates = build_rates_patch(pairs); validate = false)
end

"""
    build_perturbation_conditions() -> Vector{PerturbationCondition}

Generate the deduplicated set of 1,354 perturbation and timing conditions (6,755 total
simulation runs: `n = 5` paired CRN seeds across 1,349 infected conditions and `n = 2`
seeds across 5 sterile `0 FFU` homeostatic controls) on the `800 x 800 x 400 um^3` sheet:
1. Wild-type references (`WT_D55`, `WT_D1000`): 2 conditions (10 runs).
2. Uninfected sterile controls (`0 FFU`): 5 conditions (10 runs).
3. Complete 5%-step (`0:5:95%`, with `100%` given by `WT`) graded blockade across all 25
   pathways at `55 FFU` (500 conditions) and 13 inflammatory/immune pathways at `1,000 FFU`
   (260 conditions): 760 conditions (3,800 runs).
4. All 300 pairwise complete double knockouts (`25 x 24 / 2`) + `dAll_Immune_D55` at `55 FFU`
   (301 conditions), plus 29 storm double knockouts + `dAll_Immune_D1000` at `1,000 FFU`
   (30 conditions): 331 conditions (1,655 runs).
5. Six `6 x 6` pairwise combination surfaces (`4 x 4` interior partial-efficiency nodes = 96
   conditions, plus `8` partial x complete knockout edge nodes per surface = 48 conditions;
   single-pathway `eta = 1.0` margins, `WT`, and `DKO` corners reuse their canonical conditions
   without duplication): 144 conditions (720 runs).
6. Eight timed clinical regimens across 7 start times (`0, 12, 24, 36, 48, 60, 72 h`) at
   `55` and `1,000 FFU`: 112 conditions (560 runs).
"""
function build_perturbation_conditions()
    conds = PerturbationCondition[]
    seen_codes = Set{String}()
    cid = 0

    function push_unique!(substage::String, code::String, dose::Float64,
                          ba::String, ea::Float64, bb::String, eb::Float64,
                          rx::String, ts::Float64, sterile::Bool, n_seeds::Int)
        code in seen_codes && error("Duplicate perturbation cond_code detected: $code")
        push!(seen_codes, code)
        cid += 1
        push!(conds, PerturbationCondition(cid, substage, code, dose, ba, ea, bb, eb, rx, ts, sterile, n_seeds))
        return nothing
    end

    # 1. Wild-type baselines at 55 FFU and 1,000 FFU (2 conditions)
    push_unique!("5A_wt", "WT_D55",   55.0,   "NONE", 1.0, "NONE", 1.0, "NONE", 0.0, false, K_SEEDS_INFECTED)
    push_unique!("5A_wt", "WT_D1000", 1000.0, "NONE", 1.0, "NONE", 1.0, "NONE", 0.0, false, K_SEEDS_INFECTED)

    # 2. Sterile 0 FFU homeostatic controls (5 conditions, n = 2 seeds each)
    sterile_specs = (
        ("WT_sterile",          "NONE"),
        ("KO_ADAR1_sterile",    "ADAR1"),
        ("KO_CASP8_sterile",    "CASP8"),
        ("KO_Effero_sterile",   "Effero"),
        ("dAll_Immune_sterile", "ALL_IMM"),
    )
    for (sc, ba) in sterile_specs
        push_unique!("5A_sterile", sc, 0.0, ba, ba == "NONE" ? 1.0 : 0.0, "NONE", 1.0, "NONE", 0.0, true, K_SEEDS_STERILE)
    end

    # 3A. Coarse graded grid (0:20:80%) across all 25 branches at 55 FFU (125 conditions)
    for b in BRANCH_CODES_25, eta in COARSE_ETAS_5
        pct = round(Int, 100 * eta)
        cname = pct == 0 ? "KO_$(b)_D55" : "EFF_$(b)_$(lpad(string(pct), 2, '0'))_D55"
        push_unique!("5A_graded_D55", cname, 55.0, b, eta, "NONE", 1.0, "NONE", 0.0, false, K_SEEDS_INFECTED)
    end

    # 3B. Coarse graded grid (0:20:80%) across 13 storm/immune branches at 1,000 FFU (65 conditions)
    for b in STORM_GRADED_BRANCHES_13, eta in COARSE_ETAS_5
        pct = round(Int, 100 * eta)
        cname = pct == 0 ? "KO_$(b)_D1000" : "EFF_$(b)_$(lpad(string(pct), 2, '0'))_D1000"
        push_unique!("5A_graded_D1000", cname, 1000.0, b, eta, "NONE", 1.0, "NONE", 0.0, false, K_SEEDS_INFECTED)
    end

    # 4A. All 300 pairwise complete double knockouts + dAll_Immune at 55 FFU (301 conditions)
    for i in 1:length(BRANCH_CODES_25), j in (i + 1):length(BRANCH_CODES_25)
        ba, bb = BRANCH_CODES_25[i], BRANCH_CODES_25[j]
        push_unique!("5B_dko_D55", "DKO_$(ba)__$(bb)_D55", 55.0, ba, 0.0, bb, 0.0, "NONE", 0.0, false, K_SEEDS_INFECTED)
    end
    push_unique!("5B_t002_D55", "dAll_Immune_D55", 55.0, "ALL_IMM", 0.0, "NONE", 1.0, "NONE", 0.0, false, K_SEEDS_INFECTED)

    # 4B. Storm immune/death double knockouts (28 + NK_GzmB__NK_IFNg = 29) + dAll_Immune at 1,000 FFU (30 conditions)
    for i in 1:length(STORM_DKO_BRANCHES_8), j in (i + 1):length(STORM_DKO_BRANCHES_8)
        ba, bb = STORM_DKO_BRANCHES_8[i], STORM_DKO_BRANCHES_8[j]
        push_unique!("5B_dko_D1000", "DKO_$(ba)__$(bb)_D1000", 1000.0, ba, 0.0, bb, 0.0, "NONE", 0.0, false, K_SEEDS_INFECTED)
    end
    push_unique!("5B_dko_D1000",  "DKO_NK_GzmB__NK_IFNg_D1000", 1000.0, "NK_GzmB", 0.0, "NK_IFNg", 0.0, "NONE", 0.0, false, K_SEEDS_INFECTED)
    push_unique!("5B_t002_D1000", "dAll_Immune_D1000",          1000.0, "ALL_IMM", 0.0, "NONE",    1.0, "NONE", 0.0, false, K_SEEDS_INFECTED)

    # 5A. Six 6x6 combination surfaces: 4x4 interior nodes (96 conditions)
    for (ba, bb, dose) in COMBINATION_SURFACES_6
        dtag = "D$(round(Int, dose))"
        for ea in SURFACE_INNER_ETAS, eb in SURFACE_INNER_ETAS
            pa, pb = round(Int, 100 * ea), round(Int, 100 * eb)
            cname = "SURF_$(ba)_$(pa)__$(bb)_$(pb)_$(dtag)"
            push_unique!("5C_surface_$(dtag)", cname, dose, ba, ea, bb, eb, "NONE", 0.0, false, K_SEEDS_INFECTED)
        end
    end

    # 6. Timed clinical regimens: 8 regimens x 7 start times x 2 doses (112 conditions; completes cond_id 1..736)
    for dose in (55.0, 1000.0)
        dtag = "D$(round(Int, dose))"
        for rx in TIMED_REGIMENS_8, ts in TIMED_START_HOURS_7
            cname = "$(rx)_t$(lpad(string(round(Int, ts)), 2, '0'))h_$(dtag)"
            push_unique!("5D_chrono_$(dtag)", cname, dose, "NONE", 1.0, "NONE", 1.0, rx, ts, false, K_SEEDS_INFECTED)
        end
    end

    # 7. Intermediate 5%-step efficiency nodes completing 0:5:100% graded curves (cond_id 2001..2570; 570 conditions)
    cid = 2000
    for b in BRANCH_CODES_25, eta in FINE_ETAS_15
        pct = round(Int, 100 * eta)
        cname = "EFF_$(b)_$(lpad(string(pct), 2, '0'))_D55"
        push_unique!("5A_graded_D55", cname, 55.0, b, eta, "NONE", 1.0, "NONE", 0.0, false, K_SEEDS_INFECTED)
    end
    for b in STORM_GRADED_BRANCHES_13, eta in FINE_ETAS_15
        pct = round(Int, 100 * eta)
        cname = "EFF_$(b)_$(lpad(string(pct), 2, '0'))_D1000"
        push_unique!("5A_graded_D1000", cname, 1000.0, b, eta, "NONE", 1.0, "NONE", 0.0, false, K_SEEDS_INFECTED)
    end

    # 8. Partial x complete knockout (eta = 0) combination surface boundary nodes (cond_id 3001..3048; 48 conditions)
    cid = 3000
    for (ba, bb, dose) in COMBINATION_SURFACES_6
        dtag = "D$(round(Int, dose))"
        for eb in SURFACE_INNER_ETAS
            pb = round(Int, 100 * eb)
            push_unique!("5C_surface_edge_$(dtag)", "SURF_$(ba)_0__$(bb)_$(pb)_$(dtag)", dose, ba, 0.0, bb, eb, "NONE", 0.0, false, K_SEEDS_INFECTED)
        end
        for ea in SURFACE_INNER_ETAS
            pa = round(Int, 100 * ea)
            push_unique!("5C_surface_edge_$(dtag)", "SURF_$(ba)_$(pa)__$(bb)_0_$(dtag)", dose, ba, ea, bb, 0.0, "NONE", 0.0, false, K_SEEDS_INFECTED)
        end
    end

    return conds
end

"""
    build_perturbation_units(conds) -> Vector{Tuple{Int, Int}}

Expand `conds` into `(condition_index, seed)` pairs (`6,755` total simulation runs).
"""
function build_perturbation_units(conds::AbstractVector{PerturbationCondition})
    units = Tuple{Int, Int}[]
    for (idx, c) in enumerate(conds), s in 1:c.n_seeds
        push!(units, (idx, s))
    end
    return units
end

"""
    prepare_perturbation_params(c, base_r, p_wt, u_wt) -> NamedTuple{(:p_init, :p_active, :u_rest)}

Prepare initial and active parameter structures and pre-equilibrated resting ODE state `u_rest`
for condition `c`. Timed interventions initialize on wild-type tissue (`p_wt`, `u_wt`) and switch
to `p_active` at `t >= c.t_start_h`.
"""
function prepare_perturbation_params(c::PerturbationCondition, base_r, p_wt, u_wt::Vector{Float64})
    if startswith(c.substage, "5D_chrono")
        return (p_init = p_wt, p_active = build_regimen_params(c.rx_code, base_r), u_rest = u_wt)
    elseif c.branch_a == "NONE"
        return (p_init = p_wt, p_active = p_wt, u_rest = u_wt)
    end
    pairs = Tuple{Symbol, Symbol, Float64}[]
    if c.branch_a == "ALL_IMM"
        push_branch_eta!(pairs, "dNeu", 0.0, base_r)
        push_branch_eta!(pairs, "dMac", 0.0, base_r)
        push_branch_eta!(pairs, "dNK",  0.0, base_r)
    else
        c.branch_a != "NONE" && push_branch_eta!(pairs, c.branch_a, c.eta_a, base_r)
        c.branch_b != "NONE" && push_branch_eta!(pairs, c.branch_b, c.eta_b, base_r)
    end
    p_pert = make_params(rates = build_rates_patch(pairs); validate = false)
    u_rest = Vector{Float64}(resting_state(p_pert))
    return (p_init = p_pert, p_active = p_pert, u_rest = u_rest)
end

@inline function sorted_quantile(v::Vector{Float64}, q::Float64)
    isempty(v) && return NaN
    n = length(v)
    n == 1 && return v[1]
    pos = 1.0 + q * (n - 1)
    lo = clamp(floor(Int, pos), 1, n)
    hi = clamp(ceil(Int, pos), 1, n)
    return v[lo] + (pos - lo) * (v[hi] - v[lo])
end

"""
    wt_inoculation_rng(seed, domain_um, stroma_height, base_r) -> Random.Xoshiro

Advance a `Xoshiro(seed)` stream through the exact wild-type epithelial, resident macrophage,
and resident NK cell placement draws performed by `initialize_model`. Passing this synchronized
RNG to `inoculate_aerosol_pellicle!` guarantees identical initial viral entries across wild-type
and leukocyte-depleted (`dMac`, `dNK`, `dAll_Immune`) conditions under common random numbers.
"""
function wt_inoculation_rng(seed::Int, domain_um::NTuple{3, Float64}, stroma_height::Float64, base_r)
    rng = Random.Xoshiro(seed)
    spacing = lattice_spacing(base_r)
    dom = map(d -> Float64(max(1, ceil(Int, d - 1.0e-9))), domain_um)
    nx = round(Int, dom[1] / spacing)
    ny = round(Int, dom[2] / spacing)
    n_epi_layers = round(Int, (dom[3] - stroma_height) / spacing)
    for _ in 1:(nx * ny * n_epi_layers)
        rand(rng); rand(rng); rand(rng)
    end
    n_stroma_layers = round(Int, stroma_height / spacing)
    f_mac = Float64(base_r.macrophage.f_mac_res)
    for _ in 1:(nx * ny * n_stroma_layers)
        rand(rng) < f_mac || continue
        rand(rng); rand(rng); rand(rng)
        TSC.random_unit_vector_3d(rng)
    end
    f_nk = Float64(base_r.nk.f_nk_res)
    hits_rest = base_r.nk.N_nk_hits_rest
    for _ in 1:(nx * ny * n_stroma_layers)
        rand(rng) < f_nk || continue
        rand(rng); rand(rng); rand(rng)
        TSC.draw_gzmb_budget(rng, hits_rest)
        TSC.random_unit_vector_3d(rng)
    end
    return rng
end

@inline function prime_constitutive_fluxes_if_needed!(model, p_step)
    if model.time == 0.0 && isempty(model.uptake_fieldno)
        if isdefined(TSC, :_prime_initial_constitutive_fluxes!)
            TSC._prime_initial_constitutive_fluxes!(model, p_step)
        elseif isdefined(TSC, :prime_initial_constitutive_fluxes!)
            TSC.prime_initial_constitutive_fluxes!(model, p_step)
        end
    end
    return nothing
end

"""
    evaluate_perturbation_seed(c, prep, seed; domain_um = DOMAIN_SEC24_UM, sim_hours = 120.0)

Simulate one 3D mucosal trajectory (`800 x 800 x 400 um^3`, `21,632` epithelial cells) for
condition `c` and CRN `seed`, returning lowercase `snake_case` seed summary pairs (`kvs`)
and per-infected-cell survival records (`cell_rows`) for `SURVIVAL_COHORT_CONDS`.
"""
function evaluate_perturbation_seed(c::PerturbationCondition, prep, seed::Int;
                                    domain_um::NTuple{3, Float64} = DOMAIN_SEC24_UM,
                                    sim_hours::Float64 = 120.0)
    t0 = time()
    p_init = prep.p_init
    p_active = prep.p_active
    model = initialize_model(prep.u_rest, p_init;
                             domain = domain_um,
                             stroma_height = STROMA_SEC24_UM,
                             seed = seed)
    Lx, Ly, _ = model.domain
    cx, cy = 0.5 * Lx, 0.5 * Ly

    inoc = if c.sterile
        (n_founders = 0, n_infected_cells = 0)
    else
        rng_inoc = wt_inoculation_rng(seed, domain_um, STROMA_SEC24_UM, default_rates())
        r_in = inoculate_aerosol_pellicle!(model, p_init;
                                           challenge_ffu = c.dose_ffu,
                                           center_xy = (cx, cy),
                                           spread_radius = c.dose_ffu >= 500.0 ? 55.0 : 25.0,
                                           condition_on_establishment = true,
                                           rng = rng_inoc)
        (n_founders = r_in.n_founders, n_infected_cells = r_in.n_infected_cells)
    end

    iv = state_index(p_init, "virus.vRNA")
    v_min = Float64(p_init.rates.virus.K50_vrna_rep)
    n_epi = model.n_epithelial
    vox_v = Float64(model.voxel_volume)

    t_inf_of    = fill(NaN32, n_epi)
    t_commit_of = fill(NaN32, n_epi)
    @inbounds for a in model.epi_agents
        sl = Int(a.ode_slot)
        model.ode_matrix[iv, sl] >= 1.0 && (t_inf_of[sl] = 0.0f0)
    end

    dx = Float64(model.pde_dx)
    nx_p, ny_p, nz_p = size(model.pde_fields.V)
    iz_str_top = max(1, stroma_z_slices(model))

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
    endo_act_peak        = Float64(maximum(model.endo_activation))
    r90_invaded_peak     = 0.0
    r90_dead_120         = 0.0
    alive_96             = n_epi

    neu_onset_h = NaN; neu_peak_n = 0; neu_net_peak_n = 0
    mac_onset_h = NaN; mac_peak_n = 0; mac_act_peak_n = 0
    nk_onset_h  = NaN; nk_peak_n  = 0; nk_lic_peak_n  = 0

    is_chrono = startswith(c.substage, "5D_chrono")
    rx_applied = false
    pad4_mult = c.rx_code == "Rx_PAD4i_90" ?
        Float32(1.0 / (0.10^(1.0 / Float64(p_init.rates.neutrophil.n_neu_net_damp)))) : 1.0f0

    r_buf = Float64[]
    str_buf = Float32[]
    foc_buf = Float32[]
    n_steps = round(Int, sim_hours / model.dt_abm)
    dt = model.dt_abm

    for step in 1:n_steps
        p_step = if is_chrono && model.time >= c.t_start_h - 1.0e-9
            if !rx_applied
                rx_applied = true
                if pad4_mult > 1.0f0
                    for ag in allagents(model.abm)
                        if ag.kind == TSC.NeutrophilKind && ag.life == TSC.Alive && !isfinite(ag.netosis_timer)
                            ag.damp_threshold *= pad4_mult
                        end
                    end
                end
            end
            p_active
        else
            p_init
        end

        if is_chrono && c.rx_code == "Rx_IFNL_bolus" && model.time >= c.t_start_h - 1.0e-9
            # Exogenous pegylated IFN-III mucosal delivery: 25 nM initial bolus plus
            # continuous +1.5 nM/h * exp(-ln(2) * dt / 60 h) deposition without mutating
            # s_ifn_iii_epi_basal (preserving physiological epithelial wake thresholds).
            prime_constitutive_fluxes_if_needed!(model, p_step)
            decay_peg = exp(-log(2.0) * max(0.0, model.time - c.t_start_h) / 60.0)
            if isapprox(model.time, c.t_start_h; atol = 0.5 * dt)
                c_bolus = Float32(25.0 * decay_peg)
                f_ifn3 = model.pde_fields.IFN_III
                @inbounds for iz in 1:nz_p, iy in 1:ny_p, ix in 1:nx_p
                    f_ifn3[ix, iy, iz] < c_bolus && (f_ifn3[ix, iy, iz] = c_bolus)
                end
            end
            fno_ifn3 = findfirst(==(:IFN_III), keys(model.pde_fields))
            gain_peg = Float32(TSC.cytoplasm_to_interstitial(Float64(model.phi_porosity))) *
                       Float32(model.subvoxels_per_cell)
            r_peg = Float32(1.5 * decay_peg) * gain_peg
            fp_idx = model.epi_fp_idx
            fp_ptr = model.epi_fp_ptr
            @inbounds for ag_e in model.epi_agents
                ag_e.life == TSC.Alive || continue
                sl_e = Int(ag_e.ode_slot)
                TSC.deposit_rate_csr!(model, fno_ifn3, fp_idx, fp_ptr[sl_e], fp_ptr[sl_e + 1] - Int32(1), r_peg)
            end
        end

        model_step!(model, p_step)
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
            _, d_p95 = stroma_field_mean_and_p95!(str_buf, model.pde_fields.DAMP, iz_str_top)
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

        n_neu_rec = 0; n_neu_net = 0; n_mac_rec = 0; n_mac_act = 0; n_nk_rec = 0; n_nk_lic = 0
        for a in allagents(model.abm)
            a.kind == TSC.Epithelium && continue
            if a.kind == TSC.NeutrophilKind
                a.life == TSC.Alive ? (a.is_recruited && (n_neu_rec += 1)) : (n_neu_net += 1)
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

        isapprox(t, 96.0; atol = 1.0e-5) && (alive_96 = count(a -> a.life == TSC.Alive, model.epi_agents))
    end

    empty!(r_buf)
    @inbounds for a in model.epi_agents
        a.life != TSC.Alive && push!(r_buf, hypot(a.pos[1] - cx, a.pos[2] - cy))
    end
    if !isempty(r_buf)
        sort!(r_buf)
        r90_dead_120 = r_buf[clamp(ceil(Int, 0.90 * length(r_buf)), 1, length(r_buf))]
    end

    att = death_attribution(model, v_min)
    alive_120 = count(a -> a.life == TSC.Alive, model.epi_agents)
    n_sec_nec = count(a -> a.secondary_necrosis, model.epi_agents)
    n_cleared = count(a -> a.life == TSC.ClearedMatrix, model.epi_agents)
    n_phago   = count(a -> a.life != TSC.Alive && a.corpse_remaining <= 0.0f0 && !isnan(a.phago_contact_time), model.epi_agents)

    lts_all = Float64[]
    lts_died = Float64[]
    n_ever_inf = 0
    n_inf_surv_120 = 0
    cell_rows = Vector{NTuple{7, Any}}()
    save_cells = c.cond_code in SURVIVAL_COHORT_CONDS

    for a in model.epi_agents
        sl = Int(a.ode_slot)
        ti = t_inf_of[sl]
        isnan(ti) && continue
        n_ever_inf += 1
        tc = t_commit_of[sl]
        cens = isnan(tc)
        lt = cens ? (sim_hours - Float64(ti)) : max(0.0, Float64(tc) - Float64(ti))
        push!(lts_all, lt)
        cens ? (n_inf_surv_120 += 1) : push!(lts_died, lt)
        if save_cells
            dm = a.deathMode == TSC.NecroptosisMode ? "Necroptosis" :
                 a.deathMode == TSC.ApoptosisMode   ? "Apoptosis" :
                 a.deathMode == TSC.PyroptosisMode  ? "Pyroptosis" : "Alive"
            push!(cell_rows, (sl, Float64(ti), Float64(tc), lt, cens, dm, a.secondary_necrosis))
        end
    end
    sort!(lts_all)
    sort!(lts_died)

    kvs = Pair{String, Any}[
        "cond_id"               => c.cond_id,
        "substage"              => c.substage,
        "cond_code"             => c.cond_code,
        "dose_ffu"              => c.dose_ffu,
        "branch_a"              => c.branch_a,
        "eta_a"                 => c.eta_a,
        "branch_b"              => c.branch_b,
        "eta_b"                 => c.eta_b,
        "rx_code"               => c.rx_code,
        "t_start_h"             => c.t_start_h,
        "sterile"               => c.sterile,
        "seed"                  => seed,
        "n_founders"            => inoc.n_founders,
        "n_inoculated"          => inoc.n_infected_cells,
        "n_ever_infected"       => n_ever_inf,
        "n_inf_surviving_120h"  => n_inf_surv_120,
        "n_epithelial"          => n_epi,
        "alive_96h"             => alive_96,
        "alive_120h"            => alive_120,
        "survival_frac_120h"    => alive_120 / max(1, n_epi),
        "n_deaths"              => att.n_total,
        "n_necroptosis"         => att.n_necroptosis,
        "n_apoptosis"           => att.n_apoptosis,
        "n_pyroptosis"          => att.n_pyroptosis,
        "n_secondary_necrosis"  => n_sec_nec,
        "n_cleared_corpses"     => n_cleared,
        "n_phago_cleared"       => n_phago,
        "n_necro_inf"           => att.counts[(TSC.NecroptosisMode, true)],
        "n_necro_byst"          => att.counts[(TSC.NecroptosisMode, false)],
        "n_apo_inf"             => att.counts[(TSC.ApoptosisMode, true)],
        "n_apo_byst"            => att.counts[(TSC.ApoptosisMode, false)],
        "n_pyro_inf"            => att.counts[(TSC.PyroptosisMode, true)],
        "n_pyro_byst"           => att.counts[(TSC.PyroptosisMode, false)],
        "r90_invaded_peak_um"   => r90_invaded_peak,
        "r90_dead_120h_um"      => r90_dead_120,
        "inf_lt_all_median_h"   => sorted_quantile(lts_all, 0.50),
        "inf_lt_died_median_h"  => sorted_quantile(lts_died, 0.50),
        "v_tot_virions_peak"    => tot_peak[:V],
        "v_tot_virions_auc"     => tot_auc[:V],
        "ifn_iii_fmol_auc"      => tot_auc[:IFN_III],
        "ifn_i_fmol_auc"        => tot_auc[:IFN_I],
        "tnf_fmol_auc"          => tot_auc[:TNF],
        "damp_fmol_auc"         => tot_auc[:DAMP],
        "cxcl10_fmol_auc"       => tot_auc[:CXCL10],
        "peak_max_v"            => peak_max[:V],
        "peak_max_ifn_iii"      => peak_max[:IFN_III],
        "peak_max_tnf"          => peak_max[:TNF],
        "peak_max_damp"         => peak_max[:DAMP],
        "focus_damp_p95_peak"   => focus_damp_p95_peak,
        "stroma_damp_p95_peak"  => stroma_damp_p95_peak,
        "endo_act_peak"         => endo_act_peak,
        "neu_onset_h"           => neu_onset_h,
        "neu_peak_n"            => neu_peak_n,
        "neu_net_peak_n"        => neu_net_peak_n,
        "mac_onset_h"           => mac_onset_h,
        "mac_peak_n"            => mac_peak_n,
        "mac_act_peak_n"        => mac_act_peak_n,
        "nk_onset_h"            => nk_onset_h,
        "nk_peak_n"             => nk_peak_n,
        "nk_lic_peak_n"         => nk_lic_peak_n,
        "wall_s"                => time() - t0,
    ]
    return (kvs = kvs, cell_rows = cell_rows)
end
