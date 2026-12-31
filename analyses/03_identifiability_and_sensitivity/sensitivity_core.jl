# Section 2.3 & Supplementary S4.3: Shared resting homeostasis, 78-benchmark intracellular
# ODE evaluator, and 3D mucosal focus evaluator (`150 x 150 x 300 um^3`, MOI = 2, 120 h)
# with 12 Scenario V1 validation gates and 10-timepoint cohort trajectory slices.

if !isdefined(@__MODULE__, :RELEASE_SRC_DIR)
    include(joinpath(@__DIR__, "..", "common", "AnalysisCommon.jl"))
end

if !isdefined(@__MODULE__, :SEC23_MANIFESTS_DIR)
    const SEC23_MANIFESTS_DIR = joinpath(@__DIR__, "manifests")
end

module _SensBenchSuite
    include(joinpath(@__DIR__, "..", "..", "calibration", "calibration_benchmarks.jl"))
    include(joinpath(@__DIR__, "..", "..", "validation", "validation_benchmarks.jl"))

    const INTRACELLULAR_BENCHMARKS = vcat(
        STAGE1_CELLULAR_BENCHMARKS,
        Obs[e for e in VALIDATION_QUANTITATIVE_BENCHMARKS if e.scale === :intracellular],
    )
end

# --- Manifest parameter-column extraction -------------------------------------

"""
    manifest_parameter_columns(header, meta_cols; lut = parameter_column_lookup())
        -> Vector{Tuple{String, Symbol, Symbol}}

Resolve every non-metadata column in `header` (whether `snake_case` or `module.param`)
to `(col_name, module_sym, param_sym)`.
"""
function manifest_parameter_columns(
    header::AbstractVector{<:AbstractString},
    meta_cols::Set{String};
    lut::Dict{String, Tuple{Symbol, Symbol}} = parameter_column_lookup(),
)
    cols = Tuple{String, Symbol, Symbol}[]
    for raw_col in header
        col = String(raw_col)
        (col in meta_cols) && continue
        haskey(lut, col) || error("Unrecognized parameter column '$col' in manifest header")
        msym, psym = lut[col]
        push!(cols, (col, msym, psym))
    end
    return cols
end

# --- Resting homeostasis, parameter limits, and 78-benchmark ODE check --------

"""
    eval_homeostasis_and_ode(rates_patch; run_ode_battery = true) -> NamedTuple

Evaluate resting uninfected steady-state viability (`< 5%` apoptotic and lytic commitment
thresholds), all 101 parameter/ratio limits (`PARAMETER_LIMITS`), and—when `run_ode_battery`
is true and homeostasis is viable—all 69 cellular calibration (`:calib`) and 9 intracellular
held-out validation (`:valid`) benchmarks.
"""
function eval_homeostasis_and_ode(rates_patch::NamedTuple; run_ode_battery::Bool = true)
    t0 = time()
    p_use = try
        make_params(rates = rates_patch; validate = false)
    catch
        return (
            params_ok = false, resting_ok = false, homeostasis_viable = false,
            p_use = nothing, u_rest = Float64[],
            rest_apop_ratio = NaN, rest_lytic_ratio = NaN,
            limits_pass = 0, limits_fail = 101, limits_max_miss = 10.0,
            ode_calib_pass = 0, ode_calib_fail = 69, ode_calib_max_miss = 10.0,
            ode_calib_sum_miss = 690.0, ode_calib_max_abs_z = NaN, ode_calib_worst = "PARAM_ERR",
            ode_valid_pass = 0, ode_valid_fail = 9, ode_valid_max_miss = 10.0,
            ode_valid_sum_miss = 90.0, ode_valid_worst = "PARAM_ERR",
            ode_rows = nothing, ode_wall_s = time() - t0,
        )
    end

    lim_rows = _SensBenchSuite.eval_limits(_SensBenchSuite.PARAMETER_LIMITS, p_use)
    lim_pass = count(_SensBenchSuite.inside, lim_rows)
    lim_fail = count(s -> _SensBenchSuite.judged(s) && !_SensBenchSuite.inside(s), lim_rows)
    lim_max_miss = isempty(lim_rows) ? 0.0 : maximum(s -> _SensBenchSuite.miss(s), lim_rows)

    u_rest = Float64[]
    resting_ok = true
    try
        u_rest = Vector{Float64}(resting_state(p_use))
    catch
        resting_ok = false
    end

    if !resting_ok
        return (
            params_ok = true, resting_ok = false, homeostasis_viable = false,
            p_use = p_use, u_rest = Float64[],
            rest_apop_ratio = NaN, rest_lytic_ratio = NaN,
            limits_pass = lim_pass, limits_fail = lim_fail, limits_max_miss = lim_max_miss,
            ode_calib_pass = 0, ode_calib_fail = 69, ode_calib_max_miss = 10.0,
            ode_calib_sum_miss = 690.0, ode_calib_max_abs_z = NaN, ode_calib_worst = "NO_RESTING_SS",
            ode_valid_pass = 0, ode_valid_fail = 9, ode_valid_max_miss = 10.0,
            ode_valid_sum_miss = 90.0, ode_valid_worst = "NO_RESTING_SS",
            ode_rows = nothing, ode_wall_s = time() - t0,
        )
    end

    thr = commitment_thresholds(u_rest, p_use)
    i_prot = state_index(p_use, "apoptosis.proteolysis")
    i_dmg  = state_index(p_use, "stress.membrane_damage")
    r_apop  = u_rest[i_prot] / max(thr.apoptotic, 1.0e-12)
    r_lytic = u_rest[i_dmg]  / max(thr.lytic,     1.0e-12)
    viable = isfinite(r_apop) && isfinite(r_lytic) && (r_apop < 0.05) && (r_lytic < 0.05)

    if !run_ode_battery || !viable
        return (
            params_ok = true, resting_ok = true, homeostasis_viable = viable,
            p_use = p_use, u_rest = u_rest,
            rest_apop_ratio = r_apop, rest_lytic_ratio = r_lytic,
            limits_pass = lim_pass, limits_fail = lim_fail, limits_max_miss = lim_max_miss,
            ode_calib_pass = 0, ode_calib_fail = viable ? 0 : 69, ode_calib_max_miss = viable ? 0.0 : 10.0,
            ode_calib_sum_miss = viable ? 0.0 : 690.0, ode_calib_max_abs_z = NaN,
            ode_calib_worst = viable ? "SKIPPED" : "SPONTANEOUS_DEATH",
            ode_valid_pass = 0, ode_valid_fail = viable ? 0 : 9, ode_valid_max_miss = viable ? 0.0 : 10.0,
            ode_valid_sum_miss = viable ? 0.0 : 90.0,
            ode_valid_worst = viable ? "SKIPPED" : "SPONTANEOUS_DEATH",
            ode_rows = nothing, ode_wall_s = time() - t0,
        )
    end

    ode_rows = try
        _SensBenchSuite.set_overrides!(rates_patch)
        res = _SensBenchSuite.eval_battery(_SensBenchSuite.INTRACELLULAR_BENCHMARKS,
                                           _SensBenchSuite.PROTOCOLS).rows
        _SensBenchSuite.set_overrides!(NamedTuple())
        res
    catch
        _SensBenchSuite.set_overrides!(NamedTuple())
        nothing
    end

    if ode_rows === nothing
        return (
            params_ok = true, resting_ok = true, homeostasis_viable = viable,
            p_use = p_use, u_rest = u_rest,
            rest_apop_ratio = r_apop, rest_lytic_ratio = r_lytic,
            limits_pass = lim_pass, limits_fail = lim_fail, limits_max_miss = lim_max_miss,
            ode_calib_pass = 0, ode_calib_fail = 69, ode_calib_max_miss = 10.0,
            ode_calib_sum_miss = 690.0, ode_calib_max_abs_z = NaN, ode_calib_worst = "ODE_EVAL_ERR",
            ode_valid_pass = 0, ode_valid_fail = 9, ode_valid_max_miss = 10.0,
            ode_valid_sum_miss = 90.0, ode_valid_worst = "ODE_EVAL_ERR",
            ode_rows = nothing, ode_wall_s = time() - t0,
        )
    end

    c_pass = 0; c_fail = 0; c_max_m = 0.0; c_sum_m = 0.0; c_max_z = 0.0; c_worst = "NONE"
    v_pass = 0; v_fail = 0; v_max_m = 0.0; v_sum_m = 0.0; v_worst = "NONE"

    for s in ode_rows
        isnan(s.lo) && continue
        m = !isempty(s.err) ? 10.0 : _SensBenchSuite.miss(s)
        ok = isempty(s.err) && _SensBenchSuite.inside(s)
        z = abs(gate_norm_z(s.value, s.lo, s.hi))
        if s.role === :calib
            ok ? (c_pass += 1) : (c_fail += 1)
            c_sum_m += m
            if m > c_max_m
                c_max_m = m
                c_worst = s.id
            end
            isfinite(z) && s.lo > 0.0 && isfinite(s.hi) && z > c_max_z && (c_max_z = z)
        elseif s.role === :valid
            ok ? (v_pass += 1) : (v_fail += 1)
            v_sum_m += m
            if m > v_max_m
                v_max_m = m
                v_worst = s.id
            end
        end
    end

    return (
        params_ok = true, resting_ok = true, homeostasis_viable = viable,
        p_use = p_use, u_rest = u_rest,
        rest_apop_ratio = r_apop, rest_lytic_ratio = r_lytic,
        limits_pass = lim_pass, limits_fail = lim_fail, limits_max_miss = lim_max_miss,
        ode_calib_pass = c_pass, ode_calib_fail = c_fail, ode_calib_max_miss = c_max_m,
        ode_calib_sum_miss = c_sum_m, ode_calib_max_abs_z = c_max_z, ode_calib_worst = c_worst,
        ode_valid_pass = v_pass, ode_valid_fail = v_fail, ode_valid_max_miss = v_max_m,
        ode_valid_sum_miss = v_sum_m, ode_valid_worst = v_worst,
        ode_rows = ode_rows, ode_wall_s = time() - t0,
    )
end

# --- Canonical 3D mucosal focus evaluator (150 x 150 x 300 um^3, MOI = 2) -----

const T3D_SLICE_HOURS = (12.0, 24.0, 36.0, 48.0, 60.0, 72.0, 84.0, 96.0, 108.0, 120.0)

const T3D_COHORT_SPECIES = (
    ("vRNA",      "virus.vRNA"),
    ("aISGF3",    "signaling.aISGF3"),
    ("IRF1",      "signaling.IRF1"),
    ("ADAR1",     "signaling.ADAR1"),
    ("AVP",       "signaling.AVP"),
    ("cGAMP_int", "signaling.cGAMP_int"),
    ("aNFkB",     "tnf_nfkb.aNFkB"),
    ("aCASP8_2",  "core.aCASP8_2"),
    ("aCASP3",    "core.aCASP3"),
    ("ZBP1",      "necroptosis.ZBP1"),
    ("ZNA",       "necroptosis.ZNA"),
    ("mpMLKL",    "necroptosis.mpMLKL"),
    ("GSDME",     "pyroptosis.GSDME"),
    ("mGSDME",    "pyroptosis.mGSDME"),
    ("ROS",       "stress.ROS"),
)

# 12 Scenario V1 quantitative validation gates evaluated on the `:tissue_3d` protocol
const T3D_GATES = (
    ("peak_v_time",                   72.0,   148.0),
    ("p_infected_given_necroptosis",   0.80,    1.00),
    ("p_infected_given_apoptosis",     0.00,    0.60),
    ("permissiveness_classes",        37.50,   96.00),
    ("damp_inflamed_tissue",          72.30,  417.80),
    ("ifn_ii_onset_mucosa",            2.79,    4.53),
    ("neutrophil_tissue_density",     18.50,  178.00),
    ("macrophage_onset_after_insult",  4.00,  120.00),
    ("macrophage_peak_time",          19.20,  120.00),
    ("nk_onset_after_insult",         48.00,  120.00),
    ("nk_peak_time",                  72.00,  144.00),
    ("immune_arrival_order",           1.00,    1.00),
)

"""
    eval_3d_focus_seed(p_use, u_rest, seed; domain_um = (150, 150, 300), stroma_h = 170,
                       sim_hours = 120, record_slices = true) -> NamedTuple

Simulate one common-random-number replicate of the canonical 3D mucosal focus
(`150 x 150 x 300 um^3`, apical MOI = 2 inoculation over `r = 45 um`, `120 h`),
scoring all 12 Scenario V1 `:tissue_3d` validation gates and optionally recording
10-timepoint extracellular and infected/bystander cohort trajectories.
"""
function eval_3d_focus_seed(
    p_use,
    u_rest::Vector{Float64},
    seed::Int;
    domain_um::NTuple{3, Float64} = (150.0, 150.0, 300.0),
    stroma_h::Float64 = 170.0,
    sim_hours::Float64 = 120.0,
    record_slices::Bool = true,
)
    t0 = time()
    model = initialize_model(u_rest, p_use; domain = domain_um, stroma_height = stroma_h, seed = seed)
    Lx, Ly, Lz = model.domain
    inoc = inoculate_apical_moi!(model, p_use; moi = 2.0, center_xy = (Lx / 2.0, Ly / 2.0),
                                 radius = 45.0, max_depth_layers = 2.5, min_infected = 6)

    iv = state_index(p_use, "virus.vRNA")
    v_min = Float64(p_use.rates.virus.K50_vrna_rep)
    cohort_idx = Int[state_index(p_use, full_nm) for (_, full_nm) in T3D_COHORT_SPECIES]

    n_steps = round(Int, sim_hours / model.dt_abm)
    dt = model.dt_abm
    vol_mm3 = (Lx * Ly * Lz) * 1.0e-9
    iz_stroma = stroma_z_slices(model)

    fnames = collect(Symbol, keys(model.pde_fields))
    peak_val = Dict{Symbol, Float64}(nm => 0.0 for nm in fnames)
    auc_val  = Dict{Symbol, Float64}(nm => 0.0 for nm in fnames)

    v_mean_peak   = 0.0
    v_mean_peak_t = 0.0
    base_cxcl10   = 0.0
    ifng_onset_h  = NaN

    neu_onset_h = NaN; neu_peak_n = 0; neu_peak_h = 0.0
    mac_onset_h = NaN; mac_peak_n = 0; mac_peak_h = 0.0
    nk_onset_h  = NaN; nk_peak_n  = 0; nk_peak_h  = 0.0

    mac_act_peak_n = 0
    nk_lic_peak_n  = 0
    neu_net_peak_n = 0

    stroma_damp_p95_peak = 0.0
    endo_act_peak        = Float64(maximum(model.endo_activation))
    endo_act_mean_peak   = Float64(mean(model.endo_activation))

    perm_low_max = 0.0
    neu_na_96    = NaN
    mac_na_96    = NaN
    nk_na_96     = NaN
    alive_96     = model.n_epithelial

    str_buf = Float32[]
    slices = Vector{Vector{Float64}}()
    if record_slices
        sizehint!(slices, length(T3D_SLICE_HOURS))
    end

    for step in 1:n_steps
        model_step!(model, p_use)
        t = model.time

        for nm in fnames
            f = getfield(model.pde_fields, nm)
            mx = Float64(maximum(f))
            mx > peak_val[nm] && (peak_val[nm] = mx)
            auc_val[nm] += Float64(mean(f)) * dt
        end

        if step % 5 == 0
            _, d_p95 = stroma_field_mean_and_p95!(str_buf, model.pde_fields.DAMP, iz_stroma)
            d_p95 > stroma_damp_p95_peak && (stroma_damp_p95_peak = d_p95)
            emx = Float64(maximum(model.endo_activation))
            emn = Float64(mean(model.endo_activation))
            emx > endo_act_peak      && (endo_act_peak = emx)
            emn > endo_act_mean_peak && (endo_act_mean_peak = emn)
        end

        if isapprox(t, 1.0; atol = 1.0e-5)
            base_cxcl10 = Float64(maximum(model.pde_fields.CXCL10))
        end

        vm = Float64(mean(model.pde_fields.V))
        if t >= 48.0 && vm > v_mean_peak
            v_mean_peak   = vm
            v_mean_peak_t = t
        end
        if isnan(ifng_onset_h) && t >= 24.0 && Float64(mean(model.pde_fields.IFN_II)) >= 1.0e-4
            ifng_onset_h = t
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
        if n_neu_rec > neu_peak_n
            neu_peak_n = n_neu_rec; neu_peak_h = t
        end
        isnan(mac_onset_h) && n_mac_rec >= 1 && (mac_onset_h = t)
        if n_mac_rec > mac_peak_n
            mac_peak_n = n_mac_rec; mac_peak_h = t
        end
        isnan(nk_onset_h) && n_nk_rec >= 1 && (nk_onset_h = t)
        if n_nk_rec > nk_peak_n
            nk_peak_n = n_nk_rec; nk_peak_h = t
        end
        n_mac_act > mac_act_peak_n && (mac_act_peak_n = n_mac_act)
        n_nk_lic  > nk_lic_peak_n  && (nk_lic_peak_n  = n_nk_lic)
        n_neu_net > neu_net_peak_n && (neu_net_peak_n = n_neu_net)

        for tp in (24.0, 36.0, 48.0, 72.0)
            if isapprox(t, tp; atol = 1.0e-5)
                n_ge1 = 0
                n_lt100 = 0
                for a in model.epi_agents
                    if a.life == TSC.Alive && a.solve_ode
                        vv = model.ode_matrix[iv, a.ode_slot]
                        if vv >= 1.0
                            n_ge1 += 1
                            vv < 100.0 && (n_lt100 += 1)
                        end
                    end
                end
                if n_ge1 > 0
                    c_lo = 100.0 * n_lt100 / n_ge1
                    perm_low_max = max(perm_low_max, c_lo)
                end
            end
        end

        if isapprox(t, 96.0; atol = 1.0e-5)
            alive_96 = count(a -> a.life == TSC.Alive, model.epi_agents)
            n_neu_all = 0; n_mac_all = 0; n_nk_all = 0
            for a in allagents(model.abm)
                a.kind == TSC.NeutrophilKind && (n_neu_all += 1)
                a.kind == TSC.MacrophageKind && (n_mac_all += 1)
                a.kind == TSC.NKKind         && (n_nk_all  += 1)
            end
            neu_na_96 = neutrophil_section_density(n_neu_all / vol_mm3)
            mac_na_96 = abercrombie_section_density(n_mac_all / vol_mm3, MAC_NUCLEUS_DIAMETER_UM)
            nk_na_96  = abercrombie_section_density(n_nk_all  / vol_mm3, 2.0 * sphere_radius(p_use.rates.nk.V_nk))
        end

        if record_slices && any(th -> isapprox(t, th; atol = 1.0e-5), T3D_SLICE_HOURS)
            sl = Float64[t]
            for nm in fnames
                push!(sl, Float64(mean(getfield(model.pde_fields, nm))))
            end
            _, d_str95 = stroma_field_mean_and_p95!(str_buf, model.pde_fields.DAMP, iz_stroma)
            push!(sl, d_str95)
            push!(sl, Float64(mean(model.endo_activation)))

            n_al_s = 0; n_inf_s = 0; n_byst_s = 0
            c_nec_s = 0; c_apo_s = 0; c_pyr_s = 0
            inf_sums  = zeros(Float64, length(cohort_idx))
            byst_sums = zeros(Float64, length(cohort_idx))
            @inbounds for a in model.epi_agents
                slot = a.ode_slot
                if a.life == TSC.Alive
                    n_al_s += 1
                    vv = model.ode_matrix[iv, slot]
                    if vv >= v_min
                        n_inf_s += 1
                        for k in eachindex(cohort_idx)
                            inf_sums[k] += model.ode_matrix[cohort_idx[k], slot]
                        end
                    elseif a.solve_ode
                        n_byst_s += 1
                        for k in eachindex(cohort_idx)
                            byst_sums[k] += model.ode_matrix[cohort_idx[k], slot]
                        end
                    end
                end
                a.deathMode == TSC.NecroptosisMode && (c_nec_s += 1)
                a.deathMode == TSC.ApoptosisMode   && (c_apo_s += 1)
                a.deathMode == TSC.PyroptosisMode  && (c_pyr_s += 1)
            end
            push!(sl, Float64(n_al_s), Float64(n_inf_s), Float64(n_byst_s),
                      Float64(c_nec_s), Float64(c_apo_s), Float64(c_pyr_s),
                      Float64(n_neu_rec), Float64(n_mac_rec), Float64(n_mac_act), Float64(n_nk_lic))

            for k in eachindex(cohort_idx)
                push!(sl, n_inf_s  > 0 ? inf_sums[k]  / n_inf_s  : 0.0)
            end
            for k in eachindex(cohort_idx)
                push!(sl, n_byst_s > 0 ? byst_sums[k] / n_byst_s : 0.0)
            end
            push!(slices, sl)
        end
    end

    att = death_attribution(model, v_min)
    alive_120 = count(a -> a.life == TSC.Alive, model.epi_agents)
    n_sec_nec = count(a -> a.secondary_necrosis, model.epi_agents)

    order_ok = (!isnan(neu_onset_h) && !isnan(mac_onset_h) && !isnan(nk_onset_h) &&
                neu_onset_h < mac_onset_h && neu_onset_h < nk_onset_h) ? 1.0 : 0.0
    ifng_onset_d = ifng_onset_h / 24.0
    p_apo_judged = isnan(att.p_infected_given_apoptosis) ? 0.0 : att.p_infected_given_apoptosis

    gate_vals = (
        v_mean_peak_t,
        att.p_infected_given_necroptosis,
        p_apo_judged,
        perm_low_max,
        peak_val[:DAMP],
        ifng_onset_d,
        neu_na_96,
        mac_onset_h,
        mac_peak_h,
        nk_onset_h,
        nk_peak_h,
        order_ok,
    )

    g_pass = 0
    g_max_miss = 0.0
    g_sum_miss = 0.0
    g_worst = "NONE"
    for (k, (gid, glo, ghi)) in enumerate(T3D_GATES)
        gv = gate_vals[k]
        if gid == "immune_arrival_order"
            ok = (gv == 1.0)
            m  = ok ? 0.0 : 1.0
        else
            ok = isfinite(gv) && (glo <= gv <= ghi)
            m  = ok ? 0.0 : gate_log_miss(gv, glo, ghi; penalty = 5.0)
        end
        ok && (g_pass += 1)
        g_sum_miss += m
        if m > g_max_miss
            g_max_miss = m
            g_worst = gid
        end
    end

    return (
        seed = seed,
        n_founders = inoc.n_founders,
        n_inoculated = inoc.n_infected_cells,
        n_epithelial = model.n_epithelial,
        alive_96h = alive_96,
        alive_120h = alive_120,
        survival_frac_120h = alive_120 / max(1, model.n_epithelial),
        n_deaths = att.n_total,
        n_necroptosis = att.n_necroptosis,
        n_apoptosis = att.n_apoptosis,
        n_pyroptosis = att.n_pyroptosis,
        n_secondary_necrosis = n_sec_nec,
        n_necro_inf = att.counts[(TSC.NecroptosisMode, true)],
        n_necro_byst = att.counts[(TSC.NecroptosisMode, false)],
        n_apo_inf = att.counts[(TSC.ApoptosisMode, true)],
        n_apo_byst = att.counts[(TSC.ApoptosisMode, false)],
        n_pyro_inf = att.counts[(TSC.PyroptosisMode, true)],
        n_pyro_byst = att.counts[(TSC.PyroptosisMode, false)],
        p_inf_necro = att.p_infected_given_necroptosis,
        p_inf_apo = att.p_infected_given_apoptosis,
        p_inf_pyro = att.p_infected_given_pyroptosis,
        v_mean_peak_t = v_mean_peak_t,
        ifng_onset_d = ifng_onset_d,
        perm_low = perm_low_max,
        neu_onset_h = neu_onset_h, neu_peak_n = neu_peak_n, neu_peak_h = neu_peak_h, neu_na_96 = neu_na_96, neu_net_peak_n = neu_net_peak_n,
        mac_onset_h = mac_onset_h, mac_peak_n = mac_peak_n, mac_peak_h = mac_peak_h, mac_na_96 = mac_na_96, mac_act_peak_n = mac_act_peak_n,
        nk_onset_h = nk_onset_h,   nk_peak_n = nk_peak_n,   nk_peak_h = nk_peak_h,   nk_na_96 = nk_na_96,   nk_lic_peak_n = nk_lic_peak_n,
        order_ok = order_ok,
        stroma_damp_p95_peak = stroma_damp_p95_peak,
        endo_act_peak = endo_act_peak,
        endo_act_mean_peak = endo_act_mean_peak,
        cxcl10_rise = peak_val[:CXCL10] / max(base_cxcl10, 1.0e-12),
        peak_val = peak_val,
        auc_val = auc_val,
        t3d_gates_pass = g_pass,
        t3d_max_miss = g_max_miss,
        t3d_sum_miss = g_sum_miss,
        t3d_worst_gate = g_worst,
        slices = slices,
        wall_s = time() - t0,
    )
end

function slice_column_names()
    fnames = Symbol[:V, :TNF, :IFN_I, :IFN_III, :IFN_II, :DAMP, :CCL2, :CXCL10, :CXCL8, :IL12_18, :FMS]
    cols = String["time_h"]
    for nm in fnames
        push!(cols, normalize_snake_case("pde_$(nm)_mean"))
    end
    push!(cols, "stroma_damp_p95", "endo_act_mean")
    push!(cols, "n_epi_alive", "n_epi_infected", "n_epi_bystander",
                "cum_necroptosis", "cum_apoptosis", "cum_pyroptosis",
                "n_neu_alive", "n_mac_recruited", "n_mac_activated", "n_nk_licensed")
    for (short_nm, _) in T3D_COHORT_SPECIES
        push!(cols, normalize_snake_case("ode_inf_$(short_nm)_mean"))
    end
    for (short_nm, _) in T3D_COHORT_SPECIES
        push!(cols, normalize_snake_case("ode_byst_$(short_nm)_mean"))
    end
    return cols
end

function seed_result_kvs(prefix_kvs::Vector{Pair{String, Any}}, r)
    fnames = (:V, :TNF, :IFN_I, :IFN_III, :IFN_II, :DAMP, :CCL2, :CXCL10, :CXCL8, :IL12_18, :FMS)
    out = copy(prefix_kvs)
    append!(out, Pair{String, Any}[
        "seed" => r.seed,
        "n_founders" => r.n_founders,
        "n_inoculated" => r.n_inoculated,
        "n_epithelial" => r.n_epithelial,
        "alive_96h" => r.alive_96h,
        "alive_120h" => r.alive_120h,
        "survival_frac_120h" => r.survival_frac_120h,
        "n_deaths" => r.n_deaths,
        "n_necroptosis" => r.n_necroptosis,
        "n_apoptosis" => r.n_apoptosis,
        "n_pyroptosis" => r.n_pyroptosis,
        "n_secondary_necrosis" => r.n_secondary_necrosis,
        "n_necro_inf" => r.n_necro_inf,
        "n_necro_byst" => r.n_necro_byst,
        "n_apo_inf" => r.n_apo_inf,
        "n_apo_byst" => r.n_apo_byst,
        "n_pyro_inf" => r.n_pyro_inf,
        "n_pyro_byst" => r.n_pyro_byst,
        "p_inf_necro" => r.p_inf_necro,
        "p_inf_apo" => r.p_inf_apo,
        "p_inf_pyro" => r.p_inf_pyro,
        "v_mean_peak_t" => r.v_mean_peak_t,
        "ifng_onset_d" => r.ifng_onset_d,
        "perm_low" => r.perm_low,
        "neu_onset_h" => r.neu_onset_h, "neu_peak_n" => r.neu_peak_n, "neu_peak_h" => r.neu_peak_h, "neu_na_96" => r.neu_na_96, "neu_net_peak_n" => r.neu_net_peak_n,
        "mac_onset_h" => r.mac_onset_h, "mac_peak_n" => r.mac_peak_n, "mac_peak_h" => r.mac_peak_h, "mac_na_96" => r.mac_na_96, "mac_act_peak_n" => r.mac_act_peak_n,
        "nk_onset_h" => r.nk_onset_h,   "nk_peak_n" => r.nk_peak_n,   "nk_peak_h" => r.nk_peak_h,   "nk_na_96" => r.nk_na_96,   "nk_lic_peak_n" => r.nk_lic_peak_n,
        "order_ok" => r.order_ok,
        "stroma_damp_p95_peak" => r.stroma_damp_p95_peak,
        "endo_act_peak" => r.endo_act_peak,
        "endo_act_mean_peak" => r.endo_act_mean_peak,
        "cxcl10_rise" => r.cxcl10_rise,
        "t3d_gates_pass" => r.t3d_gates_pass,
        "t3d_max_miss" => r.t3d_max_miss,
        "t3d_sum_miss" => r.t3d_sum_miss,
        "t3d_worst_gate" => r.t3d_worst_gate,
    ])
    for nm in fnames
        push!(out, normalize_snake_case("peak_$(nm)") => r.peak_val[nm])
    end
    for nm in fnames
        push!(out, normalize_snake_case("auc_$(nm)") => r.auc_val[nm])
    end
    push!(out, "wall_s" => r.wall_s)
    return out
end
