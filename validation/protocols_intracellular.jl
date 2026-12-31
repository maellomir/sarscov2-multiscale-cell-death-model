# Isolated epithelial ODE simulation protocols and cellular readout extractors
# shared between Stage 1 calibration and held-out validation scenarios.

if !isdefined(@__MODULE__, :Expected)
    include(joinpath(@__DIR__, "benchmark_common.jl"))
end

# --- Single-cell ODE simulation drivers ---------------------------------------

"""Integrate an isolated epithelial cell from `U_REST` under constant inputs and optional initial pool overrides."""
function go(p; tmax = 24.0, saveat = 0.25, V0 = 0.0, gzmb = 0.0, u0_set = ())
    u0 = copy(U_REST)
    V0 > 0 && (u0[state_index(p, "virus.vRNA")] = V0)
    gzmb > 0 && (u0[state_index(p, "stress.GZMB")] += gzmb)
    for (path, value) in u0_set
        u0[state_index(p, path)] = value
    end
    sol = solve_cell(cell_ode_problem(u0, (0.0, tmax), p); saveat = saveat)
    return (sol = sol, p = p)
end

"""Integrate an isolated epithelial cell at clamped cytosolic oxidative stress `level` (nM H2O2 equivalent)."""
function go_ros(level; tmax = 48.0, saveat = 0.02)
    p = bp(rates = (stress = (k_ros_deg = 0.0,),))
    u0 = copy(U_REST)
    u0[state_index(p, "stress.ROS")] = level
    sol = solve_cell(cell_ode_problem(u0, (0.0, tmax), p); saveat = saveat)
    return (sol = sol, p = p)
end

"""Build parameters for TNF + SMAC mimetic + pan-caspase inhibitor (TSI) necroptosis isolation."""
function tsi_params()
    return with_inputs(bp(
        rates = (tnf_nfkb = (s_ciap_basal = 0.0, k_ciap_syn_nfkb = 0.0),
                 caspase_switch = (k_casp8_act = 0.0,
                                   k_ripk1_cleav_flipl = 0.0,
                                   k_ripk3_cleav_flipl = 0.0,
                                   k_ripk1_cleav_acasp8 = 0.0,
                                   k_ripk3_cleav_acasp8 = 0.0),
                 apoptosis = (k_bid_cleav_acasp8 = 0.0,
                              k_bid_cleav_flipl = 0.0,
                              k_casp3_act_acasp9 = 0.0,
                              k_casp3_cleav_acasp8 = 0.0,
                              k_casp3_cleav_flipl = 0.0))); TNF = 1.0)
end

"""Simulate a transient TNF pulse of duration `pulse_h` followed by ligand washout over `tmax`."""
function go_pulse(; dose = 5.0, pulse_h = 0.5 / 60, tmax = 6.0)
    p_on = with_inputs(P0; TNF = dose)
    s_on = solve_cell(cell_ode_problem(copy(U_REST), (0.0, pulse_h), p_on);
                      saveat = pulse_h)
    u_mid = Array(s_on.u[end])
    s_off = solve_cell(cell_ode_problem(u_mid, (0.0, tmax), P0); saveat = 1 / 600)
    return (sol = s_off, p = P0)
end

"""Rate overrides mimicking cycloheximide (CHX) translational arrest of short-lived anti-apoptotic brakes."""
chx_rates(; extra_apop::NamedTuple = NamedTuple()) = (
    tnf_nfkb = (s_ciap_basal = 0.0,
                k_ciap_syn_nfkb = 0.0,
                k_flipl_syn_nfkb = 0.0,
                k_flips_syn_nfkb = 0.0),
    caspase_switch = (s_flipl_basal = 0.0,
                      s_flips_basal = 0.0),
    apoptosis = extra_apop,
)

const SAVEAT_FAST = 1.0 / 600.0
const SAVEAT_MED  = 1.0 / 300.0
const SAVEAT_LONG = 0.01

# --- Conserved moiety groupings and cellular observable helpers ---------------

const MLKL_FORMS = ["necroptosis.MLKL", "necroptosis.pMLKL", "necroptosis.mpMLKL"]
const PMLKL_FORMS = ["necroptosis.pMLKL", "necroptosis.mpMLKL"]
const IKB_FORMS  = ["tnf_nfkb.IkB", "tnf_nfkb.IkB_NFkB"]
const NFKB_FORMS = ["tnf_nfkb.NFkB", "tnf_nfkb.IkB_NFkB", "tnf_nfkb.aNFkB"]
const C1_FORMS   = ["tnf_nfkb.TNFR1_RIPK1", "tnf_nfkb.TNFR1_RIPK1_Ub"]
const TNFR1_FORMS = ["tnf_nfkb.TNFR1_free", "tnf_nfkb.aTNFR1", "tnf_nfkb.TNFR1_int",
                     "tnf_nfkb.TNFR1_RIPK1", "tnf_nfkb.TNFR1_RIPK1_Ub"]
const TNFR1_SURFACE = ["tnf_nfkb.TNFR1_free", "tnf_nfkb.aTNFR1",
                       "tnf_nfkb.TNFR1_RIPK1", "tnf_nfkb.TNFR1_RIPK1_Ub"]
const STAT1_FORMS = ["signaling.STAT1", "signaling.pSTAT1", "signaling.aISGF3"]
const PSTAT1_FORMS = ["signaling.pSTAT1", "signaling.aISGF3"]
const STAT2_FORMS = ["signaling.STAT2", "signaling.pSTAT2", "signaling.aISGF3"]
const BID_FORMS  = ["apoptosis.BID", "apoptosis.tBID"]
const PARP_FORMS = ["apoptosis.PARP", "apoptosis.cPARP"]
const XIAP_FORMS = ["apoptosis.XIAP", "apoptosis.XIAP_CASP3", "apoptosis.XIAP_CASP9"]
const BAXBAK_FORMS = ["apoptosis.BAXBAK", "apoptosis.aBAXBAK"]
const ZBP1_FORMS = ["necroptosis.ZBP1", "necroptosis.aZBP1", "necroptosis.aZBP1_RIPK1",
                    "necroptosis.sNecrosome_Z", "necroptosis.aNecrosome_Z"]
const CASP8_FORMS = ["core.proCASP8", "core.aCASP8_2", "caspase_switch.CASP8_platform",
                     "caspase_switch.CASP8_FLIPL", "caspase_switch.CASP8_FLIPS"]
const CASP3_FORMS = ["core.CASP3", "core.aCASP3", "apoptosis.XIAP_CASP3"]
const FADD_RIPK1_FORMS = ["caspase_switch.RIPK1_FADD", "caspase_switch.CASP8_platform",
                          "caspase_switch.CASP8_FLIPL", "caspase_switch.CASP8_FLIPS"]
const FADD_FORMS = ["caspase_switch.FADD"; FADD_RIPK1_FORMS]
const GSDME_FORMS = ["pyroptosis.GSDME", "pyroptosis.GSDME_N", "pyroptosis.mGSDME"]
const CLEAVED_GSDME_FORMS = ["pyroptosis.GSDME_N", "pyroptosis.mGSDME"]
const NECROSOME_FORMS = ["necroptosis.sNecrosome_Z", "necroptosis.aNecrosome_Z",
                         "necroptosis.sNecrosome_R", "necroptosis.aNecrosome_R"]
const MATURE_NECROSOME_FORMS = ["necroptosis.aNecrosome_Z", "necroptosis.aNecrosome_R"]
const ACTIVE_RIPK1_FORMS = ["tnf_nfkb.rRIPK1", "caspase_switch.RIPK1_FADD",
                            "caspase_switch.CASP8_platform", "caspase_switch.CASP8_FLIPL",
                            "caspase_switch.CASP8_FLIPS", "necroptosis.aZBP1_RIPK1",
                            "necroptosis.sNecrosome_Z", "necroptosis.aNecrosome_Z",
                            "necroptosis.sNecrosome_R", "necroptosis.aNecrosome_R"]
const ALL_RIPK1_FORMS = ["core.RIPK1", "tnf_nfkb.TNFR1_RIPK1", "tnf_nfkb.TNFR1_RIPK1_Ub",
                         "tnf_nfkb.rRIPK1", "caspase_switch.RIPK1_FADD",
                         "caspase_switch.CASP8_platform", "caspase_switch.CASP8_FLIPL",
                         "caspase_switch.CASP8_FLIPS", "necroptosis.aZBP1_RIPK1",
                         "necroptosis.sNecrosome_Z", "necroptosis.aNecrosome_Z",
                         "necroptosis.sNecrosome_R", "necroptosis.aNecrosome_R"]
const RIPK1_FORMS = ALL_RIPK1_FORMS
const ACE2_FORMS = ["virus.ACE2_free", "virus.V_ACE2", "virus.ACE2_int"]

const ROS_LEVELS = (10.0, 20.0, 35.0, 60.0, 120.0, 300.0)
const ROS_KEYS   = (:ros_10, :ros_20, :ros_35, :ros_60, :ros_120, :ros_300)

"""Total caspase-8 pool at time `t`, accounting for the homodimeric platform stoichiometry (`2` zymogens)."""
casp8_total(run, t) = at(run, "core.proCASP8", t) + at(run, "core.aCASP8_2", t) +
                      2 * at(run, "caspase_switch.CASP8_platform", t) +
                      at(run, "caspase_switch.CASP8_FLIPL", t) +
                      at(run, "caspase_switch.CASP8_FLIPS", t)

"""Time (hours) when cleaved PARP reaches fraction `frac` of total `PARP + cPARP`."""
function t_cparp_frac(run, frac::Real)
    i_p  = state_index(run.p, "apoptosis.PARP")
    i_cp = state_index(run.p, "apoptosis.cPARP")
    u1 = run.sol.u[1]
    d_prev = u1[i_cp] - frac * (u1[i_p] + u1[i_cp])
    d_prev >= 0 && return run.sol.t[1]
    for k in 2:length(run.sol.t)
        uk = run.sol.u[k]
        d_cur = uk[i_cp] - frac * (uk[i_p] + uk[i_cp])
        if d_cur >= 0
            w = -d_prev / (d_cur - d_prev)
            return run.sol.t[k - 1] + w * (run.sol.t[k] - run.sol.t[k - 1])
        end
        d_prev = d_cur
    end
    return Inf
end

"""Executioner switch duration (hours) for cleaved PARP to advance from fraction `lo` to `hi` of total PARP."""
function cparp_switch_duration(run, lo::Real = 0.1, hi::Real = 0.9)
    t_lo = t_cparp_frac(run, lo)
    t_hi = t_cparp_frac(run, hi)
    (isfinite(t_lo) && isfinite(t_hi)) || return NaN
    return t_hi - t_lo
end

function min_sum_until(run, fields, tmax::Real)
    idx = [state_index(run.p, f) for f in fields]
    ts = run.sol.t
    n = findlast(t -> t <= tmax, ts)
    n === nothing && return NaN
    ys = [sum(run.sol.u[k][i] for i in idx) for k in 1:n]
    k = argmin(ys)
    return _parabolic_extremum(@view(ts[1:n]), ys, k; is_max = false)[2]
end

function min_sum_time_until(run, fields, tmax::Real)
    idx = [state_index(run.p, f) for f in fields]
    ts = run.sol.t
    n = findlast(t -> t <= tmax, ts)
    n === nothing && return NaN
    ys = [sum(run.sol.u[k][i] for i in idx) for k in 1:n]
    k = argmin(ys)
    return _parabolic_extremum(@view(ts[1:n]), ys, k; is_max = false)[1]
end

function peaktime_until(run, field, tmax::Real)
    i = state_index(run.p, field)
    ts = run.sol.t
    n = findlast(t -> t <= tmax, ts)
    n === nothing && return NaN
    ys = [Float64(run.sol.u[k][i]) for k in 1:n]
    k = argmax(ys)
    return _parabolic_extremum(@view(ts[1:n]), ys, k; is_max = true)[1]
end

function peak_sum_time_until(run, fields, tmax::Real)
    idx = [state_index(run.p, f) for f in fields]
    ts = run.sol.t
    n = findlast(t -> t <= tmax, ts)
    n === nothing && return NaN
    ys = [sum(run.sol.u[k][i] for i in idx) for k in 1:n]
    k = argmax(ys)
    return _parabolic_extremum(@view(ts[1:n]), ys, k; is_max = true)[1]
end

function peak_sum_until(run, fields, tmax::Real)
    idx = [state_index(run.p, f) for f in fields]
    ts = run.sol.t
    n = findlast(t -> t <= tmax, ts)
    n === nothing && return NaN
    ys = [sum(run.sol.u[k][i] for i in idx) for k in 1:n]
    k = argmax(ys)
    return _parabolic_extremum(@view(ts[1:n]), ys, k; is_max = true)[2]
end

function first_trough_after_peak(run, field; tmax::Real = 3.0)
    i = state_index(run.p, field)
    ts = run.sol.t
    us = [u[i] for u in run.sol.u]
    n = findlast(t -> t <= tmax, ts)
    (n === nothing || n < 3) && return Inf
    ipk = 0
    for k in 2:(n - 1)
        if us[k] > us[1] && us[k] >= us[k - 1] && us[k] >= us[k + 1] && us[k] > 1e-6
            ipk = k
            break
        end
    end
    ipk == 0 && return Inf
    for k in (ipk + 1):(n - 1)
        if us[k] <= us[k - 1] && us[k] <= us[k + 1] && us[k] < 0.9 * us[ipk]
            return _parabolic_extremum(@view(ts[1:n]), @view(us[1:n]), k; is_max = false)[1]
        end
    end
    for k in (ipk + 1):n
        us[k] <= 0.5 * us[ipk] && return ts[k]
    end
    return Inf
end

"""Time (hours) when the sum of `fields` first falls to fraction `f` of its initial total."""
function t_sum_falls_to(run, fields, f)
    idx = [state_index(run.p, x) for x in fields]
    u = run.sol.u
    ts = run.sol.t
    v0 = sum(u[1][i] for i in idx)
    target = f * v0
    v0 <= target && return ts[1]
    s_prev = v0
    for k in 2:length(ts)
        s_curr = sum(u[k][i] for i in idx)
        if s_curr <= target
            denom = s_prev - s_curr
            frac = denom > 1e-30 ? clamp((s_prev - target) / denom, 0.0, 1.0) : 0.0
            return ts[k - 1] + frac * (ts[k] - ts[k - 1])
        end
        s_prev = s_curr
    end
    return Inf
end

t_reaches_frac_of(run, field, f, tref) = tcross(run, field, f * at(run, field, tref))

"""Operational MOMP onset time defined by Smac-mediated depletion of 50% of total cellular XIAP."""
momp_time(run) = t_sum_falls_to(run, XIAP_FORMS, 0.50)

"""Cellular death commitment time matching `tissue/cell_fates.jl` (first of lytic membrane or apoptotic proteolysis thresholds)."""
function death_time(run)
    return min(tcross(run, "stress.membrane_damage",
                      run.p.rates.stress.theta_mem_crit),
               tcross(run, "apoptosis.proteolysis", 1.0))
end

function ikb_depletion_from_rest(run; tmax::Real = 1.0)
    rest = sum(U_REST[state_index(run.p, f)] for f in IKB_FORMS)
    rest <= 0 && return NaN
    return 1 - min_sum_until(run, IKB_FORMS, tmax) / rest
end

function interior_peaktime(run, field)
    i = state_index(run.p, field)
    ys = [Float64(u[i]) for u in run.sol.u]
    ipk = argmax(ys)
    ipk == length(ys) && return Inf
    return _parabolic_extremum(run.sol.t, ys, ipk; is_max = true)[1]
end

function avp_protection_plateau(run; horizon::Real = 24.0)
    k50 = Float64(run.p.rates.virus.K50_vrna_inhib_avp)
    i = state_index(run.p, "signaling.AVP")
    u, t = run.sol.u, run.sol.t
    supp = [1 - k50 / (k50 + u[j][i]) for j in 1:length(u)]
    idx_24 = [j for j in 1:length(t) if t[j] <= horizon]
    isempty(idx_24) && return NaN
    smax = maximum(supp[j] for j in idx_24)
    smax <= 1e-3 && return NaN
    thr = 0.9 * smax
    supp[1] >= thr && return t[1]
    for j in 2:length(t)
        if supp[j] >= thr
            w = (thr - supp[j - 1]) / (supp[j] - supp[j - 1])
            return t[j - 1] + w * (t[j] - t[j - 1])
        end
    end
    return Inf
end

function t_fall_after_peak(run, field, frac)
    i = state_index(run.p, field)
    u = run.sol.u
    ts = run.sol.t
    ipk = argmax([u[k][i] for k in 1:length(u)])
    thr = frac * u[ipk][i]
    for k in (ipk + 1):length(u)
        if u[k][i] <= thr
            y_prev = Float64(u[k - 1][i])
            y_cur  = Float64(u[k][i])
            w = (y_prev > y_cur) ? (y_prev - thr) / (y_prev - y_cur) : 0.0
            return Float64(ts[k - 1]) + clamp(w, 0.0, 1.0) * Float64(ts[k] - ts[k - 1])
        end
    end
    return Inf
end

"""High-resolution TNF dose scan (pM of trimers) for half-maximal IkB depletion via 61-point log grid + bisection."""
function compute_tnf_ec50_highres()
    run_sat = go(with_inputs(P0; TNF = 5.0); tmax = 2.5, saveat = SAVEAT_FAST)
    sat = ikb_depletion_from_rest(run_sat; tmax = 2.0)
    (isnan(sat) || sat <= 0.0) && return (ec50_pM = NaN,)

    eval_frac(dose_pM::Float64) = begin
        rn = go(with_inputs(P0; TNF = dose_pM * 1e-3); tmax = 2.5, saveat = SAVEAT_FAST)
        ikb_depletion_from_rest(rn; tmax = 2.0) / sat
    end

    grid_pM = [10.0^x for x in range(-3.0, 3.0, length = 61)]
    fr_prev = eval_frac(grid_pM[1])
    fr_prev >= 0.5 && return (ec50_pM = grid_pM[1],)

    lo_log = log(grid_pM[1])
    hi_log = NaN
    fr_lo = fr_prev
    fr_hi = NaN
    for k in 2:length(grid_pM)
        fk = eval_frac(grid_pM[k])
        if fk >= 0.5
            lo_log = log(grid_pM[k - 1])
            hi_log = log(grid_pM[k])
            fr_lo = fr_prev
            fr_hi = fk
            break
        end
        fr_prev = fk
    end
    isnan(hi_log) && return (ec50_pM = NaN,)

    for _ in 1:20
        mid_log = 0.5 * (lo_log + hi_log)
        fm = eval_frac(exp(mid_log))
        if fm >= 0.5
            hi_log = mid_log
            fr_hi = fm
        else
            lo_log = mid_log
            fr_lo = fm
        end
    end
    w = (fr_hi > fr_lo) ? clamp((0.5 - fr_lo) / (fr_hi - fr_lo), 0.0, 1.0) : 0.5
    return (ec50_pM = exp(lo_log + w * (hi_log - lo_log)),)
end

tnf_ec50_ikb(r) = haskey(r, :tnf_ec50_scan) ? r[:tnf_ec50_scan].ec50_pM : NaN

"""High-resolution extracellular cGAMP dose scan (nM) for half-maximal STING activation via 41-point log grid + bisection."""
function compute_cgamp_ec50_highres()
    run_sat = go(with_inputs(P0; cGAMP = 1.0e4); tmax = 12.0, saveat = SAVEAT_FAST)
    base = start(run_sat, "signaling.aSTING")
    sat = peak(run_sat, "signaling.aSTING") - base
    sat <= 0.0 && return (ec50_nM = NaN,)

    eval_frac(dose_nM::Float64) = begin
        rn = go(with_inputs(P0; cGAMP = dose_nM); tmax = 12.0, saveat = SAVEAT_FAST)
        (peak(rn, "signaling.aSTING") - start(rn, "signaling.aSTING")) / sat
    end

    grid_nM = [10.0^x for x in range(log10(0.2), log10(500.0), length = 41)]
    fr_prev = eval_frac(grid_nM[1])
    fr_prev >= 0.5 && return (ec50_nM = grid_nM[1],)

    lo_log = log(grid_nM[1])
    hi_log = NaN
    fr_lo = fr_prev
    fr_hi = NaN
    for k in 2:length(grid_nM)
        fk = eval_frac(grid_nM[k])
        if fk >= 0.5
            lo_log = log(grid_nM[k - 1])
            hi_log = log(grid_nM[k])
            fr_lo = fr_prev
            fr_hi = fk
            break
        end
        fr_prev = fk
    end
    isnan(hi_log) && return (ec50_nM = NaN,)

    for _ in 1:20
        mid_log = 0.5 * (lo_log + hi_log)
        fm = eval_frac(exp(mid_log))
        if fm >= 0.5
            hi_log = mid_log
            fr_hi = fm
        else
            lo_log = mid_log
            fr_lo = fm
        end
    end
    w = (fr_hi > fr_lo) ? clamp((0.5 - fr_lo) / (fr_hi - fr_lo), 0.0, 1.0) : 0.5
    return (ec50_nM = exp(lo_log + w * (hi_log - lo_log)),)
end

cgamp_half_response(r) = haskey(r, :cgamp_scan) ? r[:cgamp_scan].ec50_nM : NaN

"""Cumulative non-lytic virion release `integral(k_vir_exp * V_assembled dt)` up to death commitment."""
function virions_released(run)
    k = run.p.rates.virus.k_vir_exp
    t = run.sol.t
    v = series(run, "virus.V_assembled")
    t_end = death_time(run)
    isfinite(t_end) || (t_end = t[end])
    total = 0.0
    for i in 2:length(t)
        if t[i] >= t_end
            dt_part = t_end - t[i - 1]
            if dt_part > 0.0
                v_end = at(run, "virus.V_assembled", t_end)
                total += 0.5 * k * (v[i - 1] + v_end) * dt_part
            end
            break
        end
        total += 0.5 * k * (v[i - 1] + v[i]) * (t[i] - t[i - 1])
    end
    return total
end

"""Cellular CXCL10 secretion rate (nM/h in cell volume) at the end of `run` following `tissue/field_coupling.jl`."""
function cxcl10_rate_end(run)
    p = run.p
    qs = p.rates.epithelium
    u = run.sol.u[end]
    aISGF3 = u[state_index(p, "signaling.aISGF3")]
    IRF1   = u[state_index(p, "signaling.IRF1")]
    aMDA5  = u[state_index(p, "signaling.aMDA5")]
    aNFkB  = u[state_index(p, "tnf_nfkb.aNFkB")]
    isre = qs.k_cxcl10_epi_sec_isgf3 * aISGF3 +
           qs.k_cxcl10_epi_sec_irf1  * IRF1 +
           qs.k_cxcl10_epi_sec_amda5 * aMDA5
    return qs.k_cxcl10_epi_sec_nfkb * aNFkB + isre +
           qs.k_cxcl10_coop_nfkb * aNFkB * isre
end

"""Share of 16 h induced CXCL8 vesicular release exocytosed within the first 4 h under `run`."""
function cxcl8_released_share_4h(run)
    q = run.p.rates.epithelium
    kr = q.k_cxcl8_epi_rel
    ksec = q.k_cxcl8_epi_sec_nfkb
    b0 = start(run, "tnf_nfkb.aNFkB")
    dt = 0.001
    s_ind = 0.0
    rel4 = 0.0
    rel16 = 0.0
    n_steps = round(Int, 16.0 / dt)
    n_4h    = round(Int, 4.0 / dt)
    for step in 1:n_steps
        t_mid = (step - 0.5) * dt
        nf = at(run, "tnf_nfkb.aNFkB", t_mid)
        prod_ind = ksec * max(nf - b0, 0.0)
        s_new = (prod_ind / kr) + (s_ind - prod_ind / kr) * exp(-kr * dt)
        out_ind = prod_ind * dt - (s_new - s_ind)
        s_ind = s_new
        step <= n_4h && (rel4 += out_ind)
        rel16 += out_ind
    end
    return rel4 / max(rel16, 1e-30)
end

"""Lag (hours) from viral replication start until `aSTING + aMDA5` reaches 10% of its `horizon` gain."""
function ifn_onset_after_replication(run; horizon::Real = 24.0)
    i_s = state_index(run.p, "signaling.aSTING")
    i_m = state_index(run.p, "signaling.aMDA5")
    u, t = run.sol.u, run.sol.t
    drv = [uk[i_s] + uk[i_m] for uk in u]
    d0 = drv[1]
    d24 = at(run, "signaling.aSTING", horizon) + at(run, "signaling.aMDA5", horizon)
    thr = d0 + 0.1 * (d24 - d0)
    thr <= d0 && return NaN
    for k in 2:length(t)
        if drv[k] >= thr
            w = (thr - drv[k - 1]) / (drv[k] - drv[k - 1])
            return t[k - 1] + w * (t[k] - t[k - 1])
        end
    end
    return Inf
end

"""High-resolution sustained ROS scan (nM) via 61-point log grid + bisection (lethality) + golden-section search (aCASP3 peak)."""
function compute_ros_highres()
    grid = [10.0^x for x in range(log10(5.0), log10(2000.0), length = 61)]
    lethal_flags = Vector{Bool}(undef, length(grid))
    casp3_peaks  = Vector{Float64}(undef, length(grid))

    for (k, lvl) in enumerate(grid)
        rn = go_ros(lvl)
        lethal_flags[k] = isfinite(tcross(rn, "apoptosis.proteolysis", 1.0))
        casp3_peaks[k]  = peak(rn, "core.aCASP3")
    end

    lethal_thr = NaN
    idx_die = findfirst(identity, lethal_flags)
    if idx_die !== nothing
        if idx_die == 1
            lethal_thr = grid[1]
        else
            lo_log = log(grid[idx_die - 1])
            hi_log = log(grid[idx_die])
            for _ in 1:22
                mid_log = 0.5 * (lo_log + hi_log)
                rn_m = go_ros(exp(mid_log))
                if isfinite(tcross(rn_m, "apoptosis.proteolysis", 1.0))
                    hi_log = mid_log
                else
                    lo_log = mid_log
                end
            end
            lethal_thr = exp(0.5 * (lo_log + hi_log))
        end
    end

    k_max = argmax(casp3_peaks)
    a_log = log(grid[max(1, k_max - 1)])
    b_log = log(grid[min(length(grid), k_max + 1)])
    phi_inv = (sqrt(5.0) - 1.0) / 2.0
    c_log = b_log - phi_inv * (b_log - a_log)
    d_log = a_log + phi_inv * (b_log - a_log)
    fc = peak(go_ros(exp(c_log)), "core.aCASP3")
    fd = peak(go_ros(exp(d_log)), "core.aCASP3")
    for _ in 1:18
        if fc >= fd
            b_log = d_log
            d_log = c_log
            fd = fc
            c_log = b_log - phi_inv * (b_log - a_log)
            fc = peak(go_ros(exp(c_log)), "core.aCASP3")
        else
            a_log = c_log
            c_log = d_log
            fc = fd
            d_log = a_log + phi_inv * (b_log - a_log)
            fd = peak(go_ros(exp(d_log)), "core.aCASP3")
        end
    end
    peak_casp3_level = exp(0.5 * (a_log + b_log))

    return (lethal_thr = lethal_thr, peak_casp3_level = peak_casp3_level)
end

ros_lethal_threshold(r) = haskey(r, :ros_scan) ? r[:ros_scan].lethal_thr : NaN
ros_level_of_max_casp3(r) = haskey(r, :ros_scan) ? r[:ros_scan].peak_casp3_level : NaN

function peak_until(run, field, t_end)
    ts = run.sol.t
    n = findlast(t -> t <= t_end, ts)
    n === nothing && return NaN
    v = series(run, field)
    ys = @view v[1:n]
    k = argmax(ys)
    return _parabolic_extremum(@view(ts[1:n]), ys, k; is_max = true)[2]
end

function ciap_versus_xiap_loss(r)
    t_ciap = death_time(r[:tnf_ciap0])
    t_xiap = death_time(r[:tnf_xiap0])
    (isfinite(t_ciap) || isfinite(t_xiap)) || return NaN
    return t_xiap / t_ciap
end

"""First time `field` rises above fraction `frac` of total parent `pool` at `t = 0`."""
function t_detectable(run, field, pool, frac)
    thr = frac * sum_at(run, pool, 0.0)
    return tcross(run, field, thr)
end

"""First time the sum of `fields` reaches fraction `frac` of total parent `pool` at `t = 0`."""
function t_sum_detectable(run, fields, pool, frac)
    thr = frac * sum_at(run, pool, 0.0)
    ts = run.sol.t
    prev = sum(run.sol.u[1][state_index(run.p, f)] for f in fields)
    prev >= thr && return ts[1]
    for i in 2:length(ts)
        cur = sum(run.sol.u[i][state_index(run.p, f)] for f in fields)
        if cur >= thr
            w = (thr - prev) / (cur - prev)
            return ts[i - 1] + w * (ts[i] - ts[i - 1])
        end
        prev = cur
    end
    return Inf
end

frac_at(run, part, whole, t) = sum_at(run, part, t) / max(sum_at(run, whole, t), 1e-30)

# --- Cellular ODE protocol definitions ----------------------------------------

const INTRACELLULAR_PROTOCOLS = Dict{Symbol, Function}(
    :rest       => () -> go(P0; tmax = 96.0, saveat = SAVEAT_LONG),
    :tnf_min    => () -> go(with_inputs(P0; TNF = 5.0); tmax = 6.0, saveat = SAVEAT_FAST),
    :tnf_day    => () -> go(with_inputs(P0; TNF = 5.0); tmax = 24.0, saveat = SAVEAT_MED),
    :tsi        => () -> go(tsi_params(); tmax = 24.0, saveat = SAVEAT_MED,
                            u0_set = ("tnf_nfkb.cIAP" => 0.0,)),
    :tsi_nsa_5h => () -> begin
        p_on = tsi_params()
        u0 = copy(U_REST)
        u0[state_index(p_on, "tnf_nfkb.cIAP")] = 0.0
        s_on = solve_cell(cell_ode_problem(u0, (0.0, 5.0), p_on); saveat = SAVEAT_MED)
        u_mid = Array(s_on.u[end])
        p_off = with_inputs(bp(
            rates = (tnf_nfkb = (s_ciap_basal = 0.0, k_ciap_syn_nfkb = 0.0),
                     caspase_switch = (k_casp8_act = 0.0,
                                       k_ripk1_cleav_flipl = 0.0,
                                       k_ripk3_cleav_flipl = 0.0,
                                       k_ripk1_cleav_acasp8 = 0.0,
                                       k_ripk3_cleav_acasp8 = 0.0),
                     apoptosis = (k_bid_cleav_acasp8 = 0.0,
                                  k_bid_cleav_flipl = 0.0,
                                  k_casp3_act_acasp9 = 0.0,
                                  k_casp3_cleav_acasp8 = 0.0,
                                  k_casp3_cleav_flipl = 0.0),
                     necroptosis = (k_pmlkl_ins = 0.0,))); TNF = 1.0)
        s_off = solve_cell(cell_ode_problem(u_mid, (5.0, 24.0), p_off); saveat = SAVEAT_MED)
        (sol = s_off, p = p_off)
    end,
    :ciap_recov => () -> go(with_inputs(P0; TNF = 5.0); tmax = 6.0, saveat = SAVEAT_FAST,
                            u0_set = ("tnf_nfkb.cIAP" => 0.0,)),
    :tnf_ec50_scan => () -> compute_tnf_ec50_highres(),
    :cgamp_scan    => () -> compute_cgamp_ec50_highres(),
    :ros_scan      => () -> compute_ros_highres(),
    :tnf_pulse  => () -> go_pulse(dose = 0.392, pulse_h = 0.5 / 60, tmax = 6.0),
    :tnf_cont   => () -> go(with_inputs(P0; TNF = 0.392); tmax = 6.0, saveat = SAVEAT_FAST),
    :ifng       => () -> go(with_inputs(P0; IFN_II = 1.18); tmax = 24.0, saveat = SAVEAT_MED),
    :tnf_48h    => () -> go(with_inputs(P0; TNF = 0.196); tmax = 48.0, saveat = SAVEAT_LONG),
    :ifng_min   => () -> go(with_inputs(P0; IFN_II = 0.29); tmax = 12.0, saveat = SAVEAT_FAST),
    :ifng_nodephos => () -> go(with_inputs(
        bp(rates = (signaling = (k_pstat1_deact = 0.0,),)); IFN_II = 10.0);
        tmax = 12.0, saveat = SAVEAT_FAST),
    :ifn1       => () -> go(with_inputs(P0; IFN_I = 1.25); tmax = 24.0, saveat = SAVEAT_MED),
    :ifn1_72h   => () -> go(with_inputs(P0; IFN_I = 1.25); tmax = 72.0, saveat = SAVEAT_LONG),
    :ifn1_min   => () -> go(with_inputs(P0; IFN_I = 1.25); tmax = 12.0, saveat = SAVEAT_FAST),
    :ifn1_long  => () -> go(with_inputs(P0; IFN_I = 1.25); tmax = 120.0, saveat = SAVEAT_LONG),
    :virus      => () -> go(with_inputs(P0; V = 0.05); tmax = 96.0, saveat = SAVEAT_LONG, V0 = 5.0),
    :virus_ifn  => () -> go(with_inputs(P0; V = 0.05, IFN_I = 1.25);
                            tmax = 48.0, saveat = SAVEAT_LONG, V0 = 5.0),
    :virus_ifn_noadar => () -> go(with_inputs(bp(
                                rates = (necroptosis = (k_zna_edit_adar1 = 0.0,),));
                              V = 0.05, IFN_I = 1.25); tmax = 48.0, saveat = SAVEAT_LONG, V0 = 5.0),
    :virus_necro => () -> go(with_inputs(P0; V = 0.05, IFN_I = 1.25);
                             tmax = 96.0, saveat = SAVEAT_LONG, V0 = 5.0),
    :virus_necro_mlkl0 => () -> go(with_inputs(bp(
                                rates = (necroptosis = (k_pmlkl_ins = 0.0,),));
                              V = 0.05, IFN_II = 10.0); tmax = 120.0, saveat = SAVEAT_LONG, V0 = 5.0),
    :tnf_lo     => () -> go(with_inputs(bp(rates = chx_rates()); TNF = 0.0005); tmax = 24.0, saveat = SAVEAT_MED),
    :tnf_hi     => () -> go(with_inputs(bp(rates = chx_rates()); TNF = 0.25);   tmax = 24.0, saveat = SAVEAT_MED),
    :tnf_chx    => () -> go(with_inputs(bp(rates = chx_rates());
                             TNF = 5.0); tmax = 24.0, saveat = SAVEAT_MED),
    :tnf_bypass => () -> go(with_inputs(bp(rates = chx_rates(
                                extra_apop = (k_baxbak_act_tbid = 0.0,
                                    s_xiap_basal = 0.1 * bp().rates.apoptosis.s_xiap_basal)));
                             TNF = 5.0); tmax = 24.0, saveat = SAVEAT_MED),
    :tnf_xiap   => () -> go(with_inputs(bp(rates = chx_rates(
                                extra_apop = (s_xiap_basal =
                                    5.0 * bp().rates.apoptosis.s_xiap_basal,)));
                             TNF = 5.0); tmax = 24.0, saveat = SAVEAT_MED,
                            u0_set = ("apoptosis.XIAP" => 5.0 * U_REST[state_index(P0, "apoptosis.XIAP")],)),
    :tnf_ciap0  => () -> go(with_inputs(bp(
                                rates = (tnf_nfkb = (s_ciap_basal = 0.0,
                                                     k_ciap_syn_nfkb = 0.0),));
                             TNF = 5.0); tmax = 24.0, saveat = SAVEAT_MED,
                            u0_set = ("tnf_nfkb.cIAP" => 0.0,)),
    :tnf_xiap0  => () -> go(with_inputs(bp(
                                rates = (apoptosis = (s_xiap_basal = 0.0,),));
                             TNF = 5.0); tmax = 24.0, saveat = SAVEAT_MED,
                            u0_set = ("apoptosis.XIAP" => 0.0,)),
    :gzmb       => () -> go(P0; tmax = 24.0, saveat = SAVEAT_FAST, gzmb = 20.0),
    :tnf_fine   => () -> go(with_inputs(P0; TNF = 5.0); tmax = 24.0, saveat = SAVEAT_MED),
    :cgamp_24h  => () -> go(with_inputs(P0; cGAMP = 148.3);  tmax = 24.0, saveat = SAVEAT_MED),
    :ros_10     => () -> go_ros(10.0),
    :ros_20     => () -> go_ros(20.0),
    :ros_35     => () -> go_ros(35.0),
    :ros_60     => () -> go_ros(60.0),
    :ros_120    => () -> go_ros(120.0),
    :ros_300    => () -> go_ros(300.0),
    :ros_6670   => () -> go_ros(6670.0; tmax = 1.0, saveat = SAVEAT_FAST),
    :damp_40    => () -> go(with_inputs(P0; DAMP = 40.2);    tmax = 24.0, saveat = SAVEAT_MED),
    :cxcl10_virus        => () -> go(with_inputs(P0; IFN_I = 0.0819, IFN_III = 1.0815);
                                     tmax = 24.0, saveat = SAVEAT_MED, V0 = 1.0),
    :cxcl10_ifng         => () -> go(with_inputs(P0; IFN_II = 2.94);
                                     tmax = 24.0, saveat = SAVEAT_MED),
    :cxcl10_virus_ifng   => () -> go(with_inputs(P0; IFN_I = 0.0819, IFN_III = 1.0815, IFN_II = 2.94);
                                     tmax = 24.0, saveat = SAVEAT_MED, V0 = 1.0),
    :cxcl10_virus_ifnar0 => () -> go(with_inputs(bp(rates = (signaling = (k_ifnar_on = 0.0,),));
                                                 IFN_I = 0.0819, IFN_III = 1.0815);
                                     tmax = 24.0, saveat = SAVEAT_MED, V0 = 1.0),
    :cxcl10_virus_stat10 => () -> go(with_inputs(bp(rates = (epithelium = (k_cxcl10_epi_sec_isgf3 = 0.0,
                                                                           k_cxcl10_epi_sec_irf1 = 0.0),));
                                                 IFN_I = 0.0819, IFN_III = 1.0815);
                                     tmax = 24.0, saveat = SAVEAT_MED, V0 = 1.0),
    :ifnl_25ng    => () -> go(with_inputs(P0; IFN_III = 1.25); tmax = 24.0, saveat = SAVEAT_MED),
    :tnf_ifn1_72h => () -> go(with_inputs(P0; TNF = 0.392, IFN_I = 1.0); tmax = 72.0, saveat = SAVEAT_LONG),
    :tnf_ciap_mono => () -> go(with_inputs(bp(
                                rates = (tnf_nfkb = (
                                    s_ciap_basal    = 0.1055 * P0.rates.tnf_nfkb.s_ciap_basal,
                                    k_ciap_syn_nfkb = 0.1055 * P0.rates.tnf_nfkb.k_ciap_syn_nfkb),));
                                TNF = 0.392); tmax = 1.0, saveat = SAVEAT_FAST,
                               u0_set = ("tnf_nfkb.cIAP" => 0.1055 * U_REST[state_index(P0, "tnf_nfkb.cIAP")],)),
)

merge!(PROTOCOLS, INTRACELLULAR_PROTOCOLS)
