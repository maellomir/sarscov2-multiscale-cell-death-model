# Section 2.3 & Supplementary S4.2: Calibration loss engine J(theta) across all 75
# quantitative calibration benchmarks and sensitivity Jacobian / dependency builder.

if !isdefined(@__MODULE__, :RELEASE_SRC_DIR)
    include(joinpath(@__DIR__, "..", "common", "AnalysisCommon.jl"))
end

module _CalibSuite
    include(joinpath(@__DIR__, "..", "..", "calibration", "calibration_benchmarks.jl"))
end

const SEC23_MANIFESTS_DIR = joinpath(@__DIR__, "manifests")

# --- Stage 1 & Stage 2 calibrated parameter axis specification (87 axes) ------

"""
    CalibAxis

Metadata and search/prior bounds for one of the 87 calibrated parameters constrained
by leukocyte-free cellular and spatial transport benchmarks (83 Stage 1 intracellular
constants plus `k_cgamp_gj`, `k_cxcl10_coop_nfkb`, `C_hs_ecm`, and `D_cxcl10`).
"""
struct CalibAxis
    axis_id::Int
    manifest_idx::Int
    mod::Symbol
    param::Symbol
    status_code::String
    v0::Float64
    box_lo::Float64
    box_hi::Float64
    eff_lo::Float64
    eff_hi::Float64
    opt_lo::Float64
    opt_hi::Float64
    u_floor::Float64
end

"""
    load_stage12_axes(manifest_path) -> Vector{CalibAxis}

Load all 87 Stage 1/2 calibrated parameter axes from `identifiability_99params_manifest.csv`,
anchoring `v0` to exact double-precision values from `ModelParameters.default_rates()`.
"""
function load_stage12_axes(
    manifest_path::AbstractString = joinpath(SEC23_MANIFESTS_DIR, "identifiability_99params_manifest.csv")
)
    parsed = parse_csv_simple(manifest_path)
    dr = default_rates()
    axes = CalibAxis[]
    aid = 0
    for r in parsed.rows
        midx = parse(Int, r["param_idx"])
        (midx <= 85 || midx == 95 || midx == 96) || continue
        aid += 1
        mod = Symbol(r["module"])
        par = Symbol(r["param"])
        stc = r["status_code"]
        v0  = Float64(getfield(getfield(dr, mod), par))
        blo = min(parse(Float64, r["box_lo"]), v0)
        bhi = max(parse(Float64, r["box_hi"]), v0)
        elo = min(parse(Float64, r["eff_lo"]), v0)
        ehi = max(parse(Float64, r["eff_hi"]), v0)
        # Parameter #10 (k_stat1_act_ifnlr) is constrained via its ratio to k_stat1_act_ifnar (EV109)
        olo = (midx == 10) ? blo : elo
        ohi = (midx == 10) ? bhi : ehi
        u_fl = olo > 0.0 ? olo : (v0 > 0.0 ? min(v0 * 1.0e-3, ohi * 1.0e-6) : 1.0e-12)
        push!(axes, CalibAxis(aid, midx, mod, par, stc, v0, blo, bhi, elo, ehi, olo, ohi, u_fl))
    end
    length(axes) == 87 || error("Expected 87 Stage 1/2 calibrated axes, found $(length(axes))")
    return axes
end

@inline function val_to_u(ax::CalibAxis, val::Float64; use_box::Bool = false)
    lo = use_box ? ax.box_lo : ax.opt_lo
    fl = lo > 0.0 ? lo : ax.u_floor
    return log(max(val, fl))
end

@inline function u_to_val(ax::CalibAxis, u::Float64; use_box::Bool = false)
    lo = use_box ? ax.box_lo : ax.opt_lo
    hi = use_box ? ax.box_hi : ax.opt_hi
    if lo == 0.0 && u <= log(ax.u_floor) + 1.0e-11
        return 0.0
    end
    return clamp(exp(u), lo, hi)
end

@inline function axis_u_bounds(ax::CalibAxis; use_box::Bool = false)
    lo = use_box ? ax.box_lo : ax.opt_lo
    hi = use_box ? ax.box_hi : ax.opt_hi
    fl = lo > 0.0 ? lo : ax.u_floor
    return (log(fl), log(hi))
end

"""
    build_stage12_rates_patch(axes, vals) -> NamedTuple

Assemble nested `rates` overrides for `vals` across all 87 Stage 1/2 axes,
preserving the derived EV109 STAT2 activation stoichiometry (`k_stat2_act_ifnlr = k_stat2_act_ifnar / 3`).
"""
function build_stage12_rates_patch(axes::Vector{CalibAxis}, vals::Vector{Float64})
    pairs = Tuple{Symbol, Symbol, Float64}[]
    stat2_ifnar_val = nothing
    for k in eachindex(axes)
        ax = axes[k]
        v  = vals[k]
        v == ax.v0 && continue
        push!(pairs, (ax.mod, ax.param, v))
        if ax.mod === :signaling && ax.param === :k_stat2_act_ifnar
            stat2_ifnar_val = v
        end
    end
    if stat2_ifnar_val !== nothing
        push!(pairs, (:signaling, :k_stat2_act_ifnlr, stat2_ifnar_val / 3.0))
    end
    return build_rates_patch(pairs)
end

# --- Full 75-benchmark calibration suite (69 cellular ODE + 6 spatial) --------

const INTRA_CALIB_ENTRIES   = _CalibSuite.STAGE1_CELLULAR_BENCHMARKS
const SPATIAL_CALIB_ENTRIES = vcat(_CalibSuite.STAGE2_TRANSPORT_BENCHMARKS, _CalibSuite.STAGE1_MONOCULTURE_BENCHMARKS)
const ALL_CALIB_ENTRIES     = _CalibSuite.CALIBRATION_QUANTITATIVE_BENCHMARKS

const INTRA_CALIB_PROTS   = sort(unique(vcat((e.protocols for e in INTRA_CALIB_ENTRIES)...)))
const SPATIAL_CALIB_PROTS = Symbol[:sp_sting_wave, :sp_chemokine_decay, :sp_viral_patch]
const ALL_CALIB_PROTS     = vcat(INTRA_CALIB_PROTS, SPATIAL_CALIB_PROTS)
const ALL_CALIB_IDS       = String[e.id for e in ALL_CALIB_ENTRIES]

length(ALL_CALIB_IDS) == 75 || error("Expected 75 quantitative calibration benchmarks, found $(length(ALL_CALIB_IDS))")

# --- Logarithmic interval loss J(theta), EV109 ratio, and normalized z_m ------

@inline function calib_miss(val::Float64, lo::Float64, hi::Float64; penalty::Float64 = 10.0)
    isnan(val) && return penalty
    (lo <= val && val <= hi) && return 0.0
    isfinite(val) || return penalty
    val < lo && return log(lo / max(val, 1.0e-12))
    val > hi && return log(val / max(hi, 1.0e-12))
    return 0.0
end

@inline function calib_norm_coord(val::Float64, lo::Float64, hi::Float64)
    isnan(val) && return 10.0
    (val == Inf && hi == Inf) && return 0.0
    isfinite(val) || return 10.0
    if lo > 0.0 && isfinite(hi) && hi > lo
        if hi / lo >= 2.0
            c = 0.5 * (log(lo) + log(hi))
            w = max(0.5 * (log(hi) - log(lo)), 1.0e-12)
            return (log(max(val, 1.0e-30)) - c) / w
        else
            c = 0.5 * (lo + hi)
            w = max(0.5 * (hi - lo), 1.0e-12)
            return (val - c) / w
        end
    elseif lo == 0.0 && isfinite(hi) && hi > 0.0
        return val / hi
    elseif lo > 0.0 && !isfinite(hi)
        return lo / max(val, 1.0e-12)
    end
    return 0.0
end

const _BASE_UREST_REF      = Ref{Vector{Float64}}(Float64[])
const _BASE_CHEM_DECAY_REF = Ref{Any}(nothing)

@inline function score_ifnlr_ratio_limit(p_use)
    num = Float64(p_use.rates.signaling.k_stat1_act_ifnlr)
    den = Float64(p_use.rates.signaling.k_stat1_act_ifnar)
    den > 0.0 || return (fail = 1, miss = 10.0, ratio = NaN)
    r = num / den
    lo = 0.3333 / 1.1
    hi = 0.3333 * 1.1
    m = calib_miss(r, lo, hi)
    return (fail = m > 0.0 ? 1 : 0, miss = m, ratio = r)
end

struct FullCalibEval
    viable::Bool
    n_fail::Int
    sum_miss::Float64
    max_miss::Float64
    worst_id::String
    values::Vector{Float64}
    misses::Vector{Float64}
    zcoords::Vector{Float64}
    u_rest::Vector{Float64}
    runs::Dict{Symbol, Any}
end

function run_single_calib_protocol(prot::Symbol, p_use, u_rest::Vector{Float64})
    if prot === :sp_sting_wave
        return _CalibSuite.run_sp_sting_wave(p_use, u_rest)
    elseif prot === :sp_chemokine_decay
        return _CalibSuite.run_sp_chemokine_decay(p_use, u_rest)
    elseif prot === :sp_viral_patch
        return _CalibSuite.run_sp_viral_patch(p_use, u_rest)
    else
        return _CalibSuite.PROTOCOLS[prot]()
    end
end

function score_from_runs(p_use, u_rest::Vector{Float64}, runs::Dict{Symbol, Any})
    vals   = Vector{Float64}(undef, 75)
    misses = Vector{Float64}(undef, 75)
    zcs    = Vector{Float64}(undef, 75)

    n_fail = 0
    sum_m  = 0.0
    max_m  = 0.0
    worst  = "NONE"

    for k in 1:75
        e = ALL_CALIB_ENTRIES[k]
        v = NaN
        if all(haskey(runs, pr) for pr in e.protocols)
            try
                v = Float64(e.compute(runs))
            catch
                v = NaN
            end
        end
        m = calib_miss(v, e.expected.lo, e.expected.hi)
        vals[k]   = v
        misses[k] = m
        zcs[k]    = calib_norm_coord(v, e.expected.lo, e.expected.hi)
        if m > 0.0
            n_fail += 1
            sum_m  += m
            if m > max_m
                max_m = m
                worst = e.id
            end
        end
    end

    rl = score_ifnlr_ratio_limit(p_use)
    if rl.fail > 0
        n_fail += 1
        sum_m  += rl.miss
        if rl.miss > max_m
            max_m = rl.miss
            worst = "EV109_ifnlr_over_ifnar"
        end
    end

    return FullCalibEval(true, n_fail, sum_m, max_m, worst, vals, misses, zcs, u_rest, runs)
end

function make_infeasible_eval(pen::Float64, reason::String)
    return FullCalibEval(
        false, 76, pen, pen, reason,
        fill(NaN, 75), fill(10.0, 75), fill(10.0, 75),
        Float64[], Dict{Symbol, Any}()
    )
end

"""
    eval_calib_75(axes, vals; prev_eval=nothing, changed_axes=nothing, axis_prots=nothing, fast_inner=false)

Evaluate uninfected resting homeostasis (`r_apop < 0.05`, `r_lytic < 0.05`), all 75 quantitative
calibration benchmarks, and the EV109 `IFNLR/IFNAR` STAT1 activation ratio constraint.
When `prev_eval` and `changed_axes` are provided and `u_rest` is unchanged (`<= 1e-13`),
unaffected deterministic protocol trajectories are reused without loss of accuracy.
"""
function eval_calib_75(axes::Vector{CalibAxis}, vals::Vector{Float64};
                       prev_eval::Union{Nothing, FullCalibEval} = nothing,
                       changed_axes::Union{Nothing, Vector{Int}} = nothing,
                       axis_prots::Union{Nothing, Vector{Vector{Symbol}}} = nothing,
                       fast_inner::Bool = false)
    patch = build_stage12_rates_patch(axes, vals)
    p_use = try
        make_params(rates = patch; validate = false)
    catch
        return make_infeasible_eval(800.0, "PARAM_ERR")
    end

    u_rest = Float64[]
    try
        u_rest = Vector{Float64}(resting_state(p_use))
    catch
        return make_infeasible_eval(780.0, "NO_RESTING_SS")
    end

    thr = commitment_thresholds(u_rest, p_use)
    i_prot = state_index(p_use, "apoptosis.proteolysis")
    i_dmg  = state_index(p_use, "stress.membrane_damage")
    r_apop  = u_rest[i_prot] / max(thr.apoptotic, 1.0e-12)
    r_lytic = u_rest[i_dmg]  / max(thr.lytic,     1.0e-12)
    if !(isfinite(r_apop) && isfinite(r_lytic) && r_apop < 0.05 && r_lytic < 0.05)
        pen = 760.0 + 100.0 * max(0.0, isfinite(r_apop) ? r_apop - 0.05 : 1.0) +
                      100.0 * max(0.0, isfinite(r_lytic) ? r_lytic - 0.05 : 1.0)
        return make_infeasible_eval(pen, "SPONTANEOUS_DEATH")
    end

    prots_to_run = ALL_CALIB_PROTS
    runs = Dict{Symbol, Any}()
    if prev_eval !== nothing && prev_eval.viable && changed_axes !== nothing && axis_prots !== nothing
        urest_diff = maximum(abs.(u_rest .- prev_eval.u_rest))
        if urest_diff <= 1.0e-13
            dirty = Set{Symbol}()
            for k in changed_axes
                for pr in axis_prots[k]
                    push!(dirty, pr)
                end
            end
            for (pr, sol_obj) in prev_eval.runs
                (pr in dirty) || (runs[pr] = sol_obj)
            end
            prots_to_run = Symbol[pr for pr in ALL_CALIB_PROTS if pr in dirty]
        end
    end

    is_exact_baseline = isempty(patch)
    chem_unchanged = _BASE_CHEM_DECAY_REF[] !== nothing && vals[86] == axes[86].v0 && vals[87] == axes[87].v0 &&
                     (fast_inner || (!isempty(_BASE_UREST_REF[]) &&
                                     maximum(abs.(u_rest .- _BASE_UREST_REF[])) <= 1.0e-13 &&
                                     vals[85] == axes[85].v0))

    _CalibSuite.set_overrides!(patch)

    for pr in prots_to_run
        if pr === :sp_chemokine_decay && chem_unchanged
            runs[pr] = _BASE_CHEM_DECAY_REF[]
            continue
        end
        try
            res_pr = run_single_calib_protocol(pr, p_use, u_rest)
            runs[pr] = res_pr
            if pr === :sp_chemokine_decay && is_exact_baseline
                _BASE_UREST_REF[]      = copy(u_rest)
                _BASE_CHEM_DECAY_REF[] = res_pr
            end
        catch
        end
    end

    _CalibSuite.set_overrides!(NamedTuple())
    return score_from_runs(p_use, u_rest, runs)
end

@inline function is_better_eval(cand::FullCalibEval, best::FullCalibEval)
    cand.viable && !best.viable && return true
    !cand.viable && best.viable && return false
    if cand.n_fail == 0 && best.n_fail > 0
        return true
    elseif cand.n_fail > 0 && best.n_fail == 0
        return false
    end
    if abs(cand.sum_miss - best.sum_miss) > 1.0e-9
        return cand.sum_miss < best.sum_miss
    end
    return cand.n_fail < best.n_fail
end

# --- Sensitivity Jacobian (87 x 75) & protocol dependency graph ---------------

"""
    load_deps_and_jacobian(csv_path) -> NamedTuple{(:changes_urest, :axis_prots, :S_jac)}

Load the precomputed 75 x 87 normalized sensitivity Jacobian `S_{mk} = d(z_m)/d(ln theta_k)`
and per-axis protocol dependency graph from `identifiability_jacobian_87x75.csv`.
"""
function load_deps_and_jacobian(
    csv_path::AbstractString = joinpath(SEC23_MANIFESTS_DIR, "identifiability_jacobian_87x75.csv")
)
    isfile(csv_path) || error("Sensitivity Jacobian manifest not found: $(csv_path)")
    parsed = parse_csv_simple(csv_path)
    length(parsed.rows) >= 87 || error("Incomplete Jacobian CSV ($(length(parsed.rows)) rows): $(csv_path)")

    changes_urest = falses(87)
    axis_prots    = Vector{Vector{Symbol}}(undef, 87)
    S_jac         = zeros(Float64, 75, 87)

    for r in parsed.rows
        aid = parse(Int, r["axis_id"])
        changes_urest[aid] = (r["changes_urest"] == "1")
        p_str = replace(r["prots"], "\"" => "")
        axis_prots[aid] = isempty(p_str) ? Symbol[] : Symbol.(split(p_str, ';'))
        for m in 1:75
            col_lc = "j_$(m)"
            col_uc = "J_$(m)"
            raw_v = haskey(r, col_lc) ? r[col_lc] : r[col_uc]
            v = parse(Float64, raw_v)
            S_jac[m, aid] = isfinite(v) ? v : 0.0
        end
    end
    return (changes_urest = changes_urest, axis_prots = axis_prots, S_jac = S_jac)
end

"""
    probe_single_axis(ax, axes, v0_vec, base_ev) -> NamedTuple{(:changes_urest, :prots, :jac)}

Compute the 75-element normalized sensitivity column `d(z_m)/d(ln theta_k)` around `v0`
(`du = +-0.20` log-units) and determine the complete subset of cellular and spatial protocols
sensitive to `ax` across both local and mid-wing perturbations.
"""
function probe_single_axis(ax::CalibAxis, axes::Vector{CalibAxis}, v0_vec::Vector{Float64},
                           base_ev::FullCalibEval)
    k = ax.axis_id
    u_lo, u_hi = axis_u_bounds(ax; use_box = true)
    u0 = val_to_u(ax, ax.v0; use_box = true)

    du = 0.20
    u_plus  = min(u_hi, u0 + du)
    u_minus = max(u_lo, u0 - du)

    v_plus  = copy(v0_vec); v_plus[k]  = u_to_val(ax, u_plus;  use_box = true)
    v_minus = copy(v0_vec); v_minus[k] = u_to_val(ax, u_minus; use_box = true)

    ev_plus  = (v_plus[k]  != ax.v0) ? eval_calib_75(axes, v_plus)  : base_ev
    ev_minus = (v_minus[k] != ax.v0) ? eval_calib_75(axes, v_minus) : base_ev

    jac_col = zeros(Float64, 75)
    if ev_plus.viable && ev_minus.viable && (u_plus - u_minus) > 1.0e-6
        denom = u_plus - u_minus
        for m in 1:75
            if isfinite(ev_plus.zcoords[m]) && isfinite(ev_minus.zcoords[m])
                jac_col[m] = (ev_plus.zcoords[m] - ev_minus.zcoords[m]) / denom
            end
        end
    elseif ev_plus.viable && (u_plus - u0) > 1.0e-6
        denom = u_plus - u0
        for m in 1:75
            if isfinite(ev_plus.zcoords[m]) && isfinite(base_ev.zcoords[m])
                jac_col[m] = (ev_plus.zcoords[m] - base_ev.zcoords[m]) / denom
            end
        end
    elseif ev_minus.viable && (u0 - u_minus) > 1.0e-6
        denom = u0 - u_minus
        for m in 1:75
            if isfinite(base_ev.zcoords[m]) && isfinite(ev_minus.zcoords[m])
                jac_col[m] = (base_ev.zcoords[m] - ev_minus.zcoords[m]) / denom
            end
        end
    end

    u_far_lo = 0.5 * (u0 + u_lo)
    u_far_hi = 0.5 * (u0 + u_hi)
    v_far1 = copy(v0_vec); v_far1[k] = u_to_val(ax, u_far_lo; use_box = true)
    v_far2 = copy(v0_vec); v_far2[k] = u_to_val(ax, u_far_hi; use_box = true)
    ev_far1 = (v_far1[k] != ax.v0) ? eval_calib_75(axes, v_far1) : base_ev
    ev_far2 = (v_far2[k] != ax.v0) ? eval_calib_75(axes, v_far2) : base_ev

    probes = FullCalibEval[ev_plus, ev_minus, ev_far1, ev_far2]
    changes_urest = false
    for ev in probes
        if !ev.viable || maximum(abs.(ev.u_rest .- base_ev.u_rest)) > 1.0e-13
            changes_urest = true
            break
        end
    end

    dirty_prots = Set{Symbol}()
    if changes_urest
        for pr in ALL_CALIB_PROTS
            push!(dirty_prots, pr)
        end
    else
        for ev in probes
            ev.viable || continue
            for m in 1:75
                v_new = ev.values[m]
                v_ref = base_ev.values[m]
                changed = (isnan(v_new) != isnan(v_ref)) ||
                          (!isnan(v_new) && abs(v_new - v_ref) > 1.0e-12 * max(1.0, abs(v_ref)))
                if changed
                    for pr in ALL_CALIB_ENTRIES[m].protocols
                        push!(dirty_prots, pr)
                    end
                end
            end
        end
        # Include module-associated protocols for branches quiescent at baseline
        if ax.mod === :pyroptosis
            for pr in (:gzmb, :virus, :virus_necro, :tnf_chx)
                push!(dirty_prots, pr)
            end
        elseif ax.mod === :stress
            for pr in (:gzmb, :ros_6670, :damp_40, :tnf_min, :tnf_cont, :virus,
                       :ros_10, :ros_20, :ros_35, :ros_60, :ros_120, :ros_300)
                haskey(_CalibSuite.PROTOCOLS, pr) && push!(dirty_prots, pr)
            end
        elseif ax.mod === :caspase_switch || ax.mod === :necroptosis || ax.mod === :apoptosis
            for pr in (:tsi, :tsi_nsa_5h, :virus, :virus_necro, :virus_ifn, :virus_ifn_noadar,
                       :tnf_chx, :tnf_lo, :tnf_hi, :tnf_bypass, :tnf_xiap, :tnf_ciap0, :tnf_xiap0,
                       :tnf_48h, :tnf_fine, :gzmb)
                haskey(_CalibSuite.PROTOCOLS, pr) && push!(dirty_prots, pr)
            end
        elseif ax.mod === :virus
            for pr in (:virus, :virus_ifn, :virus_ifn_noadar, :virus_necro,
                       :cxcl10_virus, :cxcl10_virus_ifnar0, :cxcl10_virus_stat10, :sp_viral_patch)
                push!(dirty_prots, pr)
            end
        elseif ax.mod === :epithelium
            if ax.param === :k_cgamp_gj
                push!(dirty_prots, :sp_sting_wave)
                push!(dirty_prots, :sp_viral_patch)
            else
                for pr in (:cxcl10_ifng, :cxcl10_virus, :cxcl10_virus_ifnar0, :cxcl10_virus_stat10)
                    push!(dirty_prots, pr)
                end
            end
        elseif ax.mod === :extracellular
            push!(dirty_prots, :sp_chemokine_decay)
        end
    end

    return (changes_urest = changes_urest, prots = sort(collect(dirty_prots)), jac = jac_col)
end

function run_jacobian_worker!(wrk_id::Int, n_wrk::Int, out_dir::AbstractString)
    axes = load_stage12_axes()
    v0_vec = Float64[ax.v0 for ax in axes]
    t0 = time()
    base_ev = eval_calib_75(axes, v0_vec)
    if wrk_id == 1
        (base_ev.viable && base_ev.n_fail == 0 && base_ev.sum_miss == 0.0) ||
            error("Baseline theta_0 failed 75-benchmark verification: n_fail=$(base_ev.n_fail), worst=$(base_ev.worst_id)")
        open(joinpath(out_dir, "baseline_75_verified.txt"), "w") do io
            @printf(io, "viable=%s n_fail=%d sum_miss=%.10f max_miss=%.10f worst=%s wall_s=%.2f\n",
                    string(base_ev.viable), base_ev.n_fail, base_ev.sum_miss, base_ev.max_miss,
                    base_ev.worst_id, time() - t0)
            for m in 1:75
                @printf(io, "%02d %-40s val=%.6g z=%.4f miss=%.6g\n",
                        m, ALL_CALIB_IDS[m], base_ev.values[m], base_ev.zcoords[m], base_ev.misses[m])
            end
        end
    end

    out_path = joinpath(out_dir, "wrk_$(wrk_id)_jac.csv")
    open(out_path, "w") do io
        hdr = vcat(["axis_id", "manifest_idx", "module", "param", "changes_urest", "prots"],
                   ["j_$(m)" for m in 1:75])
        println(io, join(hdr, ','))
        for k in wrk_id:n_wrk:length(axes)
            res = probe_single_axis(axes[k], axes, v0_vec, base_ev)
            prots_str = join(String.(res.prots), ';')
            row_s = vcat(
                [string(axes[k].axis_id), string(axes[k].manifest_idx),
                 String(axes[k].mod), String(axes[k].param),
                 res.changes_urest ? "1" : "0", fmt_csv_val(prots_str)],
                [fmt_csv_val(res.jac[m]) for m in 1:75]
            )
            println(io, join(row_s, ','))
            flush(io)
        end
    end
    return nothing
end

function build_sensitivity_jacobian!(out_dir::AbstractString, script_file::AbstractString;
                                     n_wrk::Int = 16, thr_per_wrk::Int = 2)
    mkpath(out_dir)
    julia_bin = joinpath(Sys.BINDIR, Base.julia_exename())
    proj_dir  = normpath(joinpath(@__DIR__, "..", ".."))

    procs = Base.Process[]
    for w in 1:n_wrk
        cmd_raw = Cmd([
            julia_bin, "--startup-file=no", "--project=$(proj_dir)",
            "--threads=$(thr_per_wrk)", script_file, "--jac-worker", string(w), string(n_wrk), out_dir
        ])
        cmd_env = addenv(cmd_raw, "JULIA_NUM_THREADS" => string(thr_per_wrk), "OPENBLAS_NUM_THREADS" => "1")
        push!(procs, run(pipeline(cmd_env, stdout = stdout, stderr = stderr); wait = false))
        sleep(0.2)
    end
    for p in procs
        wait(p)
    end

    header_line = ""
    by_id = Dict{Int, String}()
    for w in 1:n_wrk
        f = joinpath(out_dir, "wrk_$(w)_jac.csv")
        isfile(f) || continue
        lns = readlines(f)
        isempty(lns) && continue
        isempty(header_line) && (header_line = lns[1])
        for i in 2:length(lns)
            isempty(lns[i]) && continue
            aid = parse(Int, first(split(lns[i], ',')))
            by_id[aid] = lns[i]
        end
        rm(f; force = true)
    end

    final_csv = joinpath(out_dir, "identifiability_jacobian_87x75.csv")
    open(final_csv, "w") do io
        println(io, header_line)
        for aid in 1:87
            haskey(by_id, aid) || error("Missing Jacobian row for axis_id=$(aid)")
            println(io, by_id[aid])
        end
    end
    return final_csv
end
