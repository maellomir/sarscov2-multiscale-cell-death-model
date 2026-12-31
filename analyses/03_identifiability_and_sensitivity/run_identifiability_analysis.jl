# Section 2.3 & Supplementary S4.2: Unified practical and predictive parameter
# identifiability analysis runner.
#
# Execution modes (`--mode=<mode>` or `ANALYSIS_MODE=<mode>`):
#   - `reopt_profiles`      : Optimization-based profile feasibility bounds across all
#                             87 Stage 1/2 calibrated constants against all 75 quantitative
#                             calibration benchmarks (`J_prof(theta_j)`).
#   - `halton_audit`        : 450-vector joint 87D Halton perturbation audit across the
#                             75 calibration benchmarks (`150` each at `+-10%`, `+-30%`, `0.25-4x`).
#   - `immune_3d_scans`     : Common-random-number 3D mucosal scans (`150 x 150 x 300 um^3`,
#                             MOI = 2, 120 h) for all 12 Stage 2 leukocyte/endothelial constants
#                             (`86` grid points x `12` seeds + `24` baseline seeds at `theta_0`
#                             = `1,056` 3D runs) against the 12 Scenario V1 validation gates.
#   - `predictive_ensemble` : Predictive identifiability verification across the 24 maximally
#                             separated `J_prof = 0` parameter vectors (`12` seeds on
#                             `150 x 150 x 300 um^3` MOI = 2 [`288` runs] + `8` seeds on
#                             full-domain `800 x 800 x 400 um^3` 55 FFU [`192` runs] = `480` runs).
#   - `build_jacobian`      : Recompute the `87 x 75` normalized log-sensitivity Jacobian and
#                             protocol dependency map (`manifests/identifiability_jacobian_87x75.csv`).
#   - `all`                 : Execute `reopt_profiles`, `halton_audit`, `immune_3d_scans`, and
#                             `predictive_ensemble` sequentially for the assigned array shard.

if !isdefined(@__MODULE__, :eval_calib_75)
    include(joinpath(@__DIR__, "identifiability_core.jl"))
end
if !isdefined(@__MODULE__, :eval_3d_focus_seed)
    include(joinpath(@__DIR__, "sensitivity_core.jl"))
end

const SEC23_SUBDIR = "03_identifiability_and_sensitivity"
const MAX_IDENT_WALL_SEC = 11.2 * 3600.0

# Stage 2 leukocyte & endothelial parameter indices in `identifiability_99params_manifest.csv`
const STAGE2_IMMUNE_PARAM_INDICES = (86, 87, 88, 89, 90, 91, 92, 93, 94, 97, 98, 99)

# 20-point spatial refinement grid resolving both boundaries of `macrophage.K50_mac_act_damp` (#86)
const MAC_K50_DAMP_T3D_GRID = Float64[
    1.0, 1.316199171, 3.001141361, 3.872983346, 6.843074865,
    9.0, 11.29018621, 14.16314495, 15.0, 18.80325103,
    20.53703501, 22.28829722, 26.6, 27.95989177, 35.07470937,
    44.0, 171.4186542, 320.4452762, 1104.675, 3798.817161,
]

const FIRST_87_PRIMES = Int[
      2,   3,   5,   7,  11,  13,  17,  19,  23,  29,  31,  37,  41,  43,  47,  53,  59,  61,
     67,  71,  73,  79,  83,  89,  97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151,
    157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227, 229, 233, 239, 241, 251,
    257, 263, 269, 271, 277, 281, 283, 293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359,
    367, 373, 379, 383, 389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449,
]

# ==============================================================================
# Mode 1: Re-optimized profile feasibility across all 87 Stage 1/2 parameters
# ==============================================================================

function build_outward_branches(ax::CalibAxis; n_per_side::Int = 12)
    u_blo, u_bhi = axis_u_bounds(ax; use_box = true)
    u0 = val_to_u(ax, ax.v0; use_box = true)

    has_left  = (ax.box_lo == 0.0 && ax.v0 > 0.0) || (u0 - u_blo > 1.0e-5)
    has_right = (u_bhi - u0 > 1.0e-5)

    n_left  = has_left  ? (has_right ? n_per_side : 20) : 0
    n_right = has_right ? (has_left  ? n_per_side : 20) : 0

    left_vals = Float64[]
    for i in 1:n_left
        frac = (i / n_left)^1.35
        ui = u0 - frac * (u0 - u_blo)
        vi = (i == n_left) ? ax.box_lo : u_to_val(ax, ui; use_box = true)
        (isempty(left_vals) || abs(vi - left_vals[end]) > 1.0e-14 * max(1.0, abs(ax.v0))) &&
            push!(left_vals, vi)
    end

    right_vals = Float64[]
    for i in 1:n_right
        frac = (i / n_right)^1.35
        ui = u0 + frac * (u_bhi - u0)
        vi = (i == n_right) ? ax.box_hi : u_to_val(ax, ui; use_box = true)
        (isempty(right_vals) || abs(vi - right_vals[end]) > 1.0e-14 * max(1.0, abs(ax.v0))) &&
            push!(right_vals, vi)
    end

    return (left = left_vals, right = right_vals)
end

@inline function enforce_nuisance_couplings!(
    vals::Vector{Float64},
    axes::Vector{CalibAxis},
    fixed_aid::Int;
    ifnar_moved::Bool = false,
)
    # Axis 9 = k_stat1_act_ifnar, Axis 10 = k_stat1_act_ifnlr (EV109 stoichiometry 0.3333 +- 10%)
    if ifnar_moved && fixed_aid != 10
        vals[10] = clamp(0.333333 * vals[9], axes[10].opt_lo, axes[10].opt_hi)
    end
    return vals
end

"""
    svd_compensating_candidates(axes, fixed_aid, v_target, ref_vals, ref_ev, S_jac)

Generate damped Gauss-Newton / ridge-SVD nuisance-compensation trial vectors in log-parameter
space from the `75 x 87` sensitivity Jacobian `S_jac`.
"""
function svd_compensating_candidates(
    axes::Vector{CalibAxis},
    fixed_aid::Int,
    v_target::Float64,
    ref_vals::Vector{Float64},
    ref_ev::FullCalibEval,
    S_jac::Matrix{Float64},
)
    cands = Vector{Vector{Float64}}()
    ref_ev.viable || return cands

    act_m = Int[]
    weights = Float64[]
    rhs = Float64[]
    for m in 1:75
        zm = ref_ev.zcoords[m]
        isfinite(zm) || continue
        # Benchmark 66 (`cxcl8_released_share_4h`) sits near its upper edge at baseline;
        # avoid perturbing it unless it is actively violated.
        (m == 66 && ref_ev.misses[m] == 0.0) && continue
        if abs(zm) > 0.55 || ref_ev.misses[m] > 0.0
            push!(act_m, m)
            w = ref_ev.misses[m] > 0.0 ? 4.5 : 0.45
            z_goal = clamp(zm, -0.35, 0.35)
            push!(weights, w)
            push!(rhs, sqrt(w) * (z_goal - zm))
        end
    end
    isempty(act_m) && return cands

    tnf_clean = !(axes[fixed_aid].mod in (:tnf_nfkb, :caspase_switch, :apoptosis, :necroptosis)) &&
                all(ref_ev.misses[m] == 0.0 for m in 31:49)

    free_aids = Int[
        k for k in 1:87
        if k != fixed_aid &&
           axes[k].opt_hi > axes[k].opt_lo * (1.0 + 1.0e-9) &&
           !(tnf_clean && axes[k].mod === :tnf_nfkb)
    ]
    isempty(free_aids) && return cands

    A = zeros(Float64, length(act_m), length(free_aids))
    for (row_i, m) in enumerate(act_m)
        sw = sqrt(weights[row_i])
        for (col_j, k) in enumerate(free_aids)
            A[row_i, col_j] = sw * S_jac[m, k]
        end
    end

    AtA = A' * A
    Atb = A' * rhs
    u_ref = Float64[val_to_u(axes[k], ref_vals[k]; use_box = (k == fixed_aid)) for k in 1:87]

    for lam in (1.0e-3, 3.0e-2, 0.25, 1.5)
        M = AtA + lam * I
        du_free = try
            M \ Atb
        catch
            continue
        end
        max_step = maximum(abs.(du_free))
        if max_step > 2.2
            du_free .*= (2.2 / max_step)
        end
        trial = copy(ref_vals)
        trial[fixed_aid] = v_target
        moved_9 = false
        for (col_j, k) in enumerate(free_aids)
            u_lo, u_hi = axis_u_bounds(axes[k]; use_box = false)
            uk_new = clamp(u_ref[k] + du_free[col_j], u_lo, u_hi)
            trial[k] = u_to_val(axes[k], uk_new; use_box = false)
            (k == 9 && abs(du_free[col_j]) > 1.0e-4) && (moved_9 = true)
        end
        enforce_nuisance_couplings!(trial, axes, fixed_aid; ifnar_moved = moved_9)
        push!(cands, trial)
    end
    return cands
end

"""
    select_active_compensators(axes, fixed_aid, ev, S_jac; max_axes = 26) -> Vector{Int}

Rank free nuisance parameters by local sensitivity on violated and boundary-proximal
calibration benchmarks, guaranteeing inclusion of top Jacobian regulators for every active miss.
"""
function select_active_compensators(
    axes::Vector{CalibAxis},
    fixed_aid::Int,
    ev::FullCalibEval,
    S_jac::Matrix{Float64};
    max_axes::Int = 26,
)
    if fixed_aid == 42
        return Int[37, 40, 41, 43]
    elseif fixed_aid in (75, 76, 77, 78)
        return Int[k for k in (75, 76, 77, 78) if k != fixed_aid]
    elseif fixed_aid in (86, 87)
        return Int[k for k in (86, 87) if k != fixed_aid]
    elseif fixed_aid == 84
        # Gap-junctional cGAMP permeability couples directly to STING activation/clearance
        return Int[21, 22, 23, 24, 25]
    end

    must_have = Int[]
    scores = zeros(Float64, 87)
    if ev.viable
        for m in 1:75
            zm = ev.zcoords[m]
            isfinite(zm) || continue
            if ev.misses[m] > 0.0
                w = 6.0 + 6.0 * ev.misses[m]
                top_m = sort(
                    Int[k for k in 1:87 if k != fixed_aid && abs(S_jac[m, k]) > 0.02],
                    by = k -> abs(S_jac[m, k]),
                    rev = true,
                )
                for k in top_m[1:min(3, length(top_m))]
                    (k in must_have) || push!(must_have, k)
                end
            else
                w = abs(zm) > 0.65 ? abs(zm) : 0.02
            end
            for k in 1:87
                scores[k] += w * abs(S_jac[m, k])
            end
        end
    else
        for k in 1:87
            if axes[k].mod in (:signaling, :tnf_nfkb, :caspase_switch, :necroptosis, :apoptosis)
                scores[k] = 1.0
            end
        end
    end

    for k in 1:87
        if axes[k].mod === axes[fixed_aid].mod
            scores[k] += 0.25
        end
    end
    for iso in (42, 75, 76, 77, 78, 86, 87)
        scores[iso] *= 0.01
    end
    scores[fixed_aid] = -1.0

    cand_k = Int[
        k for k in 1:87
        if k != fixed_aid && axes[k].opt_hi > axes[k].opt_lo * (1.0 + 1.0e-9) && scores[k] > 0.0
    ]
    sort!(cand_k, by = k -> scores[k], rev = true)

    out = Int[k for k in must_have if axes[k].opt_hi > axes[k].opt_lo * (1.0 + 1.0e-9)]
    for k in cand_k
        length(out) >= max_axes && break
        (k in out) || push!(out, k)
    end
    return out
end

"""
    reoptimize_at_point(axes, fixed_aid, v_target, v0_vec, prev1_vals, prev2_vals,
                        prev1_u_self, prev2_u_self, S_jac, axis_prots; max_fast_evals = 260)

Evaluate frozen OAT loss `J(theta_j, theta_{-j,0})` and minimize nuisance-reoptimized
calibration loss `J_prof(theta_j) = min_{theta_{-j}} J(theta_j, theta_{-j})` using
continuation, secant extrapolation, ridge-SVD predictor steps, and Hooke-Jeeves / Powell
coordinate-conjugate search with full uncached verification on every `J = 0` candidate.
"""
function reoptimize_at_point(
    axes::Vector{CalibAxis},
    fixed_aid::Int,
    v_target::Float64,
    v0_vec::Vector{Float64},
    prev1_vals::Union{Nothing, Vector{Float64}},
    prev2_vals::Union{Nothing, Vector{Float64}},
    prev1_u_self::Float64,
    prev2_u_self::Float64,
    S_jac::Matrix{Float64},
    axis_prots::Vector{Vector{Symbol}};
    max_fast_evals::Int = 260,
)
    t_pt = time()
    n_evals = 0

    vals_frozen = copy(v0_vec)
    vals_frozen[fixed_aid] = v_target
    ev_frozen = eval_calib_75(axes, vals_frozen; fast_inner = false)
    n_evals += 1

    if ev_frozen.viable && ev_frozen.n_fail == 0 && ev_frozen.sum_miss == 0.0
        return (
            ev_frozen = ev_frozen,
            ev_reopt  = ev_frozen,
            vals_reopt = vals_frozen,
            n_evals = n_evals,
            wall_s = time() - t_pt,
        )
    end

    best_vals = copy(vals_frozen)
    best_ev   = ev_frozen

    function verify_and_accept_zero!(cand_vals::Vector{Float64}, cand_ev_cached::FullCalibEval)
        if cand_ev_cached.viable && cand_ev_cached.n_fail == 0 && cand_ev_cached.sum_miss == 0.0
            full_ev = eval_calib_75(axes, cand_vals; fast_inner = false)
            n_evals += 1
            if is_better_eval(full_ev, best_ev)
                best_ev = full_ev
                best_vals = copy(cand_vals)
            end
            return (full_ev.viable && full_ev.n_fail == 0 && full_ev.sum_miss == 0.0)
        end
        return false
    end

    u_cur_self = val_to_u(axes[fixed_aid], v_target; use_box = true)
    warm_list = Vector{Vector{Float64}}()

    if prev1_vals !== nothing
        w1 = copy(prev1_vals)
        w1[fixed_aid] = v_target
        push!(warm_list, w1)

        if prev2_vals !== nothing && abs(prev1_u_self - prev2_u_self) > 1.0e-5
            slope_f = clamp((u_cur_self - prev1_u_self) / (prev1_u_self - prev2_u_self), -3.0, 3.0)
            w_sec = copy(prev1_vals)
            w_sec[fixed_aid] = v_target
            moved_9 = false
            for k in 1:87
                k == fixed_aid && continue
                u1 = val_to_u(axes[k], prev1_vals[k]; use_box = false)
                u2 = val_to_u(axes[k], prev2_vals[k]; use_box = false)
                if abs(u1 - u2) > 1.0e-7
                    u_lo, u_hi = axis_u_bounds(axes[k]; use_box = false)
                    uk = clamp(u1 + slope_f * (u1 - u2), u_lo, u_hi)
                    w_sec[k] = u_to_val(axes[k], uk; use_box = false)
                    k == 9 && (moved_9 = true)
                end
            end
            enforce_nuisance_couplings!(w_sec, axes, fixed_aid; ifnar_moved = moved_9)
            push!(warm_list, w_sec)
        end
    end

    prev1_ev_here = nothing
    for (idx_w, wv) in enumerate(warm_list)
        ev_w = eval_calib_75(axes, wv; fast_inner = true)
        n_evals += 1
        idx_w == 1 && (prev1_ev_here = ev_w)
        if verify_and_accept_zero!(wv, ev_w)
            return (ev_frozen = ev_frozen, ev_reopt = best_ev, vals_reopt = best_vals,
                    n_evals = n_evals, wall_s = time() - t_pt)
        end
        if is_better_eval(ev_w, best_ev)
            best_ev = ev_w
            best_vals = copy(wv)
        end
    end

    svd_cands = svd_compensating_candidates(axes, fixed_aid, v_target, best_vals, best_ev, S_jac)
    if prev1_ev_here !== nothing && best_vals !== vals_frozen
        append!(svd_cands, svd_compensating_candidates(axes, fixed_aid, v_target, vals_frozen, ev_frozen, S_jac))
    end
    for sc in svd_cands
        ev_s = eval_calib_75(axes, sc; fast_inner = true)
        n_evals += 1
        if verify_and_accept_zero!(sc, ev_s)
            return (ev_frozen = ev_frozen, ev_reopt = best_ev, vals_reopt = best_vals,
                    n_evals = n_evals, wall_s = time() - t_pt)
        end
        if is_better_eval(ev_s, best_ev)
            best_ev = ev_s
            best_vals = copy(sc)
        end
    end

    step_scales = (0.75, 0.36, 0.16, 0.07, 0.025)
    cur_vals = copy(best_vals)
    cur_ev   = best_ev

    for (s_idx, du) in enumerate(step_scales)
        n_evals >= max_fast_evals && break
        act_axes = select_active_compensators(axes, fixed_aid, cur_ev, S_jac;
                                              max_axes = (s_idx <= 2 ? 28 : 20))
        isempty(act_axes) && break

        max_sweeps = (s_idx <= 2) ? 3 : 2
        for _ in 1:max_sweeps
            n_evals >= max_fast_evals && break
            u_pass_start = Float64[val_to_u(axes[k], cur_vals[k]; use_box = (k == fixed_aid)) for k in 1:87]
            improved_in_pass = false
            changed_in_pass  = Int[]

            for k in act_axes
                n_evals >= max_fast_evals && break
                u_lo, u_hi = axis_u_bounds(axes[k]; use_box = false)
                uk0 = val_to_u(axes[k], cur_vals[k]; use_box = false)

                for dir in (1.0, -1.0)
                    uk_try = clamp(uk0 + dir * du, u_lo, u_hi)
                    vk_try = u_to_val(axes[k], uk_try; use_box = false)
                    abs(vk_try - cur_vals[k]) <= 1.0e-14 * max(1.0, abs(cur_vals[k])) && continue

                    trial = copy(cur_vals)
                    trial[k] = vk_try
                    chg = (k == 9 && fixed_aid != 10) ? Int[9, 10] : Int[k]
                    if k == 9 && fixed_aid != 10
                        enforce_nuisance_couplings!(trial, axes, fixed_aid; ifnar_moved = true)
                    end

                    ev_try = eval_calib_75(axes, trial; prev_eval = cur_ev,
                                           changed_axes = chg, axis_prots = axis_prots,
                                           fast_inner = true)
                    n_evals += 1

                    if verify_and_accept_zero!(trial, ev_try)
                        return (ev_frozen = ev_frozen, ev_reopt = best_ev, vals_reopt = best_vals,
                                n_evals = n_evals, wall_s = time() - t_pt)
                    end

                    if is_better_eval(ev_try, cur_ev)
                        cur_ev   = ev_try
                        cur_vals = trial
                        append!(changed_in_pass, chg)
                        improved_in_pass = true
                        if is_better_eval(cur_ev, best_ev)
                            best_ev   = cur_ev
                            best_vals = copy(cur_vals)
                        end
                        break
                    end
                end
            end

            if improved_in_pass && length(unique(changed_in_pass)) >= 2 && n_evals < max_fast_evals
                chg_u = unique(changed_in_pass)
                u_now = Float64[val_to_u(axes[k], cur_vals[k]; use_box = (k == fixed_aid)) for k in 1:87]
                for alpha in (0.85, 1.75)
                    n_evals >= max_fast_evals && break
                    trial_p = copy(cur_vals)
                    moved_9 = false
                    any_diff = false
                    for k in chg_u
                        k == fixed_aid && continue
                        u_lo, u_hi = axis_u_bounds(axes[k]; use_box = false)
                        uk_p = clamp(u_now[k] + alpha * (u_now[k] - u_pass_start[k]), u_lo, u_hi)
                        vp = u_to_val(axes[k], uk_p; use_box = false)
                        abs(vp - cur_vals[k]) > 1.0e-14 * max(1.0, abs(cur_vals[k])) && (any_diff = true)
                        trial_p[k] = vp
                        k == 9 && (moved_9 = true)
                    end
                    any_diff || continue
                    enforce_nuisance_couplings!(trial_p, axes, fixed_aid; ifnar_moved = moved_9)
                    ev_p = eval_calib_75(axes, trial_p; prev_eval = cur_ev,
                                         changed_axes = chg_u, axis_prots = axis_prots,
                                         fast_inner = true)
                    n_evals += 1
                    if verify_and_accept_zero!(trial_p, ev_p)
                        return (ev_frozen = ev_frozen, ev_reopt = best_ev, vals_reopt = best_vals,
                                n_evals = n_evals, wall_s = time() - t_pt)
                    end
                    if is_better_eval(ev_p, cur_ev)
                        cur_ev   = ev_p
                        cur_vals = trial_p
                        if is_better_eval(cur_ev, best_ev)
                            best_ev   = cur_ev
                            best_vals = copy(cur_vals)
                        end
                    end
                end
            end

            improved_in_pass || break
        end

        if s_idx == 2 && cur_ev.viable && cur_ev.n_fail > 0 && n_evals + 4 < max_fast_evals
            for sc in svd_compensating_candidates(axes, fixed_aid, v_target, cur_vals, cur_ev, S_jac)
                ev_s = eval_calib_75(axes, sc; fast_inner = true)
                n_evals += 1
                if verify_and_accept_zero!(sc, ev_s)
                    return (ev_frozen = ev_frozen, ev_reopt = best_ev, vals_reopt = best_vals,
                            n_evals = n_evals, wall_s = time() - t_pt)
                end
                if is_better_eval(ev_s, cur_ev)
                    cur_ev   = ev_s
                    cur_vals = copy(sc)
                    if is_better_eval(cur_ev, best_ev)
                        best_ev   = cur_ev
                        best_vals = copy(cur_vals)
                    end
                end
            end
        end
    end

    final_ev = eval_calib_75(axes, best_vals; fast_inner = false)
    n_evals += 1
    if !is_better_eval(ev_frozen, final_ev)
        best_ev = final_ev
    else
        best_ev = ev_frozen
        best_vals = vals_frozen
    end

    return (
        ev_frozen = ev_frozen,
        ev_reopt  = best_ev,
        vals_reopt = best_vals,
        n_evals = n_evals,
        wall_s = time() - t_pt,
    )
end

function interp_u_vec(
    axes::Vector{CalibAxis},
    fixed_aid::Int,
    v_target::Float64,
    v_a::Float64,
    vec_a::Vector{Float64},
    v_b::Float64,
    vec_b::Vector{Float64},
)
    ua = val_to_u(axes[fixed_aid], v_a; use_box = true)
    ub = val_to_u(axes[fixed_aid], v_b; use_box = true)
    ut = val_to_u(axes[fixed_aid], v_target; use_box = true)
    alpha = abs(ub - ua) > 1.0e-9 ? clamp((ut - ua) / (ub - ua), 0.0, 1.0) : 0.5

    out = Vector{Float64}(undef, 87)
    moved_9 = false
    for k in 1:87
        if k == fixed_aid
            out[k] = v_target
        else
            uk_a = val_to_u(axes[k], vec_a[k]; use_box = false)
            uk_b = val_to_u(axes[k], vec_b[k]; use_box = false)
            u_lo, u_hi = axis_u_bounds(axes[k]; use_box = false)
            uk = clamp((1.0 - alpha) * uk_a + alpha * uk_b, u_lo, u_hi)
            out[k] = u_to_val(axes[k], uk; use_box = false)
            (k == 9 && abs(uk_a - uk_b) > 1.0e-6) && (moved_9 = true)
        end
    end
    enforce_nuisance_couplings!(out, axes, fixed_aid; ifnar_moved = moved_9)
    return out
end

"""
    polish_interior_gaps!(records, axes, aid, v0_vec, S_jac, axis_prots)

Ensure profile monotonicity across curved valleys: if an interior grid node exhibits
`J_reopt > 0` while flanked on both sides by verified `J_reopt == 0` solutions, initialize
from log-space convex interpolation between the flanking feasible vectors and polish locally.
"""
function polish_interior_gaps!(
    records::Vector{NamedTuple},
    axes::Vector{CalibAxis},
    aid::Int,
    v0_vec::Vector{Float64},
    S_jac::Matrix{Float64},
    axis_prots::Vector{Vector{Symbol}},
)
    sort!(records, by = r -> r.val)
    is_zero_rec(r) = r.ev_reopt.viable && r.ev_reopt.n_fail == 0 && r.ev_reopt.sum_miss == 0.0
    z_idx = findall(is_zero_rec, records)
    length(z_idx) >= 2 || return records

    i_min, i_max = first(z_idx), last(z_idx)
    for idx in (i_min + 1):(i_max - 1)
        is_zero_rec(records[idx]) && continue
        i_lo = idx - 1
        while i_lo >= i_min && !is_zero_rec(records[i_lo])
            i_lo -= 1
        end
        i_hi = idx + 1
        while i_hi <= i_max && !is_zero_rec(records[i_hi])
            i_hi += 1
        end
        (i_lo >= i_min && i_hi <= i_max) || continue

        rec = records[idx]
        v_interp = interp_u_vec(
            axes, aid, rec.val,
            records[i_lo].val, records[i_lo].vals_reopt,
            records[i_hi].val, records[i_hi].vals_reopt,
        )
        u_lo_self = val_to_u(axes[aid], records[i_lo].val; use_box = true)
        res_p = reoptimize_at_point(
            axes, aid, rec.val, v0_vec,
            v_interp, records[i_lo].vals_reopt, u_lo_self, NaN,
            S_jac, axis_prots; max_fast_evals = 280,
        )
        if is_better_eval(res_p.ev_reopt, rec.ev_reopt)
            records[idx] = (
                val = rec.val,
                branch = rec.branch,
                is_bisect = rec.is_bisect,
                ev_frozen = rec.ev_frozen,
                ev_reopt = res_p.ev_reopt,
                vals_reopt = res_p.vals_reopt,
                n_evals = rec.n_evals + res_p.n_evals,
                wall_s = rec.wall_s + res_p.wall_s,
            )
        end
    end
    return records
end

function summarize_top_compensators(
    axes::Vector{CalibAxis},
    fixed_aid::Int,
    vals::Vector{Float64},
    v0_vec::Vector{Float64};
    top_n::Int = 4,
)
    shifts = Tuple{Float64, String}[]
    for k in 1:87
        k == fixed_aid && continue
        v_cur = vals[k]
        v_ref = v0_vec[k]
        (v_cur == v_ref) && continue
        if v_ref > 0.0 && v_cur > 0.0
            lfc = abs(log10(v_cur / v_ref))
            lfc >= 0.02 && push!(shifts, (lfc, @sprintf("%s=%.3gx", String(axes[k].param), v_cur / v_ref)))
        else
            push!(shifts, (1.0, @sprintf("%s=%.3g", String(axes[k].param), v_cur)))
        end
    end
    isempty(shifts) && return "NONE"
    sort!(shifts, by = first, rev = true)
    take_n = min(top_n, length(shifts))
    return join([shifts[i][2] for i in 1:take_n], "; ")
end

function run_single_axis_profile!(
    aid::Int,
    out_dir::AbstractString,
    t_global_start::Float64 = time();
    axes::Vector{CalibAxis} = load_stage12_axes(),
    dj = load_deps_and_jacobian(),
)
    ax = axes[aid]
    v0_vec = Float64[a.v0 for a in axes]
    branches = build_outward_branches(ax; n_per_side = 12)

    println("[axis $(aid)/87] START $(ax.mod).$(ax.param) (v0=$(ax.v0), box=[$(ax.box_lo), $(ax.box_hi)], left=$(length(branches.left)), right=$(length(branches.right)))")
    flush(stdout)

    ev0 = eval_calib_75(axes, v0_vec; fast_inner = false)
    records = Vector{NamedTuple}()
    push!(records, (
        val = ax.v0, branch = "center", is_bisect = false,
        ev_frozen = ev0, ev_reopt = ev0, vals_reopt = copy(v0_vec),
        n_evals = 1, wall_s = 0.0,
    ))

    for (bname, bvals) in (("left", branches.left), ("right", branches.right))
        isempty(bvals) && continue
        prev1_vals = copy(v0_vec)
        prev2_vals = nothing
        prev1_u    = val_to_u(ax, ax.v0; use_box = true)
        prev2_u    = NaN

        last_ok_val  = ax.v0
        last_ok_vals = copy(v0_vec)
        crossed_boundary = false

        for (step_i, vt) in enumerate(bvals)
            (time() - t_global_start) > MAX_IDENT_WALL_SEC && break
            budget = (!crossed_boundary) ? 380 : 200
            res = reoptimize_at_point(
                axes, aid, vt, v0_vec,
                prev1_vals, prev2_vals, prev1_u, prev2_u,
                dj.S_jac, dj.axis_prots; max_fast_evals = budget,
            )

            is_ok = res.ev_reopt.viable && res.ev_reopt.n_fail == 0 && res.ev_reopt.sum_miss == 0.0

            if !crossed_boundary && !is_ok
                crossed_boundary = true
                u_ok  = val_to_u(ax, last_ok_val; use_box = true)
                u_bad = val_to_u(ax, vt;          use_box = true)
                cur_ok_vals = copy(last_ok_vals)
                cur_ok_u    = u_ok

                for _ in 1:3
                    (time() - t_global_start) > MAX_IDENT_WALL_SEC && break
                    abs(u_bad - cur_ok_u) <= 0.025 && break
                    u_mid = 0.5 * (cur_ok_u + u_bad)
                    v_mid = u_to_val(ax, u_mid; use_box = true)
                    res_mid = reoptimize_at_point(
                        axes, aid, v_mid, v0_vec,
                        cur_ok_vals, nothing, cur_ok_u, NaN,
                        dj.S_jac, dj.axis_prots; max_fast_evals = 360,
                    )
                    push!(records, (
                        val = v_mid, branch = bname, is_bisect = true,
                        ev_frozen = res_mid.ev_frozen, ev_reopt = res_mid.ev_reopt,
                        vals_reopt = res_mid.vals_reopt,
                        n_evals = res_mid.n_evals, wall_s = res_mid.wall_s,
                    ))
                    mid_ok = res_mid.ev_reopt.viable && res_mid.ev_reopt.n_fail == 0 && res_mid.ev_reopt.sum_miss == 0.0
                    if mid_ok
                        cur_ok_u     = u_mid
                        cur_ok_vals  = copy(res_mid.vals_reopt)
                        last_ok_val  = v_mid
                        last_ok_vals = copy(res_mid.vals_reopt)
                    else
                        u_bad = u_mid
                    end
                end
            end

            push!(records, (
                val = vt, branch = bname, is_bisect = false,
                ev_frozen = res.ev_frozen, ev_reopt = res.ev_reopt,
                vals_reopt = res.vals_reopt,
                n_evals = res.n_evals, wall_s = res.wall_s,
            ))

            if is_ok
                last_ok_val  = vt
                last_ok_vals = copy(res.vals_reopt)
            end

            if res.ev_reopt.viable
                prev2_vals = prev1_vals
                prev2_u    = prev1_u
                prev1_vals = copy(res.vals_reopt)
                prev1_u    = val_to_u(ax, vt; use_box = true)
            end

            @printf(
                "[axis %02d] %-6s %2d/%2d val=%.5g (x%.3g) | J_froz=%.4g (fail=%d) -> J_reopt=%.4g (fail=%d, worst=%s) [%d ev, %.1fs]\n",
                aid, bname, step_i, length(bvals), vt, ax.v0 > 0 ? vt / ax.v0 : NaN,
                res.ev_frozen.sum_miss, res.ev_frozen.n_fail,
                res.ev_reopt.sum_miss, res.ev_reopt.n_fail, res.ev_reopt.worst_id,
                res.n_evals, res.wall_s,
            )
            flush(stdout)
        end
    end

    polish_interior_gaps!(records, axes, aid, v0_vec, dj.S_jac, dj.axis_prots)
    sort!(records, by = r -> r.val)

    prof_dir = joinpath(out_dir, "identifiability_profiles")
    mkpath(prof_dir)
    prof_csv = joinpath(prof_dir, @sprintf("axis_%02d_profile.csv", aid))
    vec_csv  = joinpath(prof_dir, @sprintf("axis_%02d_vectors.csv", aid))

    open(prof_csv, "w") do io_p
        println(io_p, join([
            "axis_id", "manifest_idx", "module", "param", "status_code",
            "v0", "box_lo", "box_hi", "eff_lo", "eff_hi",
            "pt_idx", "branch", "is_bisect", "val", "fold_over_v0",
            "d_prior_self",
            "viable_frozen", "n_fail_frozen", "j_frozen", "max_miss_frozen", "worst_frozen",
            "viable_reopt", "n_fail_reopt", "j_reopt", "j_total_with_prior", "max_miss_reopt", "worst_reopt",
            "top_compensators", "n_evals", "wall_s",
        ], ','))

        for (pi, r) in enumerate(records)
            has_self_frame = (ax.manifest_idx != 10) && (ax.eff_lo > ax.box_lo || ax.eff_hi < ax.box_hi)
            d_prior = has_self_frame ? calib_miss(r.val, ax.eff_lo, ax.eff_hi) : 0.0
            j_tot   = r.ev_reopt.sum_miss + d_prior
            fold_v0 = ax.v0 > 0.0 ? r.val / ax.v0 : NaN
            comp_s  = summarize_top_compensators(axes, aid, r.vals_reopt, v0_vec)

            println(io_p, join(fmt_csv_val.([
                ax.axis_id, ax.manifest_idx, ax.mod, ax.param, ax.status_code,
                ax.v0, ax.box_lo, ax.box_hi, ax.eff_lo, ax.eff_hi,
                pi, r.branch, r.is_bisect, r.val, fold_v0,
                d_prior,
                r.ev_frozen.viable, r.ev_frozen.n_fail, r.ev_frozen.sum_miss, r.ev_frozen.max_miss, r.ev_frozen.worst_id,
                r.ev_reopt.viable, r.ev_reopt.n_fail, r.ev_reopt.sum_miss, j_tot, r.ev_reopt.max_miss, r.ev_reopt.worst_id,
                comp_s, r.n_evals, r.wall_s,
            ]), ','))
        end
    end

    open(vec_csv, "w") do io_v
        hdr_v = vcat(
            ["axis_id", "manifest_idx", "param", "pt_idx", "val", "n_fail_reopt", "j_reopt", "d_prior_self"],
            [normalize_snake_case("$(a.mod)_$(a.param)") for a in axes],
        )
        println(io_v, join(hdr_v, ','))
        for (pi, r) in enumerate(records)
            has_self_frame = (ax.manifest_idx != 10) && (ax.eff_lo > ax.box_lo || ax.eff_hi < ax.box_hi)
            d_prior = has_self_frame ? calib_miss(r.val, ax.eff_lo, ax.eff_hi) : 0.0
            row_v = vcat(
                fmt_csv_val.([ax.axis_id, ax.manifest_idx, ax.param, pi, r.val, r.ev_reopt.n_fail, r.ev_reopt.sum_miss, d_prior]),
                fmt_csv_val.(r.vals_reopt),
            )
            println(io_v, join(row_v, ','))
        end
    end

    println("[axis $(aid)/87] FINISHED $(ax.mod).$(ax.param) ($(length(records)) pts)")
    flush(stdout)
end

function run_mode_reopt_profiles!(task_id::Int, num_tasks::Int, out_dir::AbstractString)
    axes = load_stage12_axes()
    dj   = load_deps_and_jacobian()
    t0   = time()
    my_aids = collect(task_id:num_tasks:length(axes))
    println("[reopt_profiles] task $(task_id)/$(num_tasks): $(length(my_aids)) axes -> $(my_aids)")
    flush(stdout)
    for aid in my_aids
        (time() - t0) > MAX_IDENT_WALL_SEC && break
        run_single_axis_profile!(aid, out_dir, t0; axes = axes, dj = dj)
    end
end

# ==============================================================================
# Mode 2: 450-vector joint 87D Halton calibration loss audit
# ==============================================================================

struct HaltonAuditItem
    mode_name::String
    fold_span::Float64
    sample_idx::Int
    halton_index::Int
end

function halton_scalar(index::Int, base::Int)
    f = 1.0
    r = 0.0
    i = index
    while i > 0
        f /= base
        r += f * (i % base)
        i ÷= base
    end
    return r
end

"""
    build_halton_audit_queue() -> Vector{HaltonAuditItem}

Construct the 450 joint 87D Halton perturbation vectors (`150` each at `+-10%`, `+-30%`,
and `0.25-4x` around `theta_0` inside `opt_lo..opt_hi`).
"""
function build_halton_audit_queue()
    items = HaltonAuditItem[]
    sizehint!(items, 450)
    for (mode_name, fold_span, n_pts, h_offset) in (
        ("pm10pct", 1.10, 150, 100),
        ("pm30pct", 1.30, 150, 500),
        ("wide_x4", 4.00, 150, 1000),
    )
        for s in 1:n_pts
            push!(items, HaltonAuditItem(mode_name, fold_span, s, h_offset + s))
        end
    end
    return items
end

function run_mode_halton_audit!(task_id::Int, num_tasks::Int, out_dir::AbstractString)
    axes = load_stage12_axes()
    all_items = build_halton_audit_queue()
    my_items = [all_items[i] for i in task_id:num_tasks:length(all_items)]
    isempty(my_items) && return

    by_mode = Dict{String, Vector{HaltonAuditItem}}()
    for it in my_items
        push!(get!(by_mode, it.mode_name, HaltonAuditItem[]), it)
    end

    t0 = time()
    for mode_name in ("pm10pct", "pm30pct", "wide_x4")
        sub = get(by_mode, mode_name, HaltonAuditItem[])
        isempty(sub) && continue
        sfx = num_tasks > 1 ? @sprintf("_task%03d", task_id) : ""
        out_csv = joinpath(out_dir, "halton_75calib_$(mode_name)$(sfx).csv")
        open(out_csv, "w") do io
            println(io, "sample_idx,cloud_mode,fold_span,viable,n_fail_75,j_sum_miss_75,max_miss_75,worst_id")
            for it in sub
                (time() - t0) > MAX_IDENT_WALL_SEC && break
                vals = Vector{Float64}(undef, 87)
                for k in 1:87
                    ax = axes[k]
                    q = halton_scalar(it.halton_index, FIRST_87_PRIMES[k])
                    lo_s = max(ax.opt_lo, ax.v0 / it.fold_span)
                    hi_s = min(ax.opt_hi, ax.v0 * it.fold_span)
                    if k == 10
                        lo_r = max(ax.opt_lo, (0.3333 / 1.09) * vals[9])
                        hi_r = min(ax.opt_hi, (0.3333 * 1.09) * vals[9])
                        vals[k] = exp(log(lo_r) + q * (log(hi_r) - log(lo_r)))
                    elseif lo_s > 0.0 && hi_s > lo_s
                        vals[k] = exp(log(lo_s) + q * (log(hi_s) - log(lo_s)))
                    elseif hi_s > lo_s
                        vals[k] = lo_s + q * (hi_s - lo_s)
                    else
                        vals[k] = ax.v0
                    end
                end
                ev = eval_calib_75(axes, vals; fast_inner = false)
                println(io, join(fmt_csv_val.([
                    it.sample_idx, it.mode_name, it.fold_span,
                    ev.viable, ev.n_fail, ev.sum_miss, ev.max_miss, ev.worst_id,
                ]), ','))
                flush(io)
            end
        end
    end
end

# ==============================================================================
# Mode 3: 12 Stage 2 leukocyte & endothelial 3D scans (1,056 CRN runs)
# ==============================================================================

struct Immune3DWorkItem
    param_idx::Int
    mod::Symbol
    param::Symbol
    status_code::String
    v0::Float64
    grid_idx::Int
    val::Float64
    seed::Int
end

"""
    build_immune_3d_queue(manifest_path) -> Vector{Immune3DWorkItem}

Build the exact 1,056-run common-random-number 3D mucosal queue (`150 x 150 x 300 um^3`,
MOI = 2, 120 h): `24` baseline replicates at `theta_0` (`param_idx = 0`) plus `86` grid
points x `12` seeds (`1,032` runs) across the 12 Stage 2 immune/endothelial parameters.
"""
function build_immune_3d_queue(
    manifest_path::AbstractString = joinpath(SEC23_MANIFESTS_DIR, "identifiability_99params_manifest.csv");
    k_seeds_crn::Int = 12,
    k_seeds_base::Int = 24,
)
    parsed = parse_csv_simple(manifest_path)
    dr = default_rates()
    q = Immune3DWorkItem[]

    for s in 1:k_seeds_base
        push!(q, Immune3DWorkItem(0, :BASELINE, :P0, "baseline", 1.0, 0, 1.0, s))
    end

    imm_set = Set(STAGE2_IMMUNE_PARAM_INDICES)
    for r in parsed.rows
        pidx = parse(Int, r["param_idx"])
        (pidx in imm_set) || continue
        mod = Symbol(r["module"])
        par = Symbol(r["param"])
        stc = r["status_code"]
        v0  = Float64(getfield(getfield(dr, mod), par))

        grid_vals = pidx == 86 ? MAC_K50_DAMP_T3D_GRID : Float64[parse(Float64, r["t3d_$(k)"]) for k in 1:6]
        for (gi, vk) in enumerate(grid_vals)
            for s in 1:k_seeds_crn
                push!(q, Immune3DWorkItem(pidx, mod, par, stc, v0, gi, vk, s))
            end
        end
    end
    return q
end

function run_mode_immune_3d_scans!(task_id::Int, num_tasks::Int, out_dir::AbstractString)
    all_q = build_immune_3d_queue()
    my_q  = [all_q[i] for i in task_id:num_tasks:length(all_q)]
    isempty(my_q) && return

    sfx = num_tasks > 1 ? @sprintf("_task%03d", task_id) : ""
    seed_csv = joinpath(out_dir, "immune_3d_seeds$(sfx).csv")
    slc_csv  = joinpath(out_dir, "immune_3d_slices$(sfx).csv")

    ss_cache = Dict{Tuple{Int, Int}, Any}()
    slc_cols = slice_column_names()
    t0 = time()

    open(seed_csv, "w") do io_seed
        open(slc_csv, "w") do io_slc
            wrote_seed = false
            wrote_slc  = false
            for (k_run, item) in enumerate(my_q)
                (time() - t0) > MAX_IDENT_WALL_SEC && break
                ckey = (item.param_idx, item.grid_idx)
                prep = get!(ss_cache, ckey) do
                    patch = item.param_idx == 0 ? NamedTuple() :
                            build_rates_patch([(item.mod, item.param, item.val)])
                    eval_homeostasis_and_ode(patch; run_ode_battery = false)
                end
                prep.homeostasis_viable || continue

                r3d = eval_3d_focus_seed(prep.p_use, prep.u_rest, item.seed; record_slices = true)
                fold_v0 = item.v0 != 0.0 ? item.val / item.v0 : NaN
                prefix = Pair{String, Any}[
                    "param_idx" => item.param_idx,
                    "module" => item.mod,
                    "param" => item.param,
                    "status_code" => item.status_code,
                    "grid_idx" => item.grid_idx,
                    "v0" => item.v0,
                    "val" => item.val,
                    "fold_over_v0" => fold_v0,
                    "homeostasis_viable" => prep.homeostasis_viable,
                ]
                kvs_seed = seed_result_kvs(prefix, r3d)
                !wrote_seed && (write_kv_header(io_seed, kvs_seed); wrote_seed = true)
                write_kv_row(io_seed, kvs_seed)
                flush(io_seed)

                for sl in r3d.slices
                    kvs_slc = Pair{String, Any}[
                        "param_idx" => item.param_idx,
                        "module" => item.mod,
                        "param" => item.param,
                        "grid_idx" => item.grid_idx,
                        "val" => item.val,
                        "seed" => item.seed,
                    ]
                    for (cnm, sval) in zip(slc_cols, sl)
                        push!(kvs_slc, cnm => sval)
                    end
                    !wrote_slc && (write_kv_header(io_slc, kvs_slc); wrote_slc = true)
                    write_kv_row(io_slc, kvs_slc)
                end
                flush(io_slc)

                if k_run % 5 == 0 || k_run == length(my_q)
                    println("[immune_3d_scans] task $(task_id): $(k_run)/$(length(my_q)) done")
                    flush(stdout)
                end
            end
        end
    end
end

# ==============================================================================
# Mode 4: 24-vector J_prof = 0 predictive ensemble (288 small3d + 192 full800)
# ==============================================================================

struct EnsembleMember
    vec_id::Int
    label::String
    source_axis::Int
    source_param::String
    source_fold::Float64
    max_param_fold::Float64
    pairs::Vector{Tuple{Symbol, Symbol, Float64}}
end

struct EnsembleWorkItem
    member::EnsembleMember
    domain_kind::Symbol
    seed::Int
end

function load_ensemble_members(
    manifest_path::AbstractString = joinpath(SEC23_MANIFESTS_DIR, "identifiability_24ensemble_manifest.csv"),
)
    parsed = parse_csv_simple(manifest_path)
    meta_cols = Set(["vec_id", "label", "source_axis", "source_param", "source_fold", "max_param_fold"])
    param_cols = manifest_parameter_columns(parsed.header, meta_cols)
    dr = default_rates()

    members = EnsembleMember[]
    for r in parsed.rows
        vid = parse(Int, r["vec_id"])
        lbl = r["label"]
        sax = parse(Int, r["source_axis"])
        spr = r["source_param"]
        sfd = parse(Float64, r["source_fold"])
        mfd = parse(Float64, r["max_param_fold"])

        pairs = Tuple{Symbol, Symbol, Float64}[]
        if lbl != "baseline"
            for (cn, ms, ps) in param_cols
                v_csv = parse(Float64, r[cn])
                v_def = Float64(getfield(getfield(dr, ms), ps))
                if abs(v_csv - v_def) > 1.0e-6 * max(1.0, abs(v_def))
                    push!(pairs, (ms, ps, v_csv))
                    if ms === :signaling && ps === :k_stat2_act_ifnar
                        push!(pairs, (:signaling, :k_stat2_act_ifnlr, v_csv / 3.0))
                    end
                end
            end
        end
        push!(members, EnsembleMember(vid, lbl, sax, spr, sfd, mfd, pairs))
    end
    return members
end

"""
    build_predictive_ensemble_queue(manifest_path) -> Vector{EnsembleWorkItem}

Build the 480-run 3D predictive identifiability queue across all 24 `J_prof = 0` parameter
vectors (`12` seeds on `150 x 150 x 300 um^3` MOI = 2 [`288` runs] + `8` seeds on
`800 x 800 x 400 um^3` 55 FFU [`192` runs]).
"""
function build_predictive_ensemble_queue(
    manifest_path::AbstractString = joinpath(SEC23_MANIFESTS_DIR, "identifiability_24ensemble_manifest.csv");
    k_small3d::Int = 12,
    k_full800::Int = 8,
)
    members = load_ensemble_members(manifest_path)
    q = EnsembleWorkItem[]
    sizehint!(q, length(members) * (k_small3d + k_full800))
    for mem in members
        for s in 1:k_small3d
            push!(q, EnsembleWorkItem(mem, :small3d, s))
        end
        for s in 1:k_full800
            push!(q, EnsembleWorkItem(mem, :full800, s))
        end
    end
    return q
end

function run_full800_lowdose_seed(p_use, u_rest::Vector{Float64}, seed::Int)
    t0 = time()
    m = initialize_model(u_rest, p_use; domain = (800.0, 800.0, 400.0),
                         stroma_height = 270.0, seed = seed)
    Lx, Ly, _ = m.domain
    cx, cy = Lx / 2.0, Ly / 2.0
    inoc = inoculate_aerosol_pellicle!(
        m, p_use;
        challenge_ffu = 55.0,
        center_xy = (cx, cy),
        spread_radius = 25.0,
        condition_on_establishment = true,
    )

    iv = state_index(p_use, "virus.vRNA")
    vmin = Float64(p_use.rates.virus.K50_vrna_rep)
    iz_stroma = stroma_z_slices(m)
    buf = Float32[]

    rem_steps = round(Int, 120.0 / m.dt_abm)
    peak_stroma_damp_p95 = 0.0
    peak_stroma_tnf_mean = 0.0
    auc_v = 0.0

    for st in 1:rem_steps
        model_step!(m, p_use)
        auc_v += Float64(mean(m.pde_fields.V)) * m.dt_abm
        if st % 5 == 0
            _, dp95 = stroma_field_mean_and_p95!(buf, m.pde_fields.DAMP, iz_stroma)
            dp95 > peak_stroma_damp_p95 && (peak_stroma_damp_p95 = dp95)
            tm, _ = stroma_field_mean_and_p95!(buf, m.pde_fields.TNF, iz_stroma)
            tm > peak_stroma_tnf_mean && (peak_stroma_tnf_mean = tm)
        end
    end

    att = death_attribution(m, vmin)
    inf_radii = Float64[]
    for a in m.epi_agents
        if a.life == TSC.Alive
            if a.solve_ode && m.ode_matrix[iv, a.ode_slot] >= vmin
                push!(inf_radii, hypot(a.pos[1] - cx, a.pos[2] - cy))
            end
        elseif a.deathMode != TSC.NoDeath
            (a.V_at_death >= vmin) && push!(inf_radii, hypot(a.pos[1] - cx, a.pos[2] - cy))
        end
    end
    sort!(inf_radii)
    r90_inf = isempty(inf_radii) ? 0.0 :
              inf_radii[clamp(ceil(Int, 0.90 * length(inf_radii)), 1, length(inf_radii))]

    return (
        used_seed = seed,
        entries_6h = inoc.n_infected_cells,
        n_dead = att.n_total,
        n_necr_inf = att.counts[(TSC.NecroptosisMode, true)],
        n_necr_bys = att.counts[(TSC.NecroptosisMode, false)],
        n_apop_inf = att.counts[(TSC.ApoptosisMode, true)],
        n_apop_bys = att.counts[(TSC.ApoptosisMode, false)],
        n_pyro_tot = att.n_pyroptosis,
        r90_inf_um = r90_inf,
        peak_stroma_damp_p95 = peak_stroma_damp_p95,
        peak_stroma_tnf_pm = peak_stroma_tnf_mean * 1000.0,
        auc_v = auc_v,
        wall_s = time() - t0,
    )
end

function run_mode_predictive_ensemble!(task_id::Int, num_tasks::Int, out_dir::AbstractString)
    all_q = build_predictive_ensemble_queue()
    my_q  = [all_q[i] for i in task_id:num_tasks:length(all_q)]
    isempty(my_q) && return

    sfx = num_tasks > 1 ? @sprintf("_task%03d", task_id) : ""
    sm_csv = joinpath(out_dir, "ensemble_small3d_seeds$(sfx).csv")
    fl_csv = joinpath(out_dir, "ensemble_full800_seeds$(sfx).csv")

    prep_cache = Dict{Int, Any}()
    t0 = time()

    open(sm_csv, "w") do io_sm
        open(fl_csv, "w") do io_fl
            wrote_sm = false
            wrote_fl = false
            for (k_run, item) in enumerate(my_q)
                (time() - t0) > MAX_IDENT_WALL_SEC && break
                mem = item.member
                prep = get!(prep_cache, mem.vec_id) do
                    eval_homeostasis_and_ode(build_rates_patch(mem.pairs); run_ode_battery = false)
                end
                prep.homeostasis_viable || error("Ensemble vector $(mem.vec_id) violated resting homeostasis")

                if item.domain_kind === :small3d
                    r3d = eval_3d_focus_seed(prep.p_use, prep.u_rest, item.seed; record_slices = false)
                    kvs = Pair{String, Any}[
                        "vec_id" => mem.vec_id, "label" => mem.label, "seed" => item.seed,
                        "n_dead" => r3d.n_deaths, "surv_pct" => 100.0 * r3d.survival_frac_120h,
                        "n_necr_inf" => r3d.n_necro_inf, "n_necr_bys" => r3d.n_necro_byst,
                        "n_apop_inf" => r3d.n_apo_inf, "n_apop_bys" => r3d.n_apo_byst,
                        "n_pyro_tot" => r3d.n_pyroptosis,
                        "auc_v" => r3d.auc_val[:V], "peak_damp_str_p95" => r3d.stroma_damp_p95_peak,
                        "peak_v_time" => r3d.v_mean_peak_t,
                        "p_inf_necr" => r3d.p_inf_necro,
                        "p_inf_apop" => r3d.p_inf_apo,
                        "perm_classes" => r3d.perm_low,
                        "damp_inflamed" => r3d.peak_val[:DAMP],
                        "ifn2_onset" => r3d.ifng_onset_d,
                        "neu_dens" => r3d.neu_na_96,
                        "mac_onset" => r3d.mac_onset_h,
                        "mac_peak" => r3d.mac_peak_h,
                        "nk_onset" => r3d.nk_onset_h,
                        "nk_peak" => r3d.nk_peak_h,
                        "arr_order" => r3d.order_ok,
                        "t3d_gates_pass" => r3d.t3d_gates_pass,
                        "t3d_sum_miss" => r3d.t3d_sum_miss,
                        "t3d_worst_gate" => r3d.t3d_worst_gate,
                        "wall_s" => r3d.wall_s,
                    ]
                    !wrote_sm && (write_kv_header(io_sm, kvs); wrote_sm = true)
                    write_kv_row(io_sm, kvs)
                    flush(io_sm)
                else
                    rf = run_full800_lowdose_seed(prep.p_use, prep.u_rest, item.seed)
                    kvs_f = Pair{String, Any}[
                        "vec_id" => mem.vec_id, "label" => mem.label, "seed_idx" => item.seed,
                        "used_seed" => rf.used_seed, "entries_6h" => rf.entries_6h,
                        "n_dead" => rf.n_dead,
                        "n_necr_inf" => rf.n_necr_inf, "n_necr_bys" => rf.n_necr_bys,
                        "n_apop_inf" => rf.n_apop_inf, "n_apop_bys" => rf.n_apop_bys,
                        "n_pyro_tot" => rf.n_pyro_tot,
                        "r90_inf_um" => rf.r90_inf_um,
                        "peak_stroma_damp_p95" => rf.peak_stroma_damp_p95,
                        "peak_stroma_tnf_pm" => rf.peak_stroma_tnf_pm,
                        "auc_v" => rf.auc_v, "wall_s" => rf.wall_s,
                    ]
                    !wrote_fl && (write_kv_header(io_fl, kvs_f); wrote_fl = true)
                    write_kv_row(io_fl, kvs_f)
                    flush(io_fl)
                end

                if k_run % 4 == 0 || k_run == length(my_q)
                    println("[predictive_ensemble] task $(task_id): $(k_run)/$(length(my_q)) done")
                    flush(stdout)
                end
            end
        end
    end
end

# ==============================================================================
# Unified CLI / SLURM-array entry point
# ==============================================================================

function main_identifiability!()
    if length(ARGS) >= 4 && ARGS[1] == "--jac-worker"
        run_jacobian_worker!(parse(Int, ARGS[2]), parse(Int, ARGS[3]), ARGS[4])
        return nothing
    end

    mode      = resolve_analysis_mode(; default = "all")
    task_id   = resolve_task_id(; default = 1)
    num_tasks = resolve_num_tasks(; default = 1)
    out_dir   = resolve_output_dir(SEC23_SUBDIR)

    println("=== SEC 2.3 IDENTIFIABILITY RUNNER | mode=$(mode) | task=$(task_id)/$(num_tasks) | out=$(out_dir) ===")
    flush(stdout)

    if mode == "build_jacobian"
        jac_dir = parse_cli_option(ARGS, "jacobian-dir"; default = out_dir)
        n_wrk   = max(1, min(16, div(Threads.nthreads(), 2)))
        thr_wrk = max(1, div(Threads.nthreads(), n_wrk))
        build_sensitivity_jacobian!(jac_dir, @__FILE__; n_wrk = n_wrk, thr_per_wrk = thr_wrk)
    elseif mode == "reopt_profiles"
        run_mode_reopt_profiles!(task_id, num_tasks, out_dir)
    elseif mode == "halton_audit"
        run_mode_halton_audit!(task_id, num_tasks, out_dir)
    elseif mode == "immune_3d_scans"
        run_mode_immune_3d_scans!(task_id, num_tasks, out_dir)
    elseif mode == "predictive_ensemble"
        run_mode_predictive_ensemble!(task_id, num_tasks, out_dir)
    elseif mode == "all"
        run_mode_reopt_profiles!(task_id, num_tasks, out_dir)
        run_mode_halton_audit!(task_id, num_tasks, out_dir)
        run_mode_immune_3d_scans!(task_id, num_tasks, out_dir)
        run_mode_predictive_ensemble!(task_id, num_tasks, out_dir)
    else
        error("Unsupported mode '$(mode)'. Expected one of: reopt_profiles, halton_audit, immune_3d_scans, predictive_ensemble, build_jacobian, all")
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main_identifiability!()
end
