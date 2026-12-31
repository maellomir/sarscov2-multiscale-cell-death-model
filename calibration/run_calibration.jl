# Unified two-stage sequential model calibration pipeline:
#   - Stage 1 (`--stage=stage1`): Block coordinate descent across decoupled
#     intracellular sensitivity blocks (`FIT_BLOCKS`) using lexicographic
#     `(hit_count, sum_log_miss)` ranking with refinement steps `(2.0, 1.4, 1.15, 1.05)`.
#   - Stage 2 (`--stage=stage2`): With all intracellular constants frozen,
#     calibration of the 4 uninfected spatial transport and cooperativity
#     parameters (`k_cgamp_gj`, `k_cxcl10_coop_nfkb`, `C_hs_ecm`, `D_cxcl10`)
#     against uninfected cGAMP wave speed, stromal chemokine decay lengths,
#     and cellular CXCL10 secretion ratios.
#   - Verification (`--stage=verify`): Evaluates all 75 quantitative `:calib`
#     intervals, 9 uninfected resting baselines, and 101 parameter/ratio constraints.
#
# Zero held-out validation (`:valid`) benchmarks or 3D infected mucosal runs
# with leukocyte recruitment enter either stage.
#
# Usage:
#   julia --project=. calibration/run_calibration.jl --stage=all
#   julia --project=. calibration/run_calibration.jl --stage=verify
#   CLUSTER_TASK_ID=1 julia --project=. calibration/run_calibration.jl --stage=stage1

include(joinpath(@__DIR__, "calibration_benchmarks.jl"))

using Random

const FREE_KIND = Dict{Tuple{Symbol, Symbol}, Symbol}(
    (e.module_key, e.param) => e.kind for e in FREE_PARAMETERS
)

const NTASKS = parse(Int, get(ENV, "CALIB_NTASKS", haskey(ENV, "CLUSTER_TASK_ID") ? string(length(FIT_BLOCKS)) : "1"))
const TASK   = parse(Int, get(ENV, "CLUSTER_TASK_ID", "1"))
const OUTDIR = get(ENV, "CLUSTER_RESULTS_DIR", mktempdir())

const GRID   = 60
const REFINE = (2.0, 1.4, 1.15, 1.05)

value_of(p, g::Symbol, n::Symbol) = Float64(getproperty(getproperty(p.rates, g), n))

"""Construct nested `NamedTuple` rate overrides from `(module, param)` pairs and candidate values."""
function build_overrides(params::Vector{Tuple{Symbol, Symbol}}, vals::Vector{Float64})
    groups = unique(first.(params))
    per_group = Any[]
    for g in groups
        names = Symbol[]
        vs = Float64[]
        for (j, (g2, n)) in enumerate(params)
            g2 === g || continue
            push!(names, n)
            push!(vs, vals[j])
        end
        push!(per_group, NamedTuple{Tuple(names)}(Tuple(vs)))
    end
    return NamedTuple{Tuple(groups)}(Tuple(per_group))
end

"""Logarithmic axis bounds `[log(lo_eff), log(hi)]`, mapping `lo == 0` to `hi * 1e-4`."""
function axis_scale(lo::Float64, hi::Float64)
    l = lo > 0 ? lo : hi * 1e-4
    return (log(l), log(hi))
end

unlog(x::Float64) = exp(x)

const SCORE_BETTER = (a, b) -> a.hit > b.hit || (a.hit == b.hit && a.miss < b.miss)

"""Lexicographic calibration score `(hit, miss)` strictly excluding any `:valid` observables."""
function score_calibration(rows::Vector{Scored})
    hit = 0
    tot = 0.0
    for s in rows
        s.role === :valid && continue
        inside(s) && (hit += 1)
        tot += miss(s)
    end
    return (hit = hit, miss = tot)
end

# --- Stage 1: Decoupled intracellular block calibration -----------------------

function run_stage1_calibration(out_dir::AbstractString)
    mkpath(out_dir)
    println("="^100)
    println("  STAGE 1 INTRACELLULAR CALIBRATION: task $TASK of $NTASKS ($(length(FIT_BLOCKS)) blocks total)")
    println("="^100)

    param_csv = open(joinpath(out_dir, "stage1_fit_params_task_$(TASK).csv"), "w")
    println(param_csv, "block_idx,block_id,method,module_code,parameter_id,v0,v_fit,lo,hi")
    bench_csv = open(joinpath(out_dir, "stage1_fit_benchmarks_task_$(TASK).csv"), "w")
    println(bench_csv, "block_idx,block_id,obs_id,role,value_before,value_after,lo,hi,miss_before,miss_after,status")

    accum_params = Tuple{Symbol, Symbol}[]
    accum_vals   = Float64[]

    for bi in TASK:NTASKS:length(FIT_BLOCKS)
        blk = FIT_BLOCKS[bi]
        axes = Tuple{Symbol, Symbol, Symbol}[]
        for (g, n, _) in blk.params
            k = get(FREE_KIND, (g, n), nothing)
            if k === nothing
                println("  block $bi ($(blk.id)): $g.$n is fixed, skipping")
            elseif search_box(g, n, k) === nothing
                println("  block $bi ($(blk.id)): $g.$n ($k) has no search bounds, skipping")
            else
                push!(axes, (g, n, k))
            end
        end
        isempty(axes) && continue

        params = Tuple{Symbol, Symbol}[(g, n) for (g, n, _) in axes]
        lohi   = Tuple{Float64, Float64}[search_box(g, n, k) for (g, n, k) in axes]
        ids    = Set(blk.rows)
        entries = Obs[e for e in STAGE1_BENCHMARKS if e.id in ids]
        isempty(entries) && continue

        set_overrides!(isempty(accum_params) ? NamedTuple() : build_overrides(accum_params, accum_vals))
        v0 = Float64[value_of(P0, g, n) for (g, n) in params]
        base_rows = eval_battery(entries, PROTOCOLS).rows
        rel = relevant_limits(params)

        evals = Ref(0)
        function try_point(vals::Vector{Float64})
            set_overrides!(build_overrides(vcat(accum_params, params), vcat(accum_vals, vals)))
            rows = eval_battery(entries, PROTOCOLS).rows
            s = score_calibration(rows)
            if !isempty(rel)
                ls = score_calibration(eval_limits(rel, P0))
                s = (hit = s.hit + ls.hit, miss = s.miss + ls.miss)
            end
            evals[] += 1
            return (s = s, rows = rows)
        end

        base = try_point(v0).s
        best = base
        n_targets = count(e -> e.role !== :valid && has_measure(e.expected), entries) + length(rel)
        @printf("\n  block %d (%s): %d axes, %d benchmarks, baseline hits %d / %d, log_miss = %.4g\n",
                bi, blk.id, length(params), length(entries), base.hit, n_targets, base.miss)

        best_vals = copy(v0)
        best_rows = base_rows
        t0 = time()

        if length(params) <= 2
            if length(params) == 1
                a, b = axis_scale(lohi[1]...)
                for k in 0:GRID
                    v = unlog(a + (b - a) * k / GRID)
                    r = try_point([v])
                    SCORE_BETTER(r.s, best) && (best = r.s; best_vals = [v]; best_rows = r.rows)
                end
            else
                a1, b1 = axis_scale(lohi[1]...)
                a2, b2 = axis_scale(lohi[2]...)
                g2 = max(8, GRID ÷ 3)
                for i in 0:g2, j in 0:g2
                    vals = [unlog(a1 + (b1 - a1) * i / g2), unlog(a2 + (b2 - a2) * j / g2)]
                    r = try_point(vals)
                    SCORE_BETTER(r.s, best) && (best = r.s; best_vals = vals; best_rows = r.rows)
                end
            end
        else
            cur_vals = copy(v0)
            cur = base
            cur_rows = base_rows
            if TASK > 1
                Random.seed!(1000 * bi + TASK)
                cur_vals = Vector{Float64}(undef, length(params))
                for j in eachindex(params)
                    a, b = axis_scale(lohi[j]...)
                    cur_vals[j] = unlog(a + (b - a) * rand())
                end
                r = try_point(cur_vals)
                cur = r.s
                cur_rows = r.rows
            end
            for f in REFINE
                improved = true
                while improved
                    improved = false
                    for j in eachindex(params)
                        lo, hi = lohi[j]
                        for v in (min(cur_vals[j] * f, hi), max(cur_vals[j] / f, lo))
                            v == cur_vals[j] && continue
                            trial = copy(cur_vals)
                            trial[j] = v
                            r = try_point(trial)
                            if SCORE_BETTER(r.s, cur)
                                cur = r.s
                                cur_vals = trial
                                cur_rows = r.rows
                                improved = true
                            end
                        end
                    end
                end
            end
            if SCORE_BETTER(cur, best)
                best = cur
                best_vals = cur_vals
                best_rows = cur_rows
            end
        end

        @printf("  -> best hits = %d / %d, log_miss = %.4g, evaluations = %d (%.1f s)\n",
                best.hit, n_targets, best.miss, evals[], time() - t0)
        method_str = length(params) <= 2 ? "grid_scan" : "coord_descent"
        for (j, (g, n)) in enumerate(params)
            changed = best_vals[j] != v0[j]
            @printf("     %-15s %-32s %12.5g -> %-12.5g %s\n",
                    g, n, v0[j], best_vals[j], changed ? "" : "(unchanged)")
            @printf(param_csv, "%d,%s,%s,%s,%s,%.8g,%.8g,%.8g,%.8g\n",
                    bi, blk.id, method_str, g, n, v0[j], best_vals[j], lohi[j][1], lohi[j][2])
        end
        for (e, b, s) in zip(entries, base_rows, best_rows)
            status = inside(s) ? "PASS" : "FAIL"
            @printf(bench_csv, "%d,%s,%s,%s,%.8g,%.8g,%.8g,%.8g,%.6g,%.6g,%s\n",
                    bi, blk.id, _csv_cell(e.id), String(e.role),
                    b.value, s.value, s.lo, s.hi, miss(b), miss(s), status)
            has_measure(e.expected) || continue
            @printf("     %-38s %10.4g -> %-10.4g  target %.4g .. %.4g  %s\n",
                    short_id(e.id), b.value, s.value, s.lo, s.hi, status)
        end
        append!(accum_params, params)
        append!(accum_vals, best_vals)
        flush(param_csv)
        flush(bench_csv)
    end

    close(param_csv)
    close(bench_csv)
    set_overrides!(NamedTuple())
    return (params = accum_params, vals = accum_vals)
end

# --- Stage 2: Uninfected spatial transport & cooperativity calibration --------

function run_stage2_transport_calibration(out_dir::AbstractString;
                                          base_params::Vector{Tuple{Symbol, Symbol}} = Tuple{Symbol, Symbol}[],
                                          base_vals::Vector{Float64} = Float64[])
    mkpath(out_dir)
    println("\n" * "="^100)
    println("  STAGE 2 UNINFECTED SPATIAL TRANSPORT CALIBRATION (INTRACELLULAR PARAMETERS FROZEN)")
    println("="^100)

    params = Tuple{Symbol, Symbol}[(g, n) for (g, n, _) in STAGE2_TRANSPORT_PARAMETERS]
    lohi   = Tuple{Float64, Float64}[FIT_BOX[(g, n)] for (g, n) in params]

    cxcl10_ids = Set(["cxcl10_ratio_ifn_ii_vs_virus", "cxcl10_residual_ifnar_block", "cxcl10_residual_no_stat1"])
    stage2_entries = vcat(
        STAGE2_TRANSPORT_BENCHMARKS,
        Obs[e for e in STAGE1_CELLULAR_BENCHMARKS if e.id in cxcl10_ids],
    )

    set_overrides!(isempty(base_params) ? NamedTuple() : build_overrides(base_params, base_vals))
    v0 = Float64[value_of(P0, g, n) for (g, n) in params]

    evals = Ref(0)
    function try_stage2(vals::Vector{Float64})
        set_overrides!(build_overrides(vcat(base_params, params), vcat(base_vals, vals)))
        rows = eval_battery(stage2_entries, PROTOCOLS).rows
        evals[] += 1
        return (s = score_calibration(rows), rows = rows)
    end

    t0 = time()
    base_res = try_stage2(v0)
    cur_vals = copy(v0)
    cur_s    = base_res.s
    cur_rows = base_res.rows

    for f in REFINE
        improved = true
        while improved
            improved = false
            for j in eachindex(params)
                lo, hi = lohi[j]
                for v in (min(cur_vals[j] * f, hi), max(cur_vals[j] / f, lo))
                    v == cur_vals[j] && continue
                    trial = copy(cur_vals)
                    trial[j] = v
                    r = try_stage2(trial)
                    if SCORE_BETTER(r.s, cur_s)
                        cur_s = r.s
                        cur_vals = trial
                        cur_rows = r.rows
                        improved = true
                    end
                end
            end
        end
    end

    @printf("  Stage 2 result: hits = %d / %d, log_miss = %.4g, evaluations = %d (%.1f s)\n",
            cur_s.hit, length(stage2_entries), cur_s.miss, evals[], time() - t0)

    out_csv = joinpath(out_dir, "stage2_fit_transport.csv")
    open(out_csv, "w") do io
        println(io, "module_code,parameter_id,v0,v_fit,lo,hi")
        for (j, (g, n)) in enumerate(params)
            @printf("     %-15s %-32s %12.5g -> %-12.5g\n", g, n, v0[j], cur_vals[j])
            @printf(io, "%s,%s,%.8g,%.8g,%.8g,%.8g\n",
                    g, n, v0[j], cur_vals[j], lohi[j][1], lohi[j][2])
        end
    end
    export_benchmarks_csv(joinpath(out_dir, "stage2_transport_benchmarks.csv"), cur_rows)
    set_overrides!(NamedTuple())
end

# --- Verification of calibrated baseline across all 75 + 9 + 101 constraints --

function run_calibration_verification(out_dir::AbstractString)
    mkpath(out_dir)
    set_overrides!(NamedTuple())

    thr = commitment_thresholds(U_REST, P0)
    r_apop  = U_REST[state_index(P0, "apoptosis.proteolysis")] / max(thr.apoptotic, 1.0e-12)
    r_lytic = U_REST[state_index(P0, "stress.membrane_damage")] / max(thr.lytic, 1.0e-12)
    @printf("\n  Resting cellular homeostasis check: r_apop = %.4g (<0.05), r_lytic = %.4g (<0.05) -> %s\n",
            r_apop, r_lytic, (r_apop < 0.05 && r_lytic < 0.05) ? "PASS" : "FAIL")

    lim_res = run_limits(PARAMETER_LIMITS, P0)
    cal_res = run_battery(vcat(CALIBRATION_QUANTITATIVE_BENCHMARKS, RESTING_BASELINE_BENCHMARKS),
                          PROTOCOLS;
                          title = "CALIBRATION SUITE VERIFICATION (75 QUANTITATIVE + 9 RESTING BASELINES)")
    export_benchmarks_csv(joinpath(out_dir, "calibration_suite_eval.csv"), cal_res.rows)
    return (limits = lim_res, calibration = cal_res)
end

function main(args::Vector{String} = ARGS)
    stage = get(ENV, "CALIBRATION_STAGE", haskey(ENV, "CLUSTER_TASK_ID") ? "stage1" : "all")
    out_dir = OUTDIR
    for arg in args
        if startswith(arg, "--stage=")
            stage = strip(arg[length("--stage=") + 1:end])
        elseif startswith(arg, "--out-dir=")
            out_dir = strip(arg[length("--out-dir=") + 1:end])
        end
    end

    if stage == "stage1"
        run_stage1_calibration(out_dir)
    elseif stage == "stage2"
        run_stage2_transport_calibration(out_dir)
    elseif stage == "verify"
        run_calibration_verification(out_dir)
    elseif stage == "all"
        s1 = run_stage1_calibration(out_dir)
        if TASK == 1
            run_stage2_transport_calibration(out_dir; base_params = s1.params, base_vals = s1.vals)
        end
    else
        error("Unknown calibration stage '$stage' (expected all, stage1, stage2, or verify)")
    end
    println("\n  Calibration outputs saved to $out_dir")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
