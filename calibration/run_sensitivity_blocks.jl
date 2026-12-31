# Stage 1 local 1.3-fold perturbation sensitivity screening across all 83
# intracellular calibrated parameters (`STAGE1_FREE_PARAMETERS`).
#
# Evaluates upward (`min(v0 * 1.3, b_max)`) and downward (`max(v0 / 1.3, b_min)`)
# perturbations against `STAGE1_BENCHMARKS` and records sparse parameter-benchmark
# couplings (`rel > 1e-4` or qualitative finiteness switch) used to partition
# sensitive parameters into independent calibration blocks (`FIT_BLOCKS`).
#
# Usage:
#   julia --project=. calibration/run_sensitivity_blocks.jl
#   CLUSTER_TASK_ID=1 CLUSTER_RESULTS_DIR=out julia --project=. calibration/run_sensitivity_blocks.jl

include(joinpath(@__DIR__, "calibration_benchmarks.jl"))

const NTASKS = parse(Int, get(ENV, "SENS_NTASKS", "24"))
const TASK   = parse(Int, get(ENV, "CLUSTER_TASK_ID", "1"))
const OUTDIR = get(ENV, "CLUSTER_RESULTS_DIR", mktempdir())

const STEP  = 1.3
const NOISE = 1e-4

let bad = [(g, n) for (g, n, k) in STAGE1_FREE_PARAMETERS if k === :stub && limit_box(g, n) !== nothing]
    isempty(bad) || error("Direct Limit constraints found on :stub parameters: $bad")
end

one_override(group::Symbol, name::Symbol, v::Float64) =
    NamedTuple{(group,)}((NamedTuple{(name,)}((v,)),))

function rows_with(ov::NamedTuple)
    set_overrides!(ov)
    return eval_battery(STAGE1_BENCHMARKS, PROTOCOLS).rows
end

function run_sensitivity_screening()
    mkpath(OUTDIR)
    mine = [STAGE1_FREE_PARAMETERS[i] for i in TASK:NTASKS:length(STAGE1_FREE_PARAMETERS)]

    println("="^96)
    println("  STAGE 1 SENSITIVITY SCREENING: task $TASK of $NTASKS ($(length(mine)) parameters)")
    println("="^96)

    t0 = time()
    base = rows_with(NamedTuple())
    p_base = P0
    @printf("  Baseline run: %d Stage 1 benchmarks evaluated in %.1f s\n", length(base), time() - t0)

    value_of_base(group::Symbol, name::Symbol) =
        Float64(getproperty(getproperty(p_base.rates, group), name))

    if TASK == 1
        open(joinpath(OUTDIR, "baseline.csv"), "w") do io
            println(io, "obs_id,pathway_group,role,model_val,lo,hi,log_miss,error")
            for s in base
                @printf(io, "%s,%s,%s,%.8g,%.8g,%.8g,%.6g,%s\n",
                        _csv_cell(s.id), _csv_cell(s.group), String(s.role),
                        s.value, s.lo, s.hi, miss(s), _csv_cell(s.err))
            end
        end
    end

    out_path = joinpath(OUTDIR, "sens_task_$(TASK).csv")
    open(out_path, "w") do out
        println(out, "module_code,parameter_id,v0,lo,hi,direction,v_perturbed,obs_id,base_value,new_value,rel_shift,elasticity,miss_before,miss_after")
        for (g, n, kind) in mine
            bd = search_box(g, n, kind)
            if bd === nothing
                println("  $g.$n ($kind) — missing search bounds, skipping")
                continue
            end
            lo, hi = bd
            v0 = value_of_base(g, n)
            if v0 == 0.0 && hi <= 0.0
                println("  $g.$n — zero value at zero upper bound, skipping")
                continue
            end
            trials = v0 == 0.0 ? [("up", 0.1 * hi)] :
                     [("up", min(v0 * STEP, hi)), ("down", max(v0 / STEP, lo))]
            for (dir, v) in trials
                v == v0 && continue
                t1 = time()
                rows = rows_with(one_override(g, n, v))
                nresp = 0
                for (b, s) in zip(base, rows)
                    den = max(abs(b.value), 1e-12)
                    rel = abs(s.value - b.value) / den
                    changed = (isfinite(b.value) != isfinite(s.value)) ||
                              (isempty(b.err) != isempty(s.err)) ||
                              (isfinite(rel) && rel > NOISE)
                    changed || continue
                    nresp += 1
                    elast = (isfinite(rel) && v0 > 0.0) ? rel * (v0 / abs(v - v0)) : Inf
                    @printf(out, "%s,%s,%.8g,%.8g,%.8g,%s,%.8g,%s,%.8g,%.8g,%.6g,%.6g,%.6g,%.6g\n",
                            g, n, v0, lo, hi, dir, v, _csv_cell(b.id),
                            b.value, s.value, rel, elast, miss(b), miss(s))
                end
                flush(out)
                @printf("  %-15s %-32s %-5s %10.4g -> %-10.4g responses=%3d (%.1f s)\n",
                        g, n, dir, v0, v, nresp, time() - t1)
            end
        end
    end

    set_overrides!(NamedTuple())
    @printf("\n  Completed in %.1f s. Wrote results to %s\n", time() - t0, OUTDIR)
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_sensitivity_screening()
end
