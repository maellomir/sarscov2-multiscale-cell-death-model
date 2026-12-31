# Standalone executable runner for Manuscript Validation Scenarios V1 through V6.
#
# Evaluates all 39 held-out quantitative validation intervals plus 3D mucosal
# diagnostic readouts with zero parameter refitting (`OVERRIDES = NamedTuple()`),
# prints a scenario-by-scenario summary table, and exports standardized CSV results.
#
# Usage:
#   julia --project=. validation/run_validation_suite.jl
#   julia --project=. validation/run_validation_suite.jl --scale=intracellular
#   julia --project=. validation/run_validation_suite.jl --scenarios=V1,V2,V3,V4,V5,V6

include(joinpath(@__DIR__, "validation_benchmarks.jl"))

function _parse_validation_cli(args::Vector{String})
    scenarios = nothing
    scale_filter = :all
    default_out = haskey(ENV, "CLUSTER_RESULTS_DIR") ?
        joinpath(ENV["CLUSTER_RESULTS_DIR"], "validation_suite_eval.csv") :
        joinpath(@__DIR__, "..", "results", "02_calibration_and_validation", "validation_suite_eval.csv")
    out_csv = default_out

    for arg in args
        if startswith(arg, "--scenarios=")
            scenarios = Set(strip.(split(arg[length("--scenarios=") + 1:end], ',')))
        elseif startswith(arg, "--scale=")
            scale_filter = Symbol(strip(arg[length("--scale=") + 1:end]))
        elseif startswith(arg, "--out=")
            out_csv = strip(arg[length("--out=") + 1:end])
        end
    end
    return (scenarios = scenarios, scale_filter = scale_filter, out_csv = out_csv)
end

function run_validation_suite(args::Vector{String} = ARGS)
    opts = _parse_validation_cli(args)
    set_overrides!(NamedTuple())

    selected = Obs[
        e for e in VALIDATION_BENCHMARKS
        if (opts.scenarios === nothing || e.scenario in opts.scenarios || e.scenario == "DIAG") &&
           (opts.scale_filter === :all || e.scale === opts.scale_filter)
    ]
    isempty(selected) && error("No validation benchmarks matched the requested filter.")

    t0 = time()
    res = run_battery(selected, PROTOCOLS;
                      title = "INDEPENDENT MODEL VALIDATION SUITE (SCENARIOS V1-V6, ZERO REFITTING)")

    println("\n  SCENARIO BREAKDOWN (QUANTITATIVE BENCHMARKS):")
    @printf("  %-8s %8s %8s %12s\n", "scenario", "pass", "total", "sum_log_miss")
    println("  " * "-"^42)
    for sc in ("V1", "V2", "V3", "V4", "V5", "V6")
        sc_rows = [s for s in res.rows if s.scenario == sc && !isnan(s.lo)]
        isempty(sc_rows) && continue
        n_pass = count(inside, sc_rows)
        s_miss = sum(miss(s) for s in sc_rows)
        @printf("  %-8s %8d %8d %12.6g\n", sc, n_pass, length(sc_rows), s_miss)
    end
    println("  " * "-"^42)

    out_path = export_benchmarks_csv(opts.out_csv, res.rows)
    @printf("\n  Completed in %.1f s. Wrote standardized CSV to %s\n", time() - t0, out_path)
    return res
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_validation_suite()
end
