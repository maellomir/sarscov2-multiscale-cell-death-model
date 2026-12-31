# Unified CLI and SLURM-array simulation runner for Section 2.4 (Pathway perturbations,
# double-knockout epistasis, combination surfaces, and therapeutic timing; 1,354 conditions,
# 6,755 runs on the 800 x 800 x 400 um^3 mucosal domain).
#
# Examples:
#   julia --project=. analyses/04_perturbations_and_therapy/run_perturbations_and_timing.jl --mode=manifest
#   julia --project=. analyses/04_perturbations_and_therapy/run_perturbations_and_timing.jl --task-id=1 --num-tasks=320
#   julia --project=. analyses/04_perturbations_and_therapy/run_perturbations_and_timing.jl --substage=5A_wt,5A_sterile

include(joinpath(@__DIR__, "perturbation_core.jl"))

const PERTURBATION_CONDITIONS = build_perturbation_conditions()

"""
    parse_int_selection(spec) -> Set{Int}

Parse comma-separated integers and `lo:hi` or `lo-hi` ranges into a `Set{Int}`.
"""
function parse_int_selection(spec::AbstractString)
    sel = Set{Int}()
    for raw_tok in split(spec, ',')
        tok = strip(raw_tok)
        isempty(tok) && continue
        if occursin(':', tok)
            parts = split(tok, ':')
            length(parts) == 2 || error("Invalid integer range specification: $tok")
            for k in parse(Int, strip(parts[1])):parse(Int, strip(parts[2]))
                push!(sel, k)
            end
        elseif occursin('-', tok)
            parts = split(tok, '-')
            length(parts) == 2 || error("Invalid integer range specification: $tok")
            for k in parse(Int, strip(parts[1])):parse(Int, strip(parts[2]))
                push!(sel, k)
            end
        else
            push!(sel, parse(Int, tok))
        end
    end
    return sel
end

"""
    select_perturbation_units(conds; cond_id_spec, cond_code_spec, substage_spec, seeds_spec)

Filter `(cond_index, seed)` simulation units according to optional CLI selection criteria.
"""
function select_perturbation_units(conds::Vector{PerturbationCondition};
                                   cond_id_spec::Union{Nothing, String} = nothing,
                                   cond_code_spec::Union{Nothing, String} = nothing,
                                   substage_spec::Union{Nothing, String} = nothing,
                                   seeds_spec::Union{Nothing, String} = nothing)
    id_set = (cond_id_spec !== nothing && !isempty(strip(cond_id_spec))) ?
        parse_int_selection(cond_id_spec) : nothing
    code_set = (cond_code_spec !== nothing && !isempty(strip(cond_code_spec))) ?
        Set{String}(strip(s) for s in split(cond_code_spec, ',') if !isempty(strip(s))) : nothing
    sub_tokens = (substage_spec !== nothing && !isempty(strip(substage_spec))) ?
        String[strip(s) for s in split(substage_spec, ',') if !isempty(strip(s))] : nothing
    seed_set = (seeds_spec !== nothing && !isempty(strip(seeds_spec))) ?
        parse_int_selection(seeds_spec) : nothing

    units = Tuple{Int, Int}[]
    for (idx, c) in enumerate(conds)
        id_set !== nothing && !(c.cond_id in id_set) && continue
        code_set !== nothing && !(c.cond_code in code_set) && continue
        if sub_tokens !== nothing
            matched = any(tok -> c.substage == tok || startswith(c.substage, tok), sub_tokens)
            matched || continue
        end
        for s in 1:c.n_seeds
            seed_set !== nothing && !(s in seed_set) && continue
            push!(units, (idx, s))
        end
    end
    return units
end

"""
    write_conditions_manifest(path, conds)

Write the complete 1,354-row condition table with lowercase `snake_case` headers.
"""
function write_conditions_manifest(path::AbstractString, conds::Vector{PerturbationCondition})
    mkpath(dirname(path))
    open(path, "w") do io
        wrote_hdr = false
        for c in conds
            kvs = Pair{String, Any}[
                "cond_id"   => c.cond_id,
                "substage"  => c.substage,
                "cond_code" => c.cond_code,
                "dose_ffu"  => c.dose_ffu,
                "branch_a"  => c.branch_a,
                "eta_a"     => c.eta_a,
                "branch_b"  => c.branch_b,
                "eta_b"     => c.eta_b,
                "rx_code"   => c.rx_code,
                "t_start_h" => c.t_start_h,
                "sterile"   => c.sterile,
                "n_seeds"   => c.n_seeds,
            ]
            if !wrote_hdr
                write_kv_header(io, kvs; snake_case = true)
                wrote_hdr = true
            end
            write_kv_row(io, kvs)
        end
    end
    return path
end

function run_perturbation_worker!(wrk_id::Int, n_wrk::Int, task_id::Int, num_tasks::Int,
                                  out_dir::AbstractString, units::Vector{Tuple{Int, Int}};
                                  sim_hours::Float64 = 120.0,
                                  seed_filename::Union{Nothing, String} = nothing,
                                  lifetime_filename::Union{Nothing, String} = nothing)
    t_start = time()
    task_u = [units[k] for k in task_id:num_tasks:length(units)]
    my_u   = [task_u[k] for k in wrk_id:n_wrk:length(task_u)]
    isempty(my_u) && return nothing

    base_r = default_rates()
    p_wt = make_params()
    u_wt = Vector{Float64}(resting_state(p_wt))
    prep_cache = Dict{Int, Any}()

    seed_path = joinpath(out_dir, something(seed_filename, "wrk_$(wrk_id)_pert_seeds.csv"))
    life_path = joinpath(out_dir, something(lifetime_filename, "wrk_$(wrk_id)_pert_lifetimes.csv"))

    wrote_seeds = false
    wrote_lifetimes = false
    open(seed_path, "w") do io_s
        open(life_path, "w") do io_t
            for (k_run, (cidx, seed)) in enumerate(my_u)
                (time() - t_start) > MAX_WALL_SEC_24 && break
                c = PERTURBATION_CONDITIONS[cidx]
                prep = get!(prep_cache, cidx) do
                    prepare_perturbation_params(c, base_r, p_wt, u_wt)
                end
                res = evaluate_perturbation_seed(c, prep, seed; sim_hours = sim_hours)
                if !wrote_seeds
                    write_kv_header(io_s, res.kvs; snake_case = true)
                    wrote_seeds = true
                end
                write_kv_row(io_s, res.kvs)
                flush(io_s)

                for (sl, ti, tc, lt, cens, dm, sn) in res.cell_rows
                    kc = Pair{String, Any}[
                        "cond_id"            => c.cond_id,
                        "cond_code"          => c.cond_code,
                        "dose_ffu"           => c.dose_ffu,
                        "seed"               => seed,
                        "slot"               => sl,
                        "t_infect_h"         => ti,
                        "t_commit_h"         => tc,
                        "lifetime_h"         => lt,
                        "censored_120h"      => cens,
                        "death_mode"         => dm,
                        "secondary_necrosis" => sn,
                    ]
                    if !wrote_lifetimes
                        write_kv_header(io_t, kc; snake_case = true)
                        wrote_lifetimes = true
                    end
                    write_kv_row(io_t, kc)
                end
                flush(io_t)
                GC.gc()
                println("[wrk $(wrk_id)] cond=$(c.cond_code) seed=$(seed) done $(k_run)/$(length(my_u)) ($(round((time() - t_start) / 60.0, digits = 1)) min)")
                flush(stdout)
            end
        end
    end
    !wrote_seeds && rm(seed_path; force = true)
    !wrote_lifetimes && rm(life_path; force = true)
    return nothing
end

function merge_worker_csvs!(out_dir::AbstractString, n_wrk::Int, worker_suffix::AbstractString, merged_name::AbstractString)
    merged_path = joinpath(out_dir, merged_name)
    wrote_header = false
    open(merged_path, "w") do io_out
        for w in 1:n_wrk
            wp = joinpath(out_dir, "wrk_$(w)_$(worker_suffix).csv")
            isfile(wp) || continue
            lines = readlines(wp)
            if isempty(lines)
                rm(wp; force = true)
                continue
            end
            if !wrote_header
                println(io_out, lines[1])
                wrote_header = true
            end
            for k in 2:length(lines)
                isempty(strip(lines[k])) || println(io_out, lines[k])
            end
            rm(wp; force = true)
        end
    end
    !wrote_header && rm(merged_path; force = true)
    return nothing
end

function main_perturbations_and_timing()
    cond_id_spec   = parse_cli_option(ARGS, "cond-id")
    cond_code_spec = parse_cli_option(ARGS, "cond-code")
    substage_spec  = parse_cli_option(ARGS, "substage")
    seeds_spec     = parse_cli_option(ARGS, "seeds")
    sim_hours_raw  = parse_cli_option(ARGS, "sim-hours"; default = "120.0")
    sim_hours      = parse(Float64, strip(String(sim_hours_raw)))

    units = select_perturbation_units(PERTURBATION_CONDITIONS;
                                      cond_id_spec = cond_id_spec,
                                      cond_code_spec = cond_code_spec,
                                      substage_spec = substage_spec,
                                      seeds_spec = seeds_spec)

    # Subprocess worker entrypoint
    worker_flag = parse_cli_option(ARGS, "worker-id")
    if worker_flag !== nothing
        wrk_id    = parse(Int, strip(worker_flag))
        n_wrk     = parse(Int, strip(String(parse_cli_option(ARGS, "num-workers"; default = "1"))))
        task_id   = resolve_task_id()
        num_tasks = resolve_num_tasks()
        w_out_dir = abspath(String(parse_cli_option(ARGS, "worker-out-dir")))
        mkpath(w_out_dir)
        run_perturbation_worker!(wrk_id, n_wrk, task_id, num_tasks, w_out_dir, units; sim_hours = sim_hours)
        return nothing
    end

    mode = resolve_analysis_mode(; default = "run")
    dry_run_opt = parse_cli_option(ARGS, "dry-run")
    is_manifest_only = (mode == "manifest" || mode == "dry-run" ||
                        (dry_run_opt !== nothing && lowercase(strip(dry_run_opt)) in ("1", "true", "yes")))

    base_out_dir = resolve_output_dir("04_perturbations_and_therapy")
    if is_manifest_only
        manifest_path = write_conditions_manifest(joinpath(base_out_dir, "perturbation_conditions_manifest.csv"),
                                                  PERTURBATION_CONDITIONS)
        total_units = sum(c.n_seeds for c in PERTURBATION_CONDITIONS)
        println("[04_perturbations_and_therapy] Manifest written to $(manifest_path)")
        println("  Total conditions: $(length(PERTURBATION_CONDITIONS)) | Total runs: $(total_units) | Selected runs: $(length(units))")
        return nothing
    end

    task_id   = resolve_task_id()
    num_tasks = resolve_num_tasks()
    (1 <= task_id <= num_tasks) || error("task_id ($task_id) must lie in 1..num_tasks ($num_tasks)")

    has_cluster_dir = !isempty(strip(get(ENV, "CLUSTER_RESULTS_DIR", "")))
    task_out_dir = (num_tasks > 1 && !has_cluster_dir) ?
        joinpath(base_out_dir, string(task_id)) : base_out_dir
    mkpath(task_out_dir)

    n_mine = length(task_id:num_tasks:length(units))
    if n_mine == 0
        println("[04_perturbations_and_therapy] Task $(task_id)/$(num_tasks): 0 assigned units; exiting cleanly.")
        return nothing
    end

    workers_opt = parse_cli_option(ARGS, "workers")
    n_wrk = if workers_opt !== nothing
        max(1, min(n_mine, parse(Int, strip(workers_opt))))
    else
        min(4, max(1, n_mine), max(1, Threads.nthreads()))
    end
    thr_w = max(1, fld(max(1, Threads.nthreads()), n_wrk))

    println("=== Section 2.4 Perturbations & Timing | Task $(task_id)/$(num_tasks) ===")
    println("Conditions: $(length(PERTURBATION_CONDITIONS)) | Selected runs: $(length(units)) | Task runs: $(n_mine) | Workers: $(n_wrk) x $(thr_w) threads")
    flush(stdout)

    # Warm up parameter construction before spawning worker subprocesses
    _ = make_params()

    if n_wrk == 1
        run_perturbation_worker!(1, 1, task_id, num_tasks, task_out_dir, units;
                                 sim_hours = sim_hours,
                                 seed_filename = "perturbation_seeds.csv",
                                 lifetime_filename = "perturbation_infected_lifetimes.csv")
    else
        julia_bin = joinpath(Sys.BINDIR, Base.julia_exename())
        proj_dir  = normpath(joinpath(@__DIR__, "..", ".."))
        script_f  = @__FILE__

        extra_flags = String[]
        cond_id_spec   !== nothing && push!(extra_flags, "--cond-id=$(cond_id_spec)")
        cond_code_spec !== nothing && push!(extra_flags, "--cond-code=$(cond_code_spec)")
        substage_spec  !== nothing && push!(extra_flags, "--substage=$(substage_spec)")
        seeds_spec     !== nothing && push!(extra_flags, "--seeds=$(seeds_spec)")
        push!(extra_flags, "--sim-hours=$(sim_hours)")

        procs = Base.Process[]
        for w in 1:n_wrk
            cmd_args = String[
                julia_bin, "--startup-file=no", "--project=$(proj_dir)", "--threads=$(thr_w)",
                script_f,
                "--worker-id=$(w)",
                "--num-workers=$(n_wrk)",
                "--task-id=$(task_id)",
                "--num-tasks=$(num_tasks)",
                "--worker-out-dir=$(task_out_dir)",
            ]
            append!(cmd_args, extra_flags)
            cmd_env = addenv(Cmd(cmd_args),
                             "JULIA_NUM_THREADS" => string(thr_w),
                             "OPENBLAS_NUM_THREADS" => "1")
            push!(procs, run(pipeline(cmd_env, stdout = stdout, stderr = stderr); wait = false))
            sleep(0.50)
        end
        for p in procs
            wait(p)
        end

        merge_worker_csvs!(task_out_dir, n_wrk, "pert_seeds", "perturbation_seeds.csv")
        merge_worker_csvs!(task_out_dir, n_wrk, "pert_lifetimes", "perturbation_infected_lifetimes.csv")
    end

    println("=== Section 2.4 Task $(task_id)/$(num_tasks) completed -> $(task_out_dir) ===")
    flush(stdout)
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    main_perturbations_and_timing()
end
