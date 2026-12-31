# Section 2.1 & Supplementary Section S4.1: Full-domain 3D numerical convergence verification.
#
# Evaluates 6 solver configurations across 8 shared CRN seeds (48 simulations, 120 h,
# 55 FFU apical salivary film inoculum) on the full 800x800x400 um^3 mucosal domain
# (21,632 epithelial cells, including the 1.5-fold refined 310x310x155 PDE mesh).

include(joinpath(@__DIR__, "..", "common", "AnalysisCommon.jl"))

const CONV_DOMAIN_800   = (800.0, 800.0, 400.0)
const CONV_STROMA_800   = 270.0
const CONV_MAX_WALL_SEC = 11.6 * 3600.0
const DEFAULT_CONV_TASKS = 24

struct ConvergenceArm
    arm_id::Int
    arm_code::String
    arm_label::String
    dt_abm::Float64
    diff_sub::Int
    mech_sub::Int
    mesh_ref::Int
    ode_abstol::Float64
    ode_reltol::Float64
    wake_scale::Float64
    tonic_wake_mult::Float64
end

const CONVERGENCE_ARMS = (
    ConvergenceArm(1, "ref_baseline",      "Baseline (dt=0.10 h, ref=4, 1e-9/1e-7)", 0.10, 16, 32, 4, 1.0e-9,  1.0e-7, 1.0, 2.0),
    ConvergenceArm(2, "strict_ode_100x",   "Strict ODE tolerances (1e-11 / 1e-9)",   0.10, 16, 32, 4, 1.0e-11, 1.0e-9, 1.0, 2.0),
    ConvergenceArm(3, "fine_pde_sub_2x",   "Fine PDE LOD substeps (32/step)",        0.10, 32, 32, 4, 1.0e-9,  1.0e-7, 1.0, 2.0),
    ConvergenceArm(4, "strict_wake_10x",   "Strict ODE wake thresholds (0.1x)",      0.10, 16, 32, 4, 1.0e-9,  1.0e-7, 0.1, 1.2),
    ConvergenceArm(5, "half_dt_abm_0p05h", "Half coupling step (dt=0.05 h)",         0.05, 16, 32, 4, 1.0e-9,  1.0e-7, 1.0, 2.0),
    ConvergenceArm(6, "fine_mesh_ref6",    "Fine 3D PDE mesh (ref=6, 3.4x voxels)",  0.10, 24, 32, 6, 1.0e-9,  1.0e-7, 1.0, 2.0),
)

struct ConvergenceUnit
    arm_id::Int
    seed::Int
end

"""
    build_convergence_units() -> Vector{ConvergenceUnit}

Enumerate all 48 `(arm_id, seed)` convergence runs (`6` solver arms x `8` matched CRN seeds).
"""
function build_convergence_units()
    units = ConvergenceUnit[]
    for arm in CONVERGENCE_ARMS
        for s in 1:8
            push!(units, ConvergenceUnit(arm.arm_id, s))
        end
    end
    return units
end

"""
    build_balanced_24task_schedule() -> Vector{Vector{ConvergenceUnit}}

Partition the 48 runs into 24 memory- and runtime-balanced tasks:
- Tasks 1..8  : Arm 6 (`fine_mesh_ref6`, 1 run x 32 threads per task)
- Tasks 9..16 : Arms 3 & 5 (`fine_pde_sub_2x`, `half_dt_abm_0p05h`, 2 runs x 16 threads per task)
- Tasks 17..24: Arms 1, 2 & 4 (`ref_baseline`, `strict_ode_100x`, `strict_wake_10x`, 3 runs x 10 threads per task)
"""
function build_balanced_24task_schedule()
    sched = [ConvergenceUnit[] for _ in 1:DEFAULT_CONV_TASKS]
    for s in 1:8
        push!(sched[s], ConvergenceUnit(6, s))
    end
    heavy_units = [ConvergenceUnit(aid, s) for aid in (3, 5) for s in 1:8]
    for (k, u) in enumerate(heavy_units)
        push!(sched[8 + ((k - 1) % 8) + 1], u)
    end
    std_units = [ConvergenceUnit(aid, s) for aid in (1, 2, 4) for s in 1:8]
    for (k, u) in enumerate(std_units)
        push!(sched[16 + ((k - 1) % 8) + 1], u)
    end
    return sched
end

function build_convergence_params(arm::ConvergenceArm)
    base_num = default_rates().numerical
    num_patch = (
        n_diffusion_substeps = arm.diff_sub,
        n_mechanics_substeps = arm.mech_sub,
        theta_cgamp_wake     = base_num.theta_cgamp_wake  * arm.wake_scale,
        theta_v_wake         = base_num.theta_v_wake      * arm.wake_scale,
        theta_tnf_wake       = base_num.theta_tnf_wake    * arm.wake_scale,
        theta_ifn_ii_wake    = base_num.theta_ifn_ii_wake * arm.wake_scale,
        theta_damp_wake      = base_num.theta_damp_wake   * arm.wake_scale,
        m_ifn_wake_tonic     = arm.tonic_wake_mult,
    )
    return make_params(rates = (numerical = num_patch,); validate = false)
end

function preseed_integrator_pool!(u_proto::Vector{Float64}, p_use, arm::ConvergenceArm)
    empty!(TSC._INTEGRATOR_POOLS)
    dummy_traj = zeros(Float32, 6, 5, 1, arm.diff_sub + 1)
    dt_sub = arm.dt_abm / arm.diff_sub
    dummy_tr = Intracellular.ReceptorTrace(view(dummy_traj, :, :, 1, :), 1.0 / dt_sub, arm.diff_sub + 1)
    proto_p = with_inputs(
        with_traces(
            with_receptor(p_use, 1.0, 1.0),
            dummy_tr,
        );
        cGAMP = 0.0,
        DAMP  = 0.0,
    )
    nworkers = max(1, Threads.nthreads())
    tspan = (0.0, arm.dt_abm)
    first_integ = make_cell_integrator(u_proto, tspan, proto_p;
                                       abstol = arm.ode_abstol, reltol = arm.ode_reltol)
    vec = Vector{typeof(first_integ)}(undef, nworkers)
    vec[1] = first_integ
    for w in 2:nworkers
        vec[w] = make_cell_integrator(u_proto, tspan, proto_p;
                                      abstol = arm.ode_abstol, reltol = arm.ode_reltol)
    end
    key = (nworkers, length(u_proto), typeof(proto_p))
    lock(TSC._INTEGRATOR_LOCK) do
        TSC._INTEGRATOR_POOLS[key] = vec
    end
    return key
end

"""
    eval_convergence_unit(unit; sim_hours = 120.0, dose_ffu = 55.0) -> Vector{Pair{String, Any}}

Execute one 120 h full-domain `800x800x400 um^3` convergence simulation for `(arm_id, seed)`.
"""
function eval_convergence_unit(
    u::ConvergenceUnit;
    domain_um::NTuple{3, Float64} = CONV_DOMAIN_800,
    sim_hours::Float64 = 120.0,
    dose_ffu::Float64 = 55.0,
)
    t0 = time()
    arm = CONVERGENCE_ARMS[u.arm_id]
    p_use = build_convergence_params(arm)
    u_rest = Vector{Float64}(resting_state(p_use))
    preseed_integrator_pool!(u_rest, p_use, arm)

    model = initialize_model(
        u_rest,
        p_use;
        domain = domain_um,
        stroma_height = CONV_STROMA_800,
        ref = arm.mesh_ref,
        dt_abm = arm.dt_abm,
        n_mechanics_substeps = arm.mech_sub,
        seed = u.seed,
    )
    lx, ly, _ = model.domain
    cx, cy = 0.5 * lx, 0.5 * ly
    inoc = inoculate_aerosol_pellicle!(
        model,
        p_use;
        challenge_ffu = dose_ffu,
        center_xy = (cx, cy),
        spread_radius = 25.0,
        condition_on_establishment = true,
    )

    iv = state_index(p_use, "virus.vRNA")
    v_min = Float64(p_use.rates.virus.K50_vrna_rep)
    n_epi = model.n_epithelial
    vox_v = Float64(model.voxel_volume)

    dx = Float64(model.pde_dx)
    nx_p, ny_p, _ = size(model.pde_fields.V)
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
    r90_invaded_peak     = 0.0
    r90_dead_120         = 0.0
    alive_96             = n_epi

    neu_peak_n = 0; neu_net_peak_n = 0
    mac_peak_n = 0; mac_act_peak_n = 0
    nk_peak_n  = 0; nk_lic_peak_n  = 0

    r_buf = Float64[]; str_buf = Float32[]; foc_buf = Float32[]
    n_steps = round(Int, sim_hours / model.dt_abm)
    dt = model.dt_abm
    stride_half = max(1, round(Int, 0.5 / dt))
    stride_2h   = max(1, round(Int, 2.0 / dt))

    for step in 1:n_steps
        model_step!(model, p_use)
        t = model.time

        if step % stride_half == 0 || step == n_steps
            dt_int = step == n_steps && (n_steps % stride_half != 0) ? (n_steps % stride_half) * dt : stride_half * dt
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
                fd = model.pde_fields.DAMP
                resize!(foc_buf, length(focus_xy) * iz_str_top)
                q = 0
                @inbounds for iz in 1:iz_str_top, (ix, iy) in focus_xy
                    q += 1
                    foc_buf[q] = fd[ix, iy, iz]
                end
                sort!(foc_buf)
                fp95 = Float64(foc_buf[clamp(ceil(Int, 0.95 * length(foc_buf)), 1, length(foc_buf))])
                fp95 > focus_damp_p95_peak && (focus_damp_p95_peak = fp95)
            end
        end

        if step % stride_2h == 0 || step == n_steps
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
                a.is_recruited && (n_mac_rec += 1); a.is_activated && (n_mac_act += 1)
            elseif a.kind == TSC.NKKind
                a.is_recruited && (n_nk_rec += 1); a.is_activated && (n_nk_lic += 1)
            end
        end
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

    return Pair{String, Any}[
        "unit_kind"            => "conv2c",
        "arm_id"               => arm.arm_id,
        "arm_code"             => arm.arm_code,
        "dt_abm"               => arm.dt_abm,
        "diff_sub"             => arm.diff_sub,
        "mesh_ref"             => arm.mesh_ref,
        "ode_abstol"           => arm.ode_abstol,
        "wake_scale"           => arm.wake_scale,
        "cloud_type"           => "WT",
        "dose_ffu"             => dose_ffu,
        "seed"                 => u.seed,
        "n_founders"           => inoc.n_founders,
        "n_inoculated"         => inoc.n_infected_cells,
        "n_epithelial"         => n_epi,
        "alive_96h"            => alive_96,
        "alive_120h"           => alive_120,
        "survival_frac_120h"   => alive_120 / max(1, n_epi),
        "n_deaths"             => att.n_total,
        "n_necroptosis"        => att.n_necroptosis,
        "n_apoptosis"          => att.n_apoptosis,
        "n_pyroptosis"         => att.n_pyroptosis,
        "n_secondary_necrosis" => n_sec_nec,
        "n_necro_inf"          => att.counts[(TSC.NecroptosisMode, true)],
        "n_necro_byst"         => att.counts[(TSC.NecroptosisMode, false)],
        "n_apo_inf"            => att.counts[(TSC.ApoptosisMode, true)],
        "n_apo_byst"           => att.counts[(TSC.ApoptosisMode, false)],
        "n_pyro_inf"           => att.counts[(TSC.PyroptosisMode, true)],
        "n_pyro_byst"          => att.counts[(TSC.PyroptosisMode, false)],
        "r90_invaded_peak_um"  => r90_invaded_peak,
        "r90_dead_120h_um"     => r90_dead_120,
        "v_tot_virions_peak"   => tot_peak[:V],
        "v_tot_virions_auc"    => tot_auc[:V],
        "ifn_iii_fmol_auc"     => tot_auc[:IFN_III],
        "tnf_fmol_auc"         => tot_auc[:TNF],
        "damp_fmol_auc"        => tot_auc[:DAMP],
        "peak_max_v"           => peak_max[:V],
        "peak_max_tnf"         => peak_max[:TNF],
        "peak_max_damp"        => peak_max[:DAMP],
        "focus_damp_p95_peak"  => focus_damp_p95_peak,
        "stroma_damp_p95_peak" => stroma_damp_p95_peak,
        "neu_peak_n"           => neu_peak_n,
        "neu_net_peak_n"       => neu_net_peak_n,
        "mac_peak_n"           => mac_peak_n,
        "mac_act_peak_n"       => mac_act_peak_n,
        "nk_peak_n"            => nk_peak_n,
        "nk_lic_peak_n"        => nk_lic_peak_n,
        "wall_s"               => time() - t0,
    ]
end

function run_convergence_worker!(wrk_id::Int, n_wrk::Int, units::Vector{ConvergenceUnit}, out_dir::AbstractString)
    t_start = time()
    my_units = [units[k] for k in wrk_id:n_wrk:length(units)]
    isempty(my_units) && return nothing

    out_path = joinpath(out_dir, "wrk_$(wrk_id)_conv_seeds.csv")
    open(out_path, "w") do io
        w_hdr = false
        for (k_run, u) in enumerate(my_units)
            (time() - t_start) > CONV_MAX_WALL_SEC && break
            kvs = eval_convergence_unit(u)
            if !w_hdr
                write_kv_header(io, kvs; snake_case = true)
                w_hdr = true
            end
            write_kv_row(io, kvs)
            flush(io)
            GC.gc()
            @printf("[wrk %d] arm = %d | seed = %d done (%d/%d, %.1f min)\n",
                    wrk_id, u.arm_id, u.seed, k_run, length(my_units), (time() - t_start) / 60.0)
            flush(stdout)
        end
    end
    return nothing
end

function resolve_task_units(task_id::Int, num_tasks::Int)
    arm_cli = parse_cli_option(ARGS, "arm-id")
    seed_cli = parse_cli_option(ARGS, "seed")
    if arm_cli !== nothing && seed_cli !== nothing
        return [ConvergenceUnit(parse(Int, strip(arm_cli)), parse(Int, strip(seed_cli)))]
    elseif num_tasks == DEFAULT_CONV_TASKS && 1 <= task_id <= DEFAULT_CONV_TASKS
        return build_balanced_24task_schedule()[task_id]
    else
        all_u = build_convergence_units()
        return [all_u[k] for k in task_id:num_tasks:length(all_u)]
    end
end

function main_numerical_convergence()
    task_id = resolve_task_id(; default = 1)
    num_tasks = resolve_num_tasks(; default = DEFAULT_CONV_TASKS)
    out_dir = resolve_output_dir("01_baseline_and_stability")

    task_units = resolve_task_units(task_id, num_tasks)
    isempty(task_units) && return nothing

    has_ref6 = any(u -> u.arm_id == 6, task_units)
    has_heavy = any(u -> u.arm_id in (3, 5), task_units)
    target_wrk = has_ref6 ? 1 : (has_heavy ? 2 : 3)
    n_wrk = min(target_wrk, length(task_units), max(1, Threads.nthreads()))
    thr_w = max(1, fld(Threads.nthreads(), n_wrk))

    @printf("[numerical_convergence] task %d/%d | units = %d | workers = %d x %d threads\n",
            task_id, num_tasks, length(task_units), n_wrk, thr_w)
    flush(stdout)

    if n_wrk == 1
        run_convergence_worker!(1, 1, task_units, out_dir)
    else
        julia_bin = joinpath(Sys.BINDIR, Base.julia_exename())
        proj_dir = normpath(joinpath(@__DIR__, "..", ".."))
        script_f = @__FILE__
        procs = Base.Process[]
        for w in 1:n_wrk
            cmd_raw = Cmd([
                julia_bin,
                "--startup-file=no",
                "--project=$(proj_dir)",
                "--threads=$(thr_w)",
                script_f,
                "--worker",
                string(w),
                string(n_wrk),
                string(task_id),
                string(num_tasks),
                out_dir,
            ])
            cmd_env = addenv(cmd_raw, "JULIA_NUM_THREADS" => string(thr_w), "OPENBLAS_NUM_THREADS" => "1")
            push!(procs, run(pipeline(cmd_env, stdout = stdout, stderr = stderr); wait = false))
            sleep(0.40)
        end
        for p in procs
            wait(p)
        end
    end

    final_path = joinpath(out_dir, "numerical_convergence_full800_replicates.csv")
    wrote_header = false
    open(final_path, "w") do io_out
        for w in 1:n_wrk
            p = joinpath(out_dir, "wrk_$(w)_conv_seeds.csv")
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
    return nothing
end

if !isempty(ARGS) && ARGS[1] == "--worker"
    w_id = parse(Int, ARGS[2])
    n_w = parse(Int, ARGS[3])
    t_id = parse(Int, ARGS[4])
    n_t = parse(Int, ARGS[5])
    o_dir = ARGS[6]
    run_convergence_worker!(w_id, n_w, resolve_task_units(t_id, n_t), o_dir)
elseif abspath(PROGRAM_FILE) == @__FILE__
    main_numerical_convergence()
end
