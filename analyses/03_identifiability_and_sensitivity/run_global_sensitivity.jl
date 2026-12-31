# Section 2.3 & Supplementary S4.3: Unified global parameter sensitivity (PRCC),
# multidimensional virtual-tissue Halton sampling, and full-domain 800 um outcome
# regime verification runner.
#
# Execution modes (`--mode=<mode>` or `ANALYSIS_MODE=<mode>`):
#   - `halton_cloud`   : Joint 99D quasi-random Halton virtual-tissue ensemble
#                        (`N = 1,000` parameter vectors: `350` narrow `+-30%` around
#                        `theta_0` + `650` wide `0.25-4x` homeostasis-viable tissues),
#                        evaluating the 78-benchmark intracellular ODE suite (`1,000`
#                        checks) and `K = 10` common-random-number 3D mucosal replicates
#                        (`150 x 150 x 300 um^3`, MOI = 2, 120 h; `10,000` 3D runs) with
#                        10-timepoint extracellular and infected/bystander cohort slices.
#   - `full800_bridge` : Full-sheet `800 x 800 x 400 um^3` (`21,632` epithelial cells,
#                        `stroma_height = 270 um`) verification across representative
#                        virtual tissues spanning all four K = 4 outcome regimes at
#                        low (`55 FFU`) and high (`500 FFU`) aerosolized inoculum doses
#                        (`80` parameter sets x `2` doses x `4` seeds = `640` 3D runs).
#   - `all`            : Execute `halton_cloud` followed by `full800_bridge` for the
#                        assigned array shard.

if !isdefined(@__MODULE__, :eval_3d_focus_seed)
    include(joinpath(@__DIR__, "sensitivity_core.jl"))
end

const SEC23_SENS_SUBDIR = "03_identifiability_and_sensitivity"
const MAX_SENS_WALL_SEC = 11.4 * 3600.0
const K_SEEDS_HALTON_CLOUD = 10

const DOMAIN_FULL800 = (800.0, 800.0, 400.0)
const STROMA_FULL800 = 270.0

# Reference numerical discretization used across all 800 x 800 x 400 um^3 bridge runs
const BRIDGE800_DT_ABM      = 0.10
const BRIDGE800_DIFF_SUB    = 16
const BRIDGE800_MECH_SUB    = 32
const BRIDGE800_MESH_REF    = 4
const BRIDGE800_ODE_ABSTOL  = 1.0e-9
const BRIDGE800_WAKE_SCALE  = 1.0

# ==============================================================================
# Mode 1: 1,000-vector 99D Halton ensemble & 10,000 3D mucosal focus simulations
# ==============================================================================

struct CloudSample
    sample_id::Int
    cloud_type::String
    pairs_vec::Vector{Tuple{Symbol, Symbol, Float64}}
end

function load_halton_samples(
    manifest_path::AbstractString = joinpath(SEC23_MANIFESTS_DIR, "sensitivity_1000halton_manifest.csv"),
)
    parsed = parse_csv_simple(manifest_path)
    meta_cols = Set(["sample_id", "cloud_type"])
    param_cols = manifest_parameter_columns(parsed.header, meta_cols)
    length(param_cols) == 99 || error("Expected 99 parameter columns in $(manifest_path), found $(length(param_cols))")

    samples = Vector{CloudSample}(undef, length(parsed.rows))
    for (idx, r) in enumerate(parsed.rows)
        sid = parse(Int, r["sample_id"])
        ctype = r["cloud_type"]
        pvec = Vector{Tuple{Symbol, Symbol, Float64}}(undef, length(param_cols))
        for (i, (cname, msym, psym)) in enumerate(param_cols)
            pvec[i] = (msym, psym, parse(Float64, r[cname]))
        end
        samples[idx] = CloudSample(sid, ctype, pvec)
    end
    sort!(samples, by = s -> s.sample_id)
    return samples
end

function build_halton_cloud_3d_queue(
    samples::Vector{CloudSample} = load_halton_samples();
    k_seeds::Int = K_SEEDS_HALTON_CLOUD,
)
    jobs = Vector{Tuple{CloudSample, Int}}()
    sizehint!(jobs, length(samples) * k_seeds)
    for smp in samples, sd in 1:k_seeds
        push!(jobs, (smp, sd))
    end
    return jobs
end

function run_mode_halton_cloud!(task_id::Int, num_tasks::Int, out_dir::AbstractString)
    t0 = time()
    all_samples = load_halton_samples()
    my_ode_samples = [all_samples[i] for i in task_id:num_tasks:length(all_samples)]

    all_3d_jobs = build_halton_cloud_3d_queue(all_samples; k_seeds = K_SEEDS_HALTON_CLOUD)
    my_3d_jobs  = [all_3d_jobs[i] for i in task_id:num_tasks:length(all_3d_jobs)]

    sfx = num_tasks > 1 ? @sprintf("_task%03d", task_id) : ""
    ode_path  = joinpath(out_dir, "sensitivity_sample_ode_summary$(sfx).csv")
    seed_path = joinpath(out_dir, "sensitivity_t3d_seeds$(sfx).csv")
    slc_path  = joinpath(out_dir, "sensitivity_t3d_slices$(sfx).csv")

    ss_cache = Dict{Int, Any}()

    if !isempty(my_ode_samples)
        open(ode_path, "w") do io_ode
            wrote_hdr = false
            for smp in my_ode_samples
                (time() - t0) > MAX_SENS_WALL_SEC && break
                patch = build_rates_patch(smp.pairs_vec)
                res = eval_homeostasis_and_ode(patch; run_ode_battery = true)
                ss_cache[smp.sample_id] = res
                kvs = Pair{String, Any}[
                    "sample_id" => smp.sample_id,
                    "cloud_type" => smp.cloud_type,
                    "homeostasis_viable" => res.homeostasis_viable,
                    "resting_ok" => res.resting_ok,
                    "rest_apop_ratio" => res.rest_apop_ratio,
                    "rest_lytic_ratio" => res.rest_lytic_ratio,
                    "limits_pass" => res.limits_pass,
                    "limits_fail" => res.limits_fail,
                    "limits_max_miss" => res.limits_max_miss,
                    "ode_calib_pass" => res.ode_calib_pass,
                    "ode_calib_fail" => res.ode_calib_fail,
                    "ode_calib_max_miss" => res.ode_calib_max_miss,
                    "ode_calib_sum_miss" => res.ode_calib_sum_miss,
                    "ode_calib_max_abs_z" => res.ode_calib_max_abs_z,
                    "ode_calib_worst" => res.ode_calib_worst,
                    "ode_valid_pass" => res.ode_valid_pass,
                    "ode_valid_fail" => res.ode_valid_fail,
                    "ode_valid_max_miss" => res.ode_valid_max_miss,
                    "ode_valid_sum_miss" => res.ode_valid_sum_miss,
                    "ode_valid_worst" => res.ode_valid_worst,
                    "ode_wall_s" => res.ode_wall_s,
                ]
                !wrote_hdr && (write_kv_header(io_ode, kvs); wrote_hdr = true)
                write_kv_row(io_ode, kvs)
                flush(io_ode)
            end
        end
    end

    slc_cols = slice_column_names()
    if !isempty(my_3d_jobs)
        open(seed_path, "w") do io_seed
            open(slc_path, "w") do io_slc
                wrote_hdr_seed = false
                wrote_hdr_slc  = false
                for (k_run, (smp, sd)) in enumerate(my_3d_jobs)
                    (time() - t0) > MAX_SENS_WALL_SEC && break
                    prep = get!(ss_cache, smp.sample_id) do
                        eval_homeostasis_and_ode(build_rates_patch(smp.pairs_vec); run_ode_battery = false)
                    end
                    prep.homeostasis_viable || continue

                    r3d = eval_3d_focus_seed(prep.p_use, prep.u_rest, sd; record_slices = true)
                    prefix = Pair{String, Any}[
                        "sample_id" => smp.sample_id,
                        "cloud_type" => smp.cloud_type,
                        "homeostasis_viable" => prep.homeostasis_viable,
                    ]
                    kvs_seed = seed_result_kvs(prefix, r3d)
                    !wrote_hdr_seed && (write_kv_header(io_seed, kvs_seed); wrote_hdr_seed = true)
                    write_kv_row(io_seed, kvs_seed)
                    flush(io_seed)

                    for sl in r3d.slices
                        kvs_slc = Pair{String, Any}[
                            "sample_id" => smp.sample_id,
                            "cloud_type" => smp.cloud_type,
                            "seed" => sd,
                        ]
                        for (cnm, sval) in zip(slc_cols, sl)
                            push!(kvs_slc, cnm => sval)
                        end
                        !wrote_hdr_slc && (write_kv_header(io_slc, kvs_slc); wrote_hdr_slc = true)
                        write_kv_row(io_slc, kvs_slc)
                    end
                    flush(io_slc)

                    if k_run % 5 == 0 || k_run == length(my_3d_jobs)
                        println("[halton_cloud] task $(task_id): $(k_run)/$(length(my_3d_jobs)) 3D runs done")
                        flush(stdout)
                    end
                end
            end
        end
    end
end

# ==============================================================================
# Mode 2: Full-sheet 800 x 800 x 400 um^3 outcome regime verification (640 runs)
# ==============================================================================

struct Bridge800Unit
    regime_s4::String
    sample_id::Int
    dose_ffu::Float64
    seed::Int
end

# 80 virtual-tissue sets evaluated across all 8 conditions (55 & 500 FFU x seeds 1..4 = 640 runs)
const BRIDGE800_FULL_SETS = (
    ("rapid_containment", Int[358, 360, 362, 364, 368, 416, 470, 516, 542, 646, 662, 782, 798, 932, 936, 973, 994]),
    ("focal_clearance",   Int[1, 146, 357, 363, 379, 406, 419, 433, 447, 463, 487, 494, 520, 558, 594, 681, 687, 709, 751, 762, 814, 874, 893, 965]),
    ("viral_persistence", Int[94, 172, 356, 410, 471, 495, 510, 541, 622, 649, 705, 710, 746, 787, 819, 826, 931, 987, 998]),
    ("hyperinflammatory", Int[361, 401, 443, 479, 485, 597, 618, 619, 699, 763, 835, 877, 881, 895, 907, 926, 939, 951, 969, 979]),
)

"""
    build_full800_bridge_queue() -> Vector{Bridge800Unit}

Construct the exact 640 full-domain `800 x 800 x 400 um^3` (`21,632` epithelial cells)
virtual-tissue simulation units across `80` parameter sets at `55 FFU` and `500 FFU`
aerosol challenges (`4` common-random-number seeds each).
"""
function build_full800_bridge_queue()
    units = Bridge800Unit[]
    sizehint!(units, 640)
    for (reg, sids) in BRIDGE800_FULL_SETS
        for sid in sids
            for dose in (55.0, 500.0), sd in 1:4
                push!(units, Bridge800Unit(reg, sid, dose, sd))
            end
        end
    end
    sort!(units, by = u -> (u.sample_id, round(Int, u.dose_ffu), u.seed))
    return units
end

function build_bridge800_params(pairs_vec::Vector{Tuple{Symbol, Symbol, Float64}})
    base_num = default_rates().numerical
    p_vec = copy(pairs_vec)
    append!(p_vec, Tuple{Symbol, Symbol, Float64}[
        (:numerical, :n_diffusion_substeps, Float64(BRIDGE800_DIFF_SUB)),
        (:numerical, :n_mechanics_substeps, Float64(BRIDGE800_MECH_SUB)),
        (:numerical, :theta_cgamp_wake,     base_num.theta_cgamp_wake  * BRIDGE800_WAKE_SCALE),
        (:numerical, :theta_v_wake,         base_num.theta_v_wake      * BRIDGE800_WAKE_SCALE),
        (:numerical, :theta_tnf_wake,       base_num.theta_tnf_wake    * BRIDGE800_WAKE_SCALE),
        (:numerical, :theta_ifn_ii_wake,    base_num.theta_ifn_ii_wake * BRIDGE800_WAKE_SCALE),
        (:numerical, :theta_damp_wake,      base_num.theta_damp_wake   * BRIDGE800_WAKE_SCALE),
        (:numerical, :m_ifn_wake_tonic,     2.0),
    ])
    return make_params(rates = build_rates_patch(p_vec); validate = false)
end

function eval_full800_bridge_unit(
    u::Bridge800Unit,
    p_use,
    u_rest::Vector{Float64},
    cloud_type::String;
    domain_um::NTuple{3, Float64} = DOMAIN_FULL800,
    sim_hours::Float64 = 120.0,
)
    t0 = time()
    model = initialize_model(
        u_rest, p_use;
        domain = domain_um,
        stroma_height = STROMA_FULL800,
        ref = BRIDGE800_MESH_REF,
        dt_abm = BRIDGE800_DT_ABM,
        n_mechanics_substeps = BRIDGE800_MECH_SUB,
        seed = u.seed,
    )
    Lx, Ly, _ = model.domain
    cx, cy = 0.5 * Lx, 0.5 * Ly
    inoc = inoculate_aerosol_pellicle!(
        model, p_use;
        challenge_ffu = u.dose_ffu,
        center_xy = (cx, cy),
        spread_radius = 25.0,
        condition_on_establishment = true,
    )

    iv    = state_index(p_use, "virus.vRNA")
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
            dt_int = step == n_steps && (n_steps % stride_half != 0) ?
                     (n_steps % stride_half) * dt : stride_half * dt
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
                a.is_recruited && (n_mac_rec += 1)
                a.is_activated && (n_mac_act += 1)
            elseif a.kind == TSC.NKKind
                a.is_recruited && (n_nk_rec += 1)
                a.is_activated && (n_nk_lic += 1)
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
        "unit_kind"            => "s4bridge",
        "dt_abm"               => BRIDGE800_DT_ABM,
        "diff_sub"             => BRIDGE800_DIFF_SUB,
        "mesh_ref"             => BRIDGE800_MESH_REF,
        "ode_abstol"           => BRIDGE800_ODE_ABSTOL,
        "wake_scale"           => BRIDGE800_WAKE_SCALE,
        "regime_s4"            => u.regime_s4,
        "sample_id"            => u.sample_id,
        "cloud_type"           => cloud_type,
        "dose_ffu"             => u.dose_ffu,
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
        "neu_peak_n" => neu_peak_n, "neu_net_peak_n" => neu_net_peak_n,
        "mac_peak_n" => mac_peak_n, "mac_act_peak_n" => mac_act_peak_n,
        "nk_peak_n"  => nk_peak_n,  "nk_lic_peak_n"  => nk_lic_peak_n,
        "wall_s"               => time() - t0,
    ]
end

function run_mode_full800_bridge!(task_id::Int, num_tasks::Int, out_dir::AbstractString)
    t0 = time()
    all_units = build_full800_bridge_queue()
    my_units  = [all_units[i] for i in task_id:num_tasks:length(all_units)]
    isempty(my_units) && return

    samples = load_halton_samples()
    by_sid = Dict{Int, CloudSample}(s.sample_id => s for s in samples)

    sfx = num_tasks > 1 ? @sprintf("_task%03d", task_id) : ""
    out_csv = joinpath(out_dir, "full800_bridge_seeds$(sfx).csv")

    param_cache = Dict{Int, Tuple{Any, Vector{Float64}, String}}()
    open(out_csv, "w") do io
        wrote_hdr = false
        for (k_run, u) in enumerate(my_units)
            (time() - t0) > MAX_SENS_WALL_SEC && break
            p_use, u_rest, ctype = get!(param_cache, u.sample_id) do
                smp = by_sid[u.sample_id]
                pu = build_bridge800_params(smp.pairs_vec)
                ur = Vector{Float64}(resting_state(pu))
                (pu, ur, smp.cloud_type)
            end
            kvs = eval_full800_bridge_unit(u, p_use, u_rest, ctype)
            !wrote_hdr && (write_kv_header(io, kvs); wrote_hdr = true)
            write_kv_row(io, kvs)
            flush(io)

            if k_run % 2 == 0 || k_run == length(my_units)
                println("[full800_bridge] task $(task_id): $(k_run)/$(length(my_units)) done")
                flush(stdout)
            end
        end
    end
end

# ==============================================================================
# Unified CLI / SLURM-array entry point
# ==============================================================================

function main_global_sensitivity!()
    mode      = resolve_analysis_mode(; default = "all")
    task_id   = resolve_task_id(; default = 1)
    num_tasks = resolve_num_tasks(; default = 1)
    out_dir   = resolve_output_dir(SEC23_SENS_SUBDIR)

    println("=== SEC 2.3 GLOBAL SENSITIVITY RUNNER | mode=$(mode) | task=$(task_id)/$(num_tasks) | out=$(out_dir) ===")
    flush(stdout)

    if mode == "halton_cloud"
        run_mode_halton_cloud!(task_id, num_tasks, out_dir)
    elseif mode == "full800_bridge"
        run_mode_full800_bridge!(task_id, num_tasks, out_dir)
    elseif mode == "all"
        run_mode_halton_cloud!(task_id, num_tasks, out_dir)
        run_mode_full800_bridge!(task_id, num_tasks, out_dir)
    else
        error("Unsupported mode '$(mode)'. Expected one of: halton_cloud, full800_bridge, all")
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main_global_sensitivity!()
end
