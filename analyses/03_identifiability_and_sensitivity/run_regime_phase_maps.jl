# Section 2.3 & Supplementary S4.3: Unified parameter phase-diagram runner
# (2D pairwise `15 x 15` phase planes, 3D `9 x 9 x 9` codimension-3 phase cube,
# and `2 x 2` isogenic 3D GSDME pyroptosis kinetic gate).
#
# Execution modes (`--mode=<mode>` or `ANALYSIS_MODE=<mode>`):
#   - `phase_2d`        : Two `15 x 15` log2-spaced (`[-2, +2]`, `0.25-4x`) pairwise
#                         parameter phase planes (`bystander_collapse` and
#                         `necroptosis_escape`, `450` grid nodes x `3` seeds = `1,350`
#                         3D mucosal runs on `150 x 150 x 300 um^3`, MOI = 2, 120 h).
#   - `phase_3d_cube`   : Complete `9 x 9 x 9` log2-spaced (`[-2, +2]`, `0.25-4x`)
#                         codimension-3 phase cube (`729` grid nodes x `2` seeds =
#                         `1,458` 3D mucosal runs; combined phase-map total = `2,808` runs).
#   - `pyroptosis_gate` : Isogenic `2 x 2` 3D mucosal experiment (`4` regimes x `12`
#                         common-random-number seeds = `48` runs) dissecting the dual
#                         kinetic gate governing primary GSDME pyroptosis vs. MLKL
#                         necroptosis and caspase-3 apoptosis.
#   - `all`             : Execute `phase_2d`, `phase_3d_cube`, and `pyroptosis_gate`
#                         sequentially for the assigned array shard.

if !isdefined(@__MODULE__, :eval_3d_focus_seed)
    include(joinpath(@__DIR__, "sensitivity_core.jl"))
end

const SEC23_PHASE_SUBDIR = "03_identifiability_and_sensitivity"
const MAX_PHASE_WALL_SEC = 11.2 * 3600.0

const N_GRID_PHASE_2D  = 15
const K_SEEDS_PHASE_2D = 3

const N_GRID_PHASE_3D  = 9
const K_SEEDS_PHASE_3D = 2

const K_SEEDS_PYRO_GATE = 12
const PYRO_SLICE_STEP_H = 4.0

# Composite regime-switch axes around Baseline theta_0 (signed multiplicative exponents)
const VIRAL_IFN_AXIS = Tuple{Symbol, Symbol, Int}[
    (:virus,     :k_vrna_rep,          +1),
    (:virus,     :K50_vrna_inhib_avp,  +1),
    (:signaling, :k_avp_syn_irf1,      -1),
    (:signaling, :k_avp_syn_isgf3,     -1),
    (:signaling, :k_stat1_act_ifnar,   -1),
]

const BYSTANDER_AXIS = Tuple{Symbol, Symbol, Int}[
    (:tnf_nfkb,       :k_ripk1_rel_c1,   +1),
    (:caspase_switch, :k_casp8_flips_on, +1),
    (:signaling,      :k_cgamp_imp,      +1),
    (:caspase_switch, :k_casp8_plat_on,  +1),
    (:tnf_nfkb,       :k_ripk1_ub_ciap,  -1),
]

const NECROPTOSIS_AXIS = Tuple{Symbol, Symbol, Int}[
    (:necroptosis, :k_zna_syn_vrna,     +1),
    (:necroptosis, :k_mlkl_act_anec,    +1),
    (:signaling,   :k_adar1_deg_asting, +1),
    (:necroptosis, :k_ripk1_rec_azbp1,  +1),
    (:necroptosis, :k_mpmlkl_deg,       -1),
]

@inline function compute_viral_retention_120h(r3d)
    v_pk  = isempty(r3d.slices) ? 0.0 : maximum(sl[2] for sl in r3d.slices)
    v_end = isempty(r3d.slices) ? 0.0 : r3d.slices[end][2]
    auc_v = Float64(r3d.auc_val[:V])
    return (v_pk > 1.0e-4 && auc_v > 0.05) ? (v_end / v_pk) : 0.0
end

# ==============================================================================
# Mode 1: 2D pairwise `15 x 15` parameter phase planes (1,350 runs)
# ==============================================================================

struct Phase2DCell
    cell_id::Int
    plane::String
    ix::Int
    iy::Int
    log2_x::Float64
    log2_y::Float64
    scale_x::Float64
    scale_y::Float64
end

function build_phase_2d_cells()
    l2_vals = collect(range(-2.0, 2.0; length = N_GRID_PHASE_2D))
    cells = Phase2DCell[]
    sizehint!(cells, 2 * N_GRID_PHASE_2D * N_GRID_PHASE_2D)
    cid = 0
    for plane in ("bystander_collapse", "necroptosis_escape")
        for (iy, l2y) in enumerate(l2_vals)
            for (ix, l2x) in enumerate(l2_vals)
                cid += 1
                push!(cells, Phase2DCell(cid, plane, ix, iy, l2x, l2y, 2.0^l2x, 2.0^l2y))
            end
        end
    end
    return cells
end

function build_phase_2d_queue(; k_seeds::Int = K_SEEDS_PHASE_2D)
    cells = build_phase_2d_cells()
    jobs = Tuple{Phase2DCell, Int}[]
    sizehint!(jobs, length(cells) * k_seeds)
    for c in cells, sd in 1:k_seeds
        push!(jobs, (c, sd))
    end
    return jobs
end

function phase_2d_pairs(dr, cell::Phase2DCell)
    pairs = Tuple{Symbol, Symbol, Float64}[]
    for (g, sym, sgn) in VIRAL_IFN_AXIS
        v0 = Float64(getfield(getfield(dr, g), sym))
        mult = sgn > 0 ? cell.scale_x : (1.0 / cell.scale_x)
        push!(pairs, (g, sym, v0 * mult))
    end
    y_axis = cell.plane == "bystander_collapse" ? BYSTANDER_AXIS : NECROPTOSIS_AXIS
    for (g, sym, sgn) in y_axis
        v0 = Float64(getfield(getfield(dr, g), sym))
        mult = sgn > 0 ? cell.scale_y : (1.0 / cell.scale_y)
        push!(pairs, (g, sym, v0 * mult))
    end
    return pairs
end

function run_mode_phase_2d!(task_id::Int, num_tasks::Int, out_dir::AbstractString)
    t0 = time()
    dr = default_rates()
    all_jobs = build_phase_2d_queue()
    my_jobs  = [all_jobs[i] for i in task_id:num_tasks:length(all_jobs)]
    isempty(my_jobs) && return

    sfx = num_tasks > 1 ? @sprintf("_task%03d", task_id) : ""
    seed_path = joinpath(out_dir, "phase_2d_seeds$(sfx).csv")
    ss_cache  = Dict{Int, Any}()

    open(seed_path, "w") do io
        wrote_hdr = false
        for (k_run, (cell, seed)) in enumerate(my_jobs)
            (time() - t0) > MAX_PHASE_WALL_SEC && break
            prep = get!(ss_cache, cell.cell_id) do
                eval_homeostasis_and_ode(build_rates_patch(phase_2d_pairs(dr, cell)); run_ode_battery = false)
            end

            prefix = Pair{String, Any}[
                "cell_id" => cell.cell_id,
                "plane" => cell.plane,
                "ix" => cell.ix,
                "iy" => cell.iy,
                "log2_x" => cell.log2_x,
                "log2_y" => cell.log2_y,
                "scale_x" => cell.scale_x,
                "scale_y" => cell.scale_y,
                "homeostasis_viable" => prep.homeostasis_viable,
            ]

            kvs = copy(prefix)
            if !prep.homeostasis_viable
                append!(kvs, Pair{String, Any}[
                    "seed" => seed,
                    "survival_frac_120h" => NaN,
                    "n_deaths" => NaN,
                    "n_necroptosis" => NaN,
                    "n_apoptosis" => NaN,
                    "n_pyroptosis" => NaN,
                    "n_secondary_necrosis" => NaN,
                    "n_apo_byst" => NaN,
                    "stroma_damp_p95_peak" => NaN,
                    "peak_v" => NaN,
                    "auc_v" => NaN,
                    "v_ret" => NaN,
                    "wall_s" => 0.0,
                ])
            else
                r3d = eval_3d_focus_seed(prep.p_use, prep.u_rest, seed; record_slices = true)
                v_ret = compute_viral_retention_120h(r3d)
                append!(kvs, Pair{String, Any}[
                    "seed" => r3d.seed,
                    "survival_frac_120h" => r3d.survival_frac_120h,
                    "n_deaths" => r3d.n_deaths,
                    "n_necroptosis" => r3d.n_necroptosis,
                    "n_apoptosis" => r3d.n_apoptosis,
                    "n_pyroptosis" => r3d.n_pyroptosis,
                    "n_secondary_necrosis" => r3d.n_secondary_necrosis,
                    "n_apo_byst" => r3d.n_apo_byst,
                    "stroma_damp_p95_peak" => r3d.stroma_damp_p95_peak,
                    "peak_v" => r3d.peak_val[:V],
                    "auc_v" => r3d.auc_val[:V],
                    "v_ret" => v_ret,
                    "wall_s" => r3d.wall_s,
                ])
            end

            !wrote_hdr && (write_kv_header(io, kvs); wrote_hdr = true)
            write_kv_row(io, kvs)
            flush(io)

            if k_run % 5 == 0 || k_run == length(my_jobs)
                println("[phase_2d] task $(task_id): $(k_run)/$(length(my_jobs)) done")
                flush(stdout)
            end
        end
    end
end

# ==============================================================================
# Mode 2: 3D `9 x 9 x 9` codimension-3 phase cube (1,458 runs)
# ==============================================================================

struct Phase3DCubeCell
    cell_id::Int
    ix::Int
    iy::Int
    iz::Int
    log2_x::Float64
    log2_y::Float64
    log2_z::Float64
    scale_x::Float64
    scale_y::Float64
    scale_z::Float64
end

function build_phase_3d_cells()
    l2_vals = collect(range(-2.0, 2.0; length = N_GRID_PHASE_3D))
    cells = Phase3DCubeCell[]
    sizehint!(cells, N_GRID_PHASE_3D^3)
    cid = 0
    for (iz, l2z) in enumerate(l2_vals)
        for (iy, l2y) in enumerate(l2_vals)
            for (ix, l2x) in enumerate(l2_vals)
                cid += 1
                push!(cells, Phase3DCubeCell(cid, ix, iy, iz, l2x, l2y, l2z, 2.0^l2x, 2.0^l2y, 2.0^l2z))
            end
        end
    end
    return cells
end

function build_phase_3d_queue(; k_seeds::Int = K_SEEDS_PHASE_3D)
    cells = build_phase_3d_cells()
    jobs = Tuple{Phase3DCubeCell, Int}[]
    sizehint!(jobs, length(cells) * k_seeds)
    for c in cells, sd in 1:k_seeds
        push!(jobs, (c, sd))
    end
    return jobs
end

function phase_3d_pairs(dr, cell::Phase3DCubeCell)
    pairs = Tuple{Symbol, Symbol, Float64}[]
    for (g, sym, sgn) in VIRAL_IFN_AXIS
        v0 = Float64(getfield(getfield(dr, g), sym))
        mult = sgn > 0 ? cell.scale_x : (1.0 / cell.scale_x)
        push!(pairs, (g, sym, v0 * mult))
    end
    for (g, sym, sgn) in BYSTANDER_AXIS
        v0 = Float64(getfield(getfield(dr, g), sym))
        mult = sgn > 0 ? cell.scale_y : (1.0 / cell.scale_y)
        push!(pairs, (g, sym, v0 * mult))
    end
    for (g, sym, sgn) in NECROPTOSIS_AXIS
        v0 = Float64(getfield(getfield(dr, g), sym))
        mult = sgn > 0 ? cell.scale_z : (1.0 / cell.scale_z)
        push!(pairs, (g, sym, v0 * mult))
    end
    return pairs
end

function run_mode_phase_3d_cube!(task_id::Int, num_tasks::Int, out_dir::AbstractString)
    t0 = time()
    dr = default_rates()
    all_jobs = build_phase_3d_queue()
    my_jobs  = [all_jobs[i] for i in task_id:num_tasks:length(all_jobs)]
    isempty(my_jobs) && return

    sfx = num_tasks > 1 ? @sprintf("_task%03d", task_id) : ""
    seed_path = joinpath(out_dir, "phase_3d_cube_seeds$(sfx).csv")
    ss_cache  = Dict{Int, Any}()

    open(seed_path, "w") do io
        wrote_hdr = false
        for (k_run, (cell, seed)) in enumerate(my_jobs)
            (time() - t0) > MAX_PHASE_WALL_SEC && break
            prep = get!(ss_cache, cell.cell_id) do
                eval_homeostasis_and_ode(build_rates_patch(phase_3d_pairs(dr, cell)); run_ode_battery = false)
            end

            prefix = Pair{String, Any}[
                "cell_id" => cell.cell_id,
                "ix" => cell.ix,
                "iy" => cell.iy,
                "iz" => cell.iz,
                "log2_x" => cell.log2_x,
                "log2_y" => cell.log2_y,
                "log2_z" => cell.log2_z,
                "scale_x" => cell.scale_x,
                "scale_y" => cell.scale_y,
                "scale_z" => cell.scale_z,
                "homeostasis_viable" => prep.homeostasis_viable,
            ]

            kvs = copy(prefix)
            if !prep.homeostasis_viable
                append!(kvs, Pair{String, Any}[
                    "seed" => seed,
                    "survival_frac_120h" => NaN,
                    "n_deaths" => NaN,
                    "n_necroptosis" => NaN,
                    "n_apoptosis" => NaN,
                    "n_pyroptosis" => NaN,
                    "n_secondary_necrosis" => NaN,
                    "n_apo_byst" => NaN,
                    "stroma_damp_p95_peak" => NaN,
                    "peak_v" => NaN,
                    "auc_v" => NaN,
                    "v_ret" => NaN,
                    "wall_s" => 0.0,
                ])
            else
                r3d = eval_3d_focus_seed(prep.p_use, prep.u_rest, seed; record_slices = true)
                v_ret = compute_viral_retention_120h(r3d)
                append!(kvs, Pair{String, Any}[
                    "seed" => r3d.seed,
                    "survival_frac_120h" => r3d.survival_frac_120h,
                    "n_deaths" => r3d.n_deaths,
                    "n_necroptosis" => r3d.n_necroptosis,
                    "n_apoptosis" => r3d.n_apoptosis,
                    "n_pyroptosis" => r3d.n_pyroptosis,
                    "n_secondary_necrosis" => r3d.n_secondary_necrosis,
                    "n_apo_byst" => r3d.n_apo_byst,
                    "stroma_damp_p95_peak" => r3d.stroma_damp_p95_peak,
                    "peak_v" => r3d.peak_val[:V],
                    "auc_v" => r3d.auc_val[:V],
                    "v_ret" => v_ret,
                    "wall_s" => r3d.wall_s,
                ])
            end

            !wrote_hdr && (write_kv_header(io, kvs); wrote_hdr = true)
            write_kv_row(io, kvs)
            flush(io)

            if k_run % 5 == 0 || k_run == length(my_jobs)
                println("[phase_3d_cube] task $(task_id): $(k_run)/$(length(my_jobs)) done")
                flush(stdout)
            end
        end
    end
end

# ==============================================================================
# Mode 3: Isogenic `2 x 2` 3D GSDME pyroptosis kinetic gate (48 runs)
# ==============================================================================

struct PyroIsogenicRegime
    id::Int
    code::String
    pairs::Vector{Tuple{Symbol, Symbol, Float64}}
end

const PYRO_ISOGENIC_REGIMES = (
    PyroIsogenicRegime(1, "baseline", Tuple{Symbol, Symbol, Float64}[]),
    PyroIsogenicRegime(2, "gate2_only", Tuple{Symbol, Symbol, Float64}[
        (:apoptosis,  :k_prot_cleav_acasp3, 0.0035),
        (:pyroptosis, :k_gsdme_ins,         2.4),
    ]),
    PyroIsogenicRegime(3, "gate1_mlkl_ko", Tuple{Symbol, Symbol, Float64}[
        (:necroptosis, :k_pmlkl_ins, 0.0),
    ]),
    PyroIsogenicRegime(4, "both_gates_pyro", Tuple{Symbol, Symbol, Float64}[
        (:necroptosis, :k_pmlkl_ins,         0.0),
        (:apoptosis,   :k_prot_cleav_acasp3, 0.0035),
        (:pyroptosis,  :k_gsdme_ins,         2.4),
    ]),
)

function build_pyroptosis_gate_queue(; k_seeds::Int = K_SEEDS_PYRO_GATE)
    jobs = Tuple{PyroIsogenicRegime, Int}[]
    sizehint!(jobs, length(PYRO_ISOGENIC_REGIMES) * k_seeds)
    for reg in PYRO_ISOGENIC_REGIMES, sd in 1:k_seeds
        push!(jobs, (reg, sd))
    end
    return jobs
end

function eval_pyro_isogenic_seed(
    p_use,
    u_rest::Vector{Float64},
    seed::Int;
    domain_um::NTuple{3, Float64} = (150.0, 150.0, 300.0),
    stroma_h::Float64 = 170.0,
    sim_hours::Float64 = 120.0,
)
    t0 = time()
    model = initialize_model(u_rest, p_use; domain = domain_um, stroma_height = stroma_h, seed = seed)
    Lx, Ly, _ = model.domain
    inoc = inoculate_apical_moi!(model, p_use; moi = 2.0, center_xy = (Lx / 2.0, Ly / 2.0),
                                 radius = 45.0, max_depth_layers = 2.5, min_infected = 6)

    iv      = state_index(p_use, "virus.vRNA")
    ig_m    = state_index(p_use, "pyroptosis.mGSDME")
    imlkl_m = state_index(p_use, "necroptosis.mpMLKL")
    iprot   = state_index(p_use, "apoptosis.proteolysis")
    v_min   = Float64(p_use.rates.virus.K50_vrna_rep)

    iz_stroma = stroma_z_slices(model)
    str_buf = Float32[]

    n_steps = round(Int, sim_hours / model.dt_abm)
    dt = model.dt_abm

    stroma_damp_p95_peak = 0.0
    auc_v = 0.0
    auc_damp = 0.0

    slice_rows = Vector{Vector{Pair{String, Any}}}()

    function record_slice_now!(t_now::Float64)
        att_s = death_attribution(model, v_min)
        n_sec_s = count(a -> a.secondary_necrosis, model.epi_agents)
        n_alive_s = 0
        n_inf_alive = 0
        sum_mgsdme = 0.0
        sum_mpmlkl = 0.0
        sum_prot   = 0.0
        @inbounds for a in model.epi_agents
            if a.life == TSC.Alive
                n_alive_s += 1
                slot = a.ode_slot
                if a.solve_ode && model.ode_matrix[iv, slot] >= v_min
                    n_inf_alive += 1
                    sum_mgsdme += model.ode_matrix[ig_m, slot]
                    sum_mpmlkl += model.ode_matrix[imlkl_m, slot]
                    sum_prot   += model.ode_matrix[iprot, slot]
                end
            end
        end
        _, d_str95 = stroma_field_mean_and_p95!(str_buf, model.pde_fields.DAMP, iz_stroma)

        push!(slice_rows, Pair{String, Any}[
            "time_h" => t_now,
            "n_alive" => n_alive_s,
            "n_inf_alive" => n_inf_alive,
            "cum_total_deaths" => att_s.n_total,
            "cum_necroptosis" => att_s.n_necroptosis,
            "cum_apoptosis" => att_s.n_apoptosis,
            "cum_pyroptosis" => att_s.n_pyroptosis,
            "cum_secondary_necrosis" => n_sec_s,
            "cum_necro_inf" => att_s.counts[(TSC.NecroptosisMode, true)],
            "cum_necro_byst" => att_s.counts[(TSC.NecroptosisMode, false)],
            "cum_apo_inf" => att_s.counts[(TSC.ApoptosisMode, true)],
            "cum_apo_byst" => att_s.counts[(TSC.ApoptosisMode, false)],
            "cum_pyro_inf" => att_s.counts[(TSC.PyroptosisMode, true)],
            "cum_pyro_byst" => att_s.counts[(TSC.PyroptosisMode, false)],
            "stroma_damp_p95" => d_str95,
            "pde_v_mean" => Float64(mean(model.pde_fields.V)),
            "pde_damp_mean" => Float64(mean(model.pde_fields.DAMP)),
            "pde_tnf_mean" => Float64(mean(model.pde_fields.TNF)),
            "pde_ifn_i_mean" => Float64(mean(model.pde_fields.IFN_I)),
            "inf_mgsdme_mean" => (n_inf_alive > 0 ? sum_mgsdme / n_inf_alive : 0.0),
            "inf_mpmlkl_mean" => (n_inf_alive > 0 ? sum_mpmlkl / n_inf_alive : 0.0),
            "inf_proteolysis_mean" => (n_inf_alive > 0 ? sum_prot / n_inf_alive : 0.0),
        ])
    end

    record_slice_now!(0.0)

    for step in 1:n_steps
        model_step!(model, p_use)
        t = model.time
        auc_v += Float64(mean(model.pde_fields.V)) * dt
        auc_damp += Float64(mean(model.pde_fields.DAMP)) * dt
        if step % 5 == 0
            _, dp95 = stroma_field_mean_and_p95!(str_buf, model.pde_fields.DAMP, iz_stroma)
            dp95 > stroma_damp_p95_peak && (stroma_damp_p95_peak = dp95)
        end
        n_q = round(Int, t / PYRO_SLICE_STEP_H)
        if n_q >= 1 && isapprox(t, n_q * PYRO_SLICE_STEP_H; atol = 1.0e-5)
            record_slice_now!(round(t; digits = 2))
        end
    end

    att = death_attribution(model, v_min)
    alive_120 = count(a -> a.life == TSC.Alive, model.epi_agents)
    n_sec_120 = count(a -> a.secondary_necrosis, model.epi_agents)

    summary_kvs = Pair{String, Any}[
        "seed" => seed,
        "n_epithelial" => model.n_epithelial,
        "n_inoculated" => inoc.n_infected_cells,
        "alive_120h" => alive_120,
        "n_deaths" => att.n_total,
        "n_necroptosis" => att.n_necroptosis,
        "n_apoptosis" => att.n_apoptosis,
        "n_pyroptosis" => att.n_pyroptosis,
        "n_secondary_necrosis" => n_sec_120,
        "n_necro_inf" => att.counts[(TSC.NecroptosisMode, true)],
        "n_necro_byst" => att.counts[(TSC.NecroptosisMode, false)],
        "n_apo_inf" => att.counts[(TSC.ApoptosisMode, true)],
        "n_apo_byst" => att.counts[(TSC.ApoptosisMode, false)],
        "n_pyro_inf" => att.counts[(TSC.PyroptosisMode, true)],
        "n_pyro_byst" => att.counts[(TSC.PyroptosisMode, false)],
        "stroma_damp_p95_peak" => stroma_damp_p95_peak,
        "auc_v" => auc_v,
        "auc_damp" => auc_damp,
        "wall_s" => time() - t0,
    ]
    return (summary = summary_kvs, slices = slice_rows)
end

function run_mode_pyroptosis_gate!(task_id::Int, num_tasks::Int, out_dir::AbstractString)
    t0 = time()
    all_jobs = build_pyroptosis_gate_queue()
    my_jobs  = [all_jobs[i] for i in task_id:num_tasks:length(all_jobs)]
    isempty(my_jobs) && return

    sfx = num_tasks > 1 ? @sprintf("_task%03d", task_id) : ""
    seed_path = joinpath(out_dir, "pyro_isogenic_seeds$(sfx).csv")
    slc_path  = joinpath(out_dir, "pyro_isogenic_slices$(sfx).csv")

    ss_cache = Dict{Int, Any}()
    open(seed_path, "w") do io_sd
        open(slc_path, "w") do io_sl
            wrote_sd = false
            wrote_sl = false
            for (k_run, (reg, sd)) in enumerate(my_jobs)
                (time() - t0) > MAX_PHASE_WALL_SEC && break
                prep = get!(ss_cache, reg.id) do
                    eval_homeostasis_and_ode(build_rates_patch(reg.pairs); run_ode_battery = false)
                end
                prep.homeostasis_viable || error("Isogenic regime $(reg.code) violated resting homeostasis")

                res = eval_pyro_isogenic_seed(prep.p_use, prep.u_rest, sd)
                prefix = Pair{String, Any}[
                    "regime_id" => reg.id,
                    "regime" => reg.code,
                ]
                kvs_sd = vcat(prefix, res.summary)
                !wrote_sd && (write_kv_header(io_sd, kvs_sd); wrote_sd = true)
                write_kv_row(io_sd, kvs_sd)
                flush(io_sd)

                for sl in res.slices
                    kvs_sl = vcat(prefix, Pair{String, Any}["seed" => sd], sl)
                    !wrote_sl && (write_kv_header(io_sl, kvs_sl); wrote_sl = true)
                    write_kv_row(io_sl, kvs_sl)
                end
                flush(io_sl)

                if k_run % 4 == 0 || k_run == length(my_jobs)
                    println("[pyroptosis_gate] task $(task_id): $(k_run)/$(length(my_jobs)) done")
                    flush(stdout)
                end
            end
        end
    end
end

# ==============================================================================
# Unified CLI / SLURM-array entry point
# ==============================================================================

function main_regime_phase_maps!()
    mode      = resolve_analysis_mode(; default = "all")
    task_id   = resolve_task_id(; default = 1)
    num_tasks = resolve_num_tasks(; default = 1)
    out_dir   = resolve_output_dir(SEC23_PHASE_SUBDIR)

    println("=== SEC 2.3 PHASE MAPS & PYROPTOSIS GATE RUNNER | mode=$(mode) | task=$(task_id)/$(num_tasks) | out=$(out_dir) ===")
    flush(stdout)

    if mode == "phase_2d"
        run_mode_phase_2d!(task_id, num_tasks, out_dir)
    elseif mode == "phase_3d_cube"
        run_mode_phase_3d_cube!(task_id, num_tasks, out_dir)
    elseif mode == "pyroptosis_gate"
        run_mode_pyroptosis_gate!(task_id, num_tasks, out_dir)
    elseif mode == "all"
        run_mode_phase_2d!(task_id, num_tasks, out_dir)
        run_mode_phase_3d_cube!(task_id, num_tasks, out_dir)
        run_mode_pyroptosis_gate!(task_id, num_tasks, out_dir)
    else
        error("Unsupported mode '$(mode)'. Expected one of: phase_2d, phase_3d_cube, pyroptosis_gate, all")
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main_regime_phase_maps!()
end
