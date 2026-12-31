# Section 2.1: Baseline low-dose mucosal infection (55 FFU human challenge protocol).
#
# Execution modes (`--mode=<mode>` or `ANALYSIS_MODE`):
#   - `inoculation_trials` : 400 unfiltered 55 FFU apical salivary film inoculation trials
#   - `productive_ensemble`: 100 productive 120 h 55 FFU simulations (`>= 1` entry, 800x800x400 um^3)
#   - `all`                : run `inoculation_trials` (on task 1) + assigned productive ensemble seeds

include(joinpath(@__DIR__, "..", "common", "AnalysisCommon.jl"))

const TOTAL_BASELINE_SEEDS = 100

# --- 1. Unfiltered 55 FFU apical salivary film inoculation trials -------------

"""
    run_inoculation_trials!(out_root; challenge_ffu = 55.0)

Evaluate infection establishment probability, founder bottleneck distribution, and strict
`ACE2+` entry specificity across 400 independent unfiltered 55 FFU inoculation trials.
"""
function run_inoculation_trials!(out_root::AbstractString; challenge_ffu::Float64 = 55.0)
    params = make_params()
    u_rest = Vector{Float64}(resting_state(params))
    iv = state_index(params, "virus.vRNA")

    trials_path = joinpath(out_root, "baseline_inoculation_400trials.csv")
    sum_path = joinpath(out_root, "baseline_inoculation_summary.csv")

    founders_estab = Int[]
    cells_estab = Int[]
    n_estab = 0
    n_trials = 0
    ace2_neg_hits = 0

    open(trials_path, "w") do io_tr
        println(io_tr, "trial_id,patch_seed,rep_id,established,n_founders,n_infected_cells,n_endocytosed")
        for patch_seed in 101:110
            m = initialize_model(
                u_rest,
                params;
                domain = (310.0, 310.0, 200.0),
                stroma_height = 70.0,
                resident_density = 0.0,
                resident_nk_density = 0.0,
                seed = patch_seed,
            )
            u_save = copy(m.ode_matrix)
            for rep in 1:40
                n_trials += 1
                copyto!(m.ode_matrix, u_save)
                for ag in m.epi_agents
                    ag.solve_ode = false
                end
                rng_rep = Xoshiro(patch_seed * 1000 + rep)
                res = inoculate_aerosol_pellicle!(
                    m,
                    params;
                    challenge_ffu = challenge_ffu,
                    condition_on_establishment = false,
                    rng = rng_rep,
                )
                for ag in m.epi_agents
                    if !ag.ace2_positive && m.ode_matrix[iv, ag.ode_slot] > 0.0
                        ace2_neg_hits += 1
                    end
                end
                est = res.n_founders > 0 ? 1 : 0
                if est == 1
                    n_estab += 1
                    push!(founders_estab, res.n_founders)
                    push!(cells_estab, res.n_infected_cells)
                end
                @printf(io_tr, "%d,%d,%d,%d,%d,%d,%d\n",
                        n_trials, patch_seed, rep, est, res.n_founders, res.n_infected_cells, res.n_endocytosed)
            end
        end
    end

    ace2_neg_hits == 0 || error("Detected productive viral entry in ACE2-negative cells: $ace2_neg_hits")

    estab_frac = n_estab / max(n_trials, 1)
    f_mean = isempty(founders_estab) ? NaN : mean(founders_estab)
    f_sd = length(founders_estab) > 1 ? std(founders_estab) : 0.0
    c_mean = isempty(cells_estab) ? NaN : mean(cells_estab)
    c_sd = length(cells_estab) > 1 ? std(cells_estab) : 0.0

    open(sum_path, "w") do io_s
        println(io_s, "challenge_ffu,n_trials,n_established,establishment_prob,mean_founders_established,sd_founders_established,mean_infected_cells_established,sd_infected_cells_established,ace2_negative_entries")
        @printf(io_s, "%.2f,%d,%d,%.6f,%.6f,%.6f,%.6f,%.6f,%d\n",
                challenge_ffu, n_trials, n_estab, estab_frac, f_mean, f_sd, c_mean, c_sd, ace2_neg_hits)
    end

    @printf("[inoculation_trials] %d / %d established (%.1f%%) | founders = %.2f +/- %.2f | ace2_neg = %d\n",
            n_estab, n_trials, 100.0 * estab_frac, f_mean, f_sd, ace2_neg_hits)
    flush(stdout)
    return nothing
end

# --- 2. Productive 120 h 55 FFU mucosal simulation (`800x800x400 um^3`) -------

"""
    run_baseline_seed!(seed, out_dir; sim_hours = 120.0, ...)

Run one productive (`>= 1` viral entry) 120 h mucosal infection on `800x800x400 um^3`
(`21,632` epithelial cells, `55 FFU`), writing half-hourly `timeseries.csv`, hourly
radial `kymograph_*.bin` files, and lowercase `snake_case` `summary_seed.csv`.
"""
function run_baseline_seed!(
    seed::Int,
    out_dir::AbstractString;
    sim_hours::Float64 = 120.0,
    domain_um::NTuple{3, Float64} = (800.0, 800.0, 400.0),
    stroma_h::Float64 = 270.0,
    challenge_ffu::Float64 = 55.0,
    spread_r::Float64 = 25.0,
)
    mkpath(out_dir)
    t0_wall = time()

    params = make_params()
    u_rest = resting_state(params)
    model = initialize_model(u_rest, params; domain = domain_um, stroma_height = stroma_h, seed = seed)

    lx, ly, lz = model.domain
    cx, cy = lx / 2.0, ly / 2.0
    inoc = inoculate_aerosol_pellicle!(
        model,
        params;
        challenge_ffu = challenge_ffu,
        center_xy = (cx, cy),
        spread_radius = spread_r,
        condition_on_establishment = true,
    )
    n_inoculated = inoc.n_infected_cells
    n_founders = inoc.n_founders

    @printf("[baseline seed %03d] n_epi = %d | infected_cells = %d | founders = %d | out_dir = %s\n",
            seed, model.n_epithelial, n_inoculated, n_founders, out_dir)
    flush(stdout)

    tel = init_telemetry(out_dir, model, params; csv_every_hours = 0.5, kymograph_every_hours = 1.0)
    maybe_record_telemetry!(tel, model)

    iv = state_index(params, "virus.vRNA")
    v_min = Float64(params.rates.virus.K50_vrna_rep)
    n_steps = round(Int, sim_hours / model.dt_abm)

    vol_domain_mm3 = (lx * ly * lz) * 1.0e-9
    r_focus_ifn_um = 85.0
    r_focus_imm_um = 150.0
    vol_focus_mm3 = (pi * r_focus_imm_um^2 * lz) * 1.0e-9

    dx_pde = Float64(model.pde_dx)
    nx_p, ny_p, nz_p = size(model.pde_fields.IFN_II)
    focus_xy_idx = Tuple{Int, Int}[]
    for iy in 1:ny_p, ix in 1:nx_p
        hypot((ix - 0.5) * dx_pde - cx, (iy - 0.5) * dx_pde - cy) <= r_focus_ifn_um &&
            push!(focus_xy_idx, (ix, iy))
    end
    n_focus_vox = max(1, length(focus_xy_idx) * nz_p)

    peak_val = Dict(nm => 0.0 for nm in keys(model.pde_fields))
    v_mean_peak_late   = 0.0
    v_mean_peak_time_h = 0.0
    v_mean_peak_all    = 0.0
    v_mean_peak_all_h  = 0.0
    base_cxcl10        = 0.0

    ifng_onset_focus_h  = NaN
    ifng_onset_domain_h = NaN
    ifng_onset_peak_h   = NaN

    neu_onset_h = NaN; neu_peak_n = 0; neu_peak_h = 0.0
    mac_onset_h = NaN; mac_peak_n = 0; mac_peak_h = 0.0
    nk_onset_h  = NaN; nk_peak_n  = 0; nk_peak_h  = 0.0

    perm_low_grid_max = 0.0
    perm_low_cont_max = 0.0
    r90_inf_peak      = 0.0
    stroma_damp_p95_peak = 0.0
    iz_stroma_top = max(1, stroma_z_slices(model))
    stroma_buf = Float32[]

    alive_96    = model.n_epithelial
    deaths_96   = 0
    r90_dead_96 = 0.0
    neu_n_96    = 0; mac_n_96 = 0; mac_rec_96 = 0; nk_n_96 = 0; nk_lic_96 = 0
    neu_na_96   = NaN; mac_na_96 = NaN; nk_na_96 = NaN
    neu_foc_na_96 = NaN; mac_foc_na_96 = NaN; nk_foc_na_96 = NaN

    v_loads_buf = Float64[]
    r_infs_buf  = Float64[]
    r_deads_buf = Float64[]

    for step in 1:n_steps
        model_step!(model, params)
        maybe_record_telemetry!(tel, model)
        t = model.time

        if step % 5 == 0
            _, d_p95 = stroma_field_mean_and_p95!(stroma_buf, model.pde_fields.DAMP, iz_stroma_top)
            d_p95 > stroma_damp_p95_peak && (stroma_damp_p95_peak = d_p95)
        end

        for nm in keys(model.pde_fields)
            mx = Float64(maximum(getfield(model.pde_fields, nm)))
            mx > peak_val[nm] && (peak_val[nm] = mx)
        end
        if isapprox(t, 1.0; atol = 1.0e-5)
            base_cxcl10 = Float64(maximum(model.pde_fields.CXCL10))
        end

        vm = Float64(mean(model.pde_fields.V))
        if vm > v_mean_peak_all
            v_mean_peak_all   = vm
            v_mean_peak_all_h = t
        end
        if t >= 48.0 && vm > v_mean_peak_late
            v_mean_peak_late   = vm
            v_mean_peak_time_h = t
        end

        if t >= 24.0
            f_ifn2 = model.pde_fields.IFN_II
            if isnan(ifng_onset_peak_h) && Float64(maximum(f_ifn2)) >= 1.0e-4
                ifng_onset_peak_h = t
            end
            if isnan(ifng_onset_domain_h) && Float64(mean(f_ifn2)) >= 1.0e-4
                ifng_onset_domain_h = t
            end
            if isnan(ifng_onset_focus_h) && !isnan(ifng_onset_peak_h)
                s_foc = 0.0
                @inbounds for iz in 1:nz_p, (ix, iy) in focus_xy_idx
                    s_foc += Float64(f_ifn2[ix, iy, iz])
                end
                if (s_foc / n_focus_vox) >= 1.0e-4
                    ifng_onset_focus_h = t
                end
            end
        end

        n_neu_rec = 0; n_mac_rec = 0; n_nk_rec = 0
        for a in allagents(model.abm)
            a.kind == TSC.Epithelium && continue
            if a.kind == TSC.NeutrophilKind && a.is_recruited && a.life == TSC.Alive
                n_neu_rec += 1
            elseif a.kind == TSC.MacrophageKind && a.is_recruited
                n_mac_rec += 1
            elseif a.kind == TSC.NKKind && a.is_recruited
                n_nk_rec += 1
            end
        end

        isnan(neu_onset_h) && n_neu_rec >= 1 && (neu_onset_h = t)
        if n_neu_rec > neu_peak_n
            neu_peak_n = n_neu_rec; neu_peak_h = t
        end
        isnan(mac_onset_h) && n_mac_rec >= 1 && (mac_onset_h = t)
        if n_mac_rec > mac_peak_n
            mac_peak_n = n_mac_rec; mac_peak_h = t
        end
        isnan(nk_onset_h) && n_nk_rec >= 1 && (nk_onset_h = t)
        if n_nk_rec > nk_peak_n
            nk_peak_n = n_nk_rec; nk_peak_h = t
        end

        if step % 10 == 0
            empty!(v_loads_buf)
            empty!(r_infs_buf)
            for a in model.epi_agents
                if a.life == TSC.Alive && a.solve_ode
                    vv = model.ode_matrix[iv, a.ode_slot]
                    vv >= 1.0 && push!(v_loads_buf, vv)
                    if vv >= v_min
                        push!(r_infs_buf, hypot(a.pos[1] - cx, a.pos[2] - cy))
                    end
                end
            end
            if !isempty(v_loads_buf)
                c_lo = 100.0 * count(<(100.0), v_loads_buf) / length(v_loads_buf)
                c_lo > perm_low_cont_max && (perm_low_cont_max = c_lo)
                if any(tp -> isapprox(t, tp; atol = 1.0e-5), (24.0, 36.0, 48.0, 72.0))
                    c_lo > perm_low_grid_max && (perm_low_grid_max = c_lo)
                end
            end
            if !isempty(r_infs_buf)
                sort!(r_infs_buf)
                r90_now = r_infs_buf[clamp(ceil(Int, 0.90 * length(r_infs_buf)), 1, length(r_infs_buf))]
                r90_now > r90_inf_peak && (r90_inf_peak = r90_now)
            end
        end

        if isapprox(t, 96.0; atol = 1.0e-5)
            alive_96 = count(a -> a.life == TSC.Alive, model.epi_agents)
            empty!(r_deads_buf)
            for a in model.epi_agents
                a.deathMode != TSC.NoDeath && push!(r_deads_buf, hypot(a.pos[1] - cx, a.pos[2] - cy))
            end
            deaths_96 = length(r_deads_buf)
            sort!(r_deads_buf)
            r90_dead_96 = isempty(r_deads_buf) ? 0.0 :
                          r_deads_buf[clamp(ceil(Int, 0.90 * length(r_deads_buf)), 1, length(r_deads_buf))]

            neu_foc_96 = 0; mac_foc_96 = 0; nk_foc_96 = 0
            for a in allagents(model.abm)
                a.kind == TSC.Epithelium && continue
                in_foc = hypot(a.pos[1] - cx, a.pos[2] - cy) <= r_focus_imm_um
                if a.kind == TSC.NeutrophilKind
                    neu_n_96 += 1
                    in_foc && (neu_foc_96 += 1)
                elseif a.kind == TSC.MacrophageKind
                    mac_n_96 += 1
                    a.is_recruited && (mac_rec_96 += 1)
                    in_foc && (mac_foc_96 += 1)
                elseif a.kind == TSC.NKKind
                    nk_n_96 += 1
                    a.is_activated && (nk_lic_96 += 1)
                    in_foc && (nk_foc_96 += 1)
                end
            end
            d_nk = 2.0 * sphere_radius(params.rates.nk.V_nk)
            neu_na_96     = neutrophil_section_density(neu_n_96 / vol_domain_mm3)
            mac_na_96     = abercrombie_section_density(mac_n_96 / vol_domain_mm3, MAC_NUCLEUS_DIAMETER_UM)
            nk_na_96      = abercrombie_section_density(nk_n_96  / vol_domain_mm3, d_nk)
            neu_foc_na_96 = neutrophil_section_density(neu_foc_96 / vol_focus_mm3)
            mac_foc_na_96 = abercrombie_section_density(mac_foc_96 / vol_focus_mm3, MAC_NUCLEUS_DIAMETER_UM)
            nk_foc_na_96  = abercrombie_section_density(nk_foc_96  / vol_focus_mm3, d_nk)
        end
    end

    finalize_telemetry!(tel, model)

    att = death_attribution(model, v_min)
    epi = model.epi_agents
    alive_120 = count(a -> a.life == TSC.Alive, epi)
    n_sec_nec = count(a -> a.secondary_necrosis, epi)

    empty!(r_deads_buf)
    for a in epi
        a.deathMode != TSC.NoDeath && push!(r_deads_buf, hypot(a.pos[1] - cx, a.pos[2] - cy))
    end
    sort!(r_deads_buf)
    r90_dead_120 = isempty(r_deads_buf) ? 0.0 :
                   r_deads_buf[clamp(ceil(Int, 0.90 * length(r_deads_buf)), 1, length(r_deads_buf))]

    neu_n_120 = 0; mac_n_120 = 0; mac_rec_120 = 0; nk_n_120 = 0; nk_lic_120 = 0
    for a in allagents(model.abm)
        a.kind == TSC.Epithelium && continue
        if a.kind == TSC.NeutrophilKind
            neu_n_120 += 1
        elseif a.kind == TSC.MacrophageKind
            mac_n_120 += 1
            a.is_recruited && (mac_rec_120 += 1)
        elseif a.kind == TSC.NKKind
            nk_n_120 += 1
            a.is_activated && (nk_lic_120 += 1)
        end
    end
    d_nk = 2.0 * sphere_radius(params.rates.nk.V_nk)
    neu_na_120 = neutrophil_section_density(neu_n_120 / vol_domain_mm3)
    mac_na_120 = abercrombie_section_density(mac_n_120 / vol_domain_mm3, MAC_NUCLEUS_DIAMETER_UM)
    nk_na_120  = abercrombie_section_density(nk_n_120  / vol_domain_mm3, d_nk)

    med_load(mode) = begin
        xs = filter(!isnan, Float64.(att.loads[mode]))
        isempty(xs) ? NaN : median(xs)
    end

    order_ok = (!isnan(neu_onset_h) && !isnan(mac_onset_h) && !isnan(nk_onset_h) &&
                neu_onset_h < mac_onset_h && neu_onset_h < nk_onset_h) ? 1 : 0
    cxcl10_rise = peak_val[:CXCL10] / max(base_cxcl10, 1.0e-12)
    wall_s = time() - t0_wall

    kvs = Pair{String, Any}[
        "seed"                   => seed,
        "n_founders"             => n_founders,
        "n_inoculated"           => n_inoculated,
        "n_epithelial"           => model.n_epithelial,
        "alive_96h"              => alive_96,
        "deaths_96h"             => deaths_96,
        "r90_dead_96h_um"        => r90_dead_96,
        "alive_120h"             => alive_120,
        "survival_frac_120h"     => alive_120 / model.n_epithelial,
        "n_necroptosis"          => att.n_necroptosis,
        "n_apoptosis"            => att.n_apoptosis,
        "n_pyroptosis"           => att.n_pyroptosis,
        "n_secondary_necrosis"   => n_sec_nec,
        "n_deaths"               => att.n_total,
        "n_necro_inf"            => att.counts[(TSC.NecroptosisMode, true)],
        "n_necro_byst"           => att.counts[(TSC.NecroptosisMode, false)],
        "n_apo_inf"              => att.counts[(TSC.ApoptosisMode, true)],
        "n_apo_byst"             => att.counts[(TSC.ApoptosisMode, false)],
        "n_pyro_inf"             => att.counts[(TSC.PyroptosisMode, true)],
        "n_pyro_byst"            => att.counts[(TSC.PyroptosisMode, false)],
        "p_inf_given_necro"      => att.p_infected_given_necroptosis,
        "p_inf_given_apo"        => att.p_infected_given_apoptosis,
        "p_inf_given_pyro"       => att.p_infected_given_pyroptosis,
        "median_v_necro"         => med_load(TSC.NecroptosisMode),
        "median_v_apo"           => med_load(TSC.ApoptosisMode),
        "median_v_pyro"          => med_load(TSC.PyroptosisMode),
        "r90_inf_peak_um"        => r90_inf_peak,
        "r90_dead_120h_um"       => r90_dead_120,
        "peak_v"                 => peak_val[:V],
        "peak_v_mean_time_h"     => v_mean_peak_time_h,
        "peak_v_mean_all_time_h" => v_mean_peak_all_h,
        "peak_tnf"               => peak_val[:TNF],
        "peak_ifn_i"             => peak_val[:IFN_I],
        "peak_ifn_iii"           => peak_val[:IFN_III],
        "peak_ifn_ii"            => peak_val[:IFN_II],
        "ifng_onset_focus_h"     => ifng_onset_focus_h,
        "ifng_onset_domain_h"    => ifng_onset_domain_h,
        "ifng_onset_peak_h"      => ifng_onset_peak_h,
        "peak_damp"              => peak_val[:DAMP],
        "peak_ccl2"              => peak_val[:CCL2],
        "peak_cxcl10"            => peak_val[:CXCL10],
        "cxcl10_rise"            => cxcl10_rise,
        "peak_cxcl8"             => peak_val[:CXCL8],
        "peak_il12_18"           => peak_val[:IL12_18],
        "peak_fms"               => peak_val[:FMS],
        "neu_onset_h"            => neu_onset_h,
        "neu_peak_n"             => neu_peak_n,
        "neu_peak_h"             => neu_peak_h,
        "neu_n_96"               => neu_n_96,
        "neu_na_96"              => neu_na_96,
        "neu_foc_na_96"          => neu_foc_na_96,
        "neu_n_120"              => neu_n_120,
        "neu_na_120"             => neu_na_120,
        "mac_onset_h"            => mac_onset_h,
        "mac_peak_n"             => mac_peak_n,
        "mac_peak_h"             => mac_peak_h,
        "mac_n_96"               => mac_n_96,
        "mac_rec_96"             => mac_rec_96,
        "mac_na_96"              => mac_na_96,
        "mac_foc_na_96"          => mac_foc_na_96,
        "mac_n_120"              => mac_n_120,
        "mac_rec_120"            => mac_rec_120,
        "mac_na_120"             => mac_na_120,
        "nk_onset_h"             => nk_onset_h,
        "nk_peak_n"              => nk_peak_n,
        "nk_peak_h"              => nk_peak_h,
        "nk_n_96"                => nk_n_96,
        "nk_lic_96"              => nk_lic_96,
        "nk_na_96"               => nk_na_96,
        "nk_foc_na_96"           => nk_foc_na_96,
        "nk_n_120"               => nk_n_120,
        "nk_lic_120"             => nk_lic_120,
        "nk_na_120"              => nk_na_120,
        "immune_order_ok"         => order_ok,
        "perm_low_pct_grid_max"   => perm_low_grid_max,
        "perm_low_pct_max"        => perm_low_cont_max,
        "wall_seconds"            => wall_s,
        "peak_stroma_damp_p95_nm" => stroma_damp_p95_peak,
    ]

    open(joinpath(out_dir, "summary_seed.csv"), "w") do io
        write_kv_header(io, kvs; snake_case = true)
        write_kv_row(io, kvs)
    end

    @printf("[baseline seed %03d] done in %.1f min | deaths_120h = %d (necro=%d, apo=%d, pyro=%d)\n",
            seed, wall_s / 60.0, att.n_total, att.n_necroptosis, att.n_apoptosis, att.n_pyroptosis)
    flush(stdout)
    return kvs
end

function main_baseline_infection()
    mode = resolve_analysis_mode(; default = "all")
    valid_modes = ("all", "inoculation_trials", "productive_ensemble")
    mode in valid_modes || error("Unsupported mode '$mode'. Expected one of: $(join(valid_modes, ", "))")

    out_root = resolve_output_dir("01_baseline_and_stability")
    task_id = resolve_task_id(; default = 1)
    num_tasks = resolve_num_tasks(; default = TOTAL_BASELINE_SEEDS)

    if mode == "inoculation_trials" || (mode == "all" && task_id == 1)
        run_inoculation_trials!(out_root)
    end

    if mode in ("all", "productive_ensemble")
        seed_cli = parse_cli_option(ARGS, "seed")
        seeds_to_run = if seed_cli !== nothing
            [parse(Int, strip(seed_cli))]
        else
            [s for s in task_id:num_tasks:TOTAL_BASELINE_SEEDS]
        end

        for seed in seeds_to_run
            seed_dir = length(seeds_to_run) == 1 && haskey(ENV, "CLUSTER_RESULTS_DIR") ?
                       out_root :
                       joinpath(out_root, @sprintf("seed_%03d", seed))
            run_baseline_seed!(seed, seed_dir)
        end
    end
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    main_baseline_infection()
end
