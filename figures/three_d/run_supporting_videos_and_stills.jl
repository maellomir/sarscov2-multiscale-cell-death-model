# run_supporting_videos_and_stills.jl — Multithreaded 3D rendering pipeline
# for Supporting Videos S1–S5 and publication-grade 3D stills for Figure 3 & Figure 15.
#
# Architecture (pure Julia, zero external GPU/X11/Python dependencies):
#   - Native 0.1 h (6 min) canonical macrostep -> 1,201 frames over 0..120 h @ 30 fps (40.0 s).
#   - 9 synchronized raw component H.264 MP4 streams (CRF 14, yuv420p, even dims) via FFMPEG_jll:
#       * scene1_cells_and_immune.mp4 : 1920x1360 (leveled horizon, focal_z=248, unified cutaway)
#       * 8 PDE fields (840x596 each) : V, IFN_III, IFN_I, DAMP, CXCL10, CXCL8 (excess dCXCL8), TNF, IFN_II
#   - Full 1,201-row `timeseries.csv` (epithelial counts, cumulative deaths, stromal DAMP p95,
#     activated M1 macrophages, licensed NK cells, neutrophils, and peak concentrations of all 8 fields).
#   - Straight-alpha 32-bit RGBA PNG stills (`stills_rgba/`) at 0, 24, 48, 72, 96, 120 h (1920x1360
#     for cells and 96 h Figure 3 fields; 840x596 for video fields) + `metadata.json` for 1920x1080 compositing.
#
# Launch (tasks 1..5 in parallel or sequentially):
#   julia --project=. -t 32 figures/three_d/run_supporting_videos_and_stills.jl 1  (tasks 1..5)

if haskey(ENV, "CLUSTER_RESULTS_DIR")
    ENV["JULIA_NUM_PRECOMPILE_TASKS"] = "4"
end

const HETEROGENEITY_LIBRARY_ONLY = true
const _VID_SAVED_ARGS = copy(ARGS)
empty!(ARGS)
include(joinpath(@__DIR__, "..", "..", "analyses", "06_heterogeneity_and_priming", "run_heterogeneity_and_priming.jl"))
include(joinpath(@__DIR__, "tissue3d_renderer.jl"))
append!(ARGS, _VID_SAVED_ARGS)

using .Tissue3DRenderer

# ---------------------------------------------------------------------------
# 1. Global Geometry, Cadence, and Calibrated PDE Colorbar Scales
# ---------------------------------------------------------------------------

const DT_FRAME_H    = 0.1                    # 6 min canonical macrostep (1,200 steps -> 1,201 frames)
const SIM_HOURS_DEF = 120.0
const FPS_OUT       = 30                     # 1,201 frames @ 30 fps = 40.03 s smooth video
const CELLS_W       = 1920
const CELLS_H       = 1360
const FIELD_W       = 840
const FIELD_H       = 596                    # even height required by libx264 yuv420p
const DOMAIN_VID    = (800.0, 800.0, 400.0)
const STROMA_VID    = 270.0
const CUT_XY_VID    = (400.0, 400.0)
const ISGF3_REF     = 0.35

# Calibrated uniform physical ceilings across S1–S5:
#   - V, IFN_III, IFN_I, DAMP, CXCL10 match standardized physical ceilings.
#   - CXCL8 is rendered as induced excess ΔCXCL8 = max(0, CXCL8(t) - CXCL8(0)) because
#     resting epithelium maintains ~48–69 nM constitutive basal CXCL8 at t = 0.
#   - TNF (TNFR1 Kd ≈ 19.4 pM) peaks at 40–95 pM in S3 breakthrough -> vmax = 0.08 nM (80 pM).
#   - IFN_II (IFN-γ from licensed NK cells) peaks at 0.3–12 pM -> vmax = 0.005 nM (5 pM).
struct FieldRenderSpec
    code::Symbol
    label::String
    vmax::Float32
    vmax_label::String
    gamma::Float32
    sigma_scale::Float32
    subtract_baseline::Bool
end

const FIELD_SPECS = FieldRenderSpec[
    FieldRenderSpec(:V,       "Virus (V)",  5.2f0,   "5.2 µm⁻³", 0.56f0, 0.020f0, false),
    FieldRenderSpec(:IFN_III, "IFN-III",    48.0f0,  "48 nM",    0.56f0, 0.015f0, false),
    FieldRenderSpec(:IFN_I,   "IFN-I",      3.4f0,   "3.4 nM",   0.56f0, 0.017f0, false),
    FieldRenderSpec(:DAMP,    "DAMP",       28.0f0,  "28 nM",    0.52f0, 0.017f0, false),
    FieldRenderSpec(:CXCL10,  "CXCL10",     15.0f0,  "15 nM",    0.55f0, 0.016f0, false),
    FieldRenderSpec(:CXCL8,   "ΔCXCL8",     20.0f0,  "20 nM",    0.55f0, 0.017f0, true),
    FieldRenderSpec(:TNF,     "TNF",        0.08f0,  "80 pM",    0.52f0, 0.018f0, false),
    FieldRenderSpec(:IFN_II,  "IFN-γ",      0.005f0, "5.0 pM",   0.50f0, 0.018f0, false),
]

function field_colormap(code::Symbol)
    code === :V       && return CMAP_VIRUS_WINE
    code === :IFN_III && return CMAP_IFN3_TEAL
    code === :IFN_I   && return CMAP_IFN1_INDIGO
    code === :DAMP    && return CMAP_DAMP_AMBER
    code === :CXCL10  && return CMAP_CXCL10_CYAN
    code === :CXCL8   && return CMAP_CXCL8_GREEN
    code === :TNF     && return CMAP_TNF_PURPLE
    code === :IFN_II  && return CMAP_IFNG_OLIVE
    error("Unknown PDE field code: $(code)")
end

# ---------------------------------------------------------------------------
# 2. Five Supporting Video Scenarios (Array Tasks 1..5)
# ---------------------------------------------------------------------------

struct VideoScenarioSpec
    task_id::Int
    video_id::String
    scen_code::String
    header_title::String
    dose_ffu::Float64
    cv_frac::Float64
    n_foci::Int
    rep_mult::Float64
    seed::Int
    spread_radius::Float64
    cell_still_hours::Vector{Int}
    field_still_hours::Vector{Int}
end

const VIDEO_TASKS = VideoScenarioSpec[
    VideoScenarioSpec(
        1, "S1", "S1_Baseline_D055_CV00",
        "S1 Video. Localized low-dose mucosal infection (55 FFU, uniform epithelium)",
        55.0, 0.00, 1, 1.00, 10, 25.0,
        [0, 24, 48, 72, 96, 120],
        [48, 72, 96, 120],
    ),
    VideoScenarioSpec(
        2, "S2", "S2_Dispersed_D2160_9sites",
        "S2 Video. Dispersed multisite high-dose infection (2,160 FFU, 9 sites)",
        2160.0, 0.00, 9, 1.00, 1, 22.0,
        [0, 24, 48, 72, 96, 120],
        [48, 72, 120],
    ),
    VideoScenarioSpec(
        3, "S3", "S3_Breakthrough_D055_Rep18x",
        "S3 Video. Inflammatory breakthrough (55 FFU, 1.8× viral RNA replication)",
        55.0, 0.00, 1, 1.80, 1, 22.0,
        [0, 24, 48, 72, 96, 120],
        [48, 72, 120],
    ),
    VideoScenarioSpec(
        4, "S4", "S4_Mosaic_D055_CV30",
        "S4 Video. Low-dose infection under protein variability (55 FFU, CV = 30%)",
        55.0, 0.30, 1, 1.00, 1, 25.0,
        [0, 24, 48, 72, 96, 120],
        [48, 72, 120],
    ),
    VideoScenarioSpec(
        5, "S5", "S5_Mosaic_D500_CV30",
        "S5 Video. High-dose infection under protein variability (500 FFU, CV = 30%)",
        500.0, 0.30, 1, 1.00, 1, 25.0,
        [0, 24, 48, 72, 96, 120],
        [48, 72, 120],
    ),
]

# ---------------------------------------------------------------------------
# 3. FFMPEG_jll Stream Management (CRF 14 lossless-like raw component MP4s)
# ---------------------------------------------------------------------------

function resolve_ffmpeg_env()::Tuple{String, String, String}
    julia_bin = joinpath(Sys.BINDIR, Base.julia_exename())
    env_dir   = joinpath(@__DIR__, "env_ffmpeg")
    probe_code = """
    using FFMPEG_jll
    cmd = FFMPEG_jll.ffmpeg()
    exe = first(cmd.exec)
    env_map = Dict{String, String}()
    if cmd.env !== nothing
        for entry in cmd.env
            k, v = split(entry, '='; limit = 2)
            env_map[k] = v
        end
    end
    println("FFMPEG_EXE=" * exe)
    println("FFMPEG_PATH=" * get(env_map, "PATH", ""))
    println("FFMPEG_LD=" * get(env_map, "LD_LIBRARY_PATH", ""))
    """
    out = try
        read(`$julia_bin --startup-file=no --project=$env_dir -e $probe_code`, String)
    catch
        ""
    end
    exe = ""; pth = ""; ld = ""
    for ln in split(out, '\n')
        s = strip(ln)
        startswith(s, "FFMPEG_EXE=")  && (exe = s[12:end])
        startswith(s, "FFMPEG_PATH=") && (pth = s[13:end])
        startswith(s, "FFMPEG_LD=")   && (ld  = s[11:end])
    end
    if isempty(exe)
        sys_ff = Sys.which("ffmpeg")
        sys_ff !== nothing && return (sys_ff, "", "")
        error("Failed to resolve FFMPEG_jll from $(env_dir) or system ffmpeg")
    end
    return (exe, pth, ld)
end

struct FFmpegStream
    tag::Symbol
    mp4_path::String
    proc::Base.Process
end

function open_ffmpeg_stream(
    ff_info::Tuple{String, String, String},
    tag::Symbol,
    mp4_path::String,
    width::Int,
    height::Int,
    fps::Int;
    crf::Int = 14,
)::FFmpegStream
    @assert iseven(width) && iseven(height) "FFmpeg yuv420p requires even dimensions, got $(width)x$(height)"
    exe, pth, ld = ff_info
    mkpath(dirname(abspath(mp4_path)))
    raw_cmd = Cmd([
        exe,
        "-y",
        "-loglevel", "error",
        "-f", "rawvideo",
        "-vcodec", "rawvideo",
        "-pix_fmt", "rgb24",
        "-s", "$(width)x$(height)",
        "-r", string(fps),
        "-i", "-",
        "-an",
        "-c:v", "libx264",
        "-crf", string(crf),
        "-preset", "fast",
        "-pix_fmt", "yuv420p",
        mp4_path,
    ])
    env_pairs = Pair{String, String}[]
    !isempty(pth) && push!(env_pairs, "PATH" => pth)
    !isempty(ld)  && push!(env_pairs, "LD_LIBRARY_PATH" => ld)
    cmd = isempty(env_pairs) ? raw_cmd : addenv(raw_cmd, env_pairs...)
    proc = open(cmd, "w")
    return FFmpegStream(tag, mp4_path, proc)
end

function composite_on_white!(rgb::Array{UInt8, 3}, rgba::Array{UInt8, 3})
    _, W, H = size(rgba)
    Threads.@threads for y in 1:H
        @inbounds for x in 1:W
            a  = rgba[4, x, y] / 255.0f0
            ia = 1.0f0 - a
            rgb[1, x, y] = round(UInt8, rgba[1, x, y] * a + 255.0f0 * ia)
            rgb[2, x, y] = round(UInt8, rgba[2, x, y] * a + 255.0f0 * ia)
            rgb[3, x, y] = round(UInt8, rgba[3, x, y] * a + 255.0f0 * ia)
        end
    end
    return rgb
end

# ---------------------------------------------------------------------------
# 4. Scenario Construction & Multi-Foci / Strain / Mosaic Initialization
# ---------------------------------------------------------------------------

function compute_mosaic_xi_ifn(n_epi::Int, seed::Int, cv_frac::Float64)::Vector{Float32}
    if cv_frac <= 0.0
        return fill(1.0f0, n_epi)
    end
    sigma = sqrt(log(1.0 + cv_frac * cv_frac))
    out = Vector{Float32}(undef, n_epi)
    for slot in 1:n_epi
        rng = Xoshiro(UInt64(seed) * 0x517cc1b727220a95 + UInt64(slot) * 0x9e3779b97f4a7c15)
        s = 0.0
        for _ in 1:4
            s += _lognorm_mean1(rng, sigma)
        end
        out[slot] = Float32(0.25 * s)
    end
    return out
end

function build_foci_coords_vid(spec::VideoScenarioSpec)::Vector{NTuple{2, Float64}}
    cx, cy = 0.5 * DOMAIN_VID[1], 0.5 * DOMAIN_VID[2]
    if spec.n_foci == 1
        return NTuple{2, Float64}[(cx, cy)]
    elseif spec.n_foci == 9
        # Symmetric 3x3 dispersed grid on 800x800 um^2 (240 um spacing, 160 um wall margin):
        # central site sits on cutaway vertex (400,400); 8 of 9 sites visible in L-cutaway.
        xs = (160.0, 400.0, 640.0)
        ys = (160.0, 400.0, 640.0)
        out = NTuple{2, Float64}[]
        for yv in ys, xv in xs
            push!(out, (xv, yv))
        end
        return out
    else
        error("Unsupported n_foci=$(spec.n_foci) in VideoScenarioSpec")
    end
end

function inoculate_scenario!(model::TissueModel, p_use, spec::VideoScenarioSpec)
    foci_xy = build_foci_coords_vid(spec)
    k = length(foci_xy)
    if k == 1
        r = inoculate_aerosol_pellicle!(
            model, p_use;
            challenge_ffu = spec.dose_ffu,
            center_xy = foci_xy[1],
            spread_radius = spec.spread_radius,
            condition_on_establishment = true,
        )
        return (n_founders = r.n_founders, n_infected_cells = r.n_infected_cells, n_foci = 1)
    end

    # Dispersed multisite inoculation protocol: avoid per-site establishment bias; retry whole sheet only if 0 total founders.
    ffu_each = spec.dose_ffu / k
    i_ace2_free = state_index(p_use, "virus.ACE2_free")
    i_ace2_int  = state_index(p_use, "virus.ACE2_int")
    i_vrna      = state_index(p_use, "virus.vRNA")
    af_bak = copy(@view model.ode_matrix[i_ace2_free, :])
    ai_bak = copy(@view model.ode_matrix[i_ace2_int,  :])

    for _ in 1:128
        tot_fnd = 0
        infected_union = Set{Int}()
        for (fx, fy) in foci_xy
            r = inoculate_aerosol_pellicle!(
                model, p_use;
                challenge_ffu = ffu_each,
                center_xy = (fx, fy),
                spread_radius = spec.spread_radius,
                condition_on_establishment = false,
            )
            tot_fnd += r.n_founders
            for sl in r.infected_slots
                push!(infected_union, sl)
            end
        end
        if tot_fnd > 0
            return (n_founders = tot_fnd, n_infected_cells = length(infected_union), n_foci = k)
        end
        model.ode_matrix[i_ace2_free, :] .= af_bak
        model.ode_matrix[i_ace2_int,  :] .= ai_bak
        @inbounds for ag in model.epi_agents
            model.ode_matrix[i_vrna, ag.ode_slot] = 0.0
            ag.solve_ode = false
        end
    end
    error("Failed to establish productive multi-foci infection for $(spec.scen_code)")
end

function build_scenario_model(spec::VideoScenarioSpec)
    p_wt = make_params(; validate = false)
    if spec.rep_mult != 1.0
        pairs = Tuple{Symbol, Symbol, Float64}[
            (:virus, :k_vrna_rep, Float64(p_wt.rates.virus.k_vrna_rep) * spec.rep_mult),
        ]
        p_use = make_params(rates = build_rates_patch(pairs); validate = false)
    else
        p_use = p_wt
    end
    u_rest = Vector{Float64}(resting_state(p_use))

    model = initialize_model(
        u_rest, p_use;
        domain = DOMAIN_VID,
        dt_abm = DT_FRAME_H,
        stroma_height = STROMA_VID,
        seed = spec.seed,
    )

    cell_ps = nothing
    exch_plan = nothing
    if spec.cv_frac > 0.0
        s7_cond = HeterogeneityCond(
            spec.task_id, "7A_mosaic_all", spec.scen_code, spec.dose_ffu,
            "all", spec.cv_frac,
            0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1,
        )
        het_setup = build_heterogeneity_cell_params!(model, s7_cond, p_use)
        cell_ps = het_setup.cell_ps
        exch_plan = het_setup.exch_plan
    end
    xi_ifn = compute_mosaic_xi_ifn(model.n_epithelial, spec.seed, spec.cv_frac)

    # Snapshot resting CXCL8 field BEFORE infection for induced ΔCXCL8 rendering
    cxcl8_rest = copy(model.pde_fields.CXCL8)

    inoc = inoculate_scenario!(model, p_use, spec)
    return (model = model, p_use = p_use, cell_ps = cell_ps, exch_plan = exch_plan, xi_ifn = xi_ifn, cxcl8_rest = cxcl8_rest, inoc = inoc)
end

# ---------------------------------------------------------------------------
# 5. Live 3D Sphere Extraction (Unified L-Cutaway + Strict Paul Tol Muted)
# ---------------------------------------------------------------------------

function extract_live_tissue_spheres!(
    prims::Vector{SpherePrim},
    model::TissueModel,
    p_use,
    xi_ifn::Vector{Float32};
    cut_xy::NTuple{2, Float64} = CUT_XY_VID,
    isgf3_ref::Float64 = ISGF3_REF,
)
    empty!(prims)
    idx_vrna  = state_index(p_use, "virus.vRNA")
    idx_isgf3 = state_index(p_use, "signaling.aISGF3")
    v_min     = Float64(p_use.rates.virus.K50_vrna_rep)
    v_epi_um3 = Float32(p_use.rates.epithelium.V_epi)
    q_neu_dmp = Float32(p_use.rates.neutrophil.Q_neu_damp)

    Cx, Cy = Float32(cut_xy[1]), Float32(cut_xy[2])

    for agent in allagents(model.abm)
        px = Float32(agent.pos[1])
        py = Float32(agent.pos[2])
        pz = Float32(agent.pos[3])
        R  = Float32(agent.radius)
        pos3 = SVector(px, py, pz)

        # UNIFIED cutaway applied strictly to ALL agents (both epithelium and leukocytes)
        (px > Cx && py < Cy) && continue

        if agent.kind == TSC.Epithelium
            agent.life == TSC.ClearedMatrix && continue
            if agent.life != TSC.Alive && agent.corpse_remaining <= 1.0f0
                continue
            end

            slot  = Int(agent.ode_slot)
            vrna  = model.ode_matrix[idx_vrna, slot]
            isgf3 = model.ode_matrix[idx_isgf3, slot]
            xi    = xi_ifn[slot]

            if agent.life != TSC.Alive
                c_frac = clamp(cbrt(max(agent.corpse_remaining, 0.0f0) / max(v_epi_um3, 1.0f0)), 0.36f0, 1.0f0)
                if agent.secondary_necrosis
                    push!(prims, SpherePrim(pos3, 0.86f0 * R * c_frac, Tissue3DRenderer.COL_DEATH_SECNEC, 0.98f0, 0.28f0, 0.72f0, 0.22f0, 22.0f0))
                elseif agent.life == TSC.Apoptosis || agent.deathMode == TSC.ApoptosisMode
                    push!(prims, SpherePrim(pos3, 0.76f0 * R * c_frac, Tissue3DRenderer.COL_DEATH_APOP, 0.98f0, 0.30f0, 0.70f0, 0.26f0, 24.0f0))
                elseif agent.deathMode == TSC.PyroptosisMode
                    push!(prims, SpherePrim(pos3, 0.93f0 * R * c_frac, Tissue3DRenderer.COL_DEATH_PYRO, 0.98f0, 0.30f0, 0.70f0, 0.26f0, 24.0f0))
                else
                    push!(prims, SpherePrim(pos3, 0.96f0 * R * c_frac, Tissue3DRenderer.COL_DEATH_NECRO, 0.98f0, 0.28f0, 0.72f0, 0.28f0, 25.0f0))
                end
            elseif vrna >= v_min
                v_prog = Float32(clamp(log10(1.0 + vrna / max(v_min, 1e-6)) / 3.0, 0.0, 1.0))
                col = (1.0f0 - v_prog) * Tissue3DRenderer.COL_EPI_INF_EARLY + v_prog * Tissue3DRenderer.COL_EPI_INF_PEAK
                c_lvl = agent.commit_level
                if c_lvl >= 0.35f0
                    w_c = 0.65f0 * clamp((c_lvl - 0.35f0) / 0.65f0, 0.0f0, 1.0f0)
                    t_col = agent.commit_pathway == TSC.ApoptosisMode  ? Tissue3DRenderer.COL_DEATH_APOP :
                            agent.commit_pathway == TSC.PyroptosisMode ? Tissue3DRenderer.COL_DEATH_PYRO :
                                                                         Tissue3DRenderer.COL_DEATH_NECRO
                    col = (1.0f0 - w_c) * col + w_c * t_col
                end
                push!(prims, SpherePrim(pos3, 0.90f0 * R, col, 0.97f0, 0.30f0, 0.70f0, 0.22f0, 20.0f0))
            else
                s_isg  = Float32(clamp((isgf3 / max(isgf3_ref, 1e-6)) ^ 0.72, 0.0, 1.0))
                w_xi   = clamp((xi - 0.65f0) / 0.85f0, 0.0f0, 1.0f0)
                c_rest = (1.0f0 - w_xi) * Tissue3DRenderer.COL_EPI_REST_WARM + w_xi * Tissue3DRenderer.COL_EPI_REST_COOL
                c_isg  = sample_cmap(CMAP_CELL_ISG, s_isg)
                col    = s_isg > 0.02f0 ? ((1.0f0 - s_isg) * c_rest + s_isg * c_isg) : c_rest
                jit    = clamp(0.93f0 + 0.11f0 * (xi - 1.0f0), 0.86f0, 1.08f0)
                col    = SVector(clamp(col[1] * jit, 0.0f0, 1.0f0), clamp(col[2] * jit, 0.0f0, 1.0f0), clamp(col[3] * jit, 0.0f0, 1.0f0))

                on_cut = (abs(px - Cx) <= 16.5f0 && py <= Cy + 8.0f0) || (abs(py - Cy) <= 16.5f0 && px >= Cx - 8.0f0)
                base_a = on_cut ? 0.38f0 : 0.095f0
                alpha  = clamp(base_a + (0.90f0 - base_a) * (s_isg ^ 0.85f0), 0.085f0, 0.93f0)
                w_det  = on_cut ? 1.0f0 : clamp(s_isg / 0.28f0, 0.0f0, 1.0f0)
                r_sc   = 0.82f0 + 0.05f0 * w_det
                amb    = 0.50f0 - 0.12f0 * w_det
                dif    = 1.0f0 - amb
                push!(prims, SpherePrim(pos3, r_sc * R, col, alpha, amb, dif, 0.15f0, 18.0f0))
            end
        else
            age_h = Float32(model.time - agent.birth_time)
            fade_in = (agent.is_recruited && model.time > 0.0) ? clamp((age_h + 0.02f0) / 0.20f0, 0.12f0, 1.0f0) : 1.0f0
            rem_h = isfinite(agent.lifespan) ? (agent.lifespan - age_h) : Inf32
            fade_out = isfinite(rem_h) ? clamp(rem_h / 0.333f0, 0.05f0, 1.0f0) : 1.0f0
            imm_alpha = fade_in * fade_out
            imm_scale = (0.72f0 + 0.28f0 * fade_in) * (0.78f0 + 0.22f0 * fade_out)

            if agent.kind == TSC.MacrophageKind
                act_d = agent.activity_timer / 0.35f0
                act_p = 0.75f0 * agent.prime_level
                act_c = (agent.clearing_corpse || agent.cargo > 1.0f0) ? 0.95f0 : 0.0f0
                act   = clamp(max(act_d, act_p, act_c), 0.0f0, 1.0f0)
                col   = (1.0f0 - act) * Tissue3DRenderer.COL_MAC_REST + act * Tissue3DRenderer.COL_MAC_ACT
                rad   = (0.96f0 + 0.16f0 * act) * R * imm_scale
                push!(prims, SpherePrim(pos3, rad, col, imm_alpha, 0.30f0, 0.70f0, 0.28f0, 24.0f0))
            elseif agent.kind == TSC.NKKind
                lic = clamp(max(agent.activity_timer, agent.is_activated ? 1.0f0 : 0.0f0), 0.0f0, 1.0f0)
                col = (1.0f0 - lic) * Tissue3DRenderer.COL_NK_REST + lic * Tissue3DRenderer.COL_NK_ACT
                rad = (1.22f0 + 0.24f0 * lic) * R * imm_scale
                push!(prims, SpherePrim(pos3, rad, col, imm_alpha, 0.32f0, 0.68f0, 0.32f0, 26.0f0))
            elseif agent.kind == TSC.NeutrophilKind
                is_net_released = !agent.movable || (agent.life == TSC.Debris && agent.damp_remaining > 0.0f0)
                is_primed = isfinite(agent.netosis_timer) || agent.cargo > 1.0f0 || agent.is_activated
                act = (is_net_released || is_primed) ? 1.0f0 : 0.0f0
                col = (1.0f0 - act) * Tissue3DRenderer.COL_NEU_REST + act * Tissue3DRenderer.COL_NEU_ACT
                if agent.life == TSC.Debris
                    dissolve = q_neu_dmp > 0.0f0 ? clamp(agent.damp_remaining / q_neu_dmp, 0.03f0, 1.0f0) : 0.2f0
                    rad_c = (0.75f0 + 0.67f0 * dissolve) * R
                    push!(prims, SpherePrim(pos3, rad_c, col, dissolve, 0.31f0, 0.69f0, 0.26f0, 22.0f0))
                    push!(prims, SpherePrim(pos3, 2.25f0 * R, Tissue3DRenderer.COL_NEU_NET_HALO, 0.28f0 * dissolve, 0.55f0, 0.45f0, 0.08f0, 12.0f0))
                else
                    rad_c = (1.20f0 + 0.22f0 * act) * R * (is_net_released ? 1.0f0 : imm_scale)
                    alp_c = is_net_released ? 1.0f0 : imm_alpha
                    push!(prims, SpherePrim(pos3, rad_c, col, alp_c, 0.31f0, 0.69f0, 0.26f0, 22.0f0))
                    if is_net_released
                        net_frac = q_neu_dmp > 0.0f0 ? clamp(agent.damp_remaining / q_neu_dmp, 0.35f0, 1.0f0) : 1.0f0
                        push!(prims, SpherePrim(pos3, 2.25f0 * R, Tissue3DRenderer.COL_NEU_NET_HALO, 0.28f0 * net_frac, 0.55f0, 0.45f0, 0.08f0, 12.0f0))
                    end
                end
            end
        end
    end
    return prims
end

function compute_excess_field!(dst::Array{Float32, 3}, cur::Array{Float32, 3}, base::Array{Float32, 3})::Float32
    mx = 0.0f0
    @inbounds for i in eachindex(dst)
        d = cur[i] - base[i]
        v = d > 0.0f0 ? d : 0.0f0
        dst[i] = v
        v > mx && (mx = v)
    end
    return mx
end

# ---------------------------------------------------------------------------
# 6. JSON Metadata Writer (Zero External Dependencies)
# ---------------------------------------------------------------------------

function _json_escape(s::AbstractString)::String
    return replace(String(s), "\\" => "\\\\", "\"" => "\\\"")
end

function write_metadata_json(
    path::AbstractString,
    spec::VideoScenarioSpec,
    inoc,
    n_frames::Int,
    cells_w::Int, cells_h::Int,
    field_w::Int, field_h::Int,
    wall_min::Float64,
    final_stats::NamedTuple,
)
    open(path, "w") do io
        println(io, "{")
        println(io, "  \"task_id\": $(spec.task_id),")
        println(io, "  \"video_id\": \"$(_json_escape(spec.video_id))\",")
        println(io, "  \"scen_code\": \"$(_json_escape(spec.scen_code))\",")
        println(io, "  \"header_title\": \"$(_json_escape(spec.header_title))\",")
        println(io, "  \"dose_ffu\": $(spec.dose_ffu),")
        println(io, "  \"cv_frac\": $(spec.cv_frac),")
        println(io, "  \"n_foci\": $(spec.n_foci),")
        println(io, "  \"rep_mult\": $(spec.rep_mult),")
        println(io, "  \"seed\": $(spec.seed),")
        println(io, "  \"spread_radius_um\": $(spec.spread_radius),")
        println(io, "  \"n_founders\": $(inoc.n_founders),")
        println(io, "  \"n_inoculated\": $(inoc.n_infected_cells),")
        println(io, "  \"domain_um\": [$(DOMAIN_VID[1]), $(DOMAIN_VID[2]), $(DOMAIN_VID[3])],")
        println(io, "  \"stroma_height_um\": $(STROMA_VID),")
        println(io, "  \"cut_xy_um\": [$(CUT_XY_VID[1]), $(CUT_XY_VID[2])],")
        println(io, "  \"dt_frame_h\": $(DT_FRAME_H),")
        println(io, "  \"fps\": $(FPS_OUT),")
        println(io, "  \"n_frames\": $(n_frames),")
        println(io, "  \"cells_resolution\": [$(cells_w), $(cells_h)],")
        println(io, "  \"field_resolution\": [$(field_w), $(field_h)],")
        println(io, "  \"wall_minutes\": $(round(wall_min; digits = 2)),")
        println(io, "  \"final_stats\": {")
        println(io, "    \"n_infected_end\": $(final_stats.n_infected),")
        println(io, "    \"n_necro_cum\": $(final_stats.n_necro),")
        println(io, "    \"n_apop_cum\": $(final_stats.n_apop),")
        println(io, "    \"n_pyro_cum\": $(final_stats.n_pyro),")
        println(io, "    \"n_cleared\": $(final_stats.n_cleared),")
        println(io, "    \"damp_stroma_p95_peak_nM\": $(round(final_stats.damp_p95_peak; digits = 4)),")
        println(io, "    \"n_mac_act_peak\": $(final_stats.mac_act_peak),")
        println(io, "    \"n_nk_lic_peak\": $(final_stats.nk_lic_peak),")
        println(io, "    \"n_neu_peak\": $(final_stats.neu_peak)")
        println(io, "  },")
        println(io, "  \"fields\": [")
        for (idx, fs) in enumerate(FIELD_SPECS)
            comma = idx < length(FIELD_SPECS) ? "," : ""
            println(io, "    {\"code\": \"$(fs.code)\", \"label\": \"$(_json_escape(fs.label))\", \"vmax\": $(fs.vmax), \"vmax_label\": \"$(_json_escape(fs.vmax_label))\", \"gamma\": $(fs.gamma), \"sigma_scale\": $(fs.sigma_scale), \"subtract_baseline\": $(fs.subtract_baseline ? "true" : "false")}$(comma)")
        end
        println(io, "  ]")
        println(io, "}")
    end
end

# ---------------------------------------------------------------------------
# 7. Main Single-Pass Simulation + 9-Stream Render Loop
# ---------------------------------------------------------------------------

function run_video_task!(
    spec::VideoScenarioSpec,
    out_dir::String;
    sim_hours::Float64 = SIM_HOURS_DEF,
    cells_w::Int = CELLS_W,
    cells_h::Int = CELLS_H,
    field_w::Int = FIELD_W,
    field_h::Int = FIELD_H,
    crf::Int = 14,
)
    t_wall0 = time()
    mkpath(out_dir)
    stills_dir = joinpath(out_dir, "stills_rgba")
    mkpath(stills_dir)

    println("=== SUPPORTING VIDEO TASK #$(spec.task_id): $(spec.scen_code) ===")
    println("Dose=$(spec.dose_ffu) FFU | CV=$(round(Int, 100 * spec.cv_frac))% | Foci=$(spec.n_foci) | Rep=$(spec.rep_mult)x | Seed=$(spec.seed)")
    println("Cells: $(cells_w)x$(cells_h) | 8 PDE fields: $(field_w)x$(field_h) | dt=$(DT_FRAME_H) h | $(FPS_OUT) fps | Threads=$(Threads.nthreads())")
    flush(stdout)

    ff_info = resolve_ffmpeg_env()
    println("FFMPEG_jll ready: $(ff_info[1])")
    flush(stdout)

    setup = build_scenario_model(spec)
    model      = setup.model
    p_use      = setup.p_use
    cell_ps    = setup.cell_ps
    exch_plan  = setup.exch_plan
    xi_ifn     = setup.xi_ifn
    cxcl8_rest = setup.cxcl8_rest
    inoc       = setup.inoc
    use_mosaic = (spec.cv_frac > 0.0)

    println("Inoculation established: n_founders=$(inoc.n_founders), n_infected_cells=$(inoc.n_infected_cells) / $(model.n_epithelial)")
    flush(stdout)

    # Cameras & buffers (leveled horizon, focal_z = 248.0 matching approved preview)
    cam_cells = default_hero_camera(; width = cells_w, height = cells_h, zoom_out = 1.18, focal_z = 248.0, level_horizon = true)
    cam_field = default_hero_camera(; width = field_w, height = field_h, zoom_out = 1.18, focal_z = 248.0, level_horizon = true)
    rig       = default_studio_rig()

    rgba_cells = Array{UInt8, 3}(undef, 4, cells_w, cells_h)
    rgb_cells  = Array{UInt8, 3}(undef, 3, cells_w, cells_h)
    rgba_field = Array{UInt8, 3}(undef, 4, field_w, field_h)
    rgb_field  = Array{UInt8, 3}(undef, 3, field_w, field_h)
    prims_buf  = SpherePrim[]
    sizehint!(prims_buf, model.n_epithelial + 1024)
    dcxcl8_buf = similar(model.pde_fields.CXCL8)

    # Open all 9 synchronized FFmpeg streams
    st_cells = open_ffmpeg_stream(ff_info, :cells, joinpath(out_dir, "$(spec.scen_code)_scene1_cells_and_immune.mp4"),
                                  cells_w, cells_h, FPS_OUT; crf = crf)
    st_fields = Dict{Symbol, FFmpegStream}()
    for fs in FIELD_SPECS
        mp4_p = joinpath(out_dir, "$(spec.scen_code)_field_$(fs.code).mp4")
        st_fields[fs.code] = open_ffmpeg_stream(ff_info, fs.code, mp4_p, field_w, field_h, FPS_OUT; crf = crf)
    end

    # Stromal DAMP p95 index setup (matches tissue telemetry `_p95_stroma_field!`)
    dx = Float64(model.pde_dx)
    _, _, nz_p = size(model.pde_fields.V)
    iz_stroma = 0
    while (iz_stroma + 0.5) * dx < model.stroma_height && iz_stroma < nz_p
        iz_stroma += 1
    end
    iz_str_top = max(1, iz_stroma)
    str_buf = Float32[]

    idx_vrna = state_index(p_use, "virus.vRNA")
    v_min    = Float64(p_use.rates.virus.K50_vrna_rep)
    n_steps  = round(Int, sim_hours / DT_FRAME_H)

    cell_still_steps  = Set(round(Int, h / DT_FRAME_H) for h in spec.cell_still_hours)
    field_still_steps = Set(round(Int, h / DT_FRAME_H) for h in spec.field_still_hours)

    csv_path = joinpath(out_dir, "$(spec.scen_code)_timeseries.csv")
    csv_io   = open(csv_path, "w")
    println(csv_io, "step,time_h,n_alive,n_infected,n_necro,n_apop,n_pyro,n_sec_nec,n_cleared,damp_stroma_mean_nM,damp_stroma_p95_nM,n_mac_tot,n_mac_act,n_nk_tot,n_nk_lic,n_neu,n_neu_net,max_V,max_IFN_III_nM,max_IFN_I_nM,max_DAMP_nM,max_CXCL10_nM,max_CXCL8_nM,max_dCXCL8_nM,max_TNF_nM,max_IFN_II_nM")

    damp_p95_peak = 0.0
    mac_act_peak  = 0
    nk_lic_peak   = 0
    neu_peak      = 0
    last_inf = 0; last_nec = 0; last_apo = 0; last_pyr = 0; last_clr = 0

    for step in 0:n_steps
        if step > 0
            if use_mosaic
                model_step_heterogeneity!(model, p_use, cell_ps, exch_plan, true, 0.0, 0.0)
            else
                model_step!(model, p_use)
            end
        end

        # 1. Compute exact excess ΔCXCL8 buffer
        max_dcxcl8 = Float64(compute_excess_field!(dcxcl8_buf, model.pde_fields.CXCL8, cxcl8_rest))

        # 2. Telemetry row (every 0.1 h)
        n_al = 0; n_in = 0; n_nc = 0; n_ap = 0; n_py = 0; n_sn = 0; n_cl = 0
        n_mc = 0; n_ma = 0; n_nk = 0; n_nl = 0; n_nu = 0; n_nn = 0
        for ag in allagents(model.abm)
            if ag.kind == TSC.Epithelium
                if ag.life == TSC.Alive
                    n_al += 1
                    model.ode_matrix[idx_vrna, Int(ag.ode_slot)] >= v_min && (n_in += 1)
                else
                    ag.life == TSC.ClearedMatrix && (n_cl += 1)
                    ag.secondary_necrosis && (n_sn += 1)
                    if ag.deathMode == TSC.ApoptosisMode
                        n_ap += 1
                    elseif ag.deathMode == TSC.PyroptosisMode
                        n_py += 1
                    elseif ag.deathMode == TSC.NecroptosisMode
                        n_nc += 1
                    end
                end
            elseif ag.kind == TSC.MacrophageKind
                n_mc += 1
                ag.is_activated && (n_ma += 1)
            elseif ag.kind == TSC.NKKind
                n_nk += 1
                ag.is_activated && (n_nl += 1)
            elseif ag.kind == TSC.NeutrophilKind
                if ag.life == TSC.Alive
                    n_nu += 1
                else
                    n_nn += 1
                end
            end
        end

        damp_str_mean, damp_str_p95 = _p95_stroma_field!(str_buf, model.pde_fields.DAMP, iz_str_top)
        damp_str_p95 > damp_p95_peak && (damp_p95_peak = damp_str_p95)
        n_ma > mac_act_peak && (mac_act_peak = n_ma)
        n_nl > nk_lic_peak  && (nk_lic_peak  = n_nl)
        n_nu > neu_peak     && (neu_peak     = n_nu)
        last_inf = n_in; last_nec = n_nc; last_apo = n_ap; last_pyr = n_py; last_clr = n_cl

        @printf(
            csv_io,
            "%d,%.4f,%d,%d,%d,%d,%d,%d,%d,%.5g,%.5g,%d,%d,%d,%d,%d,%d,%.5g,%.5g,%.5g,%.5g,%.5g,%.5g,%.5g,%.5g,%.5g\n",
            step, model.time, n_al, n_in, n_nc, n_ap, n_py, n_sn, n_cl,
            damp_str_mean, damp_str_p95, n_mc, n_ma, n_nk, n_nl, n_nu, n_nn,
            Float64(maximum(model.pde_fields.V)),
            Float64(maximum(model.pde_fields.IFN_III)),
            Float64(maximum(model.pde_fields.IFN_I)),
            Float64(maximum(model.pde_fields.DAMP)),
            Float64(maximum(model.pde_fields.CXCL10)),
            Float64(maximum(model.pde_fields.CXCL8)),
            max_dcxcl8,
            Float64(maximum(model.pde_fields.TNF)),
            Float64(maximum(model.pde_fields.IFN_II)),
        )
        step % 20 == 0 && flush(csv_io)

        hr_tag = lpad(string(round(Int, step * DT_FRAME_H)), 3, '0')

        # 3. Render cells (1920x1360)
        extract_live_tissue_spheres!(prims_buf, model, p_use, xi_ifn)
        render_cells_rgba!(rgba_cells, prims_buf, cam_cells, rig;
                           draw_wireframe = true, domain = DOMAIN_VID, cut_xy = CUT_XY_VID, stroma_h = STROMA_VID)
        composite_on_white!(rgb_cells, rgba_cells)
        write(st_cells.proc, rgb_cells)
        if step in cell_still_steps || step == n_steps
            png_p = joinpath(stills_dir, "$(spec.scen_code)_cells_t$(hr_tag)h.png")
            save_rgba_png(png_p, rgba_cells)
        end

        # 4. Render all 8 PDE fields (840x596)
        save_fld_now = (step in field_still_steps)
        for fs in FIELD_SPECS
            f_arr = fs.subtract_baseline ? dcxcl8_buf : getfield(model.pde_fields, fs.code)
            render_field_rgba!(
                rgba_field, f_arr, field_colormap(fs.code), fs.vmax, cam_field;
                dx = dx, cut_xy = CUT_XY_VID, stroma_h = STROMA_VID,
                gamma = fs.gamma, sigma_scale = fs.sigma_scale,
            )
            composite_on_white!(rgb_field, rgba_field)
            write(st_fields[fs.code].proc, rgb_field)
            if save_fld_now
                png_f = joinpath(stills_dir, "$(spec.scen_code)_field_$(fs.code)_t$(hr_tag)h.png")
                save_rgba_png(png_f, rgba_field)
            end
        end

        # 5. Ultra-HD (1920x1360) 96 h 3D extracellular fields for Figure 3 panels E-H
        if spec.task_id == 1 && step == round(Int, 96.0 / DT_FRAME_H)
            for (code, vmax_u, gam_u, sig_u) in (
                (:V,       1.0f0,  0.48f0, 0.036f0),
                (:IFN_III, 48.0f0, 0.56f0, 0.015f0),
                (:DAMP,    28.0f0, 0.52f0, 0.017f0),
                (:CXCL10,  15.0f0, 0.55f0, 0.016f0),
            )
                render_field_rgba!(
                    rgba_cells, getfield(model.pde_fields, code), field_colormap(code), vmax_u, cam_cells;
                    dx = dx, cut_xy = CUT_XY_VID, stroma_h = STROMA_VID,
                    gamma = gam_u, sigma_scale = sig_u,
                )
                png_u = joinpath(stills_dir, "$(spec.scen_code)_field_$(code)_t096h_uhd.png")
                save_rgba_png(png_u, rgba_cells)
            end
        end

        if step % 50 == 0 || step == n_steps
            el_m = (time() - t_wall0) / 60.0
            fps_s = (step + 1) / max(time() - t_wall0, 1e-3)
            eta_m = (n_steps - step) / max(fps_s, 1e-4) / 60.0
            @printf("[Task %d | %s] step %4d/%4d (t=%5.1f h) | inf=%d nec=%d apo=%d DAMPp95=%.2f M1=%d NK=%d Neu=%d | %.1f min (ETA %.1f min)\n",
                    spec.task_id, spec.scen_code, step, n_steps, model.time,
                    n_in, n_nc, n_ap, damp_str_p95, n_ma, n_nl, n_nu, el_m, eta_m)
            flush(stdout)
        end
    end

    close(csv_io)
    close(st_cells.proc); wait(st_cells.proc)
    println("Encoded: $(basename(st_cells.mp4_path)) ($(round(filesize(st_cells.mp4_path) / 1024^2; digits = 2)) MB)")
    for fs in FIELD_SPECS
        st = st_fields[fs.code]
        close(st.proc); wait(st.proc)
        println("Encoded: $(basename(st.mp4_path)) ($(round(filesize(st.mp4_path) / 1024^2; digits = 2)) MB)")
    end

    wall_min = (time() - t_wall0) / 60.0
    write_metadata_json(
        joinpath(out_dir, "$(spec.scen_code)_metadata.json"),
        spec, inoc, n_steps + 1, cells_w, cells_h, field_w, field_h, wall_min,
        (
            n_infected = last_inf, n_necro = last_nec, n_apop = last_apo,
            n_pyro = last_pyr, n_cleared = last_clr,
            damp_p95_peak = damp_p95_peak, mac_act_peak = mac_act_peak,
            nk_lic_peak = nk_lic_peak, neu_peak = neu_peak,
        ),
    )

    println("=== TASK #$(spec.task_id) ($(spec.scen_code)) COMPLETED in $(round(wall_min; digits = 2)) min ===")
    flush(stdout)
    return nothing
end

# ---------------------------------------------------------------------------
# 8. CLI Entrypoints: --check-setup | --smoke | Array Task 1..5
# ---------------------------------------------------------------------------

function run_check_setup!()
    println("=== CHECKING ALL 5 SUPPORTING VIDEO SCENARIOS (t = 0 initialization + field verification) ===")
    for spec in VIDEO_TASKS
        t0 = time()
        s = build_scenario_model(spec)
        fkeys = collect(keys(s.model.pde_fields))
        for fs in FIELD_SPECS
            @assert fs.code in fkeys "Missing PDE field $(fs.code) in model.pde_fields=$(fkeys)"
        end
        prims = SpherePrim[]
        extract_live_tissue_spheres!(prims, s.model, s.p_use, s.xi_ifn)
        # Verify cutaway invariant: NO sphere primitive in removed front quadrant (x > 400 && y < 400)
        n_bad = count(p -> p.center[1] > 400.0f0 && p.center[2] < 400.0f0, prims)
        @assert n_bad == 0 "Cutaway violation: $(n_bad) primitives in front quadrant!"
        @printf("  [OK] Task %d %-28s | dose=%6.1f CV=%2d%% foci=%d rep=%.2fx seed=%2d | founders=%3d inoc_cells=%3d | prims=%d | rest_CXCL8_max=%.2f nM (%.1fs)\n",
                spec.task_id, spec.scen_code, spec.dose_ffu, round(Int, 100 * spec.cv_frac),
                spec.n_foci, spec.rep_mult, spec.seed, s.inoc.n_founders, s.inoc.n_infected_cells,
                length(prims), Float64(maximum(s.cxcl8_rest)), time() - t0)
        flush(stdout)
    end
    println("All 5 scenarios initialized cleanly, all 8 PDE fields verified, unified cutaway verified (0 violations).")
end

function run_smoke!()
    out_dir = get(ENV, "CLUSTER_RESULTS_DIR", joinpath(@__DIR__, "..", "output", "smoke_supporting_videos"))
    spec = VIDEO_TASKS[1]
    run_video_task!(spec, out_dir; sim_hours = 0.2, cells_w = 320, cells_h = 228, field_w = 160, field_h = 114, crf = 18)
end

if !isempty(ARGS) && ARGS[1] == "--check-setup"
    run_check_setup!()
elseif !isempty(ARGS) && ARGS[1] == "--smoke"
    run_smoke!()
else
    tid = parse(Int, get(ENV, "CLUSTER_TASK_ID", isempty(ARGS) ? "1" : ARGS[1]))
    (1 <= tid <= length(VIDEO_TASKS)) || error("CLUSTER_TASK_ID=$(tid) out of range 1..$(length(VIDEO_TASKS))")
    out_dir = get(ENV, "CLUSTER_RESULTS_DIR",
                  joinpath(@__DIR__, "..", "output", "supporting_videos", string(tid)))
    run_video_task!(VIDEO_TASKS[tid], out_dir)
end
