# Spatial scaling, multisite inoculum dispersion, coalescence geometry, and 5x5 viral strain
# wavefront simulations (Results Section 2.5 and Supplementary Section S4.5; 58 conditions, 299 runs).
#
# Subprotocols:
#   - 6A_scale_1f   : Lateral domain width sweep L_xy in {200, 400, 800 (ref 3 & 4), 1600, 2400, 3200} um
#                     at L_z = 400 um under center-anchored Common Random Numbers (CRN) matched to
#                     2 central epithelial founders (7 conditions x 6 seeds = 42 runs).
#   - 6A_scale_dens : Constant areal site density (1 site of 55 FFU per 0.64 mm^2):
#                     4 sites on 1600x1600x400 um (n = 5) and 9 sites on 2400x2400x400 um (n = 4) (9 runs).
#   - 6B_t001       : Multisite inoculum dispersion on 1600x1600x400 um:
#                     240 FFU split across k in {1, 2, 4, 9, 16, 25} sites (6 x 5 = 30 runs) and
#                     total dose M in {30, 90, 720, 2160} FFU at k in {1, 9} sites (8 x 5 = 40 runs).
#   - 6B_coal_d     : Four-focus spacing sweep d in {60, 90, 130, 180, 250, 340, 460, 640, 880} um
#                     (2 founders per focus, 9 x 5 = 45 runs) vs isolated single-focus reference (n = 8) (53 runs).
#   - 6C_strain     : 5x5 grid of relative viral RNA replication rate {0.55, 0.75, 1.00, 1.35, 1.80}
#                     and viral ISGF3 antagonism {0.20, 0.50, 1.00, 2.50, 6.00} on 800x800x400 um
#                     at 55 FFU (25 conditions x 5 seeds = 125 runs).

include(joinpath(@__DIR__, "..", "common", "AnalysisCommon.jl"))
using Random: Xoshiro, seed!

const NTASKS_S6_DEFAULT = 64
const MAX_WALL_SEC_S6   = 11.6 * 3600.0
const FRONT_EVERY_H     = 2.0
const RING_DR_UM        = 15.0

struct SpatialScalingCond
    cond_id::Int
    tier::Int             # 1 (2400^2 / 3200^2, 1x32 thr) | 2 (1600^2, 2x16 thr) | 3 (200^2..800^2, 4x8 thr)
    substage::String      # "6A_scale_1f" | "6A_scale_dens" | "6B_t001" | "6B_coal_d" | "6C_strain"
    cond_code::String
    L_xy::Float64
    L_z::Float64
    stroma_h::Float64
    mesh_ref::Int
    pattern::String       # "single" | "grid_areal" | "t001_foci" | "coal_quad"
    n_foci::Int
    spacing_d::Float64
    total_ffu::Float64
    cond_estab::Bool      # per-site establishment (`true`) vs tissue-wide establishment (`false` in 6B_t001)
    rep_mult::Float64
    evasion_mult::Float64
    sink_off::Bool
    n_seeds::Int
end

function build_spatial_scaling_conditions()
    conds = SpatialScalingCond[]

    # Tier 1: Macroscale domains 2400^2 and 3200^2 (3 conditions, 16 runs)
    push!(conds, SpatialScalingCond(1, 1, "6A_scale_1f",   "SCALE_1F_L2400_ref4", 2400.0, 400.0, 270.0, 4, "single",     1,   0.0,  55.0, true,  1.0, 1.0, false, 6))
    push!(conds, SpatialScalingCond(2, 1, "6A_scale_1f",   "SCALE_1F_L3200_ref3", 3200.0, 400.0, 270.0, 3, "single",     1,   0.0,  55.0, true,  1.0, 1.0, false, 6))
    push!(conds, SpatialScalingCond(3, 1, "6A_scale_dens", "SCALE_DENS_L2400_9F", 2400.0, 400.0, 270.0, 4, "grid_areal", 9, 800.0, 495.0, true,  1.0, 1.0, false, 4))

    # Tier 2: Wide sheet 1600x1600x400 um (26 conditions, 134 runs)
    push!(conds, SpatialScalingCond(4, 2, "6A_scale_1f",   "SCALE_1F_L1600_ref4", 1600.0, 400.0, 270.0, 4, "single",     1,   0.0,  55.0, true,  1.0, 1.0, false, 6))
    push!(conds, SpatialScalingCond(5, 2, "6A_scale_dens", "SCALE_DENS_L1600_4F", 1600.0, 400.0, 270.0, 4, "grid_areal", 4, 800.0, 220.0, true,  1.0, 1.0, false, 5))

    # 6B.1: Multisite dose splitting (240 FFU across k in {1, 2, 4, 9, 16, 25}) and dose sweep (30..2160 FFU at k in {1, 9})
    cid = 5
    for k_f in (1, 2, 4, 9, 16, 25)
        cid += 1
        cname = "T001_M240_k$(lpad(string(k_f), 2, '0'))"
        push!(conds, SpatialScalingCond(cid, 2, "6B_t001", cname, 1600.0, 400.0, 270.0, 4, "t001_foci", k_f, 0.0, 240.0, false, 1.0, 1.0, false, 5))
    end
    for k_f in (1, 9)
        for m_tot in (30.0, 90.0, 720.0, 2160.0)
            cid += 1
            cname = "T001_M$(round(Int, m_tot))_k$(lpad(string(k_f), 2, '0'))"
            push!(conds, SpatialScalingCond(cid, 2, "6B_t001", cname, 1600.0, 400.0, 270.0, 4, "t001_foci", k_f, 0.0, m_tot, false, 1.0, 1.0, false, 5))
        end
    end

    # 6B.2: Inter-focus spacing sweep (single-focus reference n = 8 + four-focus quad at 9 spacings d, n = 5 each)
    cid += 1 # 20
    push!(conds, SpatialScalingCond(cid, 2, "6B_coal_d", "COAL_REF_1F_45FFU", 1600.0, 400.0, 270.0, 4, "single", 1, 0.0, 45.0, true, 1.0, 1.0, false, 8))
    for d_um in (60.0, 90.0, 130.0, 180.0, 250.0, 340.0, 460.0, 640.0, 880.0)
        cid += 1 # 21..29
        cname = "COAL_4F_d$(lpad(string(round(Int, d_um)), 3, '0'))"
        push!(conds, SpatialScalingCond(cid, 2, "6B_coal_d", cname, 1600.0, 400.0, 270.0, 4, "coal_quad", 4, d_um, 180.0, true, 1.0, 1.0, false, 5))
    end

    # Tier 3: Domains 200^2, 400^2, 800^2 (ref=4 and ref=3) + 5x5 viral strain phase grid (29 conditions, 149 runs)
    # Note: cond_id 31..59 preserves 1-to-1 numeric cond_id alignment with the archived spatial scaling summary tables.
    cid = 30
    for (lxy, mref, cname) in (
        (200.0, 4, "SCALE_1F_L0200_ref4"),
        (400.0, 4, "SCALE_1F_L0400_ref4"),
        (800.0, 4, "SCALE_1F_L0800_ref4"),
        (800.0, 3, "SCALE_1F_L0800_ref3"),
    )
        cid += 1 # 31..34
        push!(conds, SpatialScalingCond(cid, 3, "6A_scale_1f", cname, lxy, 400.0, 270.0, mref, "single", 1, 0.0, 55.0, true, 1.0, 1.0, false, 6))
    end

    for (ir, rm) in enumerate((0.55, 0.75, 1.00, 1.35, 1.80))
        for (ie, em) in enumerate((0.20, 0.50, 1.00, 2.50, 6.00))
            cid += 1 # 35..59
            cname = "STRAIN_r$(ir)_e$(ie)"
            push!(conds, SpatialScalingCond(cid, 3, "6C_strain", cname, 800.0, 400.0, 270.0, 4, "single", 1, 0.0, 55.0, true, rm, em, false, 5))
        end
    end

    @assert length(conds) == 58 "Expected 58 conditions, got $(length(conds))"
    @assert sum(c.n_seeds for c in conds) == 299 "Expected 299 total runs, got $(sum(c.n_seeds for c in conds))"
    return conds
end

const SPATIAL_SCALING_CONDS = build_spatial_scaling_conditions()

# --- Center-anchored Common Random Numbers (CRN) for domain-size invariance ---

"""Injective 64-bit lattice node identifier relative to the sheet center `(ix_rel, iy_rel, iz)`."""
@inline function _crn_uid(tag::Int, ix_rel::Int, iy_rel::Int, iz::Int)::UInt64
    ux = UInt64(ix_rel + 4096) & 0x3FFF
    uy = UInt64(iy_rel + 4096) & 0x3FFF
    uz = UInt64(iz + 64)       & 0x00FF
    ut = UInt64(tag)           & 0x00FF
    return ux | (uy << 14) | (uz << 28) | (ut << 36)
end

"""SplitMix64 avalanche mixer for `(seed, tag, ix_rel, iy_rel, iz)`."""
@inline function _crn_mix(seed::Int, tag::Int, ix_rel::Int, iy_rel::Int, iz::Int)::UInt64
    z = (UInt64(seed) * 0x9E3779B97F4A7C15) ⊻ (_crn_uid(tag, ix_rel, iy_rel, iz) * 0xD1B54A32D192ED03)
    z = (z ⊻ (z >> 30)) * 0xBF58476D1CE4E5B9
    z = (z ⊻ (z >> 27)) * 0x94D049BB133111EB
    return z ⊻ (z >> 31)
end

"""
    initialize_center_coupled_model(u_init_single, ode_params; domain, ref, dt_abm, stroma_height, seed, jitter)

Construct a `TissueModel` identical in governing equations and parameters to `TSC.initialize_model`,
anchoring all stochastic cell attributes (`pos` jitter, `ace2_positive`, `momp_scale`, `rng_state`)
and resident stromal macrophages / NK cells to signed coordinates `(ix_rel, iy_rel, iz)` relative
to the domain center so the central region matches cell-for-cell across `200^2..3200^2` um^2 domains.
"""
function initialize_center_coupled_model(
    u_init_single, ode_params;
    domain::NTuple{3, Float64},
    ref::Int = 4,
    dt_abm::Float64 = 0.1,
    stroma_height::Float64 = 270.0,
    seed::Int = 1,
    jitter::Float64 = 0.5,
)
    rates   = ode_params.rates
    mech    = rates.mechanics
    epi     = rates.epithelium
    q_mac   = rates.macrophage
    q_nk    = rates.nk
    spacing = lattice_spacing(rates)
    cell_radius          = TSC.agent_radius(TSC.Epithelium, rates)
    n_mechanics_substeps = rates.numerical.n_mechanics_substeps
    resident_density     = Float64(q_mac.f_mac_res)
    resident_nk_density  = Float64(q_nk.f_nk_res)

    dom_um = map(d -> max(1, ceil(Int, d - 1e-9)), domain)
    g_um   = reduce(gcd, dom_um)
    bucket = 1
    for k in 1:g_um
        g_um % k == 0 && k <= spacing && (bucket = k)
    end
    domain_f = Float64.(dom_um)
    rng_abm  = Xoshiro(_crn_mix(seed, 90, 0, 0, 0))
    space    = ContinuousSpace(domain_f; periodic = false, spacing = Float64(bucket))
    abm      = StandardABM(TSC.TissueAgent, space;
                           agent_step! = dummystep, model_step! = dummystep,
                           rng = rng_abm, container = Dict, warn_deprecation = false)

    zero3 = SVector(0.0, 0.0, 0.0)
    nx = round(Int, domain_f[1] / spacing)
    ny = round(Int, domain_f[2] / spacing)
    n_epi_layers = round(Int, (domain_f[3] - stroma_height) / spacing)

    ix_half = iseven(nx) ? (nx ÷ 2) : ((nx + 1) ÷ 2)
    iy_half = iseven(ny) ? (ny ÷ 2) : ((ny + 1) ÷ 2)
    anchor_xy = (ix_half * spacing, iy_half * spacing)

    n_vars       = length(u_init_single)
    n_epithelial = nx * ny * n_epi_layers
    ode_matrix   = Matrix{Float64}(undef, n_vars, n_epithelial)
    for col in 1:n_epithelial
        ode_matrix[:, col] .= u_init_single
    end

    epi_agents   = Vector{TSC.TissueAgent}(undef, n_epithelial)
    epi_max_disp = 0.0
    half         = 0.5 * spacing
    ode_slot     = 0

    for iz in 1:n_epi_layers, iy in 1:ny, ix in 1:nx
        ode_slot += 1
        ix_rel = ix - ix_half
        iy_rel = iy - iy_half

        rng_ep = Xoshiro(_crn_mix(seed, 1, ix_rel, iy_rel, iz))
        x0 = (ix - 0.5) * spacing
        y0 = (iy - 0.5) * spacing
        z0 = stroma_height + (iz - 0.5) * spacing
        cx = clamp(x0 + jitter * (rand(rng_ep) - 0.5), half, domain_f[1] - half)
        cy = clamp(y0 + jitter * (rand(rng_ep) - 0.5), half, domain_f[2] - half)
        cz = clamp(z0 + jitter * (rand(rng_ep) - 0.5), stroma_height, domain_f[3] - half)
        pos  = SVector(cx, cy, cz)
        disp = sqrt((cx - x0)^2 + (cy - y0)^2 + (cz - z0)^2)
        disp > epi_max_disp && (epi_max_disp = disp)

        uid_ep = _crn_uid(10, ix_rel, iy_rel, iz)
        p_ace2 = TSC.ace2_layer_fraction(epi.f_epi_ace2, iz, n_epi_layers)

        epi_agents[ode_slot] = add_agent!(pos, abm;
            vel = zero3, kind = TSC.Epithelium, movable = false,
            radius = Float32(cell_radius), k_rep = Float32(mech.k_rep_epi),
            k_adh = Float32(mech.k_adh_epi), rel_adh_dist = Float32(mech.m_adh_range_epi),
            migration_speed = 0.0f0, persistence_time = 1.0f0, migration_bias = 0.0f0,
            motility_dir = zero3,
            ode_slot = Int32(ode_slot),
            ace2_positive = TSC.ace2_positive_draw(seed, uid_ep, p_ace2),
            momp_scale    = TSC.momp_scale_draw(seed, uid_ep, epi.m_epi_momp_spread),
            life = TSC.Alive, deathMode = TSC.NoDeath,
            solve_ode = false, latch_triggered = false, decay_counter = Int16(0),
            commit_level = 0.0f0, commit_pathway = TSC.NoDeath,
            commit_ratio_prev = (0.0f0, 0.0f0), secondary_necrosis = false,
            V_at_death = NaN32, damp_remaining = 0.0f0, fms_remaining = 0.0f0,
            corpse_remaining = 0.0f0, phago_contact_time = NaN32,
            is_recruited = false, is_activated = false, activity_timer = 0.0f0,
            damp_threshold = 0.0f0,
            birth_time = 0.0, lifespan = Inf32, gzmb_cooldown = 0.0f0,
            gzmb_hits_left = Int16(0), clearing_corpse = false,
            effero_timer = 0.0f0, cargo = 0.0f0, phago_target = Int32(0),
            prime_level = 0.0f0, il18_remaining = 0.0f0,
            cxcl8_store = Float32(epi.s_cxcl8_epi_basal) / Float32(epi.k_cxcl8_epi_rel),
            ccl2_store  = Float32(epi.s_ccl2_epi_basal)  / Float32(epi.k_ccl2_epi_rel),
            damp_store  = Float32(epi.Q_epi_damp),
            rng_state   = TSC.agent_stream_seed(seed, uid_ep),
            netosis_timer = Inf32, motility_timer = 0.0f0)
    end

    n_stroma_layers = round(Int, stroma_height / spacing)
    r_mac = TSC.agent_radius(TSC.MacrophageKind, rates)
    for iz_s in 1:n_stroma_layers, iy in 1:ny, ix in 1:nx
        ix_rel = ix - ix_half
        iy_rel = iy - iy_half
        rng_mc = Xoshiro(_crn_mix(seed, 2, ix_rel, iy_rel, iz_s))
        rand(rng_mc) < resident_density || continue
        cx = clamp((ix - 1 + rand(rng_mc)) * spacing, cell_radius, domain_f[1] - cell_radius)
        cy = clamp((iy - 1 + rand(rng_mc)) * spacing, cell_radius, domain_f[2] - cell_radius)
        cz = clamp((iz_s - 1 + rand(rng_mc)) * spacing, cell_radius, stroma_height - cell_radius)
        a_mc = TSC.spawn_immune!(abm, TSC.MacrophageKind, SVector(cx, cy, cz), mech, r_mac, rng_mc;
                                 is_recruited = false, lifespan = Inf32, birth_time = 0.0,
                                 migration_speed = 0.0,
                                 persistence_time = q_mac.tau_mac_persist,
                                 migration_bias = q_mac.f_mac_bias,
                                 il18_remaining = q_mac.Q_mac_il18,
                                 model_seed = seed)
        a_mc.rng_state      = TSC.agent_stream_seed(seed, _crn_uid(20, ix_rel, iy_rel, iz_s))
        a_mc.motility_timer = Float32(TSC.next_exponential!(a_mc) * q_mac.tau_mac_persist)
    end

    r_nk = TSC.agent_radius(TSC.NKKind, rates)
    for iz_s in 1:n_stroma_layers, iy in 1:ny, ix in 1:nx
        ix_rel = ix - ix_half
        iy_rel = iy - iy_half
        rng_nk = Xoshiro(_crn_mix(seed, 3, ix_rel, iy_rel, iz_s))
        rand(rng_nk) < resident_nk_density || continue
        cx = clamp((ix - 1 + rand(rng_nk)) * spacing, cell_radius, domain_f[1] - cell_radius)
        cy = clamp((iy - 1 + rand(rng_nk)) * spacing, cell_radius, domain_f[2] - cell_radius)
        cz = clamp((iz_s - 1 + rand(rng_nk)) * spacing, cell_radius, stroma_height - cell_radius)
        gz_h = TSC.draw_gzmb_budget(rng_nk, q_nk.N_nk_hits_rest)
        a_nk = TSC.spawn_immune!(abm, TSC.NKKind, SVector(cx, cy, cz), mech, r_nk, rng_nk;
                                 is_recruited = false, lifespan = Inf32, birth_time = 0.0,
                                 migration_speed = q_nk.v_nk_res,
                                 persistence_time = q_nk.tau_nk_persist,
                                 migration_bias = q_nk.f_nk_bias,
                                 gzmb_hits = gz_h,
                                 model_seed = seed)
        a_nk.rng_state      = TSC.agent_stream_seed(seed, _crn_uid(30, ix_rel, iy_rel, iz_s))
        a_nk.motility_timer = Float32(TSC.next_exponential!(a_nk) * q_nk.tau_nk_persist)
    end

    pde_dx   = Float32(spacing / ref)
    pde_dims = (round(Int, domain_f[1] / pde_dx),
                round(Int, domain_f[2] / pde_dx),
                round(Int, domain_f[3] / pde_dx))
    pde_fields = (V       = zeros(Float32, pde_dims),
                  TNF     = zeros(Float32, pde_dims),
                  IFN_I   = zeros(Float32, pde_dims),
                  IFN_III = zeros(Float32, pde_dims),
                  IFN_II  = zeros(Float32, pde_dims),
                  DAMP    = zeros(Float32, pde_dims),
                  CCL2    = zeros(Float32, pde_dims),
                  CXCL10  = zeros(Float32, pde_dims),
                  CXCL8   = zeros(Float32, pde_dims),
                  IL12_18 = zeros(Float32, pde_dims),
                  FMS     = zeros(Float32, pde_dims))
    voxel_vol = pde_dx^3

    n_voxels_tot = prod(pde_dims)
    epi_fp_idx   = Int32[]
    sizehint!(epi_fp_idx, n_epithelial * max(8, ref^3))
    epi_fp_ptr   = Vector{Int32}(undef, n_epithelial + 1)
    epi_fp_ptr[1] = Int32(1)
    for slot in 1:n_epithelial
        TSC.collect_footprint!(epi_fp_idx, pde_dims, epi_agents[slot].pos, pde_dx, cell_radius)
        epi_fp_ptr[slot + 1] = Int32(length(epi_fp_idx) + 1)
    end

    vox_cnt = zeros(Int32, n_voxels_tot)
    @inbounds for q in eachindex(epi_fp_idx)
        vox_cnt[epi_fp_idx[q]] += Int32(1)
    end
    n_epi_vox    = count(>(Int32(0)), vox_cnt)
    epi_vox      = Vector{Int32}(undef, n_epi_vox)
    epi_vox_ptr  = Vector{Int32}(undef, n_epi_vox + 1)
    vox_to_epi_u = zeros(Int32, n_voxels_tot)
    u_cur   = 0
    ptr_acc = Int32(1)
    @inbounds for v in 1:n_voxels_tot
        cnt = vox_cnt[v]
        cnt > Int32(0) || continue
        u_cur += 1
        epi_vox[u_cur]     = Int32(v)
        epi_vox_ptr[u_cur] = ptr_acc
        vox_to_epi_u[v]    = Int32(u_cur)
        vox_cnt[v]         = ptr_acc
        ptr_acc           += cnt
    end
    epi_vox_ptr[n_epi_vox + 1] = ptr_acc
    epi_vox_slot = Vector{Int32}(undef, length(epi_fp_idx))
    @inbounds for slot in 1:n_epithelial
        lo = epi_fp_ptr[slot]
        hi = epi_fp_ptr[slot + 1] - Int32(1)
        for q in lo:hi
            v = epi_fp_idx[q]
            pw = vox_cnt[v]
            epi_vox_slot[pw] = Int32(slot)
            vox_cnt[v] = pw + Int32(1)
        end
    end

    c_eq_basal = TSC._init_resting_tissue_state!(pde_fields, ode_matrix, abm, epi_agents,
                                                 epi_fp_idx, epi_fp_ptr, pde_dims, pde_dx,
                                                 domain_f, stroma_height, ref^3, dt_abm, ode_params)
    iz_stroma_init = 0
    while (iz_stroma_init + 0.5) * Float64(pde_dx) < stroma_height && iz_stroma_init < pde_dims[3]
        iz_stroma_init += 1
    end
    endo_activation = fill(Float32(rates.extracellular.f_endo_basal),
                           pde_dims[1], pde_dims[2], max(1, iz_stroma_init))

    irf1_rest   = Float64(u_init_single[state_index(ode_params, "signaling.IRF1")])
    aisgf3_rest = Float64(u_init_single[state_index(ode_params, "signaling.aISGF3")])
    ros_rest    = Float64(u_init_single[state_index(ode_params, "stress.ROS")])

    seed!(abmrng(abm), _crn_mix(seed, 90, 0, 0, 0))

    model = TSC.TissueModel(
        abm, n_epithelial, ode_matrix, pde_fields, pde_dx,
        0.0, dt_abm, dt_abm / n_mechanics_substeps, n_mechanics_substeps,
        Float32(mech.f_porosity), voxel_vol,
        domain_f, stroma_height, cell_radius, ref^3, seed,
        saturating_irf1(ode_params), saturating_aisgf3(ode_params),
        irf1_rest, aisgf3_rest, ros_rest,
        c_eq_basal, endo_activation,
        zeros(Float32, pde_dims), zeros(Float32, pde_dims), Int32[],
        Int32[], Float32[], Float32[], Float32[], Int8[], Int32[],
        zeros(Int32, length(pde_fields)),
        Int32[], Float32[], Float32[], Float32[], Int32[],
        Int32[], Int32[1], Int32[], Float32[],
        zeros(Float64, 5, n_epithelial),
        zeros(Float64, 6, 5, n_epithelial),
        zeros(Float64, 6, 5, n_epithelial),
        zeros(Float32, 6, 5, n_epithelial, 2),
        zeros(Int32, n_epithelial),
        Int32[], zeros(Int8, n_voxels_tot),
        zeros(Float32, pde_dims),
        epi_agents, nx, ny, n_epi_layers, spacing, epi_max_disp,
        epi_fp_idx, epi_fp_ptr,
        epi_vox, epi_vox_slot, epi_vox_ptr, vox_to_epi_u,
        Float32[], Float32[], Float32[], Float32[],
        Int32[], Int32[],
        zeros(Float32, n_epithelial), zeros(Float32, n_epithelial))

    return model, anchor_xy
end

# --- Multisite coordinates and inoculation protocols --------------------------

"""Return inoculation site centers `(x, y)` on the `Lx x Ly` epithelial sheet."""
function build_foci_coords(c::SpatialScalingCond)
    Lx, Ly = c.L_xy, c.L_xy
    cx, cy = 0.5 * Lx, 0.5 * Ly
    if c.pattern == "single"
        return NTuple{2, Float64}[(cx, cy)]
    elseif c.pattern == "grid_areal"
        m = max(1, round(Int, sqrt(c.n_foci)))
        tile = Lx / m
        out = NTuple{2, Float64}[]
        for iy in 1:m, ix in 1:m
            push!(out, ((ix - 0.5) * tile, (iy - 0.5) * tile))
        end
        return out
    elseif c.pattern == "coal_quad"
        h = 0.5 * c.spacing_d
        return NTuple{2, Float64}[
            (cx - h, cy - h),
            (cx + h, cy - h),
            (cx - h, cy + h),
            (cx + h, cy + h),
        ]
    elseif c.pattern == "t001_foci"
        k = c.n_foci
        k == 1 && return NTuple{2, Float64}[(cx, cy)]
        if k == 2
            return NTuple{2, Float64}[(cx - 250.0, cy), (cx + 250.0, cy)]
        end
        m = round(Int, sqrt(k))
        span = k <= 4 ? 500.0 : (k <= 9 ? 800.0 : 880.0)
        xs = range(cx - 0.5 * span, cx + 0.5 * span; length = m)
        ys = range(cy - 0.5 * span, cy + 0.5 * span; length = m)
        out = NTuple{2, Float64}[]
        for yv in ys, xv in xs
            push!(out, (Float64(xv), Float64(yv)))
        end
        return out
    else
        error("Unknown focus pattern: $(c.pattern)")
    end
end

"""
Deterministic inoculation of `n_per_focus` nearest superficial `ACE2+` epithelial cells
at each coordinate in `foci_xy` (1 productive virion entry per cell), using domain-invariant
tie-breaking for `6A_scale_1f` and `6B_coal_d`.
"""
function _inoculate_fixed_founders_foci!(
    model::TissueModel, ode_params, foci_xy::Vector{NTuple{2, Float64}};
    n_per_focus::Int = 2,
    jitter::Float64 = 0.5,
)
    i_ace2_free = state_index(ode_params, "virus.ACE2_free")
    i_ace2_int  = state_index(ode_params, "virus.ACE2_int")
    i_vrna      = state_index(ode_params, "virus.vRNA")
    z_top_nom   = model.stroma_height + (model.epi_nz - 0.5) * model.epi_spacing + 0.5 * jitter
    z_cut       = z_top_nom - 3.0 * model.epi_spacing

    infected_slots = Int[]
    scored = Tuple{NTuple{3, Float64}, Int}[]

    for (fx, fy) in foci_xy
        empty!(scored)
        @inbounds for slot in 1:model.n_epithelial
            ag = model.epi_agents[slot]
            (ag.life == TSC.Alive && ag.ace2_positive) || continue
            ag.pos[3] >= z_cut || continue
            model.ode_matrix[i_ace2_free, slot] >= 1.0 || continue
            slot in infected_slots && continue
            dx_r  = ag.pos[1] - fx
            dy_r  = ag.pos[2] - fy
            dz    = max(0.0, z_top_nom - ag.pos[3])
            score = hypot(dx_r, dy_r) + 2.0 * dz
            key   = (round(score; digits = 6), round(dx_r; digits = 6), round(dy_r; digits = 6))
            push!(scored, (key, slot))
        end
        sort!(scored, by = first)
        n_pick = min(n_per_focus, length(scored))
        for m in 1:n_pick
            sl = scored[m][2]
            model.ode_matrix[i_ace2_free, sl] = max(0.0, model.ode_matrix[i_ace2_free, sl] - 1.0)
            model.ode_matrix[i_ace2_int,  sl] += 1.0
            model.ode_matrix[i_vrna,      sl] += 1.0
            model.epi_agents[sl].solve_ode = true
            push!(infected_slots, sl)
        end
    end

    return (n_founders = length(infected_slots), n_infected_cells = length(infected_slots), infected_slots = infected_slots)
end

"""Multisite aerosol pellicle inoculation across `foci_xy` for `6A_scale_dens`, `6B_t001`, and `6C_strain`."""
function inoculate_multisite_foci!(model::TissueModel, p_use, c::SpatialScalingCond, foci_xy::Vector{NTuple{2, Float64}})
    k = length(foci_xy)
    ffu_each = c.total_ffu / max(1, k)
    spread_r = 22.0

    if c.cond_estab
        tot_fnd = 0
        infected_union = Set{Int}()
        for (fx, fy) in foci_xy
            r = inoculate_aerosol_pellicle!(model, p_use;
                                            challenge_ffu = ffu_each,
                                            center_xy = (fx, fy),
                                            spread_radius = spread_r,
                                            condition_on_establishment = true)
            tot_fnd += r.n_founders
            for sl in r.infected_slots
                push!(infected_union, sl)
            end
        end
        return (n_founders = tot_fnd, n_infected_cells = length(infected_union))
    else
        # In 6B_t001 dose-splitting tests, condition on >= 1 productive entry across the entire sheet
        # rather than forcing >= 1 entry at every sub-site independently.
        i_ace2_free = state_index(p_use, "virus.ACE2_free")
        i_ace2_int  = state_index(p_use, "virus.ACE2_int")
        i_vrna      = state_index(p_use, "virus.vRNA")
        af_bak = copy(@view model.ode_matrix[i_ace2_free, :])
        ai_bak = copy(@view model.ode_matrix[i_ace2_int,  :])

        for _ in 1:128
            tot_fnd = 0
            infected_union = Set{Int}()
            for (fx, fy) in foci_xy
                r = inoculate_aerosol_pellicle!(model, p_use;
                                                challenge_ffu = ffu_each,
                                                center_xy = (fx, fy),
                                                spread_radius = spread_r,
                                                condition_on_establishment = false)
                tot_fnd += r.n_founders
                for sl in r.infected_slots
                    push!(infected_union, sl)
                end
            end
            if tot_fnd > 0
                return (n_founders = tot_fnd, n_infected_cells = length(infected_union))
            end
            model.ode_matrix[i_ace2_free, :] .= af_bak
            model.ode_matrix[i_ace2_int,  :] .= ai_bak
            @inbounds for ag in model.epi_agents
                model.ode_matrix[i_vrna, ag.ode_slot] = 0.0
                ag.solve_ode = false
            end
        end
        r_fb = inoculate_aerosol_pellicle!(model, p_use;
                                           challenge_ffu = c.total_ffu,
                                           center_xy = foci_xy[1],
                                           spread_radius = spread_r,
                                           condition_on_establishment = true)
        return (n_founders = r_fb.n_founders, n_infected_cells = r_fb.n_infected_cells)
    end
end

# --- Radial wavefront tracking and linear expansion speed ---------------------

@inline function _p90_buf!(v::Vector{Float64})
    isempty(v) && return 0.0
    sort!(v)
    idx = clamp(ceil(Int, 0.90 * length(v)), 1, length(v))
    return v[idx]
end

"""Measure radial front positions for `V`, `IFN_III`, `IFN_I`, `AVP`, `TNF`, and stromal `DAMP`."""
function measure_radial_fronts!(
    r_inf_buf::Vector{Float64}, r_inv_buf::Vector{Float64},
    r_dead_buf::Vector{Float64}, r_avp_buf::Vector{Float64},
    ring_sum::Matrix{Float64}, ring_cnt::Vector{Int},
    model::TissueModel, cx::Float64, cy::Float64,
    iv::Int, i_avp::Int, v_min::Float64, avp_thresh::Float64,
    ifn3_thresh::Float64, ifn1_thresh::Float64,
    iz_epi_mid::Int, iz_str_top::Int,
)
    empty!(r_inf_buf); empty!(r_inv_buf); empty!(r_dead_buf); empty!(r_avp_buf)

    @inbounds for a in model.epi_agents
        slot = Int(a.ode_slot)
        r = hypot(a.pos[1] - cx, a.pos[2] - cy)
        if a.life == TSC.Alive
            vv = model.ode_matrix[iv, slot]
            if vv >= v_min
                push!(r_inf_buf, r)
                push!(r_inv_buf, r)
            end
            if a.solve_ode && model.ode_matrix[i_avp, slot] >= avp_thresh
                push!(r_avp_buf, r)
            end
        else
            push!(r_dead_buf, r)
            if isfinite(a.V_at_death) && Float64(a.V_at_death) >= v_min
                push!(r_inv_buf, r)
            end
        end
    end

    nx, ny, _ = size(model.pde_fields.V)
    dx = Float64(model.pde_dx)
    r_max = hypot(0.5 * model.domain[1], 0.5 * model.domain[2]) + 16.0
    n_rings = max(1, ceil(Int, r_max / RING_DR_UM) + 1)
    if size(ring_sum, 2) < n_rings
        ring_sum = zeros(Float64, 5, n_rings)
        ring_cnt = zeros(Int, n_rings)
    else
        fill!(ring_sum, 0.0)
        fill!(ring_cnt, 0)
    end

    fV    = model.pde_fields.V
    fIFN3 = model.pde_fields.IFN_III
    fIFN1 = model.pde_fields.IFN_I
    fTNF  = model.pde_fields.TNF
    fDAMP = model.pde_fields.DAMP

    @inbounds for iy in 1:ny, ix in 1:nx
        r = hypot((ix - 0.5) * dx - cx, (iy - 0.5) * dx - cy)
        b = clamp(floor(Int, r / RING_DR_UM) + 1, 1, n_rings)
        ring_cnt[b] += 1
        ring_sum[1, b] += Float64(fV[ix, iy, iz_epi_mid])
        ring_sum[2, b] += Float64(fIFN3[ix, iy, iz_epi_mid])
        ring_sum[3, b] += Float64(fIFN1[ix, iy, iz_epi_mid])
        ring_sum[4, b] += Float64(fTNF[ix, iy, iz_epi_mid])
        ring_sum[5, b] += Float64(fDAMP[ix, iy, iz_str_top])
    end

    r_v_pde = 0.0; r_ifn3 = 0.0; r_ifn1 = 0.0; r_tnf = 0.0; r_damp20 = 0.0
    @inbounds for b in 1:n_rings
        cnt = ring_cnt[b]
        cnt > 0 || continue
        rc = (b - 0.5) * RING_DR_UM
        (ring_sum[1, b] / cnt) >= 1.0e-2      && (r_v_pde  = rc)
        (ring_sum[2, b] / cnt) >= ifn3_thresh && (r_ifn3   = rc)
        (ring_sum[3, b] / cnt) >= ifn1_thresh && (r_ifn1   = rc)
        (ring_sum[4, b] / cnt) >= 1.0e-2      && (r_tnf    = rc)
        (ring_sum[5, b] / cnt) >= 20.0        && (r_damp20 = rc)
    end

    return (
        r_inf_alive_p90 = _p90_buf!(r_inf_buf),
        r_invaded_p90   = _p90_buf!(r_inv_buf),
        r_dead_p90      = _p90_buf!(r_dead_buf),
        r_avp_p90       = _p90_buf!(r_avp_buf),
        r_v_pde         = r_v_pde,
        r_ifn3          = r_ifn3,
        r_ifn1          = r_ifn1,
        r_tnf           = r_tnf,
        r_damp20        = r_damp20,
    )
end

"""Ordinary-least-squares radial expansion speed `dR/dt` (um/h) over active window `[t_lo, t_hi]`."""
function _front_speed(ts::Vector{Float64}, rs::Vector{Float64}, t_lo::Float64 = 10.0, t_hi::Float64 = 60.0)
    sx = 0.0; sy = 0.0; sxx = 0.0; sxy = 0.0; n = 0
    for (t, r) in zip(ts, rs)
        (t_lo <= t <= t_hi && r > 0.0) || continue
        n += 1
        sx  += t; sy  += r
        sxx += t * t; sxy += t * r
    end
    n >= 3 || return 0.0
    denom = n * sxx - sx * sx
    denom > 1.0e-9 || return 0.0
    return max(0.0, (n * sxy - sx * sy) / denom)
end

function prepare_spatial_scaling_params(c::SpatialScalingCond, base_r, p_wt, u_rest_wt::Vector{Float64})
    pairs = Tuple{Symbol, Symbol, Float64}[]
    if c.rep_mult != 1.0 || c.evasion_mult != 1.0
        push!(pairs, (:virus,     :k_vrna_rep,           Float64(base_r.virus.k_vrna_rep) * c.rep_mult))
        push!(pairs, (:signaling, :K50_isgf3_inhib_vrna, Float64(base_r.signaling.K50_isgf3_inhib_vrna) / c.evasion_mult))
    end
    p_init = isempty(pairs) ? p_wt : make_params(rates = build_rates_patch(pairs); validate = false)
    u_rest = isempty(pairs) ? u_rest_wt : Vector{Float64}(resting_state(p_init))
    return (p_init = p_init, p_step = p_init, u_rest = u_rest)
end

# --- Single-replicate 3D evaluation -------------------------------------------

function eval_spatial_scaling_seed(c::SpatialScalingCond, prep, seed::Int; sim_hours::Float64 = 120.0)
    t0 = time()
    p_init = prep.p_init
    p_step = prep.p_step
    domain_um = (c.L_xy, c.L_xy, c.L_z)

    if c.substage == "6A_scale_1f"
        model, anchor_xy = initialize_center_coupled_model(
            prep.u_rest, p_init;
            domain = domain_um, stroma_height = c.stroma_h, ref = c.mesh_ref, seed = seed)
        inoc = _inoculate_fixed_founders_foci!(model, p_init, [anchor_xy]; n_per_focus = 2)
        seed!(abmrng(model.abm), _crn_mix(seed, 90, 0, 0, 0))
        cx, cy = anchor_xy
    elseif c.substage == "6B_coal_d"
        model = initialize_model(
            prep.u_rest, p_init;
            domain = domain_um, stroma_height = c.stroma_h, ref = c.mesh_ref, seed = seed)
        foci_xy = build_foci_coords(c)
        inoc = _inoculate_fixed_founders_foci!(model, p_init, foci_xy; n_per_focus = 2)
        seed!(abmrng(model.abm), _crn_mix(seed, 777, 0, 0, 0))
        cx, cy = 0.5 * model.domain[1], 0.5 * model.domain[2]
    else
        model = initialize_model(
            prep.u_rest, p_init;
            domain = domain_um, stroma_height = c.stroma_h, ref = c.mesh_ref, seed = seed)
        foci_xy = build_foci_coords(c)
        inoc = inoculate_multisite_foci!(model, p_init, c, foci_xy)
        cx, cy = 0.5 * model.domain[1], 0.5 * model.domain[2]
    end

    Lx, Ly, _ = model.domain
    area_mm2  = (Lx * Ly) * 1.0e-6
    vox_vol   = Float64(model.voxel_volume)

    iv       = state_index(p_init, "virus.vRNA")
    i_avp    = state_index(p_init, "signaling.AVP")
    i_gzmb   = state_index(p_init, "stress.GZMB")
    i_gsdme  = state_index(p_init, "pyroptosis.GSDME")
    i_gsdmen = state_index(p_init, "pyroptosis.GSDME_N")
    i_mgsdme = state_index(p_init, "pyroptosis.mGSDME")
    i_acasp3 = state_index(p_init, "core.aCASP3")

    v_min       = Float64(p_init.rates.virus.K50_vrna_rep)
    avp_thresh  = 0.50 * Float64(p_init.rates.virus.K50_vrna_inhib_avp)
    ifn3_thresh = 5.0 * tonic_ifn3_nM(p_init.rates)
    ifn1_thresh = 5.0 * tonic_ifn1_nM(p_init.rates)

    dx = Float64(model.pde_dx)
    nx_p, ny_p, nz_p = size(model.pde_fields.V)
    iz_stroma = 0
    while (iz_stroma + 0.5) * dx < model.stroma_height && iz_stroma < nz_p
        iz_stroma += 1
    end
    iz_str_top = max(1, iz_stroma)
    iz_epi_mid = clamp(iz_stroma + cld(nz_p - iz_stroma, 2), 1, nz_p)

    focus_xy = Tuple{Int, Int}[]
    for iy in 1:ny_p, ix in 1:nx_p
        hypot((ix - 0.5) * dx - cx, (iy - 0.5) * dx - cy) <= 150.0 && push!(focus_xy, (ix, iy))
    end

    n_epi       = model.n_epithelial
    had_gzmb    = falses(n_epi)
    max_gzmb    = zeros(Float32, n_epi)
    prev_latch  = falses(n_epi)
    gzmb_events = Vector{NTuple{10, Any}}()

    fnames   = collect(Symbol, keys(model.pde_fields))
    peak_max = Dict{Symbol, Float64}(nm => 0.0 for nm in fnames)
    tot_peak = Dict{Symbol, Float64}(nm => 0.0 for nm in fnames)
    tot_auc  = Dict{Symbol, Float64}(nm => 0.0 for nm in fnames)

    stroma_damp_p95_peak      = 0.0
    stroma_damp_gt20_um2_peak = 0.0
    focus_damp_p95_peak       = 0.0
    endo_act_peak             = Float64(maximum(model.endo_activation))

    neu_peak_n = 0; mac_peak_n = 0; mac_act_peak_n = 0; nk_peak_n = 0; nk_lic_peak_n = 0; neu_net_peak_n = 0
    neu_onset_h = NaN; mac_onset_h = NaN; nk_onset_h = NaN
    v_tot_peak_t = 0.0

    r_inf_buf  = Float64[]; r_inv_buf = Float64[]; r_dead_buf = Float64[]; r_avp_buf = Float64[]
    r_max_init = hypot(0.5 * Lx, 0.5 * Ly) + 16.0
    n_rings0   = max(1, ceil(Int, r_max_init / RING_DR_UM) + 1)
    ring_sum   = zeros(Float64, 5, n_rings0)
    ring_cnt   = zeros(Int, n_rings0)

    front_ts   = Float64[]; front_rinv = Float64[]; front_rv = Float64[]
    front_rifn = Float64[]; front_ravp = Float64[]; front_rtnf = Float64[]
    front_rows = Vector{NTuple{10, Float64}}()

    r90_invaded_peak = 0.0
    r90_dead_120     = 0.0
    alive_96         = n_epi

    str_buf = Float32[]; foc_buf = Float32[]
    n_steps = round(Int, sim_hours / model.dt_abm)
    dt = model.dt_abm
    front_stride = max(1, round(Int, FRONT_EVERY_H / dt))

    for step in 1:n_steps
        model_step!(model, p_step)
        t = model.time

        @inbounds for a in model.epi_agents
            slot = Int(a.ode_slot)
            gz = Float32(model.ode_matrix[i_gzmb, slot])
            if gz > 1.0f-6
                had_gzmb[slot] = true
                gz > max_gzmb[slot] && (max_gzmb[slot] = gz)
            end
            if a.latch_triggered && !prev_latch[slot]
                prev_latch[slot] = true
                if had_gzmb[slot]
                    r_c = hypot(a.pos[1] - cx, a.pos[2] - cy)
                    gsdme_tot = model.ode_matrix[i_gsdme, slot] +
                                model.ode_matrix[i_gsdmen, slot] +
                                model.ode_matrix[i_mgsdme, slot]
                    mgs = model.ode_matrix[i_mgsdme, slot]
                    ac3 = model.ode_matrix[i_acasp3, slot]
                    vr  = model.ode_matrix[iv, slot]
                    dm  = a.deathMode == TSC.NecroptosisMode ? "Necroptosis" :
                          a.deathMode == TSC.ApoptosisMode   ? "Apoptosis"   :
                          a.deathMode == TSC.PyroptosisMode  ? "Pyroptosis"  : "Other"
                    push!(gzmb_events, (slot, r_c, t, Float64(max_gzmb[slot]), gsdme_tot, mgs, ac3, vr, dm, a.secondary_necrosis))
                end
            end
        end

        if step % 5 == 0 || step == n_steps
            dt_int = step == n_steps && (n_steps % 5 != 0) ? (n_steps % 5) * dt : 5.0 * dt
            for nm in fnames
                f = getfield(model.pde_fields, nm)
                mx = Float64(maximum(f))
                mx > peak_max[nm] && (peak_max[nm] = mx)
                scale_tot = nm === :V ? vox_vol : (vox_vol * Float64(model.phi_porosity) * 1.0e-9)
                tot_now = Float64(sum(f)) * scale_tot
                if tot_now > tot_peak[nm]
                    tot_peak[nm] = tot_now
                    nm === :V && t >= 24.0 && (v_tot_peak_t = t)
                end
                tot_auc[nm] += tot_now * dt_int
            end

            _, d_p95 = _p95_stroma_field!(str_buf, model.pde_fields.DAMP, iz_str_top)
            d_p95 > stroma_damp_p95_peak && (stroma_damp_p95_peak = d_p95)

            n_gt20 = 0
            fD = model.pde_fields.DAMP
            @inbounds for iy in 1:ny_p, ix in 1:nx_p
                fD[ix, iy, iz_str_top] >= 20.0f0 && (n_gt20 += 1)
            end
            area_gt20 = n_gt20 * dx * dx
            area_gt20 > stroma_damp_gt20_um2_peak && (stroma_damp_gt20_um2_peak = area_gt20)

            if !isempty(focus_xy)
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

            emx = Float64(maximum(model.endo_activation))
            emx > endo_act_peak && (endo_act_peak = emx)
        end

        n_neu_rec = 0; n_neu_net = 0; n_mac_rec = 0; n_mac_act = 0; n_nk_rec = 0; n_nk_lic = 0
        for a in allagents(model.abm)
            a.kind == TSC.Epithelium && continue
            if a.kind == TSC.NeutrophilKind
                if a.life == TSC.Alive
                    a.is_recruited && (n_neu_rec += 1)
                else
                    n_neu_net += 1
                end
            elseif a.kind == TSC.MacrophageKind
                a.is_recruited && (n_mac_rec += 1)
                a.is_activated && (n_mac_act += 1)
            elseif a.kind == TSC.NKKind
                a.is_recruited && (n_nk_rec += 1)
                a.is_activated && (n_nk_lic += 1)
            end
        end
        isnan(neu_onset_h) && n_neu_rec >= 1 && (neu_onset_h = t)
        isnan(mac_onset_h) && n_mac_rec >= 1 && (mac_onset_h = t)
        isnan(nk_onset_h)  && n_nk_rec  >= 1 && (nk_onset_h  = t)
        n_neu_rec > neu_peak_n     && (neu_peak_n     = n_neu_rec)
        n_neu_net > neu_net_peak_n && (neu_net_peak_n = n_neu_net)
        n_mac_rec > mac_peak_n     && (mac_peak_n     = n_mac_rec)
        n_mac_act > mac_act_peak_n && (mac_act_peak_n = n_mac_act)
        n_nk_rec  > nk_peak_n      && (nk_peak_n      = n_nk_rec)
        n_nk_lic  > nk_lic_peak_n  && (nk_lic_peak_n  = n_nk_lic)

        if isapprox(t, 96.0; atol = 1.0e-5)
            alive_96 = count(a -> a.life == TSC.Alive, model.epi_agents)
        end

        if step % front_stride == 0 || step == n_steps
            fr = measure_radial_fronts!(r_inf_buf, r_inv_buf, r_dead_buf, r_avp_buf,
                                        ring_sum, ring_cnt, model, cx, cy,
                                        iv, i_avp, v_min, avp_thresh, ifn3_thresh, ifn1_thresh,
                                        iz_epi_mid, iz_str_top)
            fr.r_invaded_p90 > r90_invaded_peak && (r90_invaded_peak = fr.r_invaded_p90)
            step == n_steps && (r90_dead_120 = fr.r_dead_p90)

            push!(front_ts,   round(t; digits = 2))
            push!(front_rinv, fr.r_invaded_p90)
            push!(front_rv,   fr.r_v_pde)
            push!(front_rifn, fr.r_ifn3)
            push!(front_ravp, fr.r_avp_p90)
            push!(front_rtnf, fr.r_tnf)

            if c.n_foci == 1
                push!(front_rows, (
                    round(t; digits = 2),
                    fr.r_inf_alive_p90,
                    fr.r_invaded_p90,
                    fr.r_dead_p90,
                    fr.r_avp_p90,
                    fr.r_v_pde,
                    fr.r_ifn3,
                    fr.r_ifn1,
                    fr.r_tnf,
                    fr.r_damp20,
                ))
            end
        end
    end

    att = death_attribution(model, v_min)
    alive_120 = count(a -> a.life == TSC.Alive, model.epi_agents)
    n_sec_nec = count(a -> a.secondary_necrosis, model.epi_agents)
    n_cleared = count(a -> a.life == TSC.ClearedMatrix, model.epi_agents)

    v_inv_speed  = _front_speed(front_ts, front_rinv, 8.0, 60.0)
    v_vpde_speed = _front_speed(front_ts, front_rv,   8.0, 60.0)
    v_ifn3_speed = _front_speed(front_ts, front_rifn, 4.0, 36.0)
    v_avp_speed  = _front_speed(front_ts, front_ravp, 6.0, 48.0)
    v_tnf_speed  = _front_speed(front_ts, front_rtnf, 8.0, 60.0)
    xi_adv       = v_inv_speed / max(v_avp_speed, 0.05)

    n_gzmb_deaths = length(gzmb_events)
    n_gzmb_pyro   = count(ev -> ev[9] == "Pyroptosis", gzmb_events)
    n_gzmb_apo    = count(ev -> ev[9] == "Apoptosis",  gzmb_events)

    kvs = Pair{String, Any}[
        "cond_id"              => c.cond_id,
        "tier"                 => c.tier,
        "substage"             => c.substage,
        "cond_code"            => c.cond_code,
        "l_xy_um"              => c.L_xy,
        "l_z_um"               => c.L_z,
        "area_mm2"             => area_mm2,
        "mesh_ref"             => c.mesh_ref,
        "pattern"              => c.pattern,
        "n_foci"               => c.n_foci,
        "spacing_d_um"         => c.spacing_d,
        "total_ffu"            => c.total_ffu,
        "rep_mult"             => c.rep_mult,
        "evasion_mult"         => c.evasion_mult,
        "sink_off"             => c.sink_off,
        "seed"                 => seed,
        "n_founders"           => inoc.n_founders,
        "n_inoculated"         => inoc.n_infected_cells,
        "n_epithelial"         => n_epi,
        "alive_96h"            => alive_96,
        "alive_120h"           => alive_120,
        "survival_frac_120h"   => alive_120 / max(1, n_epi),
        "n_deaths"             => att.n_total,
        "deaths_per_mm2"       => att.n_total / area_mm2,
        "deaths_per_focus"     => att.n_total / max(1, c.n_foci),
        "n_necroptosis"        => att.n_necroptosis,
        "n_apoptosis"          => att.n_apoptosis,
        "n_pyroptosis"         => att.n_pyroptosis,
        "n_secondary_necrosis" => n_sec_nec,
        "n_cleared_corpses"    => n_cleared,
        "n_necro_inf"          => att.counts[(TSC.NecroptosisMode, true)],
        "n_necro_byst"         => att.counts[(TSC.NecroptosisMode, false)],
        "n_apo_inf"            => att.counts[(TSC.ApoptosisMode, true)],
        "n_apo_byst"           => att.counts[(TSC.ApoptosisMode, false)],
        "n_pyro_inf"           => att.counts[(TSC.PyroptosisMode, true)],
        "n_pyro_byst"          => att.counts[(TSC.PyroptosisMode, false)],
        "r90_invaded_peak_um"  => r90_invaded_peak,
        "r90_dead_120h_um"     => r90_dead_120,
        "v_invaded_um_h"       => v_inv_speed,
        "v_vpde_um_h"          => v_vpde_speed,
        "v_ifn3_um_h"          => v_ifn3_speed,
        "v_avp_um_h"           => v_avp_speed,
        "v_tnf_um_h"           => v_tnf_speed,
        "xi_wave_ratio"        => xi_adv,
        "v_tot_peak_t_h"       => v_tot_peak_t,
        "v_tot_virions_peak"   => tot_peak[:V],
        "v_tot_virions_auc"    => tot_auc[:V],
        "v_auc_per_mm2"        => tot_auc[:V] / area_mm2,
        "v_auc_per_focus"      => tot_auc[:V] / max(1, c.n_foci),
        "ifn_iii_fmol_auc"     => tot_auc[:IFN_III],
        "ifn_i_fmol_auc"       => tot_auc[:IFN_I],
        "tnf_fmol_auc"         => tot_auc[:TNF],
        "damp_fmol_auc"        => tot_auc[:DAMP],
        "cxcl10_fmol_auc"      => tot_auc[:CXCL10],
        "peak_max_v"           => peak_max[:V],
        "peak_max_ifn_iii"     => peak_max[:IFN_III],
        "peak_max_tnf"         => peak_max[:TNF],
        "peak_max_damp"        => peak_max[:DAMP],
        "stroma_damp_p95_peak" => stroma_damp_p95_peak,
        "focus_damp_p95_peak"  => focus_damp_p95_peak,
        "stroma_damp_gt20_um2" => stroma_damp_gt20_um2_peak,
        "endo_act_peak"        => endo_act_peak,
        "neu_onset_h"          => neu_onset_h,
        "neu_peak_n"           => neu_peak_n,
        "neu_net_peak_n"       => neu_net_peak_n,
        "mac_onset_h"          => mac_onset_h,
        "mac_peak_n"           => mac_peak_n,
        "mac_act_peak_n"       => mac_act_peak_n,
        "nk_onset_h"           => nk_onset_h,
        "nk_peak_n"            => nk_peak_n,
        "nk_lic_peak_n"        => nk_lic_peak_n,
        "n_gzmb_deaths"        => n_gzmb_deaths,
        "n_gzmb_apo"           => n_gzmb_apo,
        "n_gzmb_pyro"          => n_gzmb_pyro,
        "wall_s"               => time() - t0,
    ]

    return (kvs = kvs, front_rows = front_rows, gzmb_events = gzmb_events)
end

# --- Tiered SLURM array scheduling & worker execution -------------------------

"""
Build deterministic task assignments across `n_tasks`.
For `n_tasks == 64` (default `epic` array size), partitions runs across memory/thread tiers:
  - Tasks  1..16: Tier 1 (16 runs on 2400^2 / 3200^2, 1 run per task at 1x32 threads)
  - Tasks 17..48: Tier 2 (134 runs on 1600^2, ~4 runs per task at 2x16 threads)
  - Tasks 49..64: Tier 3 (149 runs on <=800^2, ~9 runs per task at 4x8 threads)
"""
function build_spatial_scaling_schedule(conds::Vector{SpatialScalingCond}, n_tasks::Int = NTASKS_S6_DEFAULT)
    t1 = Tuple{Int, Int}[]
    t2 = Tuple{Int, Int}[]
    t3 = Tuple{Int, Int}[]
    for (idx, c) in enumerate(conds)
        for s in 1:c.n_seeds
            if c.tier == 1
                push!(t1, (idx, s))
            elseif c.tier == 2
                push!(t2, (idx, s))
            else
                push!(t3, (idx, s))
            end
        end
    end

    sched = [Tuple{Int, Int}[] for _ in 1:n_tasks]
    if n_tasks == NTASKS_S6_DEFAULT
        for (k, u) in enumerate(t1)
            tid = 1 + ((k - 1) % 16)
            push!(sched[tid], u)
        end
        for (k, u) in enumerate(t2)
            tid = 17 + ((k - 1) % 32)
            push!(sched[tid], u)
        end
        for (k, u) in enumerate(t3)
            tid = 49 + ((k - 1) % 16)
            push!(sched[tid], u)
        end
    else
        all_u = vcat(t1, t2, t3)
        for (k, u) in enumerate(all_u)
            tid = 1 + ((k - 1) % n_tasks)
            push!(sched[tid], u)
        end
    end
    return sched
end

function run_worker_spatial_scaling!(
    wrk_id::Int, n_wrk::Int, task_id::Int, n_tasks::Int, out_dir::AbstractString;
    sim_hours::Float64 = 120.0,
    cond_filter::AbstractString = "",
)
    t_start = time()
    sched = build_spatial_scaling_schedule(SPATIAL_SCALING_CONDS, n_tasks)
    task_units = sched[task_id]
    if !isempty(cond_filter)
        task_units = [u for u in task_units if SPATIAL_SCALING_CONDS[u[1]].cond_code == cond_filter]
    end
    my_units = [task_units[k] for k in wrk_id:n_wrk:length(task_units)]
    isempty(my_units) && return nothing

    base_r = default_rates()
    p_wt   = make_params()
    u_wt   = Vector{Float64}(resting_state(p_wt))
    prep_cache = Dict{Int, Any}()

    seed_path = joinpath(out_dir, "wrk_$(wrk_id)_s6_seeds.csv")
    fr_path   = joinpath(out_dir, "wrk_$(wrk_id)_s6_fronts.csv")
    gz_path   = joinpath(out_dir, "wrk_$(wrk_id)_s6_gzmb_cells.csv")

    open(seed_path, "w") do io_seed
        open(fr_path, "w") do io_fr
            open(gz_path, "w") do io_gz
                w_seed = false; w_fr = false; w_gz = false
                for (u_run, (cidx, seed)) in enumerate(my_units)
                    (time() - t_start) > MAX_WALL_SEC_S6 && break
                    c = SPATIAL_SCALING_CONDS[cidx]
                    prep = get!(prep_cache, cidx) do
                        prepare_spatial_scaling_params(c, base_r, p_wt, u_wt)
                    end
                    res = eval_spatial_scaling_seed(c, prep, seed; sim_hours = sim_hours)

                    if !w_seed
                        write_kv_header(io_seed, res.kvs; snake_case = true)
                        w_seed = true
                    end
                    write_kv_row(io_seed, res.kvs)
                    flush(io_seed)

                    for (tf, r_ia, r_inv, r_dd, r_avp, r_vp, r_i3, r_i1, r_tn, r_d20) in res.front_rows
                        kvs_f = Pair{String, Any}[
                            "cond_id"            => c.cond_id,
                            "substage"           => c.substage,
                            "cond_code"          => c.cond_code,
                            "l_xy_um"            => c.L_xy,
                            "rep_mult"           => c.rep_mult,
                            "evasion_mult"       => c.evasion_mult,
                            "sink_off"           => c.sink_off,
                            "seed"               => seed,
                            "time_h"             => tf,
                            "r_inf_alive_p90_um" => r_ia,
                            "r_invaded_p90_um"   => r_inv,
                            "r_dead_p90_um"      => r_dd,
                            "r_avp_p90_um"       => r_avp,
                            "r_vpde_um"          => r_vp,
                            "r_ifn3_um"          => r_i3,
                            "r_ifn1_um"          => r_i1,
                            "r_tnf_um"           => r_tn,
                            "r_damp20_um"        => r_d20,
                        ]
                        if !w_fr
                            write_kv_header(io_fr, kvs_f; snake_case = true)
                            w_fr = true
                        end
                        write_kv_row(io_fr, kvs_f)
                    end
                    flush(io_fr)

                    for (slot, r_c, tc, m_gz, g_tot, m_gs, ac3, vr, dm, sec_n) in res.gzmb_events
                        kvs_g = Pair{String, Any}[
                            "cond_id"               => c.cond_id,
                            "substage"              => c.substage,
                            "cond_code"             => c.cond_code,
                            "l_xy_um"               => c.L_xy,
                            "seed"                  => seed,
                            "slot"                  => slot,
                            "r_center_um"           => r_c,
                            "t_commit_h"            => tc,
                            "max_gzmb"              => m_gz,
                            "gsdme_total_at_commit" => g_tot,
                            "mgsdme_at_commit"      => m_gs,
                            "acasp3_at_commit"      => ac3,
                            "vrna_at_commit"        => vr,
                            "death_mode"            => dm,
                            "secondary_necrosis"    => sec_n,
                        ]
                        if !w_gz
                            write_kv_header(io_gz, kvs_g; snake_case = true)
                            w_gz = true
                        end
                        write_kv_row(io_gz, kvs_g)
                    end
                    flush(io_gz)

                    GC.gc()
                    println("[wrk $(wrk_id)] cond=$(c.cond_code) (L=$(Int(c.L_xy))) seed=$(seed) done $(u_run)/$(length(my_units)) (elapsed $(round((time() - t_start) / 60.0, digits = 1)) min)")
                    flush(stdout)
                end
            end
        end
    end
    return nothing
end

function merge_worker_csvs(out_dir::AbstractString, pattern_prefix::String, final_name::String, n_wrk::Int)
    final_path = joinpath(out_dir, final_name)
    wrote_header = false
    open(final_path, "w") do io_out
        for w in 1:n_wrk
            p = joinpath(out_dir, "wrk_$(w)_$(pattern_prefix).csv")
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
    return final_path
end

function print_spatial_scaling_manifest()
    sched = build_spatial_scaling_schedule(SPATIAL_SCALING_CONDS, NTASKS_S6_DEFAULT)
    tot_runs = sum(length, sched)
    by_sub = Dict{String, Tuple{Int, Int}}()
    for c in SPATIAL_SCALING_CONDS
        prev = get(by_sub, c.substage, (0, 0))
        by_sub[c.substage] = (prev[1] + 1, prev[2] + c.n_seeds)
    end
    println("Section 2.5 spatial scaling & viral strains: $(length(SPATIAL_SCALING_CONDS)) conditions, $(tot_runs) replicate runs")
    for sub in sort!(collect(keys(by_sub)))
        nc, nr = by_sub[sub]
        println("  $(rpad(sub, 16)) -> $(lpad(string(nc), 2)) conditions, $(lpad(string(nr), 3)) runs")
    end
    return nothing
end

function run_smoke_spatial_scaling!()
    println("=== SMOKE VERIFICATION: SECTION 2.5 SPATIAL SCALING & VIRAL STRAINS ===")
    print_spatial_scaling_manifest()

    base_r = default_rates()
    p_wt   = make_params()
    u_wt   = Vector{Float64}(resting_state(p_wt))

    # Verify bit-identical relative coordinates of the 2 central founders across 200^2, 400^2, and 800^2 domains
    for sd in 1:2
        ref_offsets = nothing
        for lxy in (200.0, 400.0, 800.0)
            m, anc = initialize_center_coupled_model(u_wt, p_wt; domain = (lxy, lxy, 400.0), stroma_height = 270.0, ref = 3, seed = sd)
            inc = _inoculate_fixed_founders_foci!(m, p_wt, [anc]; n_per_focus = 2)
            @assert inc.n_founders == 2 && inc.n_infected_cells == 2
            offs = [(round(m.epi_agents[sl].pos[1] - anc[1]; digits = 6),
                     round(m.epi_agents[sl].pos[2] - anc[2]; digits = 6),
                     round(m.epi_agents[sl].pos[3];          digits = 6)) for sl in inc.infected_slots]
            if ref_offsets === nothing
                ref_offsets = offs
            else
                @assert offs == ref_offsets "Founder coordinate mismatch at L=$(lxy), seed=$(sd)"
            end
        end
        println("  CRN founder invariance verified for seed=$(sd): rel_xyz=$(ref_offsets)")
    end

    for cname in ("SCALE_1F_L0200_ref4", "T001_M240_k09", "COAL_4F_d180", "STRAIN_r5_e5")
        idx = findfirst(c -> c.cond_code == cname, SPATIAL_SCALING_CONDS)
        c = SPATIAL_SCALING_CONDS[idx]
        c_fast = c.L_xy > 800.0 ?
            SpatialScalingCond(c.cond_id, c.tier, c.substage, c.cond_code, 400.0, 400.0, 270.0, 4,
                               c.pattern, c.n_foci, min(c.spacing_d, 180.0), c.total_ffu, c.cond_estab,
                               c.rep_mult, c.evasion_mult, c.sink_off, 1) : c
        prep = prepare_spatial_scaling_params(c_fast, base_r, p_wt, u_wt)
        res  = eval_spatial_scaling_seed(c_fast, prep, 1; sim_hours = 0.2)
        d_map = Dict(res.kvs)
        println("  OK $(cname): n_epi=$(d_map["n_epithelial"]), founders=$(d_map["n_founders"]), wall=$(round(d_map["wall_s"], digits=2))s")
    end
    println("=== SECTION 2.5 SMOKE PASSED ===")
    return nothing
end

function _resolve_s6_num_tasks()
    cli_val = parse_cli_option(ARGS, "num-tasks")
    cli_val !== nothing && return max(1, parse(Int, strip(cli_val)))
    for env_key in ("CLUSTER_NUM_TASKS", "SLURM_ARRAY_TASK_COUNT", "SLURM_ARRAY_TASK_MAX")
        raw = strip(get(ENV, env_key, ""))
        !isempty(raw) && return max(1, parse(Int, raw))
    end
    if haskey(ENV, "CLUSTER_TASK_ID") || haskey(ENV, "SLURM_ARRAY_TASK_ID")
        return NTASKS_S6_DEFAULT
    end
    return 1
end

function run_master_spatial_scaling!()
    mode = resolve_analysis_mode(; default = "run")
    if mode in ("list", "manifest") || "--list" in ARGS || "--manifest" in ARGS || "--dry-run" in ARGS
        print_spatial_scaling_manifest()
        return nothing
    elseif mode == "smoke" || "--smoke" in ARGS
        run_smoke_spatial_scaling!()
        return nothing
    end

    n_tasks = _resolve_s6_num_tasks()
    task_id = resolve_task_id(; default = 1)
    if isempty(parse_cli_option(ARGS, "task-id") === nothing ? "" : "1") &&
       !haskey(ENV, "CLUSTER_TASK_ID") && !haskey(ENV, "SLURM_ARRAY_TASK_ID") &&
       !isempty(ARGS) && all(isdigit, ARGS[1])
        task_id = parse(Int, ARGS[1])
    end
    (1 <= task_id <= n_tasks) || error("Expected task_id in 1..$(n_tasks), got $(task_id)")

    sim_h_str = parse_cli_option(ARGS, "sim-hours"; default = "120.0")
    sim_hours = parse(Float64, strip(sim_h_str))
    cond_flt  = something(parse_cli_option(ARGS, "cond-code"; default = ""), "")

    out_dir = resolve_output_dir("05_spatial_scaling_and_variants")
    sched = build_spatial_scaling_schedule(SPATIAL_SCALING_CONDS, n_tasks)
    task_units = sched[task_id]
    if !isempty(cond_flt)
        task_units = [u for u in task_units if SPATIAL_SCALING_CONDS[u[1]].cond_code == cond_flt]
    end
    isempty(task_units) && return nothing

    # Memory-safe worker count determined by the largest domain tier assigned to this task
    min_tier = minimum(SPATIAL_SCALING_CONDS[u[1]].tier for u in task_units)
    target_wrk = min_tier == 1 ? 1 : (min_tier == 2 ? 2 : 4)
    n_wrk = min(target_wrk, max(1, length(task_units)), max(1, Threads.nthreads()))
    thr_w = max(1, fld(Threads.nthreads(), n_wrk))

    println("=== SECTION 2.5 SPATIAL SCALING & VIRAL STRAINS (TASK $(task_id)/$(n_tasks), TIER=$(min_tier)) ===")
    println("Units in task: $(length(task_units)) | workers: $(n_wrk) x $(thr_w) threads | out_dir: $(out_dir)")
    flush(stdout)

    if n_wrk == 1
        run_worker_spatial_scaling!(1, 1, task_id, n_tasks, out_dir; sim_hours = sim_hours, cond_filter = cond_flt)
    else
        julia_bin = joinpath(Sys.BINDIR, Base.julia_exename())
        proj_dir  = normpath(joinpath(@__DIR__, "..", ".."))
        script_f  = @__FILE__
        procs = Base.Process[]
        for w in 1:n_wrk
            cmd_args = String[
                julia_bin,
                "--startup-file=no",
                "--project=$(proj_dir)",
                "--threads=$(thr_w)",
                script_f,
                "--worker",
                string(w),
                string(n_wrk),
                string(task_id),
                string(n_tasks),
                out_dir,
                string(sim_hours),
                cond_flt,
            ]
            cmd_env = addenv(Cmd(cmd_args),
                             "JULIA_NUM_THREADS" => string(thr_w),
                             "OPENBLAS_NUM_THREADS" => "1")
            push!(procs, run(pipeline(cmd_env, stdout = stdout, stderr = stderr); wait = false))
            sleep(0.40)
        end
        for p in procs
            wait(p)
        end
    end

    merge_worker_csvs(out_dir, "s6_seeds",      "spatial_scaling_seeds.csv",      n_wrk)
    merge_worker_csvs(out_dir, "s6_fronts",     "spatial_scaling_fronts.csv",     n_wrk)
    merge_worker_csvs(out_dir, "s6_gzmb_cells", "spatial_scaling_gzmb_cells.csv", n_wrk)

    println("=== SECTION 2.5 TASK $(task_id)/$(n_tasks) COMPLETED ===")
    flush(stdout)
    return nothing
end

if !isempty(ARGS) && ARGS[1] == "--worker"
    run_worker_spatial_scaling!(
        parse(Int, ARGS[2]),
        parse(Int, ARGS[3]),
        parse(Int, ARGS[4]),
        parse(Int, ARGS[5]),
        ARGS[6];
        sim_hours = length(ARGS) >= 7 ? parse(Float64, ARGS[7]) : 120.0,
        cond_filter = length(ARGS) >= 8 ? ARGS[8] : "",
    )
elseif !isdefined(@__MODULE__, :SPATIAL_SCALING_LIBRARY_ONLY)
    run_master_spatial_scaling!()
end
