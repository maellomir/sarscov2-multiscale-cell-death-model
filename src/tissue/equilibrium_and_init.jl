# equilibrium_and_init.jl — Continuous 3D mucosal tissue assembly (`initialize_model`),
# homeostatic 3D pre-equilibration (`_init_resting_tissue_state!`), and inoculation protocols.

"""
    initialize_model(u_init_single, ode_params; domain, cell_radius, ref, dt_abm,
                     n_mechanics_substeps, stroma_height, seed, resident_density,
                     resident_nk_density, jitter) -> TissueModel

Construct the continuous 3D stratified mucosal tissue model, precompute forward and transpose
epithelial CSR footprints, and pre-equilibrate extracellular fields and epithelial receptors
to their uninfected steady state.
"""
function initialize_model(u_init_single, ode_params;
                           domain::NTuple{3, Float64} = ode_params.rates.numerical.L_domain,
                           cell_radius::Float64 = agent_radius(Epithelium, ode_params.rates),
                           ref::Int = 4,
                           dt_abm::Float64 = 0.1,
                           n_mechanics_substeps::Int = ode_params.rates.numerical.n_mechanics_substeps,
                           stroma_height::Float64 = domain[3] > ode_params.rates.mechanics.L_stroma ?
                               Float64(ode_params.rates.mechanics.L_stroma) :
                               max(0.0, Float64(domain[3] - ode_params.rates.mechanics.L_epi)),
                           seed::Int = 42,
                           resident_density::Float64 = ode_params.rates.macrophage.f_mac_res,
                           resident_nk_density::Float64 = ode_params.rates.nk.f_nk_res,
                           jitter::Float64 = 0.5)
    rates = ode_params.rates
    mech  = rates.mechanics
    epi   = rates.epithelium
    q_mac = rates.macrophage
    q_nk  = rates.nk
    spacing = lattice_spacing(rates)

    rng = Xoshiro(seed)
    dom_um = map(d -> max(1, ceil(Int, d - 1e-9)), domain)
    g_um = reduce(gcd, dom_um)
    bucket = 1
    for k in 1:g_um
        g_um % k == 0 && k <= spacing && (bucket = k)
    end
    grid_spacing = Float64(bucket)
    domain = Float64.(dom_um)
    space = ContinuousSpace(domain; periodic = false, spacing = grid_spacing)
    abm = StandardABM(TissueAgent, space;
                       agent_step! = dummystep, model_step! = dummystep,
                       rng = rng, container = Dict, warn_deprecation = false)

    zero3 = SVector(0.0, 0.0, 0.0)

    # --- Stratified squamous epithelial sheet with small positional jitter ---
    nx = round(Int, domain[1] / spacing)
    ny = round(Int, domain[2] / spacing)
    n_epi_layers = round(Int, (domain[3] - stroma_height) / spacing)

    n_vars = length(u_init_single)
    n_epithelial = nx * ny * n_epi_layers
    ode_matrix = Matrix{Float64}(undef, n_vars, n_epithelial)
    for col in 1:n_epithelial
        ode_matrix[:, col] .= u_init_single
    end

    epi_agents = Vector{TissueAgent}(undef, n_epithelial)
    epi_max_disp = 0.0
    ode_slot = 0
    for iz in 1:n_epi_layers, iy in 1:ny, ix in 1:nx
        ode_slot += 1
        half = spacing / 2
        x0 = (ix - 0.5) * spacing
        y0 = (iy - 0.5) * spacing
        z0 = stroma_height + (iz - 0.5) * spacing
        cx = clamp(x0 + jitter * (rand(rng) - 0.5), half, domain[1] - half)
        cy = clamp(y0 + jitter * (rand(rng) - 0.5), half, domain[2] - half)
        cz = clamp(z0 + jitter * (rand(rng) - 0.5), stroma_height, domain[3] - half)
        pos = SVector(cx, cy, cz)
        disp = sqrt((cx - x0)^2 + (cy - y0)^2 + (cz - z0)^2)
        disp > epi_max_disp && (epi_max_disp = disp)

        epi_agents[ode_slot] = add_agent!(pos, abm;
                   vel = zero3, kind = Epithelium, movable = false,
                   radius = Float32(cell_radius), k_rep = Float32(mech.k_rep_epi),
                   k_adh = Float32(mech.k_adh_epi), rel_adh_dist = Float32(mech.m_adh_range_epi),
                   migration_speed = 0.0f0, persistence_time = 1.0f0, migration_bias = 0.0f0,
                   motility_dir = zero3,
                   ode_slot = Int32(ode_slot),
                   ace2_positive = ace2_positive_draw(seed, ode_slot,
                       ace2_layer_fraction(epi.f_epi_ace2, iz, n_epi_layers)),
                   momp_scale = momp_scale_draw(seed, ode_slot, epi.m_epi_momp_spread),
                   life = Alive, deathMode = NoDeath,
                   solve_ode = false, latch_triggered = false, decay_counter = Int16(0),
                   commit_level = 0.0f0, commit_pathway = NoDeath,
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
                   ccl2_store  = Float32(epi.s_ccl2_epi_basal) / Float32(epi.k_ccl2_epi_rel),
                   damp_store  = Float32(epi.Q_epi_damp),
                   rng_state = agent_stream_seed(seed, ode_slot),
                   netosis_timer = Inf32, motility_timer = 0.0f0)
    end

    # --- Tissue-resident macrophages in vascularized lamina propria (`z < stroma_height`) ---
    n_stroma_layers = round(Int, stroma_height / spacing)
    r_mac = agent_radius(MacrophageKind, rates)
    for iz in 1:n_stroma_layers, iy in 1:ny, ix in 1:nx
        rand(rng) < resident_density || continue

        cx = clamp((ix - 1 + rand(rng)) * spacing, cell_radius, domain[1] - cell_radius)
        cy = clamp((iy - 1 + rand(rng)) * spacing, cell_radius, domain[2] - cell_radius)
        cz = clamp((iz - 1 + rand(rng)) * spacing, cell_radius, stroma_height - cell_radius)
        pos = SVector(cx, cy, cz)

        spawn_immune!(abm, MacrophageKind, pos, mech, r_mac, rng;
                       is_recruited = false, lifespan = Inf32, birth_time = 0.0,
                       migration_speed = 0.0,
                       persistence_time = q_mac.tau_mac_persist,
                       migration_bias = q_mac.f_mac_bias,
                       il18_remaining = q_mac.Q_mac_il18,
                       model_seed = seed)
    end

    # --- Tissue-resident stromal NK cells (`z < stroma_height`) ---
    r_nk = agent_radius(NKKind, rates)
    for iz in 1:n_stroma_layers, iy in 1:ny, ix in 1:nx
        rand(rng) < resident_nk_density || continue

        cx = clamp((ix - 1 + rand(rng)) * spacing, cell_radius, domain[1] - cell_radius)
        cy = clamp((iy - 1 + rand(rng)) * spacing, cell_radius, domain[2] - cell_radius)
        cz = clamp((iz - 1 + rand(rng)) * spacing, cell_radius, stroma_height - cell_radius)
        pos = SVector(cx, cy, cz)

        spawn_immune!(abm, NKKind, pos, mech, r_nk, rng;
                       is_recruited = false, lifespan = Inf32, birth_time = 0.0,
                       migration_speed = q_nk.v_nk_res,
                       persistence_time = q_nk.tau_nk_persist,
                       migration_bias = q_nk.f_nk_bias,
                       gzmb_hits = draw_gzmb_budget(rng, q_nk.N_nk_hits_rest),
                       model_seed = seed)
    end

    # --- 3D Cartesian PDE grid (`ref` subvoxels per epithelial lattice spacing) ---
    pde_dx = Float32(spacing / ref)
    pde_dims = (round(Int, domain[1] / pde_dx),
                round(Int, domain[2] / pde_dx),
                round(Int, domain[3] / pde_dx))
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

    # --- Precomputed forward and transpose CSR maps for stationary epithelium ---
    n_voxels_tot = prod(pde_dims)
    epi_fp_idx = Int32[]
    sizehint!(epi_fp_idx, n_epithelial * max(8, ref^3))
    epi_fp_ptr = Vector{Int32}(undef, n_epithelial + 1)
    epi_fp_ptr[1] = Int32(1)
    for slot in 1:n_epithelial
        collect_footprint!(epi_fp_idx, pde_dims, epi_agents[slot].pos, pde_dx, cell_radius)
        epi_fp_ptr[slot + 1] = Int32(length(epi_fp_idx) + 1)
    end

    vox_cnt = zeros(Int32, n_voxels_tot)
    @inbounds for q in eachindex(epi_fp_idx)
        vox_cnt[epi_fp_idx[q]] += Int32(1)
    end
    n_epi_vox = count(>(Int32(0)), vox_cnt)
    epi_vox = Vector{Int32}(undef, n_epi_vox)
    epi_vox_ptr = Vector{Int32}(undef, n_epi_vox + 1)
    vox_to_epi_u = zeros(Int32, n_voxels_tot)
    u_cur = 0
    ptr_acc = Int32(1)
    @inbounds for v in 1:n_voxels_tot
        c = vox_cnt[v]
        c > Int32(0) || continue
        u_cur += 1
        epi_vox[u_cur] = Int32(v)
        epi_vox_ptr[u_cur] = ptr_acc
        vox_to_epi_u[v] = Int32(u_cur)
        vox_cnt[v] = ptr_acc
        ptr_acc += c
    end
    epi_vox_ptr[n_epi_vox + 1] = ptr_acc
    epi_vox_slot = Vector{Int32}(undef, length(epi_fp_idx))
    @inbounds for slot in 1:n_epithelial
        lo = epi_fp_ptr[slot]
        hi = epi_fp_ptr[slot + 1] - Int32(1)
        for q in lo:hi
            v = epi_fp_idx[q]
            pos_w = vox_cnt[v]
            epi_vox_slot[pos_w] = Int32(slot)
            vox_cnt[v] = pos_w + Int32(1)
        end
    end

    c_eq_basal = _init_resting_tissue_state!(pde_fields, ode_matrix, abm, epi_agents,
                                             epi_fp_idx, epi_fp_ptr, pde_dims, pde_dx,
                                             domain, stroma_height, ref^3, dt_abm, ode_params)
    iz_stroma_init = 0
    while (iz_stroma_init + 0.5) * Float64(pde_dx) < stroma_height && iz_stroma_init < pde_dims[3]
        iz_stroma_init += 1
    end
    endo_activation = fill(Float32(rates.extracellular.f_endo_basal),
                           pde_dims[1], pde_dims[2], max(1, iz_stroma_init))

    irf1_rest   = Float64(u_init_single[state_index(ode_params, "signaling.IRF1")])
    aisgf3_rest = Float64(u_init_single[state_index(ode_params, "signaling.aISGF3")])
    ros_rest    = Float64(u_init_single[state_index(ode_params, "stress.ROS")])

    dt_mechanics = dt_abm / n_mechanics_substeps

    return TissueModel(abm, n_epithelial, ode_matrix, pde_fields, pde_dx,
                       0.0, dt_abm, dt_mechanics, n_mechanics_substeps,
                       Float32(mech.f_porosity), voxel_vol,
                       domain, stroma_height, cell_radius, ref^3, seed,
                       saturating_irf1(ode_params),
                       saturating_aisgf3(ode_params),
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
end

"""Analytical steady state of a single epithelial receptor block at ligand concentration `c` (nM)."""
@inline function _receptor_steady_state(c::Float64, s_R::Float64, k_on::Float64,
                                        k_off::Float64, k_int::Float64,
                                        k_rec::Float64, k_turn::Float64,
                                        k_lyso::Float64, k_ci::Float64,
                                        has_empty::Bool)
    denom_end = k_rec + k_lyso
    f_lyso = denom_end > 0.0 ? k_lyso / denom_end : 0.0
    denom_b = k_off + k_turn + k_int
    alpha = denom_b > 0.0 ? (k_on * c) / denom_b : 0.0
    loss_b = k_turn + f_lyso * k_int
    denom_r = k_turn + f_lyso * k_ci + loss_b * alpha
    R = denom_r > 0.0 ? s_R / denom_r : 0.0
    B = alpha * R
    if denom_end > 0.0
        if has_empty
            I = (k_int * B) / denom_end
            E = (k_ci * R) / denom_end
        else
            I = (k_int * B + k_ci * R) / denom_end
            E = 0.0
        end
    else
        I = 0.0
        E = 0.0
    end
    k_net = denom_b > 0.0 ? (k_on * (k_turn + k_int) / denom_b) * R : 0.0
    return (R, B, I, E, k_net)
end

"""Solve a 1D steady reaction-diffusion tridiagonal system along a grid axis."""
function _solve_vertical_tridiag!(c::Vector{Float64}, cp::Vector{Float64},
                                  dp::Vector{Float64}, diff_rate::Float64,
                                  base_diag::Vector{Float64},
                                  sink_diag::Vector{Float64},
                                  rhs::Vector{Float64})
    n = length(c)
    n == 0 && return c
    if n == 1
        d1 = base_diag[1] + sink_diag[1]
        c[1] = d1 > 0.0 ? max(0.0, rhs[1] / d1) : 0.0
        return c
    end
    @inbounds begin
        b1 = base_diag[1] + sink_diag[1]
        cp[1] = -diff_rate / b1
        dp[1] = rhs[1] / b1
        for i in 2:n
            sub = -diff_rate
            sup = i < n ? -diff_rate : 0.0
            denom = (base_diag[i] + sink_diag[i]) - sub * cp[i - 1]
            cp[i] = sup / denom
            dp[i] = (rhs[i] - sub * dp[i - 1]) / denom
        end
        c[n] = max(0.0, dp[n])
        for i in (n - 1):-1:1
            c[i] = max(0.0, dp[i] - cp[i] * c[i + 1])
        end
    end
    return c
end

"""
Pre-equilibrate uninfected 3D tissue fields and epithelial receptor pools at `t = 0`:
zero ACE2 in ACE2-negative cells, relax constitutive `CXCL8` and `CCL2` under the discrete
3D LOD operator (including resident macrophage uptake), and equilibrate `IFN_I`/`IFNAR`
and `IFN_III`/`IFNLR`.
"""
function _init_resting_tissue_state!(pde_fields, ode_matrix::Matrix{Float64}, abm,
                                     epi_agents::Vector{TissueAgent},
                                     epi_fp_idx::Vector{Int32},
                                     epi_fp_ptr::Vector{Int32},
                                     pde_dims::NTuple{3, Int}, pde_dx::Float32,
                                     domain::NTuple{3, Float64},
                                     stroma_height::Float64,
                                     subvoxels_per_cell::Int,
                                     dt_abm::Float64, ode_params)
    n_epithelial = length(epi_agents)

    # --- 1. Zero surface and endosomal ACE2 in ACE2-negative epithelial cells ---
    i_ace2_free  = state_index(ode_params, "virus.ACE2_free")
    i_ace2_bound = state_index(ode_params, "virus.V_ACE2")
    i_ace2_int   = state_index(ode_params, "virus.ACE2_int")
    @inbounds for slot in 1:n_epithelial
        if !epi_agents[slot].ace2_positive
            ode_matrix[i_ace2_free,  slot] = 0.0
            ode_matrix[i_ace2_bound, slot] = 0.0
            ode_matrix[i_ace2_int,   slot] = 0.0
        end
    end

    pnx, pny, pnz = pde_dims
    empty_basal() = (CCL2   = zeros(Float32, pde_dims),
                     CXCL8  = zeros(Float32, pde_dims),
                     CXCL10 = zeros(Float32, pde_dims))
    n_epithelial == 0 && return empty_basal()

    n_xy = pnx * pny
    (n_xy == 0 || pnz == 0) && return empty_basal()

    mech  = ode_params.rates.mechanics
    epi   = ode_params.rates.epithelium
    sig   = ode_params.rates.signaling
    ext   = ode_params.rates.extracellular
    q_mac = ode_params.rates.macrophage
    n_sub = max(1, Int(ode_params.rates.numerical.n_diffusion_substeps))
    dt_sub_target = Float32(dt_abm / n_sub)

    dx64   = Float64(pde_dx)
    dx2    = dx64 * dx64
    phi64  = Float64(mech.f_porosity)
    cb64   = cytoplasm_to_interstitial(phi64)
    subvox = Float64(subvoxels_per_cell)
    gain64 = cb64 * subvox
    V_site = (dx64^3) * subvox

    w_epi    = zeros(Float64, pnz)
    w_epi_3d = zeros(Float32, pde_dims)
    @inbounds for slot in 1:n_epithelial
        epi_agents[slot].life == Alive || continue
        lo = epi_fp_ptr[slot]
        hi = epi_fp_ptr[slot + 1] - Int32(1)
        hi >= lo || continue
        n_fp = Float64(hi - lo + 1)
        share_z  = 1.0 / (n_fp * n_xy)
        share_3d = Float32(gain64 / n_fp)
        for q in lo:hi
            v = Int(epi_fp_idx[q])
            iz = (v - 1) ÷ n_xy + 1
            w_epi[iz]   += share_z
            w_epi_3d[v] += share_3d
        end
    end

    cap_mac_ccl2 = zeros(Float64, pnz)
    cap_mac_3d   = zeros(Float32, pde_dims)
    u_max_ccl2   = Float64(q_mac.u_mac_ccl2)
    k_half_ccl2  = Float64(q_mac.K50_mac_up_ccl2)
    if u_max_ccl2 > 0.0
        V_mac64 = Float64(q_mac.V_mac)
        boost_mac = cell_to_interstitial(V_mac64, V_site, phi64)
        r_cap = sphere_radius(V_mac64) + dx64
        fp_tmp = Int32[]
        for ag in allagents(abm)
            (ag.kind == MacrophageKind && ag.life == Alive) || continue
            empty!(fp_tmp)
            n_fp = collect_footprint!(fp_tmp, pde_dims, ag.pos, pde_dx, r_cap)
            n_fp > 0 || continue
            cap_vox   = u_max_ccl2 * boost_mac * subvox / n_fp
            cap_share = cap_vox / n_xy
            cap_v32   = Float32(cap_vox)
            @inbounds for p in 1:n_fp
                v  = Int(fp_tmp[p])
                iz = (v - 1) ÷ n_xy + 1
                cap_mac_ccl2[iz] += cap_share
                cap_mac_3d[v]    += cap_v32
            end
        end
    end

    iz_stroma = 0
    while (iz_stroma + 0.5) * dx64 < stroma_height && iz_stroma < pnz
        iz_stroma += 1
    end

    k_apical = Float64(ext.k_apical_clear)
    k_str    = Float64(ext.k_basal_clear)
    props    = pde_field_properties(ext)
    Σ_endo   = Float64(sig.k_endo_exit)

    cp_buf   = zeros(Float64, pnz)
    dp_buf   = zeros(Float64, pnz)
    base_d   = zeros(Float64, pnz)
    sink_d   = zeros(Float64, pnz)
    rhs_z    = zeros(Float64, pnz)
    c_prof   = zeros(Float64, pnz)
    gx_buf   = ones(Float64, pnx)
    gy_buf   = ones(Float64, pny)

    function setup_base_diag!(pr; k_lat_override::Union{Nothing, Float64} = nothing)
        D     = Float64(pr.D)
        k_deg = Float64(pr.k_deg)
        diff_r = D > 0.0 ? D / dx2 : 0.0
        leak_b = D > 0.0 ? sqrt(D * (k_deg + k_str)) / dx64 : 0.0
        leak_a = D > 0.0 ? k_apical / dx64 : 0.0
        k_lat  = if k_lat_override !== nothing
            k_lat_override
        elseif D > 0.0
            2.0 * sqrt(D * k_deg) * (1.0 / domain[1] + 1.0 / domain[2])
        else
            0.0
        end
        @inbounds for iz in 1:pnz
            kb = (iz <= iz_stroma ? k_deg + k_str : k_deg) + k_lat
            if pnz == 1
                base_d[iz] = leak_b + leak_a + kb
            elseif iz == 1
                base_d[iz] = diff_r + leak_b + kb
            elseif iz == pnz
                base_d[iz] = diff_r + leak_a + kb
            else
                base_d[iz] = 2.0 * diff_r + kb
            end
        end
        return diff_r
    end

    function solve_lateral_factor!(g::Vector{Float64}, n::Int, D::Float64,
                                   k_deg::Float64, k_eff::Float64)
        if n <= 1 || D <= 0.0 || k_deg <= 0.0 || k_eff <= 0.0
            fill!(g, 1.0)
            return 0.0
        end
        dr = D / dx2
        ll = sqrt(D * k_deg) / dx64
        bd = Vector{Float64}(undef, n)
        sd = zeros(Float64, n)
        rh = fill(k_eff, n)
        cp_l = Vector{Float64}(undef, n)
        dp_l = Vector{Float64}(undef, n)
        @inbounds for i in 1:n
            bd[i] = (i == 1 || i == n ? dr + ll : 2.0 * dr) + k_eff
        end
        _solve_vertical_tridiag!(g, cp_l, dp_l, dr, bd, sd, rh)
        mg = sum(g) / n
        if mg > 0.0
            @inbounds for i in 1:n
                g[i] /= mg
            end
            return mg < 1.0 ? k_eff * (1.0 / mg - 1.0) : 0.0
        else
            fill!(g, 1.0)
            return 0.0
        end
    end

    function exact_lateral_rate(pr, cz::Vector{Float64}, rhs_sum::Float64)
        cz_sum = sum(cz)
        k_eff = cz_sum > 0.0 ? rhs_sum / cz_sum : Float64(pr.k_deg)
        kx = solve_lateral_factor!(gx_buf, pnx, Float64(pr.D), Float64(pr.k_deg), k_eff)
        ky = solve_lateral_factor!(gy_buf, pny, Float64(pr.D), Float64(pr.k_deg), k_eff)
        return kx + ky
    end

    function fill_3d_separable!(fld::Array{Float32, 3}, cz::Vector{Float64},
                                pr, rhs_sum::Float64)
        exact_lateral_rate(pr, cz, rhs_sum)
        @inbounds for iz in 1:pnz
            cz_i = cz[iz]
            for iy in 1:pny
                cyz = cz_i * gy_buf[iy]
                for ix in 1:pnx
                    fld[ix, iy, iz] = Float32(cyz * gx_buf[ix])
                end
            end
        end
    end

    # --- Fixed-point relaxation under the discrete 3D LOD operator ---
    fld_prev = similar(pde_fields.CXCL8)
    function _relax_3d_chemokine_eq!(fld::Array{Float32, 3}, pr, q_basal::Float64, has_mac_sink::Bool)
        Float64(pr.D) > 0.0 || return nothing
        q32 = Float32(q_basal)
        dx2_f32 = pde_dx * pde_dx
        n_vox = pnx * pny * pnz
        use_threads_eq = Threads.nthreads() > 1 && (n_vox >= 32_768)
        for (dt32, n_iters, check_conv) in ((0.5f0, 40, false), (0.1f0, 60, false), (dt_sub_target, 600, true))
            dt32 > 0.0f0 || continue
            β = Float32(pr.D) * dt32 / dx2_f32
            β > 0.0f0 || continue
            decay_sub     = exp(-Float32(pr.k_deg) * dt32)
            decay_str_sub = exp(-(Float32(pr.k_deg) + Float32(k_str)) * dt32)
            leak_lat   = Float32(sqrt(Float64(pr.D) * Float64(pr.k_deg))) * dt32 / pde_dx
            leak_basal = Float32(sqrt(Float64(pr.D) * (Float64(pr.k_deg) + k_str))) * dt32 / pde_dx
            leak_ap    = Float32(k_apical) * dt32 / pde_dx
            cpx, imx = thomas_factors(pnx, β, leak_lat, leak_lat)
            cpy, imy = thomas_factors(pny, β, leak_lat, leak_lat)
            cpz, imz = thomas_factors(pnz, β, leak_basal, leak_ap)
            dt_q32 = dt32 * q32
            dt64   = Float64(dt32)
            for iter in 1:n_iters
                check_step = check_conv && iter >= 80 && (iter % 20 == 0)
                check_step && copyto!(fld_prev, fld)
                @inbounds for iz in 1:pnz
                    d = iz <= iz_stroma ? decay_str_sub : decay_sub
                    d == 1.0f0 && continue
                    base = (iz - 1) * n_xy
                    @simd for i in 1:n_xy
                        fld[base + i] *= d
                    end
                end
                if has_mac_sink
                    @inbounds for v in 1:n_vox
                        cm = cap_mac_3d[v]
                        sw = w_epi_3d[v]
                        if cm == 0.0f0
                            sw != 0.0f0 && (fld[v] += dt_q32 * sw)
                        else
                            rhs_v = Float64(fld[v]) + dt64 * q_basal * Float64(sw)
                            dc_v  = dt64 * Float64(cm)
                            b_q   = k_half_ccl2 + dc_v - rhs_v
                            fld[v] = Float32(max(0.0, 0.5 * (sqrt(b_q * b_q + 4.0 * k_half_ccl2 * rhs_v) - b_q)))
                        end
                    end
                else
                    @inbounds @simd for v in 1:n_vox
                        fld[v] += dt_q32 * w_epi_3d[v]
                    end
                end
                sweep_x!(fld, cpx, imx, β, pnx, pny, pnz, use_threads_eq)
                sweep_y!(fld, cpy, imy, β, pnx, pny, pnz, use_threads_eq)
                sweep_z!(fld, cpz, imz, β, pnx, pny, pnz, use_threads_eq)
                if check_step
                    max_diff = 0.0f0
                    @inbounds for v in 1:n_vox
                        df = abs(fld[v] - fld_prev[v])
                        df > max_diff && (max_diff = df)
                    end
                    max_diff <= 1.0f-7 && break
                end
            end
        end
        return nothing
    end

    # --- 2a. Homeostatic CXCL8 ---
    q_cxcl8 = Float64(epi.s_cxcl8_epi_basal)
    if q_cxcl8 > 0.0
        fill!(sink_d, 0.0)
        @inbounds for iz in 1:pnz
            rhs_z[iz] = (q_cxcl8 * gain64) * w_epi[iz]
        end
        rhs_tot = sum(rhs_z)
        diff_r = setup_base_diag!(props.CXCL8)
        _solve_vertical_tridiag!(c_prof, cp_buf, dp_buf, diff_r, base_d, sink_d, rhs_z)
        for _ in 1:2
            kl = exact_lateral_rate(props.CXCL8, c_prof, rhs_tot)
            diff_r = setup_base_diag!(props.CXCL8; k_lat_override = kl)
            _solve_vertical_tridiag!(c_prof, cp_buf, dp_buf, diff_r, base_d, sink_d, rhs_z)
        end
        fill_3d_separable!(pde_fields.CXCL8, c_prof, props.CXCL8, rhs_tot)
        _relax_3d_chemokine_eq!(pde_fields.CXCL8, props.CXCL8, q_cxcl8, false)
    end
    c_eq_cxcl8 = copy(pde_fields.CXCL8)

    # --- 2b. Homeostatic CCL2 (including saturating uptake by resident macrophages) ---
    q_ccl2 = Float64(epi.s_ccl2_epi_basal)
    if q_ccl2 > 0.0
        @inbounds for iz in 1:pnz
            rhs_z[iz] = (q_ccl2 * gain64) * w_epi[iz]
        end
        rhs_tot = sum(rhs_z)
        diff_r = setup_base_diag!(props.CCL2)
        fill!(c_prof, 0.0)
        for pass in 1:15
            if pass == 5 || pass == 10
                kl = exact_lateral_rate(props.CCL2, c_prof, rhs_tot)
                diff_r = setup_base_diag!(props.CCL2; k_lat_override = kl)
            end
            @inbounds for iz in 1:pnz
                sink_d[iz] = cap_mac_ccl2[iz] > 0.0 ?
                             cap_mac_ccl2[iz] / (k_half_ccl2 + c_prof[iz]) : 0.0
            end
            _solve_vertical_tridiag!(c_prof, cp_buf, dp_buf, diff_r, base_d, sink_d, rhs_z)
        end
        fill_3d_separable!(pde_fields.CCL2, c_prof, props.CCL2, rhs_tot)
        _relax_3d_chemokine_eq!(pde_fields.CCL2, props.CCL2, q_ccl2, u_max_ccl2 > 0.0)
    end
    c_eq_ccl2 = copy(pde_fields.CCL2)

    # --- 2c. Homeostatic IFN_I and IFNAR steady state ---
    q_ifn1 = Float64(epi.s_ifn_i_epi_basal)
    if q_ifn1 > 0.0
        diff_r = setup_base_diag!(props.IFN_I)
        fill!(c_prof, 0.0)
        @inbounds for iz in 1:pnz
            rhs_z[iz] = (q_ifn1 * gain64) * w_epi[iz]
        end
        rhs_tot = sum(rhs_z)
        s_ifnar = Float64(sig.s_ifnar_basal)
        kon1  = Float64(sig.k_ifnar_on);  koff1 = Float64(sig.k_ifnar_off)
        kint1 = Float64(sig.k_ifnar_int)
        krec1 = 0.0
        ktrn1 = Float64(sig.k_ifnar_deg)
        klys1 = Σ_endo
        kci1  = Float64(sig.k_ifnar_ci)
        for pass in 1:15
            if pass == 5 || pass == 10
                kl = exact_lateral_rate(props.IFN_I, c_prof, rhs_tot)
                diff_r = setup_base_diag!(props.IFN_I; k_lat_override = kl)
            end
            @inbounds for iz in 1:pnz
                if w_epi[iz] > 0.0
                    _, _, _, _, k_net = _receptor_steady_state(
                        c_prof[iz], s_ifnar, kon1, koff1, kint1, krec1, ktrn1, klys1, kci1, true)
                    sink_d[iz] = k_net * gain64 * w_epi[iz]
                else
                    sink_d[iz] = 0.0
                end
            end
            _solve_vertical_tridiag!(c_prof, cp_buf, dp_buf, diff_r, base_d, sink_d, rhs_z)
        end
        fill_3d_separable!(pde_fields.IFN_I, c_prof, props.IFN_I, rhs_tot)
        i_r1 = state_index(ode_params, "signaling.IFNAR_free")
        i_b1 = state_index(ode_params, "signaling.aIFNAR")
        i_i1 = state_index(ode_params, "signaling.aIFNAR_int")
        i_e1 = state_index(ode_params, "signaling.IFNAR_int")
        f_ifn1 = pde_fields.IFN_I
        @inbounds for slot in 1:n_epithelial
            lo = epi_fp_ptr[slot]
            hi = epi_fp_ptr[slot + 1] - Int32(1)
            acc = 0.0
            for q in lo:hi
                acc += Float64(f_ifn1[epi_fp_idx[q]])
            end
            cbar = acc / max(1, hi - lo + 1)
            R, B, I, E, _ = _receptor_steady_state(
                cbar, s_ifnar, kon1, koff1, kint1, krec1, ktrn1, klys1, kci1, true)
            ode_matrix[i_r1, slot] = R
            ode_matrix[i_b1, slot] = B
            ode_matrix[i_i1, slot] = I
            ode_matrix[i_e1, slot] = E
        end
    end

    # --- 2d. Homeostatic IFN_III and IFNLR steady state ---
    q_ifn3 = Float64(epi.s_ifn_iii_epi_basal)
    if q_ifn3 > 0.0
        diff_r = setup_base_diag!(props.IFN_III)
        fill!(c_prof, 0.0)
        @inbounds for iz in 1:pnz
            rhs_z[iz] = (q_ifn3 * gain64) * w_epi[iz]
        end
        rhs_tot = sum(rhs_z)
        s_ifnlr = Float64(sig.s_ifnlr_basal)
        kon3  = Float64(sig.k_ifnlr_on);  koff3 = Float64(sig.k_ifnlr_off)
        kint3 = Float64(sig.k_ifnlr_int)
        frec3 = Float64(sig.f_ifnlr_rec)
        krec3 = frec3 * Σ_endo
        ktrn3 = Float64(sig.k_ifnlr_deg)
        klys3 = (1.0 - frec3) * Σ_endo
        for pass in 1:15
            if pass == 5 || pass == 10
                kl = exact_lateral_rate(props.IFN_III, c_prof, rhs_tot)
                diff_r = setup_base_diag!(props.IFN_III; k_lat_override = kl)
            end
            @inbounds for iz in 1:pnz
                if w_epi[iz] > 0.0
                    _, _, _, _, k_net = _receptor_steady_state(
                        c_prof[iz], s_ifnlr, kon3, koff3, kint3, krec3, ktrn3, klys3, 0.0, false)
                    sink_d[iz] = k_net * gain64 * w_epi[iz]
                else
                    sink_d[iz] = 0.0
                end
            end
            _solve_vertical_tridiag!(c_prof, cp_buf, dp_buf, diff_r, base_d, sink_d, rhs_z)
        end
        fill_3d_separable!(pde_fields.IFN_III, c_prof, props.IFN_III, rhs_tot)
        i_r3 = state_index(ode_params, "signaling.IFNLR_free")
        i_b3 = state_index(ode_params, "signaling.aIFNLR")
        i_i3 = state_index(ode_params, "signaling.IFNLR_int")
        f_ifn3 = pde_fields.IFN_III
        @inbounds for slot in 1:n_epithelial
            lo = epi_fp_ptr[slot]
            hi = epi_fp_ptr[slot + 1] - Int32(1)
            acc = 0.0
            for q in lo:hi
                acc += Float64(f_ifn3[epi_fp_idx[q]])
            end
            cbar = acc / max(1, hi - lo + 1)
            R, B, I, _, _ = _receptor_steady_state(
                cbar, s_ifnlr, kon3, koff3, kint3, krec3, ktrn3, klys3, 0.0, false)
            ode_matrix[i_r3, slot] = R
            ode_matrix[i_b3, slot] = B
            ode_matrix[i_i3, slot] = I
        end
    end

    return (CCL2 = c_eq_ccl2, CXCL8 = c_eq_cxcl8, CXCL10 = zeros(Float32, pde_dims))
end

"""
    infect_cell!(model, params, agent; V0 = 5.0) -> TissueAgent

Activate ODE integration for `agent` and initialize `virus.vRNA` to `V0` copies.
"""
function infect_cell!(model::TissueModel, params, agent::TissueAgent; V0::Float64 = 5.0)
    agent.solve_ode = true
    model.ode_matrix[state_index(params, "virus.vRNA"), agent.ode_slot] = V0
    return agent
end

@inline function _poisson_draw_inoc(rng, λ::Float64)
    λ <= 0.0 && return 0
    if λ < 30.0
        L = exp(-λ)
        k = 0
        p = 1.0
        while true
            k += 1
            p *= rand(rng)
            p > L || return k - 1
        end
    else
        return max(0, round(Int, λ + sqrt(λ) * randn(rng)))
    end
end

"""
    inoculate_aerosol_pellicle!(model, ode_params; kwargs...) -> NamedTuple

Physiological low-dose mucosal inoculation via microdroplet deposition onto the apical
salivary film (`L_saliva_film`, `D_v_saliva`, `k_apical_clear`), mucosal pellicle retention,
lateral diffusion to superficial ACE2-positive cells, ACE2 endocytosis, and probabilistic
endosomal escape (`f_vir_entry`).
"""
function inoculate_aerosol_pellicle!(
    model::TissueModel, ode_params;
    challenge_ffu::Float64 = 55.0,
    mean_virions::Union{Nothing, Float64} = nothing,
    mean_droplets::Float64 = 5.0,
    center_xy::Union{Nothing, NTuple{2, Float64}} = nothing,
    spread_radius::Union{Nothing, Float64} = nothing,
    condition_on_establishment::Bool = true,
    max_attempts::Int = 256,
    rng = abmrng(model.abm),
)
    n_epi = model.n_epithelial
    if n_epi == 0
        return (n_founders = 0, n_infected_cells = 0, infected_slots = Int[],
                attempts = 0, n_endocytosed = 0)
    end

    ext  = ode_params.rates.extracellular
    vir  = ode_params.rates.virus
    mech = ode_params.rates.mechanics

    i_ace2_free = state_index(ode_params, "virus.ACE2_free")
    i_ace2_int  = state_index(ode_params, "virus.ACE2_int")
    i_vrna      = state_index(ode_params, "virus.vRNA")

    f_entry = Float64(vir.f_vir_entry)
    N_comp_mean = mean_virions === nothing ? challenge_ffu / max(f_entry, 1e-12) : Float64(mean_virions)

    L_sal = Float64(ext.L_saliva_film)
    D_sal = max(Float64(ext.D_v_saliva), 1e-12)
    k_swallow = Float64(ext.k_apical_clear) / max(L_sal, 1e-12)
    P_pell = 1.0 / cosh(L_sal * sqrt(max(0.0, k_swallow / D_sal)))

    D_v = max(Float64(ext.D_v), 1e-12)
    k_loss = max(Float64(ext.k_v_deg) + Float64(ext.k_pellicle_desq), 1e-12)
    lam_pell = sqrt(D_v / k_loss)
    inv_2pi_lam2 = 1.0 / (2.0 * π * lam_pell * lam_pell)

    k_int = Float64(vir.k_ace2_int)
    k_off = Float64(vir.k_ace2_off)
    P_endo = k_int / max(k_int + k_off, 1e-12)
    phi64 = Float64(mech.f_porosity)
    k_net_per_copy = (Float64(vir.k_ace2_on) / (COPIES_PER_UM3_PER_NM * phi64)) * P_endo
    h_pell = max(phi64 * model.epi_spacing, 1e-6)

    Lx, Ly, _ = model.domain
    z_top = maximum(ag.pos[3] for ag in model.epi_agents)

    cand_slots   = Int[]
    cand_w       = Float64[]
    rollback     = Tuple{Int, Float64, Float64}[]
    infected_set = Int[]

    n_tries = condition_on_establishment ? max(1, max_attempts) : 1
    virions_per_drop = N_comp_mean / max(mean_droplets, 1e-9)

    for attempt in 1:n_tries
        empty!(rollback)
        empty!(infected_set)
        n_founders = 0
        n_endocytosed = 0

        n_drops = _poisson_draw_inoc(rng, mean_droplets)
        for _ in 1:n_drops
            n_v = _poisson_draw_inoc(rng, virions_per_drop)
            n_v > 0 || continue

            xd, yd = if center_xy === nothing
                (rand(rng) * Lx, rand(rng) * Ly)
            else
                σ = spread_radius === nothing ? 2.0 * model.epi_spacing : Float64(spread_radius)
                (mod(center_xy[1] + σ * randn(rng), Lx),
                 mod(center_xy[2] + σ * randn(rng), Ly))
            end

            for _ in 1:n_v
                rand(rng) < P_pell || continue

                empty!(cand_slots)
                empty!(cand_w)
                k_cap_tot = 0.0

                @inbounds for slot in 1:n_epi
                    ag = model.epi_agents[slot]
                    (ag.life == Alive && ag.ace2_positive) || continue
                    ace2_f = model.ode_matrix[i_ace2_free, slot]
                    ace2_f >= 1.0 || continue

                    dx_raw = abs(ag.pos[1] - xd)
                    dx_w = min(dx_raw, Lx - dx_raw)
                    dx_w <= 5.0 * lam_pell || continue
                    dy_raw = abs(ag.pos[2] - yd)
                    dy_w = min(dy_raw, Ly - dy_raw)
                    dy_w <= 5.0 * lam_pell || continue

                    r_xy = hypot(dx_w, dy_w)
                    r_xy <= 5.0 * lam_pell || continue
                    dz = max(0.0, z_top - ag.pos[3])

                    w = ((k_net_per_copy * ace2_f) / h_pell) *
                        (inv_2pi_lam2 * exp(-(r_xy + dz) / lam_pell))
                    if w > 0.0
                        push!(cand_slots, slot)
                        push!(cand_w, w)
                        k_cap_tot += w
                    end
                end

                k_cap_tot > 0.0 || continue
                rand(rng) < (k_cap_tot / (k_cap_tot + k_loss)) || continue

                u_pick = rand(rng) * k_cap_tot
                acc = 0.0
                chosen_slot = cand_slots[end]
                @inbounds for j in eachindex(cand_slots)
                    acc += cand_w[j]
                    if u_pick <= acc
                        chosen_slot = cand_slots[j]
                        break
                    end
                end

                if all(t -> t[1] != chosen_slot, rollback)
                    push!(rollback, (chosen_slot,
                                     model.ode_matrix[i_ace2_free, chosen_slot],
                                     model.ode_matrix[i_ace2_int,  chosen_slot]))
                end
                model.ode_matrix[i_ace2_free, chosen_slot] = max(0.0, model.ode_matrix[i_ace2_free, chosen_slot] - 1.0)
                model.ode_matrix[i_ace2_int,  chosen_slot] += 1.0
                n_endocytosed += 1

                if rand(rng) < f_entry
                    model.ode_matrix[i_vrna, chosen_slot] += 1.0
                    model.epi_agents[chosen_slot].solve_ode = true
                    n_founders += 1
                    chosen_slot in infected_set || push!(infected_set, chosen_slot)
                end
            end
        end

        if n_founders > 0 || !condition_on_establishment
            return (n_founders = n_founders,
                    n_infected_cells = length(infected_set),
                    infected_slots = copy(infected_set),
                    attempts = attempt,
                    n_endocytosed = n_endocytosed)
        end

        @inbounds for (sl, af0, ai0) in rollback
            model.ode_matrix[i_ace2_free, sl] = af0
            model.ode_matrix[i_ace2_int,  sl] = ai0
        end
    end

    cx, cy = center_xy === nothing ? (0.5 * Lx, 0.5 * Ly) : center_xy
    best_slot = 0
    best_score = Inf
    @inbounds for slot in 1:n_epi
        ag = model.epi_agents[slot]
        (ag.life == Alive && ag.ace2_positive) || continue
        model.ode_matrix[i_ace2_free, slot] >= 1.0 || continue
        dz = max(0.0, z_top - ag.pos[3])
        r_xy = hypot(ag.pos[1] - cx, ag.pos[2] - cy)
        score = r_xy + 2.0 * dz
        if score < best_score
            best_score = score
            best_slot = slot
        end
    end
    if best_slot > 0
        model.ode_matrix[i_ace2_free, best_slot] = max(0.0, model.ode_matrix[i_ace2_free, best_slot] - 1.0)
        model.ode_matrix[i_ace2_int,  best_slot] += 1.0
        model.ode_matrix[i_vrna,      best_slot] += 1.0
        model.epi_agents[best_slot].solve_ode = true
        return (n_founders = 1, n_infected_cells = 1, infected_slots = [best_slot],
                attempts = n_tries, n_endocytosed = 1)
    end
    return (n_founders = 0, n_infected_cells = 0, infected_slots = Int[],
            attempts = n_tries, n_endocytosed = 0)
end

"""
    inoculate_apical_moi!(model, ode_params; moi = 1.0, ...) -> NamedTuple

Direct apical inoculation at prescribed multiplicity of infection (`moi`) gated strictly
through surface `ACE2_free` on `ace2_positive` cells.
"""
function inoculate_apical_moi!(
    model::TissueModel, ode_params;
    moi::Float64 = 1.0,
    center_xy::Union{Nothing, NTuple{2, Float64}} = nothing,
    radius::Float64 = Inf,
    max_depth_layers::Float64 = 2.0,
    min_infected::Int = 1,
    rng = abmrng(model.abm),
)
    n_epi = model.n_epithelial
    if n_epi == 0
        return (n_founders = 0, n_infected_cells = 0, infected_slots = Int[])
    end

    vir = ode_params.rates.virus
    i_ace2_free = state_index(ode_params, "virus.ACE2_free")
    i_ace2_int  = state_index(ode_params, "virus.ACE2_int")
    i_vrna      = state_index(ode_params, "virus.vRNA")
    f_entry     = max(Float64(vir.f_vir_entry), 1e-6)

    z_top = maximum(ag.pos[3] for ag in model.epi_agents)
    z_cut = z_top - max_depth_layers * model.epi_spacing
    Lx, Ly, _ = model.domain
    cx, cy = center_xy === nothing ? (0.5 * Lx, 0.5 * Ly) : center_xy

    ace2_in_zone = Int[]
    n_zone_all = 0
    @inbounds for slot in 1:n_epi
        ag = model.epi_agents[slot]
        ag.life == Alive || continue
        ag.pos[3] >= z_cut || continue
        if isfinite(radius)
            hypot(ag.pos[1] - cx, ag.pos[2] - cy) <= radius || continue
        end
        n_zone_all += 1
        if ag.ace2_positive && model.ode_matrix[i_ace2_free, slot] >= 1.0
            push!(ace2_in_zone, slot)
        end
    end

    if isempty(ace2_in_zone) && min_infected > 0
        scored = Tuple{Float64, Int}[]
        @inbounds for slot in 1:n_epi
            ag = model.epi_agents[slot]
            (ag.life == Alive && ag.ace2_positive) || continue
            model.ode_matrix[i_ace2_free, slot] >= 1.0 || continue
            dz = max(0.0, z_top - ag.pos[3])
            dz <= max(max_depth_layers, 3.0) * model.epi_spacing || continue
            push!(scored, (hypot(ag.pos[1] - cx, ag.pos[2] - cy) + 2.0 * dz, slot))
        end
        sort!(scored, by = first)
        for k in 1:min(min_infected, length(scored))
            push!(ace2_in_zone, scored[k][2])
        end
    end

    isempty(ace2_in_zone) && return (n_founders = 0, n_infected_cells = 0, infected_slots = Int[])

    λ_cell = moi * max(1.0, Float64(n_zone_all) / Float64(length(ace2_in_zone)))
    infected_slots = Int[]
    total_founders = 0

    for slot in ace2_in_zone
        ace2_f = model.ode_matrix[i_ace2_free, slot]
        max_endo = floor(Int, ace2_f)
        max_endo >= 1 || continue
        n_endo_req = _poisson_draw_inoc(rng, λ_cell / f_entry)
        n_endo = min(max_endo, n_endo_req)
        n_endo >= 1 || continue
        n_prod = 0
        for _ in 1:n_endo
            rand(rng) < f_entry && (n_prod += 1)
        end
        model.ode_matrix[i_ace2_free, slot] = max(0.0, ace2_f - Float64(n_endo))
        model.ode_matrix[i_ace2_int,  slot] += Float64(n_endo)
        if n_prod > 0
            model.ode_matrix[i_vrna, slot] += Float64(n_prod)
            model.epi_agents[slot].solve_ode = true
            push!(infected_slots, slot)
            total_founders += n_prod
        end
    end

    if length(infected_slots) < min_infected
        sort!(ace2_in_zone, by = sl -> hypot(model.epi_agents[sl].pos[1] - cx,
                                             model.epi_agents[sl].pos[2] - cy))
        for slot in ace2_in_zone
            length(infected_slots) >= min_infected && break
            slot in infected_slots && continue
            ace2_f = model.ode_matrix[i_ace2_free, slot]
            ace2_f >= 1.0 || continue
            model.ode_matrix[i_ace2_free, slot] = max(0.0, ace2_f - 1.0)
            model.ode_matrix[i_ace2_int,  slot] += 1.0
            model.ode_matrix[i_vrna,      slot] += 1.0
            model.epi_agents[slot].solve_ode = true
            push!(infected_slots, slot)
            total_founders += 1
        end
    end

    return (n_founders = total_founders,
            n_infected_cells = length(infected_slots),
            infected_slots = infected_slots)
end
