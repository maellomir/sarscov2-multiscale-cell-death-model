# immune_agents.jl — Innate leukocyte dynamics: endothelial gating, extravasation,
# macrophage activation/efferocytosis, NK licensing/cytotoxicity, and neutrophil NETosis.

# ============================================================================
# 1. Shared leukocyte helpers, endothelial activation, and extravasation
# ============================================================================

"""Allocation-free count of agents of lineage `kind` in `model`."""
function count_kind(model::TissueModel, kind::CellKind)
    n = 0
    for a in allagents(model.abm)
        a.kind == kind && (n += 1)
    end
    return n
end

"""
    sample_lifespan(rng, half_life) -> Float64
    sample_lifespan(rng, lo, hi)    -> Float64

Sample recruited leukocyte tissue lifespan from an exponential distribution with half-life
`half_life` or uniformly over `[lo, hi]`.
"""
sample_lifespan(rng, half_life::Real) = -log(rand(rng)) * half_life / log(2)
sample_lifespan(rng, lo::Real, hi::Real) = lo + rand(rng) * (hi - lo)

"""Inverse log-logistic quantile `K * (u / (1 - u))^(1 / n)` for `u ∈ (0, 1)`."""
@inline function loglogistic_from_uniform(u::Real, K::Real, n::Real)
    uu = clamp(Float64(u), 1e-9, 1 - 1e-9)
    return K * (uu / (1 - uu))^(1 / n)
end

"""Sample an individual activation threshold from a log-logistic distribution `(K, n)`."""
function draw_threshold_loglogistic(rng, K::Real, n::Real)
    return loglogistic_from_uniform(rand(rng), K, n)
end

"""Maximum `activity_timer` among agents of lineage `kind` in direct contact (`d ≤ R_i + R_j`)."""
function contact_activity(abm, agent::TissueAgent, kind::CellKind,
                          max_partner_radius::Float64 = agent_radius(Epithelium))
    search_r = Float64(agent.radius) + max_partner_radius
    best = 0.0f0
    for other in nearby_agents(agent, abm, search_r; search = :exact)
        other.kind == kind || continue
        norm(other.pos - agent.pos) <= Float64(agent.radius) + Float64(other.radius) || continue
        best = max(best, other.activity_timer)
    end
    return best
end

"""Return `true` if `agent` is in direct membrane contact (`d ≤ R_i + R_j`) with any agent of `kind`."""
function has_contact_with(abm, agent::TissueAgent, kind::CellKind,
                          max_partner_radius::Float64 = agent_radius(Epithelium))
    search_r = Float64(agent.radius) + max_partner_radius
    for other in nearby_agents(agent, abm, search_r; search = :exact)
        other.kind == kind || continue
        norm(other.pos - agent.pos) <= Float64(agent.radius) + Float64(other.radius) || continue
        return true
    end
    return false
end

"""Sample a Poisson variate with mean `μ` (Knuth's algorithm capped at 64)."""
@inline function poisson_count(rng, μ::Float64)
    μ > 0.0 || return 0
    L = exp(-μ)
    k = 0
    p = 1.0
    while true
        p *= rand(rng)
        p > L || return k
        k += 1
        k >= 64 && return k
    end
end

"""
    step_endothelial_activation!(model, ext)

Advance stromal postcapillary venule endothelial activation `endo_activation ∈ [f_endo_basal, 1]`
driven by local `TNF` and `DAMP` concentrations at rate `k_endo_act`.
"""
function step_endothelial_activation!(model::TissueModel, ext)
    endo = model.endo_activation
    nx, ny, nz_endo = size(endo)
    (nx == 0 || ny == 0 || nz_endo == 0) && return nothing

    f_base   = Float64(ext.f_endo_basal)
    k_act    = Float64(ext.k_endo_act)
    k50_tnf  = max(Float64(ext.K50_endo_tnf),  1e-12)
    k50_damp = max(Float64(ext.K50_endo_damp), 1e-12)
    alpha    = 1.0 - exp(-k_act * model.dt_abm)

    f_tnf  = model.pde_fields.TNF
    f_damp = model.pde_fields.DAMP

    @inbounds for iz in 1:nz_endo, iy in 1:ny, ix in 1:nx
        tnf_v  = max(0.0, Float64(f_tnf[ix, iy, iz]))
        damp_v = max(0.0, Float64(f_damp[ix, iy, iz]))
        stim   = 1.0 - (1.0 / (1.0 + tnf_v / k50_tnf)) *
                       (1.0 / (1.0 + damp_v / k50_damp))
        e_target = f_base + (1.0 - f_base) * stim
        e_cur    = Float64(endo[ix, iy, iz])
        endo[ix, iy, iz] = Float32(clamp(e_cur + alpha * (e_target - e_cur), 0.0, 1.0))
    end
    return nothing
end

"""
    recruit_immune!(model, kind, field, q, mech, motility; ...) -> Int

Sample Poisson leukocyte extravasation across vascularized stroma (`0 < z < stroma_height`)
gated by local endothelial activation and suprabasal chemokine concentration `Δc`.
"""
function recruit_immune!(model::TissueModel, kind::CellKind,
                         field::Array{Float32, 3}, q, mech, motility;
                         threshold_draw = nothing, il18_remaining::Real = 0.0,
                         f_endo_basal::Float64 = Float64(default_rates().extracellular.f_endo_basal),
                         rel_tol::Float64 = 1.0e-4, abs_tol::Float64 = 1.0e-5)
    abm = model.abm
    rng = abmrng(abm)
    dt = model.dt_abm
    Lx, Ly, Lz = model.domain
    R_grid = model.cell_radius
    dx = model.pde_dx

    J_max, K50, tau_half, base_field, V_self = if kind == MacrophageKind
        (q.J_mac_extrav, q.K50_mac_extrav, q.tau_mac_half, model.c_eq_basal.CCL2, Float64(q.V_mac))
    elseif kind == NKKind
        (q.J_nk_extrav, q.K50_nk_extrav, q.tau_nk_half, model.c_eq_basal.CXCL10, Float64(q.V_nk))
    else
        (q.J_neu_extrav, q.K50_neu_extrav, q.tau_neu_half, model.c_eq_basal.CXCL8, Float64(q.V_neu))
    end
    R_cell = sphere_radius(V_self)

    n_elements = max(1, round(Int, (Lx * Ly) / (2R_grid)^2))
    A_elem = (Lx * Ly) / n_elements
    n_spawned = 0

    z_lo = min(R_cell, 0.5 * Lz)
    z_hi_target = model.stroma_height > 2R_cell ? model.stroma_height - R_cell : 2R_cell
    z_hi = max(z_lo, min(Lz - R_cell, z_hi_target))
    z_span = z_hi - z_lo

    endo = model.endo_activation
    enx, eny, enz = size(endo)
    base_mult = 1.0 + rel_tol

    for _ in 1:n_elements
        pos = SVector(R_cell + rand(rng) * (Lx - 2R_cell),
                      R_cell + rand(rng) * (Ly - 2R_cell),
                      z_lo + rand(rng) * z_span)

        c = Float64(trilinear_sample(field, pos, dx))
        c_base = Float64(trilinear_sample(base_field, pos, dx))
        Δc = max(0.0, c - c_base * base_mult - abs_tol)
        Δc > 0.0 || continue

        ix = clamp(floor(Int, pos[1] / Float64(dx) + 0.5), 1, max(1, enx))
        iy = clamp(floor(Int, pos[2] / Float64(dx) + 0.5), 1, max(1, eny))
        iz = clamp(floor(Int, pos[3] / Float64(dx) + 0.5), 1, max(1, enz))
        e_raw = (enx > 0 && eny > 0 && enz > 0) ? Float64(endo[ix, iy, iz]) : 1.0
        e_gate = if kind == NKKind && f_endo_basal < 1.0
            clamp((e_raw - f_endo_basal) / (1.0 - f_endo_basal), 0.0, 1.0)
        else
            e_raw
        end
        e_gate > 0.0 || continue

        J = e_gate * J_max * Δc / (K50 + Δc)
        μ = J * A_elem * dt

        for _ in 1:poisson_count(rng, μ)
            spawn_immune!(abm, kind, pos, mech, R_cell, rng;
                          is_recruited = true,
                          lifespan = sample_lifespan(rng, tau_half),
                          birth_time = model.time,
                          migration_speed = motility.speed,
                          persistence_time = motility.persistence,
                          migration_bias = motility.bias,
                          gzmb_hits = kind == NKKind ?
                                      draw_gzmb_budget(rng, q.N_nk_hits_rest) : 0,
                          damp_threshold = threshold_draw === nothing ? 0.0 :
                                           threshold_draw(rng),
                          il18_remaining = il18_remaining,
                          model_seed = model.seed)
            n_spawned += 1
        end
    end

    return n_spawned
end

"""
    step_immune_lifecycle!(model, on_death!) -> Int

Remove viable recruited leukocytes whose tissue `lifespan` has elapsed after invoking
`on_death!(model, agent)`, retaining vital-phase NETosing neutrophils until DAMP leaching finishes.
"""
function step_immune_lifecycle!(model::TissueModel, on_death!)
    n_removed = 0
    for agent in collect(allagents(model.abm))
        is_immune(agent.kind) || continue
        agent.life == Alive || continue
        agent.damp_remaining > 0.0f0 && continue
        isfinite(agent.lifespan) || continue
        (model.time - agent.birth_time) >= agent.lifespan || continue

        on_death!(model, agent)
        remove_agent!(agent, model.abm)
        n_removed += 1
    end
    return n_removed
end

# ============================================================================
# 2. Macrophages (tissue-resident and monocyte-derived)
# ============================================================================

"""
    update_macrophage_activation!(model, q, mech = nothing)

Update continuous DAMP-driven macrophage activation `activity_timer ∈ [0, 1]`, IFN-γ priming
`prime_level ∈ [0, 1]`, post-efferocytic anti-inflammatory window `effero_timer`, and migration speed.
"""
function update_macrophage_activation!(model::TissueModel, q, mech = nothing)
    dt = Float32(model.dt_abm)
    r_mac = sphere_radius(Float64(q.V_mac))

    for agent in allagents(model.abm)
        agent.kind == MacrophageKind || continue

        agent.effero_timer = agent.clearing_corpse ?
                             Float32(q.tau_mac_effero) :
                             max(0.0f0, agent.effero_timer - dt)

        env = sample_cell_environment(model, agent.pos, r_mac)

        target = Float32(hill(env.DAMP_ext, q.K50_mac_act_damp, q.n_mac_act_damp))
        decay  = exp(-dt / Float32(q.tau_mac_act))
        agent.activity_timer = target + (agent.activity_timer - target) * decay

        p_target = Float32(hill(env.IFN_II_ext, q.K50_mac_prime_ifn_ii, 1))
        p_decay  = exp(-dt / Float32(q.tau_mac_prime))
        agent.prime_level = p_target + (agent.prime_level - p_target) * p_decay
        agent.is_activated = agent.activity_timer >= 0.5f0

        v_rest, v_full = agent.is_recruited ?
            (q.v_mac_rec, q.v_mac_rec_act) :
            (0.0, q.v_mac_res_act)
        agent.migration_speed = Float32(v_rest + (v_full - v_rest) * agent.activity_timer)
        agent.movable = agent.is_recruited || agent.migration_speed > 0.0f0
    end
    return nothing
end

"""
    secrete_macrophages!(model, q)

Queue macrophage effector secretion into `TNF`, `CCL2`, `CXCL8`, `IL12_18` (IFN-γ-gated
`IL-12p70` plus preformed `IL-18`), and `CXCL10` modulated by priming and efferocytosis.
"""
function secrete_macrophages!(model::TissueModel, q)
    dx = model.pde_dx
    mass_rescale = Float32(model.subvoxels_per_cell)
    V_mac64 = Float64(q.V_mac)
    r_mac   = sphere_radius(V_mac64)
    V_site  = Float64(model.voxel_volume) * model.subvoxels_per_cell
    boost   = Float32(cell_to_interstitial(V_mac64, V_site, Float64(model.phi_porosity)))
    fno = (TNF     = findfirst(==(:TNF),     keys(model.pde_fields)),
           CCL2    = findfirst(==(:CCL2),    keys(model.pde_fields)),
           CXCL8   = findfirst(==(:CXCL8),   keys(model.pde_fields)),
           IL12_18 = findfirst(==(:IL12_18), keys(model.pde_fields)),
           CXCL10  = findfirst(==(:CXCL10),  keys(model.pde_fields)))

    for agent in allagents(model.abm)
        agent.kind == MacrophageKind || continue
        agent.activity_timer > 0.0f0 || continue

        base_intra = Float32(q.s_mac_sec_gain) * agent.activity_timer
        base = base_intra * boost * mass_rescale
        p = agent.prime_level
        prime_tnf = 1.0f0 + Float32(q.m_mac_tnf_prime - 1.0) * p
        post = agent.effero_timer > 0.0f0
        m_tnf   = post ? Float32(q.m_mac_tnf_effero)   : 1.0f0
        m_cxcl8 = post ? Float32(q.m_mac_cxcl8_effero) : 1.0f0
        m_ccl2  = post ? Float32(q.m_mac_ccl2_effero)  : 1.0f0

        deposit_rate!(model, fno.TNF, agent.pos, dx,
                      Float32(q.m_mac_tnf_sec) * base * prime_tnf * m_tnf, r_mac)
        deposit_rate!(model, fno.CCL2, agent.pos, dx,
                      Float32(q.m_mac_ccl2_sec) * base * m_ccl2, r_mac)
        deposit_rate!(model, fno.CXCL8, agent.pos, dx,
                      base * m_cxcl8, r_mac)
        deposit_rate!(model, fno.IL12_18, agent.pos, dx,
                      Float32(q.m_mac_il12_sec) * base * p, r_mac)
        if agent.il18_remaining > 0.0f0
            dt = Float32(model.dt_abm)
            want_intra = Float32(q.m_mac_il18_sec) * base_intra
            portion = min(agent.il18_remaining, want_intra * dt)
            if portion > 0.0f0
                deposit_rate!(model, fno.IL12_18, agent.pos, dx,
                              portion / dt * boost * mass_rescale, r_mac)
                agent.il18_remaining -= portion
            end
        end
        deposit_rate!(model, fno.CXCL10, agent.pos, dx,
                      Float32(q.m_mac_cxcl10_sec) * base, r_mac)
    end
    return nothing
end

"""Queue saturating endocytic uptake of `IFN_II`, `DAMP`, and `CCL2` by viable macrophages."""
function consume_macrophages!(model::TissueModel, q, mech = nothing)
    V_mac64 = Float64(q.V_mac)
    R_mac64 = sphere_radius(V_mac64)
    return consume_fields!(model, MacrophageKind, V_mac64, R_mac64,
        ((field = :IFN_II, env = :IFN_II_ext,
          u_max = Float64(q.u_mac_ifn_ii), k_half = Float64(q.K50_mac_up_ifn_ii)),
         (field = :DAMP,   env = :DAMP_ext,
          u_max = Float64(q.u_mac_damp),   k_half = Float64(q.K50_mac_up_damp)),
         (field = :CCL2,   env = :CCL2_ext,
          u_max = Float64(q.u_mac_ccl2),   k_half = Float64(q.K50_mac_up_ccl2))))
end

"""Advance macrophage extravasation, activation/priming, cytokine secretion, and ligand uptake."""
function step_macrophages!(model::TissueModel, ode_params,
                           rel_tol::Float64 = Float64(ode_params.rates.numerical.endo_basal_rel_tol),
                           abs_tol::Float64 = Float64(ode_params.rates.numerical.endo_basal_abs_tol))
    q    = ode_params.rates.macrophage
    mech = ode_params.rates.mechanics
    recruit_immune!(model, MacrophageKind, model.pde_fields.CCL2,
                    q, mech, (speed = q.v_mac_rec,
                              persistence = q.tau_mac_persist,
                              bias = q.f_mac_bias);
                    il18_remaining = q.Q_mac_il18,
                    f_endo_basal = Float64(ode_params.rates.extracellular.f_endo_basal),
                    rel_tol = rel_tol, abs_tol = abs_tol)
    update_macrophage_activation!(model, q, mech)
    secrete_macrophages!(model, q)
    consume_macrophages!(model, q, mech)
    return nothing
end

# ============================================================================
# 3. NK cells (effector licensing, IFN-γ secretion, and granzyme B cytotoxicity)
# ============================================================================

"""
    il15_presentation_in_contact(model, agent, q, IRF1_idx, aISGF3_idx) -> Float32

Maximum normalized trans-presentation of surface `IL-15/IL-15Rα` across contacting viable
epithelial cells driven by suprabasal `IRF1` and `aISGF3`.
"""
function il15_presentation_in_contact(model::TissueModel, agent, q, IRF1_idx::Int, aISGF3_idx::Int)
    abm = model.abm
    search_r = Float64(agent.radius) + model.cell_radius
    best = 0.0f0
    for other in nearby_agents(agent, abm, search_r; search = :exact)
        other.kind == Epithelium || continue
        other.life == Alive || continue
        other.solve_ode || continue
        norm(other.pos - agent.pos) <= Float64(agent.radius) + Float64(other.radius) || continue
        irf1   = model.ode_matrix[IRF1_idx, other.ode_slot]
        aisgf3 = model.ode_matrix[aISGF3_idx, other.ode_slot]
        d_irf1 = max(0.0, irf1 - model.irf1_rest) /
                 max(model.irf1_saturating - model.irf1_rest, 1e-12)
        d_isgf3 = max(0.0, aisgf3 - model.aisgf3_rest) /
                  max(model.aisgf3_saturating - model.aisgf3_rest, 1e-12)
        a = d_irf1 + Float64(q.f_nk_il15_isgf3) * d_isgf3
        best = max(best, Float32(clamp(a, 0.0, 1.0)))
    end
    return best
end

"""
    update_nk_licensing!(model, q, dt, IRF1_idx, aISGF3_idx)

Integrate cumulative NK effector licensing (`activity_timer ∈ [0, 1]`) via macrophage
contact in the presence of `IL12_18` and epithelial `IL-15` trans-presentation.
"""
function update_nk_licensing!(model::TissueModel, q, dt::Float64, IRF1_idx::Int, aISGF3_idx::Int)
    abm  = model.abm
    r_nk = sphere_radius(Float64(q.V_nk))
    for agent in allagents(abm)
        (agent.kind == NKKind && !agent.is_activated) || continue

        rate = 0.0
        a_partner = contact_activity(abm, agent, MacrophageKind, model.cell_radius)
        if a_partner > 0.0f0
            env = sample_cell_environment(model, agent.pos, r_nk)
            rate += q.k_nk_lic_il12_18 * Float64(a_partner) *
                    hill(env.IL12_18_ext, q.K50_nk_lic_il12_18, 1)
        end

        a_il15 = il15_presentation_in_contact(model, agent, q, IRF1_idx, aISGF3_idx)
        rate += q.k_nk_lic_il15 * Float64(a_il15)
        rate > 0.0 || continue

        agent.activity_timer += Float32(rate * dt)
        agent.activity_timer < 1.0f0 && continue

        agent.is_activated = true
        agent.activity_timer = 1.0f0
        agent.gzmb_hits_left = Int16(draw_gzmb_budget(abmrng(abm), q.N_nk_hits_act))
        agent.migration_speed = Float32(agent.is_recruited ? q.v_nk_act : q.v_nk_res_act)
    end
    return nothing
end

"""
    secrete_ifng!(model, q, ROS_idx = 0, IRF1_idx = 0, aISGF3_idx = 0)

Queue `IFN_II` (IFN-γ) secretion by licensed NK cells stimulated by macrophage contact,
soluble `IL12_18`, or contact recognition of ROS-stressed epithelial cells.
"""
function secrete_ifng!(model::TissueModel, q, ROS_idx::Int = 0,
                       IRF1_idx::Int = 0, aISGF3_idx::Int = 0)
    abm = model.abm
    dx = model.pde_dx
    V_nk64 = Float64(q.V_nk)
    r_nk   = sphere_radius(V_nk64)
    V_site = Float64(model.voxel_volume) * model.subvoxels_per_cell
    boost  = Float32(cell_to_interstitial(V_nk64, V_site, Float64(model.phi_porosity)))
    rate   = Float32(q.s_ifn_ii_nk_sec) * boost * Float32(model.subvoxels_per_cell)
    fno_ifng = findfirst(==(:IFN_II), keys(model.pde_fields))
    search_r = r_nk + model.cell_radius

    for agent in allagents(abm)
        (agent.kind == NKKind && agent.is_activated) || continue

        d_mac = Float64(contact_activity(abm, agent, MacrophageKind, model.cell_radius))
        env   = sample_cell_environment(model, agent.pos, r_nk)
        d_sol = hill(env.IL12_18_ext, q.K50_nk_lic_il12_18, 1)

        d_epi = 0.0
        if ROS_idx > 0
            for target in nearby_agents(agent, abm, search_r; search = :exact)
                (target.kind == Epithelium && target.life == Alive && target.solve_ode) || continue
                norm(target.pos - agent.pos) <= Float64(agent.radius) + Float64(target.radius) || continue
                ros_ex = max(0.0, model.ode_matrix[ROS_idx, target.ode_slot] - model.ros_rest)
                d_epi = max(d_epi, hill(ros_ex, q.K50_nk_recog_ros, q.n_nk_recog_ros))
            end
        end

        drive = Float32(1.0 - (1.0 - d_mac) * (1.0 - d_sol) * (1.0 - d_epi))
        drive > 0.0f0 || continue

        deposit_rate!(model, fno_ifng, agent.pos, dx, rate * drive, r_nk)
    end
    return nothing
end

"""
    cytotoxicity!(model, q, GZMB_idx, ROS_idx, dt)

Deliver discrete granzyme B hits (`Q_nk_gzmb`) across cytotoxic synapses onto ROS-stressed
contacting epithelial cells up to `gzmb_hits_left`, followed by refractory cooldown `tau_nk_gzmb_cd`.
"""
function cytotoxicity!(model::TissueModel, q, GZMB_idx::Int, ROS_idx::Int, dt::Float64)
    abm = model.abm
    r_nk = sphere_radius(Float64(q.V_nk))
    search_r = r_nk + model.cell_radius

    for agent in allagents(abm)
        agent.kind == NKKind || continue

        if agent.gzmb_cooldown > 0.0f0
            agent.gzmb_cooldown = max(0.0f0, agent.gzmb_cooldown - Float32(dt))
            continue
        end
        agent.gzmb_hits_left > Int16(0) || continue

        for target in nearby_agents(agent, abm, search_r; search = :exact)
            (target.kind == Epithelium && target.life == Alive && target.solve_ode) || continue
            norm(target.pos - agent.pos) <= Float64(agent.radius) + Float64(target.radius) || continue
            ros_ex = max(0.0, model.ode_matrix[ROS_idx, target.ode_slot] - model.ros_rest)
            next_uniform!(agent) < hill(ros_ex, q.K50_nk_recog_ros, q.n_nk_recog_ros) || continue

            model.ode_matrix[GZMB_idx, target.ode_slot] += q.Q_nk_gzmb
            agent.gzmb_cooldown = Float32(q.tau_nk_gzmb_cd)
            agent.gzmb_hits_left -= Int16(1)
            break
        end
    end
    return nothing
end

"""Queue saturating endocytic uptake of `IL12_18` and `CXCL10` by viable NK cells."""
function consume_nk!(model::TissueModel, q, mech = nothing)
    V_nk64 = Float64(q.V_nk)
    R_nk64 = sphere_radius(V_nk64)
    return consume_fields!(model, NKKind, V_nk64, R_nk64,
        ((field = :IL12_18, env = :IL12_18_ext,
          u_max = Float64(q.u_nk_il12_18), k_half = Float64(q.K50_nk_up_il12_18)),
         (field = :CXCL10,  env = :CXCL10_ext,
          u_max = Float64(q.u_nk_cxcl10),  k_half = Float64(q.Kd_nk_cxcl10))))
end

"""Advance NK cell extravasation, effector licensing, IFN-γ secretion, cytotoxicity, and ligand uptake."""
function step_nk!(model::TissueModel, ode_params,
                  GZMB_idx::Int, ROS_idx::Int, IRF1_idx::Int, aISGF3_idx::Int,
                  rel_tol::Float64 = Float64(ode_params.rates.numerical.endo_basal_rel_tol),
                  abs_tol::Float64 = Float64(ode_params.rates.numerical.endo_basal_abs_tol))
    q    = ode_params.rates.nk
    mech = ode_params.rates.mechanics
    dt   = model.dt_abm

    recruit_immune!(model, NKKind, model.pde_fields.CXCL10,
                    q, mech, (speed = q.v_nk_rest,
                              persistence = q.tau_nk_persist,
                              bias = q.f_nk_bias);
                    f_endo_basal = Float64(ode_params.rates.extracellular.f_endo_basal),
                    rel_tol = rel_tol, abs_tol = abs_tol)
    update_nk_licensing!(model, q, dt, IRF1_idx, aISGF3_idx)
    secrete_ifng!(model, q, ROS_idx, IRF1_idx, aISGF3_idx)
    cytotoxicity!(model, q, GZMB_idx, ROS_idx, dt)
    consume_nk!(model, q, mech)
    return nothing
end

# ============================================================================
# 4. Neutrophils (early infiltration, autocrine CXCL8, and NETosis)
# ============================================================================

"""
    neutrophil_death_trace!(model, agent, k_fms, V_neu = default_rates().neutrophil.V_neu)

Lifecycle callback depositing apoptotic `FMS` (without `DAMP`) upon neutrophil senescence.
"""
function neutrophil_death_trace!(model::TissueModel, agent::TissueAgent, k_fms::Float64,
                                 V_neu::Float64 = Float64(default_rates().neutrophil.V_neu))
    agent.kind == NeutrophilKind || return nothing
    V_site = Float64(model.voxel_volume) * model.subvoxels_per_cell
    boost  = Float32(cell_to_interstitial(V_neu, V_site, Float64(model.phi_porosity)))
    r_neu  = sphere_radius(V_neu)
    deposit_at!(model.pde_fields.FMS, agent.pos, model.pde_dx,
                Float32(k_fms) * boost * Float32(model.subvoxels_per_cell), r_neu)
    return nothing
end

"""Queue autocrine `CXCL8` secretion by all viable tissue neutrophils."""
function secrete_neutrophils!(model::TissueModel, q)
    rate = Float64(q.s_cxcl8_neu_sec)
    rate > 0.0 || return nothing
    dx = model.pde_dx
    V_neu64 = Float64(q.V_neu)
    r_neu   = sphere_radius(V_neu64)
    V_site  = Float64(model.voxel_volume) * model.subvoxels_per_cell
    boost   = Float32(cell_to_interstitial(V_neu64, V_site, Float64(model.phi_porosity)))
    rate_v  = Float32(rate) * boost * Float32(model.subvoxels_per_cell)
    fno_cxcl8 = findfirst(==(:CXCL8), keys(model.pde_fields))
    for agent in allagents(model.abm)
        agent.kind == NeutrophilKind || continue
        agent.life == Alive || continue
        deposit_rate!(model, fno_cxcl8, agent.pos, dx, rate_v, r_neu)
    end
    return nothing
end

"""
    netosis!(model, q) -> Int

Advance 3-stage neutrophil NETosis (decondensation delay above `damp_threshold`, immobilized
anucleate cytoplast vital phase, and DNA-bound `DAMP` dissolution), returning newly extruded NETs.
"""
function netosis!(model::TissueModel, q)
    dx = model.pde_dx
    dt = model.dt_abm
    fno_damp = findfirst(==(:DAMP), keys(model.pde_fields))
    n_released = 0

    mass_rescale = Float32(model.subvoxels_per_cell)
    V_neu64 = Float64(q.V_neu)
    r_neu   = sphere_radius(V_neu64)
    V_site  = Float64(model.voxel_volume) * model.subvoxels_per_cell
    boost   = Float32(cell_to_interstitial(V_neu64, V_site, Float64(model.phi_porosity)))

    for agent in collect(allagents(model.abm))
        agent.kind == NeutrophilKind || continue

        if agent.damp_remaining > 0.0f0
            portion = min(agent.damp_remaining,
                          Float32(q.Q_neu_damp * dt / q.tau_neu_damp_rel))
            deposit_rate!(model, fno_damp, agent.pos, dx,
                          portion / Float32(dt) * boost * mass_rescale, r_neu)
            agent.damp_remaining -= portion
        end

        if agent.life != Alive
            agent.damp_remaining > 0.0f0 || remove_agent!(agent, model.abm)
            continue
        end

        if !agent.movable
            agent.netosis_timer -= Float32(dt)
            if agent.netosis_timer <= 0.0f0
                agent.life = Debris
                agent.netosis_timer = Inf32
            end
            continue
        end

        if isfinite(agent.netosis_timer)
            agent.netosis_timer -= Float32(dt)
            agent.netosis_timer > 0.0f0 && continue
            agent.movable = false
            agent.k_rep = 0.0f0
            agent.migration_speed = 0.0f0
            agent.damp_remaining = Float32(q.Q_neu_damp)
            agent.netosis_timer = Float32(q.tau_neu_vital_min +
                next_uniform!(agent) * (q.tau_neu_vital_max - q.tau_neu_vital_min))
            n_released += 1
            continue
        end

        env = sample_cell_environment(model, agent.pos, r_neu)
        env.DAMP_ext >= agent.damp_threshold || continue

        t_scale = Float64(q.tau_neu_net_scale) / sqrt(Float64(env.DAMP_ext))
        agent.netosis_timer = Float32(Float64(q.tau_neu_net_floor) +
            loglogistic_from_uniform(next_uniform!(agent), t_scale,
                                     Float64(q.m_neu_net_spread)))
    end

    return n_released
end

"""Queue saturating endocytic uptake of `CXCL8` and `DAMP` by viable neutrophils."""
function consume_neutrophils!(model::TissueModel, q, mech = nothing)
    V_neu64 = Float64(q.V_neu)
    R_neu64 = sphere_radius(V_neu64)
    return consume_fields!(model, NeutrophilKind, V_neu64, R_neu64,
        ((field = :CXCL8, env = :CXCL8_ext,
          u_max = Float64(q.u_neu_cxcl8), k_half = Float64(q.K50_neu_up_cxcl8)),
         (field = :DAMP,  env = :DAMP_ext,
          u_max = Float64(q.u_neu_damp),  k_half = Float64(q.K50_neu_up_damp))))
end

"""Advance neutrophil extravasation, NETosis, autocrine CXCL8 secretion, and ligand uptake."""
function step_neutrophils!(model::TissueModel, ode_params,
                           rel_tol::Float64 = Float64(ode_params.rates.numerical.endo_basal_rel_tol),
                           abs_tol::Float64 = Float64(ode_params.rates.numerical.endo_basal_abs_tol))
    q    = ode_params.rates.neutrophil
    mech = ode_params.rates.mechanics

    recruit_immune!(model, NeutrophilKind, model.pde_fields.CXCL8,
                    q, mech, (speed = q.v_neu_mig,
                              persistence = q.tau_neu_persist,
                              bias = q.f_neu_bias);
                    threshold_draw = rng -> draw_threshold_loglogistic(rng,
                        q.K50_neu_net_damp, q.n_neu_net_damp),
                    f_endo_basal = Float64(ode_params.rates.extracellular.f_endo_basal),
                    rel_tol = rel_tol, abs_tol = abs_tol)
    netosis!(model, q)
    secrete_neutrophils!(model, q)
    consume_neutrophils!(model, q, mech)
    return nothing
end
