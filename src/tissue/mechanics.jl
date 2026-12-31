# mechanics.jl — Overdamped sphere mechanics and 3D von Mises-Fisher chemotactic migration.

"""Symmetric pairwise cadherin/integrin adhesion affinity `A_ij` between cell lineages."""
@inline function affinity_between(kind_i::CellKind, kind_j::CellKind, mech)
    if kind_i == Epithelium && kind_j == Epithelium
        return 1.0
    elseif kind_i == MacrophageKind && kind_j == MacrophageKind
        return mech.f_adh_mac_mac
    else
        return mech.f_adh_epi_imm
    end
end

"""
    pairwise_velocity_contribution(agent_i, agent_j, affinity) -> SVector{3, Float64}

Overdamped pairwise mechanical velocity contribution from `agent_j` onto `agent_i`
combining quadratic contact repulsion (`d < R_i + R_j`) and short-range adhesion.
"""
function pairwise_velocity_contribution(agent_i::TissueAgent, agent_j::TissueAgent, affinity::Float64)
    d_vec = agent_i.pos - agent_j.pos
    d = norm(d_vec)
    n_ij = d_vec / (d + 1e-6)

    R_ij = agent_i.radius + agent_j.radius
    f_rep = 0.0
    if d < R_ij
        delta_rep = 1.0 - d / R_ij
        f_rep = sqrt(max(agent_i.k_rep, 0.0f0) * max(agent_j.k_rep, 0.0f0)) * delta_rep^2
    end

    S_ij = agent_i.rel_adh_dist * agent_i.radius + agent_j.rel_adh_dist * agent_j.radius
    f_adh = 0.0
    if d < S_ij
        delta_adh = 1.0 - d / S_ij
        f_adh = affinity * sqrt(max(agent_i.k_adh, 0.0f0) * max(agent_j.k_adh, 0.0f0)) * delta_adh^2
    end

    return (f_rep - f_adh) * n_ij
end

"""
    boundary_velocity(pos, radius, domain, k_boundary) -> SVector{3, Float64}

Quadratic inward repulsion velocity from the six flat boundaries of the rectangular `domain`.
"""
function boundary_velocity(pos::SVector{3, Float64}, radius::Float64,
                           domain::NTuple{3, Float64}, k_boundary::Float64)
    v = MVector(0.0, 0.0, 0.0)
    for k in 1:3
        lo_gap = pos[k]
        hi_gap = domain[k] - pos[k]
        if lo_gap < radius
            v[k] = k_boundary * (1.0 - lo_gap / radius)^2
        elseif hi_gap < radius
            v[k] = -k_boundary * (1.0 - hi_gap / radius)^2
        end
    end
    return SVector(v)
end

@inline function occupancy_signal(field, pos::SVector{3, Float64}, dx, ell::Float64,
                                   kd::Float64, radius::Float64)
    c = footprint_mean(field, pos, dx, radius)
    return (ell * kd / (kd + c)^2) * footprint_mean_gradient(field, pos, dx, radius)
end

"""Inverse Langevin (Cohen) approximation for 3D von Mises-Fisher concentration `κ` from mean cosine `m`."""
@inline function kappa_from_mean_cosine(m::Float64)
    m <= 0.0 && return 0.0
    m >= 0.999 && return 1.0e3
    return m * (3 - m^2) / (1 - m^2)
end

"""
    chemotaxis_signal(model, kind, pos, rates, kappa_max) -> (dir, κ)

Evaluate receptor-occupancy chemotactic bias direction `dir` and 3D von Mises-Fisher
concentration `κ` across cell diameter `2r` (`CCL2 + FMS` for macrophages, `CXCL10` for
NK cells, `CXCL8` for neutrophils).
"""
function chemotaxis_signal(model::TissueModel, kind::CellKind,
                            pos::SVector{3, Float64}, rates, kappa_max::Float64)
    dx = model.pde_dx
    f = model.pde_fields
    r = agent_radius(kind, rates)
    ell = 2 * r
    s = if kind == MacrophageKind
        occupancy_signal(f.CCL2, pos, dx, ell, rates.macrophage.Kd_mac_ccl2, r) +
        occupancy_signal(f.FMS,  pos, dx, ell, rates.macrophage.Kd_mac_fms, r)
    elseif kind == NKKind
        occupancy_signal(f.CXCL10, pos, dx, ell, rates.nk.Kd_nk_cxcl10, r)
    elseif kind == NeutrophilKind
        occupancy_signal(f.CXCL8, pos, dx, ell, rates.neutrophil.Kd_neu_cxcl8, r)
    else
        SVector(0.0, 0.0, 0.0)
    end
    q = norm(s)
    q > 1e-12 || return (SVector(0.0, 0.0, 0.0), 0.0)
    κ = kappa_max * q / (rates.mechanics.K50_chemotaxis + q)
    return (s / q, κ)
end

"""Sample an isotropic 3D unit vector from the agent's own deterministic RNG stream."""
@inline function random_unit_vector_3d_own(agent::TissueAgent)
    z = 2 * next_uniform!(agent) - 1
    φ = 2π * next_uniform!(agent)
    r = sqrt(max(0.0, 1 - z^2))
    return SVector(r * cos(φ), r * sin(φ), z)
end

"""Sample a 3D unit vector from the von Mises-Fisher distribution around `μ` with concentration `κ`."""
function sample_vmf(agent::TissueAgent, μ::SVector{3, Float64}, κ::Float64)
    κ <= 1e-6 && return random_unit_vector_3d_own(agent)
    u = next_uniform!(agent)
    w = 1 + log(u + (1 - u) * exp(-2κ)) / κ
    w = clamp(w, -1.0, 1.0)
    φ = 2π * next_uniform!(agent)
    r = sqrt(max(0.0, 1 - w^2))
    a = abs(μ[1]) < abs(μ[2]) ?
        (abs(μ[1]) < abs(μ[3]) ? SVector(1.0, 0.0, 0.0) : SVector(0.0, 0.0, 1.0)) :
        (abs(μ[2]) < abs(μ[3]) ? SVector(0.0, 1.0, 0.0) : SVector(0.0, 0.0, 1.0))
    e1 = a - dot(a, μ) * μ
    e1 = e1 / norm(e1)
    e2 = cross(μ, e1)
    return r * cos(φ) * e1 + r * sin(φ) * e2 + w * μ
end

"""
    motility_displacement!(agent, bias_dir, κ, dt) -> SVector{3, Float64}

Integrate active persistent biased random-walk displacement over `dt` in continuous time.
"""
function motility_displacement!(agent::TissueAgent, bias_dir::SVector{3, Float64},
                                κ::Float64, dt::Float64)
    M = SVector(0.0, 0.0, 0.0)
    remaining = dt
    timer = Float64(agent.motility_timer)
    while timer <= remaining
        M += timer * agent.motility_dir
        remaining -= timer
        agent.motility_dir = (κ > 1e-6 && norm(bias_dir) > 0.5) ?
                             sample_vmf(agent, bias_dir, κ) :
                             random_unit_vector_3d_own(agent)
        timer = next_exponential!(agent) * agent.persistence_time
    end
    M += remaining * agent.motility_dir
    agent.motility_timer = Float32(timer - remaining)
    return agent.migration_speed * M
end

"""Collect deterministically `id`-sorted lists of motile agents and non-epithelial static objects."""
function _collect_mechanics_agents(abm)
    mov = TissueAgent[]
    static_other = TissueAgent[]
    for agent in allagents(abm)
        if agent.movable
            push!(mov, agent)
        elseif agent.kind != Epithelium
            push!(static_other, agent)
        end
    end
    length(mov) > 1 && sort!(mov; by = a -> a.id)
    length(static_other) > 1 && sort!(static_other; by = a -> a.id)
    return mov, static_other
end

@inline function _compute_agent_substep!(new_pos_buf::Vector{SVector{3, Float64}},
                                         i::Int, mov::Vector{TissueAgent},
                                         static_other::Vector{TissueAgent},
                                         epi::Vector{TissueAgent},
                                         nx::Int, ny::Int, nz::Int,
                                         s::Float64, z_stroma::Float64,
                                         r_cutoff2::Float64, r_reach::Float64,
                                         model::TissueModel, rates, dt::Float64)
    @inbounds begin
        mech = rates.mechanics
        a = mov[i]
        pa = a.pos
        ka = a.kind
        vi = SVector(0.0, 0.0, 0.0)

        n_mov = length(mov)
        for j in 1:n_mov
            j == i && continue
            b = mov[j]
            sum(abs2, pa - b.pos) <= r_cutoff2 || continue
            vi += pairwise_velocity_contribution(a, b, affinity_between(ka, b.kind, mech))
        end

        for j in eachindex(static_other)
            b = static_other[j]
            sum(abs2, pa - b.pos) <= r_cutoff2 || continue
            vi += pairwise_velocity_contribution(a, b, affinity_between(ka, b.kind, mech))
        end

        if !isempty(epi) && (pa[3] + r_reach >= z_stroma)
            iz_lo = max(1, ceil(Int,  (pa[3] - z_stroma - r_reach) / s + 0.5))
            iz_hi = min(nz, floor(Int, (pa[3] - z_stroma + r_reach) / s + 0.5))
            if iz_lo <= iz_hi
                iy_lo = max(1, ceil(Int,  (pa[2] - r_reach) / s + 0.5))
                iy_hi = min(ny, floor(Int, (pa[2] + r_reach) / s + 0.5))
                ix_lo = max(1, ceil(Int,  (pa[1] - r_reach) / s + 0.5))
                ix_hi = min(nx, floor(Int, (pa[1] + r_reach) / s + 0.5))
                aff_epi = affinity_between(ka, Epithelium, mech)
                for iz in iz_lo:iz_hi, iy in iy_lo:iy_hi, ix in ix_lo:ix_hi
                    b = epi[ix + nx * ((iy - 1) + ny * (iz - 1))]
                    b.movable && continue
                    sum(abs2, pa - b.pos) <= r_cutoff2 || continue
                    vi += pairwise_velocity_contribution(a, b, aff_epi)
                end
            end
        end

        v_boundary = boundary_velocity(pa, Float64(a.radius), model.domain, rates.numerical.k_boundary)
        M = if a.phago_target != Int32(0)
            SVector(0.0, 0.0, 0.0)
        else
            κ_max = kappa_from_mean_cosine(Float64(a.migration_bias))
            bias_dir, κ = chemotaxis_signal(model, ka, pa, rates, κ_max)
            motility_displacement!(a, bias_dir, κ, dt)
        end

        F = vi + v_boundary
        new_pos_buf[i] = pa + dt * F + M
        a.vel = F + M / dt
    end
    return nothing
end

function _step_mechanics_substep!(model::TissueModel, rates, dt::Float64,
                                  mov::Vector{TissueAgent},
                                  static_other::Vector{TissueAgent},
                                  new_pos_buf::Vector{SVector{3, Float64}})
    n_mov = length(mov)
    n_mov == 0 && return nothing

    mech = rates.mechanics
    abm = model.abm
    r_cutoff  = model.cell_radius * 2 * max(mech.m_adh_range_epi, mech.m_adh_range_imm)
    r_cutoff2 = r_cutoff * r_cutoff
    r_reach   = r_cutoff + model.epi_max_disp + 1.0e-9
    epi       = model.epi_agents
    nx, ny, nz = model.epi_nx, model.epi_ny, model.epi_nz
    s         = model.epi_spacing
    z_stroma  = model.stroma_height

    if Threads.nthreads() > 1 && n_mov >= 64
        Threads.@threads :static for i in 1:n_mov
            _compute_agent_substep!(new_pos_buf, i, mov, static_other, epi,
                                    nx, ny, nz, s, z_stroma, r_cutoff2, r_reach,
                                    model, rates, dt)
        end
    else
        for i in 1:n_mov
            _compute_agent_substep!(new_pos_buf, i, mov, static_other, epi,
                                    nx, ny, nz, s, z_stroma, r_cutoff2, r_reach,
                                    model, rates, dt)
        end
    end

    @inbounds for i in 1:n_mov
        a = mov[i]
        move_agent!(a, normalize_position(new_pos_buf[i], abm), abm)
    end
    return nothing
end

"""Advance a single synchronous mechanical and motility substep `dt`."""
function step_mechanics_once!(model::TissueModel, rates, rng, dt::Float64)
    mov, static_other = _collect_mechanics_agents(model.abm)
    isempty(mov) && return nothing
    new_pos_buf = Vector{SVector{3, Float64}}(undef, length(mov))
    _step_mechanics_substep!(model, rates, dt, mov, static_other, new_pos_buf)
    return nothing
end

"""Advance `n_mechanics_substeps` synchronous substeps of overdamped mechanics and leukocyte migration."""
function step_mechanics!(model::TissueModel, ode_params)
    rates = ode_params.rates
    mov, static_other = _collect_mechanics_agents(model.abm)
    isempty(mov) && return nothing
    new_pos_buf = Vector{SVector{3, Float64}}(undef, length(mov))
    for _ in 1:model.n_mechanics_substeps
        _step_mechanics_substep!(model, rates, model.dt_mechanics, mov, static_other, new_pos_buf)
    end
    return nothing
end
