# types.jl — Core enumerations, `TissueAgent` definition, per-agent RNG streams, and `TissueModel`.

@enum LifeState::UInt8 begin
    Alive = 1
    Apoptosis = 2
    Debris = 3
    ClearedMatrix = 4
    Perforated = 5
end

@enum DeathMode::UInt8 begin
    NoDeath = 1
    ApoptosisMode = 2
    NecroptosisMode = 3
    PyroptosisMode = 4
end

@enum CellKind::UInt8 begin
    Epithelium = 1
    MacrophageKind = 2
    NKKind = 3
    NeutrophilKind = 4
end

"""Return `true` for motile or recruited leukocyte agents (all cell types except epithelium)."""
@inline is_immune(kind::CellKind) = kind != Epithelium

"""Return `true` for phagocytic lineages capable of clearing apoptotic bodies and necrotic debris."""
@inline is_phagocyte(kind::CellKind) = kind == MacrophageKind || kind == NeutrophilKind

"""
    agent_radius(kind::CellKind, rates::NamedTuple = default_rates()) -> Float64

Equivalent spherical cell radius (µm) derived from lineage volume in `rates`.
"""
@inline function agent_radius(kind::CellKind, rates::NamedTuple = default_rates())
    kind == MacrophageKind && return sphere_radius(rates.macrophage.V_mac)
    kind == NKKind         && return sphere_radius(rates.nk.V_nk)
    kind == NeutrophilKind && return sphere_radius(rates.neutrophil.V_neu)
    return sphere_radius(rates.epithelium.V_epi)
end

# --- Unified spatial agent for epithelial cells and motile leukocytes ---
@agent struct TissueAgent(ContinuousAgent{3, Float64})
    kind::CellKind
    movable::Bool

    # --- Overdamped sphere mechanics ---
    radius::Float32
    k_rep::Float32
    k_adh::Float32
    rel_adh_dist::Float32

    # --- Chemotactic motility (motile leukocytes) ---
    migration_speed::Float32
    persistence_time::Float32
    migration_bias::Float32
    motility_dir::SVector{3, Float64}

    # --- Epithelial intracellular ODE state and heterogeneity (`ode_slot == 0` for leukocytes) ---
    ode_slot::Int32
    ace2_positive::Bool
    momp_scale::Float32
    life::LifeState
    deathMode::DeathMode
    solve_ode::Bool
    latch_triggered::Bool
    decay_counter::Int16

    # --- Regulated cell death commitment and post-mortem release budgets ---
    commit_level::Float32
    commit_pathway::DeathMode
    commit_ratio_prev::NTuple{2, Float32}
    secondary_necrosis::Bool
    V_at_death::Float32

    damp_remaining::Float32
    fms_remaining::Float32
    phago_contact_time::Float32
    corpse_remaining::Float32

    # --- Leukocyte activation and NETosis threshold ---
    is_recruited::Bool
    is_activated::Bool
    activity_timer::Float32
    damp_threshold::Float32

    # --- Leukocyte lifecycle and effector timers ---
    birth_time::Float64
    lifespan::Float32
    gzmb_cooldown::Float32
    clearing_corpse::Bool
    effero_timer::Float32

    # --- Phagocytic cargo and intracellular secretory pools ---
    cargo::Float32
    phago_target::Int32
    prime_level::Float32
    il18_remaining::Float32

    cxcl8_store::Float32
    ccl2_store::Float32
    damp_store::Float32
    gzmb_hits_left::Int16

    # --- Per-agent deterministic `splitmix64` RNG stream and event timers ---
    rng_state::UInt64
    netosis_timer::Float32
    motility_timer::Float32
end

"""
    next_uniform!(agent) -> Float64

Draw the next uniform variate in `[0, 1)` from the agent's deterministic `splitmix64` stream.
"""
@inline function next_uniform!(agent::TissueAgent)
    agent.rng_state += 0x9E3779B97F4A7C15
    z = agent.rng_state
    z = (z ⊻ (z >> 30)) * 0xBF58476D1CE4E5B9
    z = (z ⊻ (z >> 27)) * 0x94D049BB133111EB
    z = z ⊻ (z >> 31)
    return Float64(z >> 11) * (1.0 / 9007199254740992.0)
end

"""Draw a standard `Exp(1)` variate from the agent's deterministic RNG stream."""
@inline function next_exponential!(agent::TissueAgent)
    u = next_uniform!(agent)
    return -log(max(u, 1e-300))
end

"""Sample an isotropic unit vector on the 3D unit sphere from `rng`."""
function random_unit_vector_3d(rng)
    z = 2rand(rng) - 1
    φ = 2π * rand(rng)
    r = sqrt(max(0.0, 1 - z^2))
    return SVector(r * cos(φ), r * sin(φ), z)
end

"""
    ace2_layer_fraction(f, i, n) -> Float64

Fraction of ACE2-positive epithelial cells in layer `i` of `n` (`i = 1` basal), linearly
decreasing toward the apical surface while preserving mean fraction `f` across the sheet.
"""
@inline function ace2_layer_fraction(f::Real, i::Integer, n::Integer)
    return clamp(2.0 * f * (1.0 - (i - 0.5) / n), 0.0, 1.0)
end

"""Deterministic ACE2-positivity draw from `(model_seed, ode_slot)` independent of shared `rng`."""
@inline function ace2_positive_draw(model_seed::Integer, ode_slot::Integer, p_positive::Real)
    z = (UInt64(model_seed) * 0xD1B54A32D192ED03) ⊻ (UInt64(ode_slot) * 0xAEF17502108EF2D9)
    z = (z ⊻ (z >> 31)) * 0xBF58476D1CE4E5B9
    z = (z ⊻ (z >> 27)) * 0x94D049BB133111EB
    z = z ⊻ (z >> 31)
    return Float64(z >> 11) * 0x1p-53 < p_positive
end

"""
    momp_scale_draw(model_seed, ode_slot, sigma) -> Float32

Deterministic lognormal multiplier for single-cell MOMP threshold `K50_momp` from `(model_seed, ode_slot)`.
"""
@inline function momp_scale_draw(model_seed::Integer, ode_slot::Integer, sigma::Real)
    s = Float64(sigma)
    s <= 0.0 && return 1.0f0
    z1 = (UInt64(model_seed) * 0x94D049BB133111EB) ⊻ (UInt64(ode_slot) * 0xD1B54A32D192ED03)
    z1 = (z1 ⊻ (z1 >> 30)) * 0xBF58476D1CE4E5B9
    z1 = (z1 ⊻ (z1 >> 27)) * 0x94D049BB133111EB
    z1 = z1 ⊻ (z1 >> 31)
    z2 = z1 + 0x9E3779B97F4A7C15
    z2 = (z2 ⊻ (z2 >> 30)) * 0xBF58476D1CE4E5B9
    z2 = (z2 ⊻ (z2 >> 27)) * 0x94D049BB133111EB
    z2 = z2 ⊻ (z2 >> 31)
    u1 = clamp(Float64(z1 >> 11) * 0x1p-53, 1.0e-12, 1.0 - 1.0e-12)
    u2 = Float64(z2 >> 11) * 0x1p-53
    g  = clamp(sqrt(-2.0 * log(u1)) * cos(2π * u2), -3.0, 3.0)
    return Float32(exp(s * g))
end

"""Initialize deterministic per-agent `rng_state` from `(model_seed, agent_id)`."""
@inline function agent_stream_seed(model_seed::Integer, agent_id::Integer)
    z = (UInt64(model_seed) * 0x9E3779B97F4A7C15) ⊻ (UInt64(agent_id) * 0xBF58476D1CE4E5B9)
    z = (z ⊻ (z >> 30)) * 0xBF58476D1CE4E5B9
    z = (z ⊻ (z >> 27)) * 0x94D049BB133111EB
    return z ⊻ (z >> 31)
end

# --- 11 extracellular reaction-diffusion fields ---
const PDEFields = NamedTuple{
    (:V,
     :TNF,
     :IFN_I,
     :IFN_III,
     :IFN_II,
     :DAMP,
     :CCL2,
     :CXCL10,
     :CXCL8,
     :IL12_18,
     :FMS
    ),
    NTuple{11, Array{Float32, 3}}
}

mutable struct TissueModel{ABM <: AgentBasedModel}
    abm::ABM
    n_epithelial::Int
    ode_matrix::Matrix{Float64}

    pde_fields::PDEFields
    pde_dx::Float32

    time::Float64
    dt_abm::Float64
    dt_mechanics::Float64
    n_mechanics_substeps::Int
    phi_porosity::Float32
    voxel_volume::Float32

    domain::NTuple{3, Float64}
    stroma_height::Float64
    cell_radius::Float64
    subvoxels_per_cell::Int
    seed::Int

    # --- Reference resting and saturating epithelial states for NK recognition ---
    irf1_saturating::Float64
    aisgf3_saturating::Float64
    irf1_rest::Float64
    aisgf3_rest::Float64
    ros_rest::Float64

    # --- Homeostatic chemokine fields and stromal endothelial activation ---
    c_eq_basal::NamedTuple{(:CCL2, :CXCL8, :CXCL10), NTuple{3, Array{Float32, 3}}}
    endo_activation::Array{Float32, 3}

    # --- Dense grid and footprint scratch buffers ---
    sink_demand::Array{Float32, 3}
    sink_source::Array{Float32, 3}
    sink_fp_idx::Vector{Int32}

    # --- Continuous source (`K < 0`) and saturating leukocyte uptake (`K >= 0`) buffers ---
    uptake_idx::Vector{Int32}
    uptake_cap::Vector{Float32}
    uptake_khalf::Vector{Float32}
    uptake_src::Vector{Float32}
    uptake_fieldno::Vector{Int8}
    uptake_span::Vector{Int32}
    uptake_lin_end::Vector{Int32}
    uptake_out_idx::Vector{Int32}
    uptake_out_cap::Vector{Float32}
    uptake_out_kh::Vector{Float32}
    uptake_out_src::Vector{Float32}
    uptake_nl_order::Vector{Int32}

    # --- Coupled PDE-receptor Picard exchange buffers ---
    exch_fp_idx::Vector{Int32}
    exch_fp_ptr::Vector{Int32}
    exch_slots::Vector{Int32}
    exch_ace2::Vector{Float32}
    exch_cbar::Matrix{Float64}
    exch_work::Array{Float64, 3}
    exch_cand::Array{Float64, 3}
    exch_traj::Array{Float32, 4}
    exch_of_slot::Vector{Int32}
    exch_vox::Vector{Int32}
    exch_mark::Vector{Int8}
    exch_cnew::Array{Float32, 3}

    # --- Precomputed forward and transpose CSR maps for stationary epithelium ---
    epi_agents::Vector{TissueAgent}
    epi_nx::Int
    epi_ny::Int
    epi_nz::Int
    epi_spacing::Float64
    epi_max_disp::Float64
    epi_fp_idx::Vector{Int32}
    epi_fp_ptr::Vector{Int32}
    epi_vox::Vector{Int32}
    epi_vox_slot::Vector{Int32}
    epi_vox_ptr::Vector{Int32}
    vox_to_epi_u::Vector{Int32}
    exch_lam_lin::Vector{Float32}
    exch_qsrc_lin::Vector{Float32}
    exch_lam_q::Vector{Float32}
    exch_qsrc_q::Vector{Float32}
    exch_u_epi::Vector{Int32}
    exch_nl_q::Vector{Int32}
    exch_slot_lam::Vector{Float32}
    exch_slot_src::Vector{Float32}
end

"""Backward-compatible alias for `TissueModel`."""
const EpitheliumModel = TissueModel

"""
    collect_footprint!(idx, dims, pos, dx, radius) -> Int

Append linear indices of voxels whose centers fall within `radius` of `pos` and return their count,
falling back to the nearest voxel at domain boundaries to conserve mass.
"""
function collect_footprint!(idx::Vector{Int32}, dims::NTuple{3, Int},
                             pos::SVector{3, Float64}, dx::Float32, radius::Float64)
    nx, ny, nz = dims
    r2 = radius * radius
    ix0 = clamp(floor(Int, (pos[1] - radius) / dx + 0.5), 1, nx)
    ix1 = clamp(ceil(Int,  (pos[1] + radius) / dx + 0.5), 1, nx)
    iy0 = clamp(floor(Int, (pos[2] - radius) / dx + 0.5), 1, ny)
    iy1 = clamp(ceil(Int,  (pos[2] + radius) / dx + 0.5), 1, ny)
    iz0 = clamp(floor(Int, (pos[3] - radius) / dx + 0.5), 1, nz)
    iz1 = clamp(ceil(Int,  (pos[3] + radius) / dx + 0.5), 1, nz)
    n = 0
    @inbounds for iz in iz0:iz1, iy in iy0:iy1, ix in ix0:ix1
        d2 = ((ix - 0.5) * dx - pos[1])^2 + ((iy - 0.5) * dx - pos[2])^2 +
             ((iz - 0.5) * dx - pos[3])^2
        d2 <= r2 || continue
        push!(idx, Int32(ix + nx * ((iy - 1) + ny * (iz - 1))))
        n += 1
    end
    n == 0 || return n

    ix = clamp(round(Int, pos[1] / dx + 0.5), 1, nx)
    iy = clamp(round(Int, pos[2] / dx + 0.5), 1, ny)
    iz = clamp(round(Int, pos[3] / dx + 0.5), 1, nz)
    push!(idx, Int32(ix + nx * ((iy - 1) + ny * (iz - 1))))
    return 1
end

"""
    draw_gzmb_budget(rng, buckets) -> Int

Sample an NK cell's serial granzyme B hit budget from cumulative `(lo, hi, cum)` buckets.
"""
function draw_gzmb_budget(rng, buckets)
    u = rand(rng)
    for (lo, hi, cum) in buckets
        if u < cum
            return hi == lo ? lo : lo + rand(rng, 0:(hi - lo))
        end
    end
    return last(buckets)[2]
end

"""Return lineage-specific mechanical repulsion stiffness for an immune agent."""
@inline function immune_k_rep(kind::CellKind, mech)
    kind === NeutrophilKind && return mech.k_rep_neu
    kind === NKKind         && return mech.k_rep_nk
    return mech.k_rep_mac
end

"""
    spawn_immune!(abm, kind, pos, mech, radius, rng; ...) -> TissueAgent

Create a resident or recruited leukocyte agent and initialize its deterministic `rng_state` stream.
"""
function spawn_immune!(abm, kind::CellKind, pos::SVector{3, Float64}, mech,
                        radius::Float64, rng;
                        is_recruited::Bool, lifespan::Real, birth_time::Float64,
                        migration_speed::Real, persistence_time::Real, migration_bias::Real,
                        gzmb_hits::Integer = 0, damp_threshold::Real = 0.0,
                        il18_remaining::Real = 0.0,
                        model_seed::Integer = 42)
    zero3 = SVector(0.0, 0.0, 0.0)
    a = add_agent!(pos, abm;
               vel = zero3, kind = kind,
               movable = is_recruited || Float64(migration_speed) > 0.0,
               radius = Float32(radius), k_rep = Float32(immune_k_rep(kind, mech)),
               k_adh = Float32(mech.k_adh_imm),
               rel_adh_dist = Float32(mech.m_adh_range_imm),
               migration_speed = Float32(migration_speed),
               persistence_time = Float32(persistence_time),
               migration_bias = Float32(migration_bias),
               motility_dir = random_unit_vector_3d(rng),
               ode_slot = Int32(0), ace2_positive = false, momp_scale = 1.0f0,
               life = Alive, deathMode = NoDeath,
               solve_ode = false, latch_triggered = false, decay_counter = Int16(0),
               commit_level = 0.0f0, commit_pathway = NoDeath,
               commit_ratio_prev = (0.0f0, 0.0f0), secondary_necrosis = false,
               V_at_death = NaN32, damp_remaining = 0.0f0, fms_remaining = 0.0f0,
               corpse_remaining = 0.0f0, phago_contact_time = NaN32,
               is_recruited = is_recruited, is_activated = false, activity_timer = 0.0f0,
               damp_threshold = Float32(damp_threshold),
               birth_time = birth_time, lifespan = Float32(lifespan),
               gzmb_cooldown = 0.0f0, gzmb_hits_left = Int16(gzmb_hits),
               clearing_corpse = false, effero_timer = 0.0f0,
               cargo = 0.0f0, phago_target = Int32(0), prime_level = 0.0f0,
               il18_remaining = Float32(il18_remaining),
               cxcl8_store = 0.0f0, ccl2_store = 0.0f0, damp_store = 0.0f0,
               rng_state = UInt64(0), netosis_timer = Inf32, motility_timer = 0.0f0)
    a.rng_state = agent_stream_seed(model_seed, a.id)
    a.motility_timer = Float32(next_exponential!(a) * persistence_time)
    return a
end

"""Return all epithelial agents as a dense vector ordered by `ode_slot`."""
epithelial_agents(model::TissueModel) = copy(model.epi_agents)

"""Return all macrophage agents as a dense vector."""
macrophage_agents(model::TissueModel) = [a for a in allagents(model.abm) if a.kind == MacrophageKind]

"""Return all agents of lineage `kind` as a dense vector."""
agents_of_kind(model::TissueModel, kind::CellKind) =
    kind == Epithelium ? copy(model.epi_agents) : [a for a in allagents(model.abm) if a.kind == kind]

"""Return all motile leukocyte agents (macrophages, NK cells, and neutrophils)."""
immune_agents(model::TissueModel) = [a for a in allagents(model.abm) if is_immune(a.kind)]
