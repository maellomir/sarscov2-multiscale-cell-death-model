# cell_fates.jl — Regulated cell death commitment, post-rupture virion/DAMP/FMS release,
# contact phagocytosis, gap-junction cGAMP transfer, and cumulative death attribution.

"""
    _cross_fraction(prev, cur) -> Float64

Linearly interpolated substep fraction in `[0, 1]` at which a commitment ratio crossed `1.0`
(`Inf` if uncrossed), used to order competing death pathways within a single `dt_abm` step.
"""
@inline function _cross_fraction(prev::Real, cur::Real)
    cur < 1.0 && return Inf
    prev >= 1.0 && return 0.0
    denom = cur - prev
    denom <= 0.0 && return 0.0
    return clamp((1.0 - prev) / denom, 0.0, 1.0)
end

"""Intrinsic lineage volume (µm³) of a phagocyte from `rates`."""
@inline function phagocyte_volume_um3(kind::CellKind, rates::NamedTuple = default_rates())
    kind == NeutrophilKind && return Float64(rates.neutrophil.V_neu)
    return Float64(rates.macrophage.V_mac)
end

"""
    phagocyte_capacity_um3(kind, reserve, vol_um3 = phagocyte_volume_um3(kind)) -> Float64

Maximum engulfable cargo volume (µm³) constrained by spare plasma membrane surface area
`reserve = A / A0` via `x^(2/3) + (1 + x)^(2/3) = reserve`.
"""
function phagocyte_capacity_um3(kind::CellKind, reserve::Float64,
                                vol_um3::Float64 = phagocyte_volume_um3(kind))
    lo, hi = 0.0, 64.0
    for _ in 1:40
        mid = 0.5 * (lo + hi)
        if cbrt(mid)^2 + cbrt(1 + mid)^2 < reserve
            lo = mid
        else
            hi = mid
        end
    end
    return lo * vol_um3
end

"""Sample duration (h) from discrete `(hours, weight)` pairs using the agent's RNG stream."""
@inline function sample_bucketed_hours(agent::TissueAgent, buckets)
    total = 0.0
    for (_, w) in buckets
        total += w
    end
    u = next_uniform!(agent) * total
    acc = 0.0
    for (h, w) in buckets
        acc += w
        u <= acc && return h
    end
    return buckets[end][1]
end

"""Return `id` of the nearest contacting epithelial corpse (`corpse_remaining > 0`, `d ≤ R_i + R_j`)."""
function nearest_corpse(abm, ph::TissueAgent, epi_radius::Float64 = agent_radius(Epithelium))
    search_r = Float64(ph.radius) + epi_radius
    best_id = Int32(0)
    best_d = Inf
    for other in nearby_agents(ph, abm, search_r; search = :exact)
        other.kind == Epithelium || continue
        other.corpse_remaining > 0.0f0 || continue
        d = norm(other.pos - ph.pos)
        d <= Float64(ph.radius) + Float64(other.radius) || continue
        d < best_d || continue
        best_d = d
        best_id = Int32(other.id)
    end
    return best_id
end

"""
    step_phagocyte_cargo!(abm, now, dt, uptake, reserve_macrophage, reserve_neutrophil,
                          digest, vol_macrophage, vol_neutrophil, epi_radius)

Advance contact-dependent corpse engulfment and phagolysosomal cargo digestion across phagocytes.
"""
function step_phagocyte_cargo!(abm, now::Float64, dt::Float64, uptake::Float64,
                               reserve_macrophage::Float64, reserve_neutrophil::Float64,
                               digest::Float64,
                               vol_macrophage::Float64 = phagocyte_volume_um3(MacrophageKind),
                               vol_neutrophil::Float64 = phagocyte_volume_um3(NeutrophilKind),
                               epi_radius::Float64 = agent_radius(Epithelium))
    digest_step = Float32(digest * dt)
    cap_mac = Float32(phagocyte_capacity_um3(MacrophageKind, reserve_macrophage, vol_macrophage))
    cap_neu = Float32(phagocyte_capacity_um3(NeutrophilKind, reserve_neutrophil, vol_neutrophil))
    for ph in allagents(abm)
        is_phagocyte(ph.kind) || continue
        if ph.life != Alive
            ph.phago_target = Int32(0)
            continue
        end

        ph.cargo = max(0.0f0, ph.cargo - digest_step)

        capacity = ph.kind == NeutrophilKind ? cap_neu : cap_mac
        ph.cargo < capacity || (ph.phago_target = Int32(0); continue)

        if ph.phago_target == Int32(0)
            ph.phago_target = nearest_corpse(abm, ph, epi_radius)
            ph.phago_target == Int32(0) && continue
        end

        if !hasid(abm, Int(ph.phago_target))
            ph.phago_target = Int32(0)
            continue
        end
        corpse = abm[Int(ph.phago_target)]
        if corpse.corpse_remaining <= 0.0f0 ||
           norm(corpse.pos - ph.pos) > Float64(ph.radius) + Float64(corpse.radius)
            ph.phago_target = Int32(0)
            continue
        end

        dV = min(Float32(uptake * dt), corpse.corpse_remaining, capacity - ph.cargo)
        isnan(corpse.phago_contact_time) && (corpse.phago_contact_time = Float32(now))
        corpse.corpse_remaining -= dV
        ph.cargo += dV
        corpse.life == Apoptosis && (ph.clearing_corpse = true)
    end
    return nothing
end

"""
    process_cell_fates_and_releases!(model, proteolysis_idx, mpMLKL_idx, mGSDME_idx, V_int_idx, ...;
                                     V_asm_idx, damage_idx, rates, tau_epi_rupture_min,
                                     tau_epi_rupture_max, f_vir_inf)

Advance phagocytic clearance, evaluate irreversible epithelial commitment to apoptosis,
necroptosis, or pyroptosis, progress membrane rupture and secondary necrosis with burst
release of `V_assembled`, emit sustained `FMS` and `DAMP` fluxes, and transition cleared
or degraded corpses to `ClearedMatrix`.
"""
function process_cell_fates_and_releases!(
    model::TissueModel, proteolysis_idx::Int, mpMLKL_idx::Int, mGSDME_idx::Int,
    V_int_idx::Int,
    Q_epi_fms::Float64 = 1.408e5, tau_epi_fms_rel::Float64 = 1.5,
    k_rep_epi_apop::Float64 = 4.0,
    tau_epi_sec_nec = ((0.78, 1.0),),
    k_corpse_deg::Float64 = 0.0389,
    k_phago_uptake::Float64 = 3400.0,
    m_mac_spare_mem::Float64 = 4.56,
    m_neu_spare_mem::Float64 = 2.6,
    k_phago_digest::Float64 = 249.0,
    Q_epi_damp::Float64 = 10.0, tau_epi_damp_rel::Float64 = 15.0;
    V_asm_idx::Int,
    damage_idx::Int,
    rates,
    tau_epi_rupture_min::Float64 = 1.0, tau_epi_rupture_max::Float64 = 3.0,
    f_vir_inf::Float64 = 1.0,
)
    V_epi = Float64(rates.epithelium.V_epi)
    V_mac = Float64(rates.macrophage.V_mac)
    V_neu = Float64(rates.neutrophil.V_neu)
    copies_per_nM = COPIES_PER_UM3_PER_NM * V_epi
    membrane_area_nm2 = (4π * cbrt(3 * V_epi / (4π))^2) * 1.0e6
    necro    = rates.necroptosis
    pyro     = rates.pyroptosis
    stress_r = rates.stress

    abm = model.abm
    dx = model.pde_dx
    cell_vol_um3 = Float32(Float64(model.voxel_volume) * model.subvoxels_per_cell)
    dt = model.dt_abm
    fno_fms  = findfirst(==(:FMS), keys(model.pde_fields))
    fno_damp = findfirst(==(:DAMP), keys(model.pde_fields))
    mass_rescale = Float32(model.subvoxels_per_cell)
    for a in allagents(abm)
        a.clearing_corpse = false
    end
    boost = Float32(cytoplasm_to_interstitial(Float64(model.phi_porosity)))

    step_phagocyte_cargo!(abm, model.time, dt, k_phago_uptake,
                          m_mac_spare_mem, m_neu_spare_mem, k_phago_digest,
                          V_mac, V_neu, model.cell_radius)

    fp_idx = model.epi_fp_idx
    fp_ptr = model.epi_fp_ptr

    for agent in model.epi_agents
        slot = Int(agent.ode_slot)

        if agent.life == Alive && !agent.latch_triggered && agent.solve_ode
            u_cell = @view model.ode_matrix[:, slot]

            proteolysis_val = u_cell[proteolysis_idx]
            mpMLKL_val = u_cell[mpMLKL_idx]
            mGSDME_val = u_cell[mGSDME_idx]
            damage_val = u_cell[damage_idx]

            perf_mlkl = mpMLKL_val * copies_per_nM / necro.N_mlkl_pore *
                        necro.A_mlkl_pore / membrane_area_nm2
            perf_gsdme = mGSDME_val * copies_per_nM / pyro.N_gsdme_pore *
                         pyro.A_gsdme_pore / membrane_area_nm2

            ratios = commitment_ratios(damage_val, proteolysis_val, stress_r.theta_mem_crit)
            ratio_lytic = ratios.lytic
            ratio_apop  = ratios.apoptotic
            if leading_pathway(ratio_lytic, ratio_apop, perf_mlkl, perf_gsdme) === :apoptosis
                agent.commit_level = Float32(clamp(ratio_apop, 0.0, 1.0))
                agent.commit_pathway = ApoptosisMode
            else
                agent.commit_level = Float32(clamp(ratio_lytic, 0.0, 1.0))
                agent.commit_pathway = lytic_label(perf_mlkl, perf_gsdme) === :necroptosis ?
                    NecroptosisMode : PyroptosisMode
            end

            prev = agent.commit_ratio_prev
            frac_lytic = _cross_fraction(prev[1], ratio_lytic)
            frac_apop  = _cross_fraction(prev[2], ratio_apop)
            agent.commit_ratio_prev = (Float32(ratio_lytic), Float32(ratio_apop))

            new_life = Alive
            new_death_mode = NoDeath
            triggered = false

            frac_min = min(frac_lytic, frac_apop)
            if isfinite(frac_min)
                triggered = true
                if frac_lytic <= frac_apop
                    new_life = Perforated
                    new_death_mode = lytic_label(perf_mlkl, perf_gsdme) === :necroptosis ?
                        NecroptosisMode : PyroptosisMode
                else
                    new_life = Apoptosis
                    new_death_mode = ApoptosisMode
                end
            end

            if triggered
                hours = if new_life == Perforated
                    tau_epi_rupture_min + next_uniform!(agent) *
                        (tau_epi_rupture_max - tau_epi_rupture_min)
                else
                    sample_bucketed_hours(agent, tau_epi_sec_nec)
                end
                init_counter = Int16(clamp(round(Int, hours / dt), 1, typemax(Int16)))

                agent.life = new_life
                agent.deathMode = new_death_mode
                agent.V_at_death = Float32(u_cell[V_int_idx])
                agent.solve_ode = false
                agent.latch_triggered = true
                agent.decay_counter = init_counter
                agent.corpse_remaining = Float32(V_epi)
                agent.phago_contact_time = NaN32
                agent.commit_level = 1.0f0
                agent.commit_pathway = new_death_mode
                agent.k_rep = Float32(k_rep_epi_apop)

                if new_life == Apoptosis
                    agent.fms_remaining = Float32(Q_epi_fms)
                end
            end

        elseif agent.life == Perforated
            new_counter = Int16(max(0, Int(agent.decay_counter) - 1))

            if new_counter == Int16(0)
                u_cell = @view model.ode_matrix[:, slot]
                V_assembled_copies = f_vir_inf * u_cell[V_asm_idx]
                delta_V_density = Float32(V_assembled_copies / cell_vol_um3) * mass_rescale
                deposit_at!(model.pde_fields.V, agent.pos, dx, delta_V_density, model.cell_radius)
                agent.damp_remaining = agent.damp_store
                agent.damp_store = 0.0f0

                agent.life = Debris
                debris_hours = -log(max(1e-12, next_uniform!(agent))) / k_corpse_deg
                agent.decay_counter = Int16(clamp(round(Int, debris_hours / dt), 1, typemax(Int16)))
                agent.k_rep = 0.0f0
            else
                agent.decay_counter = new_counter
            end

        elseif agent.life == Apoptosis
            cleared_by_phagocytes = agent.corpse_remaining <= 0.0f0 &&
                                    !isnan(agent.phago_contact_time)
            new_counter = Int16(max(0, Int(agent.decay_counter) - 1))

            if agent.fms_remaining > 0.0f0
                portion = min(agent.fms_remaining,
                              Float32(Q_epi_fms * dt / tau_epi_fms_rel))
                deposit_rate_csr!(model, fno_fms, fp_idx, fp_ptr[slot], fp_ptr[slot + 1] - Int32(1),
                                  portion / Float32(dt) * boost * mass_rescale)
                agent.fms_remaining -= portion
            end

            if cleared_by_phagocytes
                agent.life = ClearedMatrix
                agent.decay_counter = Int16(0)
                agent.k_rep = 0.0f0
            elseif new_counter == Int16(0)
                u_cell = @view model.ode_matrix[:, slot]
                V_assembled_copies = f_vir_inf * u_cell[V_asm_idx]
                delta_V_density = Float32(V_assembled_copies / cell_vol_um3) * mass_rescale
                deposit_at!(model.pde_fields.V, agent.pos, dx, delta_V_density, model.cell_radius)
                agent.damp_remaining = agent.damp_store
                agent.damp_store = 0.0f0

                agent.life = Debris
                debris_hours = -log(max(1e-12, next_uniform!(agent))) / k_corpse_deg
                agent.decay_counter = Int16(clamp(round(Int, debris_hours / dt), 1, typemax(Int16)))
                agent.k_rep = 0.0f0
                agent.secondary_necrosis = true
            else
                agent.decay_counter = new_counter
            end

        elseif agent.life == Debris
            cleared_by_phagocytes = agent.corpse_remaining <= 0.0f0 &&
                                    !isnan(agent.phago_contact_time)
            new_counter = Int16(max(0, Int(agent.decay_counter) - 1))

            if agent.damp_remaining > 0.0f0
                portion = min(agent.damp_remaining,
                              Float32(Q_epi_damp * dt / tau_epi_damp_rel))
                prate = portion / Float32(dt) * boost * mass_rescale
                deposit_rate_csr!(model, fno_damp, fp_idx, fp_ptr[slot], fp_ptr[slot + 1] - Int32(1), prate)
                agent.damp_remaining -= portion
            end

            agent.decay_counter = new_counter
            (cleared_by_phagocytes || new_counter == Int16(0)) &&
                (agent.life = ClearedMatrix)
        end
    end
    return nothing
end

# --- Gap-junction cGAMP exchange between contacting viable epithelial cells ---

const MAX_CONTACTS = 26
const SAFE_OUTFLUX_FRACTION = 0.5

"""
    transfer_juxtacrine_cgamp!(model, cGAMP_int_idx, k_gap, theta_wake, contact_slack = 2.0)

Exchange cytosolic `cGAMP` across gap junctions between contacting viable epithelial cells
with stability-adaptive substepping, waking quiescent recipients above `theta_wake`.
"""
function transfer_juxtacrine_cgamp!(
    model::TissueModel, cGAMP_int_idx::Int,
    k_gap::Float64,
    theta_wake::Float64,
    contact_slack::Float64 = 2.0,
)
    epi = model.epi_agents
    n_epi = length(epi)
    (n_epi <= 1 || k_gap <= 0.0) && return nothing

    any_cgamp = false
    @inbounds for i in 1:n_epi
        if model.ode_matrix[cGAMP_int_idx, i] > 0.0
            any_cgamp = true
            break
        end
    end
    any_cgamp || return nothing

    dt = model.dt_abm
    r_contact  = model.cell_radius * 2.0 + contact_slack
    r_contact2 = r_contact * r_contact
    r_reach    = r_contact + model.epi_max_disp + 1.0e-9
    nx, ny, nz = model.epi_nx, model.epi_ny, model.epi_nz
    s          = model.epi_spacing
    z_stroma   = model.stroma_height

    pairs = Tuple{Int32, Int32}[]
    sizehint!(pairs, 14 * n_epi)
    @inbounds for slot_a in 1:n_epi
        a = epi[slot_a]
        a.life == Alive || continue
        pa = a.pos
        iz_lo = max(1, ceil(Int,  (pa[3] - z_stroma - r_reach) / s + 0.5))
        iz_hi = min(nz, floor(Int, (pa[3] - z_stroma + r_reach) / s + 0.5))
        iy_lo = max(1, ceil(Int,  (pa[2] - r_reach) / s + 0.5))
        iy_hi = min(ny, floor(Int, (pa[2] + r_reach) / s + 0.5))
        ix_lo = max(1, ceil(Int,  (pa[1] - r_reach) / s + 0.5))
        ix_hi = min(nx, floor(Int, (pa[1] + r_reach) / s + 0.5))
        for iz in iz_lo:iz_hi, iy in iy_lo:iy_hi, ix in ix_lo:ix_hi
            slot_b = ix + nx * ((iy - 1) + ny * (iz - 1))
            slot_a < slot_b || continue
            b = epi[slot_b]
            b.life == Alive || continue
            sum(abs2, pa - b.pos) <= r_contact2 || continue
            push!(pairs, (Int32(slot_a), Int32(slot_b)))
        end
    end
    isempty(pairs) && return nothing

    n_sub = max(1, ceil(Int, k_gap * dt * MAX_CONTACTS / SAFE_OUTFLUX_FRACTION))
    transfer_factor = k_gap * (dt / n_sub)

    delta_cgamp = zeros(Float64, n_epi)
    step_delta  = zeros(Float64, n_epi)

    @inbounds for _ in 1:n_sub
        fill!(step_delta, 0.0)

        for (i, j) in pairs
            flux = transfer_factor * (model.ode_matrix[cGAMP_int_idx, i] -
                                      model.ode_matrix[cGAMP_int_idx, j])
            step_delta[i] -= flux
            step_delta[j] += flux
        end

        for i in 1:n_epi
            if step_delta[i] != 0.0
                model.ode_matrix[cGAMP_int_idx, i] =
                    max(0.0, model.ode_matrix[cGAMP_int_idx, i] + step_delta[i])
                delta_cgamp[i] += step_delta[i]
            end
        end
    end

    @inbounds for slot in 1:n_epi
        agent = epi[slot]
        (agent.life == Alive && !agent.solve_ode) || continue
        delta_cgamp[slot] > 0.0 || continue
        model.ode_matrix[cGAMP_int_idx, slot] >= theta_wake || continue
        agent.solve_ode = true
    end
    return nothing
end

# --- Cumulative regulated cell death attribution by pathway and infection status ---

"""
    death_attribution(model, v_threshold) -> NamedTuple

Cross-tabulate cumulative epithelial cell deaths by pathway and productive infection status
(`V_at_death >= v_threshold`).
"""
function death_attribution(model::TissueModel, v_threshold::Real)
    counts = Dict{Tuple{DeathMode, Bool}, Int}()
    loads  = Dict{DeathMode, Vector{Float32}}()
    for mode in (NecroptosisMode, ApoptosisMode, PyroptosisMode)
        counts[(mode, true)]  = 0
        counts[(mode, false)] = 0
        loads[mode] = Float32[]
    end

    for a in model.epi_agents
        a.deathMode != NoDeath || continue
        push!(loads[a.deathMode], a.V_at_death)
        counts[(a.deathMode, a.V_at_death >= v_threshold)] += 1
    end

    n(mode) = counts[(mode, true)] + counts[(mode, false)]
    frac(mode) = n(mode) == 0 ? NaN : counts[(mode, true)] / n(mode)

    return (
        counts = counts,
        loads = loads,
        v_threshold = Float64(v_threshold),
        n_necroptosis = n(NecroptosisMode),
        n_apoptosis   = n(ApoptosisMode),
        n_pyroptosis  = n(PyroptosisMode),
        n_total       = n(NecroptosisMode) + n(ApoptosisMode) + n(PyroptosisMode),
        p_infected_given_necroptosis = frac(NecroptosisMode),
        p_infected_given_apoptosis   = frac(ApoptosisMode),
        p_infected_given_pyroptosis  = frac(PyroptosisMode),
    )
end

"""Format the summary table returned by `death_attribution` as a human-readable string."""
function format_death_attribution(att)
    c = att.counts
    io = IOBuffer()
    println(io, "  infection threshold V >= ", att.v_threshold, " copies/cell")
    println(io)
    println(io, "  status\\mode     necroptosis    apoptosis   pyroptosis        total")
    for (label, inf) in (("infected  ", true), ("bystanders", false))
        nec = c[(NecroptosisMode, inf)]
        apo = c[(ApoptosisMode, inf)]
        pyr = c[(PyroptosisMode, inf)]
        println(io, "  ", label, " ", lpad(nec, 12), " ", lpad(apo, 12), " ",
                lpad(pyr, 12), " ", lpad(nec + apo + pyr, 12))
    end
    println(io, "  total      ", lpad(att.n_necroptosis, 12), " ",
            lpad(att.n_apoptosis, 12), " ", lpad(att.n_pyroptosis, 12), " ",
            lpad(att.n_total, 12))
    println(io)
    println(io, "  P(infected | pathway):  necroptosis ", round(att.p_infected_given_necroptosis, digits = 3),
            "   apoptosis ", round(att.p_infected_given_apoptosis, digits = 3),
            "   pyroptosis ", round(att.p_infected_given_pyroptosis, digits = 3))

    med(mode) = isempty(att.loads[mode]) ? NaN :
                sort(Float64.(att.loads[mode]))[cld(length(att.loads[mode]), 2)]
    println(io, "  median V at death: necroptosis ", round(med(NecroptosisMode), sigdigits = 3),
            "   apoptosis ", round(med(ApoptosisMode), sigdigits = 3),
            "   pyroptosis ", round(med(PyroptosisMode), sigdigits = 3))
    print(io, "  Expected pattern: higher viral load in necroptosis than in apoptosis")
    return String(take!(io))
end
