# simulation_step.jl — Operator-splitting macro-step `model_step!` for 3D mucosal simulations.

"""
    _prime_initial_constitutive_fluxes!(model, ode_params)

Queue constitutive basal epithelial secretion (`CXCL8`, `CCL2`, `IFN_I`, `IFN_III`) and
resident leukocyte uptake prior to the first `step_pde_diffusion!` call at `model.time == 0.0`
so `[0, dt_abm]` preserves exact homeostatic equilibrium.
"""
function _prime_initial_constitutive_fluxes!(model::TissueModel, ode_params)
    epi  = ode_params.rates.epithelium
    mech = ode_params.rates.mechanics
    fnames    = keys(model.pde_fields)
    fno_ifn1  = findfirst(==(:IFN_I),   fnames)
    fno_ifn3  = findfirst(==(:IFN_III), fnames)
    fno_ccl2  = findfirst(==(:CCL2),    fnames)
    fno_cxcl8 = findfirst(==(:CXCL8),   fnames)

    gain = Float32(cytoplasm_to_interstitial(Float64(model.phi_porosity))) *
           Float32(model.subvoxels_per_cell)
    r_cxcl8 = Float32(epi.s_cxcl8_epi_basal)   * gain
    r_ccl2  = Float32(epi.s_ccl2_epi_basal)    * gain
    r_ifn1  = Float32(epi.s_ifn_i_epi_basal)   * gain
    r_ifn3  = Float32(epi.s_ifn_iii_epi_basal) * gain

    fp_idx = model.epi_fp_idx
    fp_ptr = model.epi_fp_ptr
    @inbounds for agent in model.epi_agents
        agent.life == Alive || continue
        slot  = Int(agent.ode_slot)
        fp_lo = fp_ptr[slot]
        fp_hi = fp_ptr[slot + 1] - Int32(1)
        r_cxcl8 > 0.0f0 && deposit_rate_csr!(model, fno_cxcl8, fp_idx, fp_lo, fp_hi, r_cxcl8)
        r_ccl2  > 0.0f0 && deposit_rate_csr!(model, fno_ccl2,  fp_idx, fp_lo, fp_hi, r_ccl2)
        r_ifn1  > 0.0f0 && deposit_rate_csr!(model, fno_ifn1,  fp_idx, fp_lo, fp_hi, r_ifn1)
        r_ifn3  > 0.0f0 && deposit_rate_csr!(model, fno_ifn3,  fp_idx, fp_lo, fp_hi, r_ifn3)
    end

    consume_macrophages!(model, ode_params.rates.macrophage, mech)
    consume_nk!(model, ode_params.rates.nk, mech)
    consume_neutrophils!(model, ode_params.rates.neutrophil, mech)
    return nothing
end

"""
    model_step!(model, ode_params)

Advance the 3D mucosal tissue model by one operator-splitting macro-step `dt_abm`:
substepped 3D LOD reaction-diffusion and Picard receptor exchange, parallel epithelial ODEs,
gap-junction `cGAMP` transfer, epithelial secretion, regulated cell death and phagocytosis,
endothelial activation and leukocyte dynamics (macrophages → NK cells → neutrophils), and
substepped overdamped mechanics and chemotactic migration.
"""
function model_step!(model::TissueModel, ode_params)
    proteolysis_idx = state_index(ode_params, "apoptosis.proteolysis")
    mpMLKL_idx      = state_index(ode_params, "necroptosis.mpMLKL")
    mGSDME_idx      = state_index(ode_params, "pyroptosis.mGSDME")
    damage_idx      = state_index(ode_params, "stress.membrane_damage")
    V_int_idx       = state_index(ode_params, "virus.vRNA")
    V_asm_idx       = state_index(ode_params, "virus.V_assembled")
    cGAMP_idx       = state_index(ode_params, "signaling.cGAMP_int")
    aSTING_idx      = state_index(ode_params, "signaling.aSTING")
    aMDA5_idx       = state_index(ode_params, "signaling.aMDA5")
    aISGF3_idx      = state_index(ode_params, "signaling.aISGF3")
    aNFkB_idx       = state_index(ode_params, "tnf_nfkb.aNFkB")
    GZMB_idx        = state_index(ode_params, "stress.GZMB")
    ROS_idx         = state_index(ode_params, "stress.ROS")
    IRF1_idx        = state_index(ode_params, "signaling.IRF1")

    exch_plan = build_exchange_plan(ode_params)

    if model.time == 0.0 && isempty(model.uptake_fieldno)
        _prime_initial_constitutive_fluxes!(model, ode_params)
    end

    # --- 1. Substepped 3D LOD diffusion, decay, and coupled receptor-field exchange ---
    uptake = step_pde_diffusion!(model, ode_params.rates.extracellular.k_apical_clear,
                                 ode_params.rates.numerical.n_diffusion_substeps,
                                 ode_params.rates.extracellular.k_basal_clear;
                                 exch_plan = exch_plan,
                                 extracellular = ode_params.rates.extracellular)
    if uptake.requested > 0 && uptake.taken < 0.5 * uptake.requested
        @debug "Receptor uptake limited by local ligand supply" time=model.time requested=uptake.requested taken=uptake.taken
    end

    # --- 2. Active epithelial intracellular ODE integration ---
    ode_stats = step_active_odes!(model, ode_params; P_idx = V_asm_idx)
    ode_stats.n_failed > 0 &&
        @warn "Intracellular ODE integration failed to converge" n_cells=ode_stats.n_failed time=model.time

    # --- 3. Contact-dependent gap-junction cGAMP transfer ---
    transfer_juxtacrine_cgamp!(model, cGAMP_idx,
                               ode_params.rates.epithelium.k_cgamp_gj,
                               ode_params.rates.numerical.theta_cgamp_wake,
                               ode_params.rates.numerical.gap_junction_contact_slack)

    # --- 4. Epithelial cytokine and DAMP secretion ---
    secrete_epithelial_cytokines!(
        model,
        (aSTING = aSTING_idx, aMDA5 = aMDA5_idx, aISGF3 = aISGF3_idx,
         aNFkB = aNFkB_idx, IRF1 = IRF1_idx, V = V_int_idx, ROS = ROS_idx),
        ode_params.rates.epithelium,
        ode_params.rates.stress,
    )

    # --- 5. Regulated cell death commitment, post-rupture release, and phagocytosis ---
    epi_r = ode_params.rates.epithelium
    mac_r = ode_params.rates.macrophage
    neu_r = ode_params.rates.neutrophil
    process_cell_fates_and_releases!(
        model, proteolysis_idx, mpMLKL_idx, mGSDME_idx, V_int_idx,
        epi_r.Q_epi_fms,
        epi_r.tau_epi_fms_rel,
        ode_params.rates.mechanics.k_rep_epi_apop,
        epi_r.tau_epi_sec_nec,
        epi_r.k_corpse_deg,
        mac_r.k_phago_uptake,
        mac_r.m_mac_spare_mem,
        neu_r.m_neu_spare_mem,
        mac_r.k_phago_digest,
        epi_r.Q_epi_damp,
        epi_r.tau_epi_damp_rel;
        V_asm_idx = V_asm_idx, damage_idx = damage_idx,
        rates = ode_params.rates,
        tau_epi_rupture_min = epi_r.tau_epi_rupture_min,
        tau_epi_rupture_max = epi_r.tau_epi_rupture_max,
        f_vir_inf = ode_params.rates.virus.f_vir_inf,
    )

    # --- 6. Leukocyte lifespan and stromal endothelial activation ---
    step_immune_lifecycle!(model,
        (m, a) -> neutrophil_death_trace!(m, a, neu_r.Q_neu_fms, Float64(neu_r.V_neu)))
    step_endothelial_activation!(model, ode_params.rates.extracellular)

    # --- 7–9. Innate leukocyte recruitment and effector dynamics ---
    step_macrophages!(model, ode_params)
    step_nk!(model, ode_params, GZMB_idx, ROS_idx, IRF1_idx, aISGF3_idx)
    step_neutrophils!(model, ode_params)

    # --- 10. Substepped overdamped cell mechanics and chemotactic migration ---
    step_mechanics!(model, ode_params)

    model.time += model.dt_abm
    return nothing
end
