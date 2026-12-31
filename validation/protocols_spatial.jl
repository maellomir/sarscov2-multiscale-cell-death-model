# 3D mucosal tissue, vascular recruitment, efferocytosis, and uninfected spatial
# transport simulation protocols shared across Stage 1/2 calibration and V1-V6 validation.

if !isdefined(@__MODULE__, :Expected)
    include(joinpath(@__DIR__, "benchmark_common.jl"))
end

const TSC = Tissue

const IFN1_MOLAR_MASS  = 20000.0
const IFN3_MOLAR_MASS  = 20000.0
const CCL2_MOLAR_MASS  = 8600.0
const CXCL8_MOLAR_MASS = 8400.0

# --- Parameterized spatial calibration & transport protocols ------------------

"""
Stationary 1/e decay lengths `x_{1/e}` (um) of excess chemokine gradients
`(:CCL2, :CXCL8, :CXCL10)` from a planar source boundary (`ix = 1`) in intact
3D vascularized mucosa (`800 x 300 x 400 um^3`) relative to `m.c_eq_basal`.
"""
function pde_planar_tissue_decay_lengths(p_use = P0, u_rest = U_REST;
                                         s_plane::Float32 = 100.0f0,
                                         t_end::Float64 = 24.0,
                                         include_ccl2::Bool = true)
    m = initialize_model(u_rest, p_use; domain = (800.0, 300.0, 400.0),
                         ref = 4, dt_abm = 0.1,
                         seed = 42, resident_density = 0.0044, resident_nk_density = 0.00137,
                         stroma_height = 270.0)
    dx = Float64(m.pde_dx)
    nx, ny, nz = size(m.pde_fields.CCL2)
    flds = include_ccl2 ? (:CCL2, :CXCL8, :CXCL10) : (:CXCL8, :CXCL10)
    fnos = map(f -> Int8(findfirst(==(f), keys(m.pde_fields))), flds)

    iz_str = max(1, min(nz, floor(Int, m.stroma_height / dx)))
    iy_lo = max(1, fld1(ny, 3))
    iy_hi = min(ny, cld(2 * ny, 3))
    n_yz = (iy_hi - iy_lo + 1) * iz_str
    n_steps = round(Int, t_end / m.dt_abm)
    ext_base = p_use.rates.extracellular
    ext_chem = include_ccl2 ? merge(ext_base, (
        D_v = 0.0, D_tnf = 0.0, D_ifn_i = 0.0, D_ifn_ii = 0.0,
        D_ifn_iii = 0.0, D_damp = 0.0, D_il12_18 = 0.0, D_fms = 0.0,
    )) : merge(ext_base, (
        D_v = 0.0, D_tnf = 0.0, D_ifn_i = 0.0, D_ifn_ii = 0.0,
        D_ifn_iii = 0.0, D_damp = 0.0, D_il12_18 = 0.0, D_fms = 0.0,
        D_ccl2 = 0.0,
    ))
    n_sub = p_use.rates.numerical.n_diffusion_substeps
    for _ in 1:n_steps
        clear_uptake!(m)
        Tissue._prime_initial_constitutive_fluxes!(m, p_use)
        for fno in fnos
            @inbounds for iz in 1:nz, iy in 1:ny
                v = Int32(1 + nx * ((iy - 1) + ny * (iz - 1)))
                push!(m.uptake_idx, v)
                push!(m.uptake_cap, 0.0f0)
                push!(m.uptake_khalf, -1.0f0)
                push!(m.uptake_src, s_plane)
                push!(m.uptake_fieldno, fno)
            end
        end
        step_pde_diffusion!(m, ext_chem.k_apical_clear, n_sub, ext_chem.k_basal_clear;
                            extracellular = ext_chem)
    end

    function _extract_lambda(fld::Symbol)
        arr = getproperty(m.pde_fields, fld)
        arr_bg = getproperty(m.c_eq_basal, fld)
        prof = zeros(Float64, nx)
        @inbounds for ix in 1:nx
            acc = 0.0
            for iz in 1:iz_str, iy in iy_lo:iy_hi
                acc += max(0.0, Float64(arr[ix, iy, iz]) - Float64(arr_bg[ix, iy, iz]))
            end
            prof[ix] = acc / n_yz
        end
        c0 = prof[1]
        c0 > 0.0 || return NaN
        target_c = c0 / exp(1.0)
        for ix in 2:nx
            c_prev = prof[ix - 1]
            c_curr = prof[ix]
            if c_curr <= target_c && c_prev > target_c
                frac = (c_prev - target_c) / max(c_prev - c_curr, 1.0e-12)
                return ((ix - 2) + frac) * dx
            end
        end
        c_mid = prof[cld(nx, 2)]
        if 0.0 < c_mid < c0
            return ((cld(nx, 2) - 1) * dx) / log(c0 / c_mid)
        end
        return NaN
    end

    if include_ccl2
        return (ccl2 = _extract_lambda(:CCL2),
                cxcl8 = _extract_lambda(:CXCL8),
                cxcl10 = _extract_lambda(:CXCL10))
    else
        return (cxcl8 = _extract_lambda(:CXCL8),
                cxcl10 = _extract_lambda(:CXCL10))
    end
end

"""Fast planar chemokine decay evaluator for CXCL8 and CXCL10 transport benchmarks."""
run_sp_chemokine_decay(p_use = P0, u_rest = U_REST; s_plane::Float32 = 100.0f0, t_end::Float64 = 24.0) =
    pde_planar_tissue_decay_lengths(p_use, u_rest; s_plane = s_plane, t_end = t_end, include_ccl2 = false)

"""Intercellular gap-junction cGAMP -> aSTING wave propagation speed (um/h) on an uninfected monolayer."""
function run_sp_sting_wave(p_use = P0, u_rest = U_REST)
    cg_idx = state_index(p_use, "signaling.cGAMP_int")
    asting_idx = state_index(p_use, "signaling.aSTING")
    sting_tot = p_use.rates.signaling.s_sting_basal / p_use.rates.signaling.k_sting_deg
    m = initialize_model(u_rest, p_use; domain = (180.0, 60.0, 60.0),
                         ref = 4, dt_abm = 0.1,
                         seed = 42, resident_density = 0.0, resident_nk_density = 0.0,
                         stroma_height = 40.0)
    epi = epithelial_agents(m)
    donor = argmin(a -> a.pos[1], epi)
    t_cross = Dict{Int, Float64}()
    for step in 1:80
        m.ode_matrix[cg_idx, donor.ode_slot] = 50.0
        donor.solve_ode = true
        model_step!(m, p_use)
        t_now = step * m.dt_abm
        for a in epi
            a === donor && continue
            if !haskey(t_cross, a.id) && m.ode_matrix[asting_idx, a.ode_slot] >= 0.05 * sting_tot
                t_cross[a.id] = t_now
            end
        end
    end
    spds = Float64[]
    for a in epi
        if haskey(t_cross, a.id)
            dx = abs(a.pos[1] - donor.pos[1])
            dx >= 25.0 && push!(spds, dx / t_cross[a.id])
        end
    end
    return (speed = isempty(spds) ? NaN : mean(spds),)
end

"""Leukocyte-free epithelial patch viral eclipse duration, day-2/day-1 vRNA slowdown, and IFN-I suppression."""
function run_sp_viral_patch(p_use = P0, u_rest = U_REST)
    r_epi = agent_radius(Epithelium, p_use.rates)
    spacing = lattice_spacing(p_use.rates)
    n_steps = max(1, ceil(Int, 60.0 / spacing))
    side = n_steps * spacing
    m = initialize_model(u_rest, p_use; domain = (side, side, side), cell_radius = r_epi,
                         ref = 4, dt_abm = 0.1, seed = 42,
                         resident_density = 0.0, resident_nk_density = 0.0,
                         stroma_height = 40.0)
    inoculate_apical_moi!(m, p_use; moi = 2.0, max_depth_layers = 2.5, min_infected = 1)
    v_idx = state_index(p_use, "virus.vRNA")
    t_eclipse = NaN
    for _ in 1:80
        model_step!(m, p_use)
        if isnan(t_eclipse) && maximum(m.pde_fields.V) >= 1.0f-7
            t_eclipse = m.time
            break
        end
    end

    u_un = Array(u_rest)
    u_un[v_idx] = 5.0
    sol_inf_un = solve_cell(cell_ode_problem(u_un, (0.0, 48.0), with_inputs(p_use; V = 0.05));
                            saveat = [8.0, 24.0, 48.0])
    v_8h  = sol_inf_un.u[1][v_idx]
    v_24h = sol_inf_un.u[2][v_idx]
    v_48h = sol_inf_un.u[3][v_idx]
    rate_day1 = (v_24h - v_8h) / 16.0
    rate_day2 = max((v_48h - v_24h) / 24.0, 1e-6)
    slowdown = rate_day1 / rate_day2

    p_ifn_pre = with_inputs(p_use; IFN_I = 0.05)
    sol_pre = solve_cell(cell_ode_problem(Array(u_rest), (0.0, 24.0), p_ifn_pre); saveat = 24.0)
    u_pre = Array(sol_pre.u[end])
    u_pre[v_idx] = 5.0
    sol_inf_ifn = solve_cell(cell_ode_problem(u_pre, (0.0, 24.0), with_inputs(p_use; IFN_I = 0.05, V = 0.05));
                             saveat = 24.0)
    ifn_reduction = v_24h / max(sol_inf_ifn.u[end][v_idx], 1e-6)

    return (t_eclipse = t_eclipse, slowdown = slowdown, ifn_reduction = ifn_reduction)
end

"""Ensemble latency (hours) to first recruited leukocyte from an inflamed stromal vascular bed (`n_seeds = 40`)."""
function run_extravasation_latency(kind::CellKind, fld::Symbol, q, c_vasc::Float64; n_seeds::Int = 40)
    t_firsts = Float64[]
    for s in 1:n_seeds
        m = initialize_model(U_REST, P0; domain = (300.0, 300.0, 60.0),
                             ref = 4, dt_abm = 0.05,
                             seed = s, resident_density = 0.0, resident_nk_density = 0.0,
                             stroma_height = 40.0)
        f = getproperty(m.pde_fields, fld)
        base_field = getproperty(m.c_eq_basal, fld)
        f .= base_field .+ Float32(c_vasc)
        fill!(m.endo_activation, 1.0f0)
        t_hit = 48.0
        for step in 1:960
            m.time = step * m.dt_abm
            n_sp = recruit_immune!(m, kind, f, q,
                                   P0.rates.mechanics,
                                   (speed = 0.0, persistence = 1.0, bias = 0.0))
            if n_sp > 0
                t_hit = m.time
                break
            end
        end
        push!(t_firsts, t_hit)
    end
    return mean(t_firsts)
end

"""Build parameters for polarized air-liquid interface (ALI) epithelial cultures without vascular extravasation."""
function ali_params(; extra = NamedTuple())
    no_imm = (
        macrophage = (J_mac_extrav = 0.0,),
        neutrophil = (J_neu_extrav = 0.0,),
        nk         = (J_nk_extrav = 0.0,),
    )
    return bp(rates = merge_group_rates(no_imm, extra))
end

# --- Spatial & 3D mucosal protocol registry -----------------------------------

const SPATIAL_PROTOCOLS = Dict{Symbol, Function}(
    # Homeostatic uninfected mucosal tissue snapshot for Table S11 resting baselines
    :resting_mucosa => () -> begin
        m = initialize_model(U_REST, P0; domain = (120.0, 120.0, 400.0),
                             ref = 4, dt_abm = 0.1, seed = 42, stroma_height = 270.0)
        iz_epi_lo = max(1, floor(Int, m.stroma_height / Float64(m.pde_dx)) + 1)
        zbp1_idx  = state_index(P0, "necroptosis.ZBP1")
        ros_idx   = state_index(P0, "stress.ROS")
        (
            zbp1_nM       = Float64(U_REST[zbp1_idx]),
            ros_nM        = Float64(U_REST[ros_idx]),
            ifn_i_pg_ml   = Float64(mean(@view m.pde_fields.IFN_I[:, :, iz_epi_lo:end])) * IFN1_MOLAR_MASS,
            ifn_ii_nM     = Float64(mean(m.pde_fields.IFN_II)),
            ifn_iii_pg_ml = Float64(mean(@view m.pde_fields.IFN_III[:, :, iz_epi_lo:end])) * IFN3_MOLAR_MASS,
            ccl2_pg_ml    = Float64(mean(m.c_eq_basal.CCL2)) * CCL2_MOLAR_MASS,
            cxcl8_pg_ml   = Float64(mean(m.c_eq_basal.CXCL8)) * CXCL8_MOLAR_MASS,
            cxcl10_pg_ml  = Float64(mean(m.c_eq_basal.CXCL10)) * CXCL10_MOLAR_MASS,
            damp_nM       = Float64(mean(m.pde_fields.DAMP)),
        )
    end,

    # 1. NK cell licensing and IFN-gamma secretion onset under IL-12/18 (EV647)
    :nk_ifng => () -> begin
        m, p = build_test_model(domain = (60.0, 60.0, 60.0), resident_density = 0.0, dt = 0.05)
        add_immune!(m, p, TSC.NKKind, SVector(30.0, 30.0, 20.0))
        mac = add_macrophage!(m, p, SVector(30.0, 30.0, 25.0))
        mac.activity_timer = 1.0f0
        fill!(m.pde_fields.IL12_18, Float32(5.0e3 / IL12_MOLAR_MASS))
        irf1_idx = state_index(p, "signaling.IRF1")
        aisgf3_idx = state_index(p, "signaling.aISGF3")
        t_onset = NaN
        for step in 1:200
            m.time = step * m.dt_abm
            clear_uptake!(m)
            update_nk_licensing!(m, p.rates.nk, m.dt_abm, irf1_idx, aisgf3_idx)
            secrete_ifng!(m, p.rates.nk)
            if requested_rate(m, :IFN_II) > 0.0
                t_onset = m.time
                break
            end
        end
        (t_onset = t_onset,)
    end,

    # 2. Loss of licensed NK response upon epithelial IL-15 trans-presentation blockade (EV645)
    :nk_il15_loss => () -> begin
        irf1_idx = state_index(P0, "signaling.IRF1")
        aisgf3_idx = state_index(P0, "signaling.aISGF3")
        function count_licensed(p_use)
            m, _ = build_test_model(domain = (60.0, 60.0, 60.0), resident_density = 0.0, dt = 0.1)
            epi = epithelial_agents(m)
            for a in epi
                a.solve_ode = true
                m.ode_matrix[irf1_idx, a.ode_slot] = m.irf1_saturating
                m.ode_matrix[aisgf3_idx, a.ode_slot] = m.aisgf3_saturating
            end
            for k in 1:4
                e = epi[k]
                add_immune!(m, p_use, TSC.NKKind, e.pos + SVector(0.0, 0.0, -10.0))
            end
            mac_pos = SVector(30.0, 30.0, 10.0)
            mac = add_macrophage!(m, p_use, mac_pos)
            mac.activity_timer = 1.0f0
            add_immune!(m, p_use, TSC.NKKind, mac_pos + SVector(8.0, 0.0, 0.0))
            fill!(m.pde_fields.IL12_18, Float32(0.05))
            for _ in 1:150
                update_nk_licensing!(m, p_use.rates.nk, m.dt_abm, irf1_idx, aisgf3_idx)
            end
            return count(a -> a.kind == TSC.NKKind && a.is_activated, allagents(m.abm))
        end
        n_wt = count_licensed(P0)
        n_ko = count_licensed(bp(rates = (nk = (k_nk_lic_il15 = 0.0,),)))
        (loss_frac = 1.0 - n_ko / max(n_wt, 1),)
    end,

    # 3. Vascular extravasation latencies (EV584, EV585, EV646, EV690-EV693)
    :extravasation => () -> begin
        t_neu = run_extravasation_latency(TSC.NeutrophilKind, :CXCL8,
                                          P0.rates.neutrophil, 0.08)
        t_mac = run_extravasation_latency(TSC.MacrophageKind, :CCL2,
                                          P0.rates.macrophage, 0.06)
        t_nk  = run_extravasation_latency(TSC.NKKind, :CXCL10,
                                          P0.rates.nk, 0.85)
        (t_neu = t_neu, t_mac = t_mac, t_nk = t_nk)
    end,

    # 4. Intercellular gap-junction STING wave propagation speed (EV480)
    :sting_wave    => () -> run_sp_sting_wave(P0, U_REST),
    :sp_sting_wave => () -> run_sp_sting_wave(P0, U_REST),

    # 5. Stromal chemokine decay lengths from planar source in 3D mucosa (EV785, EV791, EV792, EV787)
    :chemokine_decay    => () -> pde_planar_tissue_decay_lengths(P0, U_REST; include_ccl2 = true),
    :sp_chemokine_decay => () -> run_sp_chemokine_decay(P0, U_REST),

    # 6. Apoptotic epithelial corpse efferocytosis time (EV582, EV583)
    :corpse_clearance => () -> begin
        m, p = build_test_model(domain = (60.0, 60.0, 60.0), resident_density = 0.0, dt = 0.02)
        apo = epithelial_agents(m)[1]
        apo.life = TSC.Apoptosis
        apo.corpse_remaining = Float32(p.rates.epithelium.V_epi)
        apo.phago_contact_time = NaN32
        apo.deathMode = TSC.ApoptosisMode
        apo.solve_ode = false
        apo.latch_triggered = true
        apo.decay_counter = Int16(1000)
        for off in (SVector(0.0, 0.0, -12.0), SVector(12.0, 0.0, 0.0), SVector(-12.0, 0.0, 0.0))
            add_macrophage!(m, p, apo.pos + off)
        end
        t_clear = NaN
        for step in 1:100
            m.time = step * m.dt_abm
            run_fates!(m, p)
            if apo.life == TSC.ClearedMatrix
                t_clear = (m.time - Float64(apo.phago_contact_time)) * 60.0
                break
            end
        end
        (minutes = t_clear,)
    end,

    # 7. Viral eclipse duration and vRNA kinetics in leukocyte-free epithelium (EV021, EV036, EV023, EV024)
    :viral_patch    => () -> run_sp_viral_patch(P0, U_REST),
    :sp_viral_patch => () -> run_sp_viral_patch(P0, U_REST),

    # 8. Epithelial survival fraction under combined TNF + IFN-gamma vs TNF bath over 72 h (EV481)
    :tnf_ifng_survival => () -> begin
        m_tnf, p_tnf = build_test_model(domain = (120.0, 120.0, 90.0), resident_density = 0.0, dt = 0.1)
        m_both, p_both = build_test_model(domain = (120.0, 120.0, 90.0), resident_density = 0.0, dt = 0.1)
        nx, ny, nz = size(m_both.pde_fields.IFN_II)
        n_vox = Int32(nx * ny * nz)
        fnames = keys(m_both.pde_fields)
        fno_tnf  = Int8(findfirst(==(:TNF),    fnames))
        fno_ifn2 = Int8(findfirst(==(:IFN_II), fnames))
        r_bath   = 1.0f6
        tnf_bath_nM  = Float32(10.0e3 / TNF_MOLAR_MASS)
        ifng_bath_nM = Float32(10.0e3 / IFNG_DIMER_MOLAR_MASS)
        fill!(m_tnf.pde_fields.TNF,    tnf_bath_nM)
        fill!(m_both.pde_fields.TNF,   tnf_bath_nM)
        fill!(m_both.pde_fields.IFN_II, ifng_bath_nM)
        function clamp_bath!(m, p_use, with_ifng::Bool)
            if m.time == 0.0 && isempty(m.uptake_fieldno)
                Tissue._prime_initial_constitutive_fluxes!(m, p_use)
            end
            @inbounds for v in Int32(1):n_vox
                push!(m.uptake_idx, v)
                push!(m.uptake_cap, r_bath)
                push!(m.uptake_khalf, -1.0f0)
                push!(m.uptake_src, r_bath * tnf_bath_nM)
                push!(m.uptake_fieldno, fno_tnf)
            end
            if with_ifng
                @inbounds for v in Int32(1):n_vox
                    push!(m.uptake_idx, v)
                    push!(m.uptake_cap, r_bath)
                    push!(m.uptake_khalf, -1.0f0)
                    push!(m.uptake_src, r_bath * ifng_bath_nM)
                    push!(m.uptake_fieldno, fno_ifn2)
                end
            end
        end
        for _ in 1:720
            clamp_bath!(m_tnf, p_tnf, false)
            model_step!(m_tnf, p_tnf)
            clamp_bath!(m_both, p_both, true)
            model_step!(m_both, p_both)
        end
        alive_tnf = count(a -> a.life == TSC.Alive, epithelial_agents(m_tnf)) / m_tnf.n_epithelial
        alive_both = count(a -> a.life == TSC.Alive, epithelial_agents(m_both)) / m_both.n_epithelial
        (surv_pct = 100.0 * alive_both / max(alive_tnf, 1e-6),)
    end,

    # 9. Sublinear scaling of day-4 neutrophil infiltration with viral titer (EV689)
    :neu_virus_sensitivity => () -> begin
        k_rep0 = P0.rates.virus.k_vrna_rep
        function run_regime(phi_inf::Float64, k_rep_mult::Float64)
            p_use = bp(rates = (virus = (f_vir_inf = phi_inf,
                                         k_vrna_rep = k_rep_mult * k_rep0),))
            u_rest = resting_state(p_use)
            v_acc = 0.0
            neu_acc = 0.0
            seeds = (1, 2)
            for s in seeds
                m = initialize_model(u_rest, p_use; domain = (150.0, 150.0, 300.0),
                                     ref = 4, dt_abm = 0.1,
                                     seed = s, stroma_height = 170.0)
                inoculate_apical_moi!(m, p_use; moi = 2.0, max_depth_layers = 3.0, min_infected = 8)
                v_late = 0.0
                neu_late = 0.0
                n_samp = 0
                for _ in 1:960
                    model_step!(m, p_use)
                    if m.time >= 72.0
                        v_late += Float64(mean(m.pde_fields.V))
                        neu_late += count(a -> a.kind == TSC.NeutrophilKind, allagents(m.abm))
                        n_samp += 1
                    end
                end
                v_acc += v_late / max(n_samp, 1)
                neu_acc += neu_late / max(n_samp, 1)
            end
            return (v_d4 = v_acc / length(seeds), neu_d4 = neu_acc / length(seeds))
        end
        hi = run_regime(0.50, 1.00)
        lo = run_regime(0.02, 0.65)
        slope = log10(max(hi.neu_d4, 0.1) / max(lo.neu_d4, 0.1)) /
                max(log10(hi.v_d4 / max(lo.v_d4, 1e-9)), 1e-6)
        (slope = slope,)
    end,

    # 10. Vascularized 3D focal mucosal infection (`150 x 150 x 300 um^3`, stroma = 170 um, 120 h)
    :tissue_3d => () -> begin
        model = initialize_model(U_REST, P0; domain = (150.0, 150.0, 300.0),
                                 stroma_height = 170.0, seed = 1)
        Lx, Ly, Lz = model.domain
        inoculate_apical_moi!(model, P0; moi = 2.0, center_xy = (Lx / 2, Ly / 2),
                              radius = 45.0, max_depth_layers = 2.5, min_infected = 6)

        iv = state_index(P0, "virus.vRNA")
        v_min = P0.rates.virus.K50_vrna_rep
        n_steps = round(Int, 120.0 / model.dt_abm)

        peak_val = Dict(nm => 0.0 for nm in keys(model.pde_fields))
        v_mean_peak = 0.0
        v_mean_peak_t = 0.0
        base_cxcl10 = 0.0
        ifng_onset_h = NaN

        neu_onset_h = NaN; neu_peak_n = 0; neu_peak_h = 0.0
        mac_onset_h = NaN; mac_peak_n = 0; mac_peak_h = 0.0
        nk_onset_h  = NaN; nk_peak_n  = 0; nk_peak_h  = 0.0

        perm_low_max = 0.0
        neu_na_96 = NaN
        mac_na_96 = NaN
        vol_mm3 = (Lx * Ly * Lz) * 1e-9

        for _ in 1:n_steps
            model_step!(model, P0)
            t = model.time

            for nm in keys(model.pde_fields)
                f = getfield(model.pde_fields, nm)
                mx = Float64(maximum(f))
                if mx > peak_val[nm]
                    peak_val[nm] = mx
                end
            end
            if isapprox(t, 1.0; atol = 1e-5)
                base_cxcl10 = Float64(maximum(model.pde_fields.CXCL10))
            end
            vm = Float64(mean(model.pde_fields.V))
            if t >= 48.0 && vm > v_mean_peak
                v_mean_peak = vm
                v_mean_peak_t = t
            end
            if isnan(ifng_onset_h) && t >= 24.0 && Float64(mean(model.pde_fields.IFN_II)) >= 1.0e-4
                ifng_onset_h = t
            end

            agents = allagents(model.abm)
            n_neu_rec = count(a -> a.kind == TSC.NeutrophilKind && a.is_recruited && a.life == TSC.Alive, agents)
            n_mac_rec = count(a -> a.kind == TSC.MacrophageKind && a.is_recruited, agents)
            n_nk_rec  = count(a -> a.kind == TSC.NKKind && a.is_recruited, agents)

            if isnan(neu_onset_h) && n_neu_rec >= 1
                neu_onset_h = t
            end
            if n_neu_rec > neu_peak_n
                neu_peak_n = n_neu_rec
                neu_peak_h = t
            end

            if isnan(mac_onset_h) && n_mac_rec >= 1
                mac_onset_h = t
            end
            if n_mac_rec > mac_peak_n
                mac_peak_n = n_mac_rec
                mac_peak_h = t
            end

            if isnan(nk_onset_h) && n_nk_rec >= 1
                nk_onset_h = t
            end
            if n_nk_rec > nk_peak_n
                nk_peak_n = n_nk_rec
                nk_peak_h = t
            end

            for tp in (24.0, 36.0, 48.0, 72.0)
                if isapprox(t, tp; atol = 1e-5)
                    v_loads = [model.ode_matrix[iv, a.ode_slot]
                               for a in agents
                               if a.kind == TSC.Epithelium && a.life == TSC.Alive &&
                                  a.solve_ode && model.ode_matrix[iv, a.ode_slot] >= 1.0]
                    if !isempty(v_loads)
                        c_lo = 100.0 * count(v -> v < 100.0, v_loads) / length(v_loads)
                        perm_low_max = max(perm_low_max, c_lo)
                    end
                end
            end

            if isapprox(t, 96.0; atol = 1e-5)
                n_neu_all = count(a -> a.kind == TSC.NeutrophilKind, agents)
                n_mac_all = count(a -> a.kind == TSC.MacrophageKind, agents)
                neu_na_96 = neutrophil_section_density(n_neu_all / vol_mm3)
                mac_na_96 = abercrombie_section_density(n_mac_all / vol_mm3, MAC_NUCLEUS_DIAMETER_UM)
            end
        end

        att = death_attribution(model, v_min)
        order_ok = (neu_onset_h < mac_onset_h && neu_onset_h < nk_onset_h) ? 1.0 : 0.0

        (
            peak_val = peak_val,
            v_mean_peak_t = v_mean_peak_t,
            cxcl10_rise = peak_val[:CXCL10] / max(base_cxcl10, 1e-12),
            ifng_onset_d = ifng_onset_h / 24.0,
            neu_onset_h = neu_onset_h,
            neu_peak_h = neu_peak_h,
            mac_onset_h = mac_onset_h,
            mac_peak_h = mac_peak_h,
            nk_onset_h = nk_onset_h,
            nk_peak_h = nk_peak_h,
            order_ok = order_ok,
            perm_low = perm_low_max,
            neu_na_96 = neu_na_96,
            mac_na_96 = mac_na_96,
            p_inf_necro = att.p_infected_given_necroptosis,
            p_inf_apo = att.p_infected_given_apoptosis,
            n_dead = att.n_total,
        )
    end,

    # 11. Polarized ALI epithelial culture under MLKL membrane insertion blockade (EV286, EV018)
    :ali_mlkl_blockade => () -> begin
        function run_arm(ov)
            p_use = ali_params(extra = ov)
            u0 = resting_state(p_use)
            m = initialize_model(u0, p_use; domain = (120.0, 120.0, 150.0), stroma_height = 20.0,
                                 resident_density = 0.0, resident_nk_density = 0.0, seed = 11)
            inoculate_apical_moi!(m, p_use; moi = 2.0, max_depth_layers = 3.0, min_infected = 6)
            v_ap_120 = 0.0
            k_ap = p_use.rates.extracellular.k_apical_clear
            for _ in 1:round(Int, 144.0 / m.dt_abm)
                model_step!(m, p_use)
                if m.time <= 120.0
                    v_ap_120 += k_ap * Float64(mean(@view m.pde_fields.V[:, :, end])) * m.dt_abm
                end
            end
            att = death_attribution(m, p_use.rates.virus.K50_vrna_rep)
            epi = epithelial_agents(m)
            n_sec_nec = count(a -> a.deathMode == TSC.ApoptosisMode &&
                                   (a.life == TSC.Debris || a.life == TSC.Perforated), epi)
            n_lysed = att.n_necroptosis + att.n_pyroptosis + n_sec_nec
            return (n_lysed = n_lysed, v_ap_120 = v_ap_120)
        end
        wt = run_arm(NamedTuple())
        ko = run_arm((necroptosis = (k_pmlkl_ins = 0.0,),))
        (
            lysis_reduction = 1.0 - ko.n_lysed / max(wt.n_lysed, 1),
            shedding_gain   = ko.v_ap_120 / max(wt.v_ap_120, 1e-12),
        )
    end,

    # 12. Multi-round low-MOI ALI spread under JAK1/2 STAT1/2 blockade (EV133)
    :ali_jak_blockade => () -> begin
        function run_arm(ov)
            p_use = ali_params(extra = ov)
            u0 = resting_state(p_use)
            m = initialize_model(u0, p_use; domain = (110.0, 110.0, 60.0), stroma_height = 20.0,
                                 resident_density = 0.0, resident_nk_density = 0.0, seed = 7)
            Lx, Ly, _ = m.domain
            inoculate_apical_moi!(m, p_use; moi = 0.05, center_xy = (Lx / 2, Ly / 2),
                                  radius = 25.0, max_depth_layers = 2.0, min_infected = 1)
            v72 = 0.0
            v96 = 0.0
            for _ in 1:round(Int, 96.0 / m.dt_abm)
                model_step!(m, p_use)
                if isapprox(m.time, 72.0; atol = 1e-5)
                    v72 = Float64(mean(m.pde_fields.V))
                elseif isapprox(m.time, 96.0; atol = 1e-5)
                    v96 = Float64(mean(m.pde_fields.V))
                end
            end
            return v72 + v96
        end
        v_wt = run_arm(NamedTuple())
        v_ko = run_arm((signaling = (k_stat1_act_ifnar = 0.0,
                                     k_stat2_act_ifnar = 0.0,
                                     k_stat1_act_ifnlr = 0.0,
                                     k_stat2_act_ifnlr = 0.0),))
        (late_v_gain = v_ko / max(v_wt, 1e-12),)
    end,

    # 13. Necroptotic fraction of infected epithelial cells across low vs high viral load regimes (EV293)
    :necro_vl_regimes => () -> begin
        function run_vl(moi_val::Float64, min_inf::Int, phi_inf::Float64)
            p_use = bp(rates = (virus = (f_vir_inf = phi_inf,),))
            u0 = resting_state(p_use)
            m = initialize_model(u0, p_use; domain = (150.0, 150.0, 300.0), stroma_height = 170.0, seed = 3)
            inoculate_apical_moi!(m, p_use; moi = moi_val, max_depth_layers = 3.0, min_infected = min_inf)
            for _ in 1:round(Int, 72.0 / m.dt_abm)
                model_step!(m, p_use)
            end
            iv = state_index(p_use, "virus.vRNA")
            ipmlkl = state_index(p_use, "necroptosis.pMLKL")
            impmlkl = state_index(p_use, "necroptosis.mpMLKL")
            v_min = p_use.rates.virus.K50_vrna_rep
            n_n_pos = 0
            n_n_pmlkl = 0
            for a in epithelial_agents(m)
                if a.life == TSC.Alive && a.solve_ode && m.ode_matrix[iv, a.ode_slot] >= v_min
                    n_n_pos += 1
                    if m.ode_matrix[ipmlkl, a.ode_slot] + m.ode_matrix[impmlkl, a.ode_slot] >= 1.0
                        n_n_pmlkl += 1
                    end
                elseif a.life != TSC.Alive && a.life != TSC.ClearedMatrix &&
                       isfinite(a.V_at_death) && a.V_at_death >= v_min
                    n_n_pos += 1
                    a.deathMode == TSC.NecroptosisMode && (n_n_pmlkl += 1)
                end
            end
            return n_n_pmlkl / max(n_n_pos, 1)
        end
        lo_frac = run_vl(0.5, 4, 0.02)
        hi_frac = run_vl(5.0, 12, 0.50)
        (gain = hi_frac / max(lo_frac, 1e-12),)
    end,

    # 14. Paired 3D focal mucosal infection (`150 x 150 x 300 um^3`, 120 h) under STING blockade (EV152, EV153)
    :tissue_3d_sting_inh => () -> begin
        p_inh = bp(rates = (signaling = (k_sting_act_cgamp = 0.0,),))
        u0 = resting_state(p_inh)
        model = initialize_model(u0, p_inh; domain = (150.0, 150.0, 300.0),
                                 stroma_height = 170.0, seed = 1)
        Lx, Ly, _ = model.domain
        inoculate_apical_moi!(model, p_inh; moi = 2.0, center_xy = (Lx / 2, Ly / 2),
                              radius = 45.0, max_depth_layers = 2.5, min_infected = 6)
        n_steps = round(Int, 120.0 / model.dt_abm)
        for _ in 1:n_steps
            model_step!(model, p_inh)
        end
        att = death_attribution(model, p_inh.rates.virus.K50_vrna_rep)
        (n_dead = att.n_total,)
    end,

    # 15. Acute synchronous intranasal mucosal bolus (`300 x 300 x 200 um^3`, MOI = 5, 60 h; EV694, EV695)
    :acute_mucosal_bolus => () -> begin
        m = initialize_model(U_REST, P0; domain = (300.0, 300.0, 200.0),
                             stroma_height = 80.0, seed = 1)
        inoculate_apical_moi!(m, P0; moi = 5.0, max_depth_layers = 3.5, min_infected = 20)
        q_neu = P0.rates.neutrophil
        J_max = Float64(q_neu.J_neu_extrav)
        K50   = Float64(q_neu.K50_neu_extrav)
        A_turbinate_um2 = 1.46e7
        f_cxcl8 = m.pde_fields.CXCL8
        f_base  = m.c_eq_basal.CXCL8
        endo    = m.endo_activation
        enx, eny, enz = size(endo)
        n_str_vox = max(1, enx * eny * enz)
        cum_hazard = 0.0
        neu_onset_h = NaN
        neu_peak_n = 0
        neu_peak_h = 0.0
        for _ in 1:round(Int, 60.0 / m.dt_abm)
            model_step!(m, P0)
            t = m.time
            if isnan(neu_onset_h)
                j_sum = 0.0
                @inbounds for iz in 1:enz, iy in 1:eny, ix in 1:enx
                    dc = max(0.0, Float64(f_cxcl8[ix, iy, iz]) - Float64(f_base[ix, iy, iz]) * 1.0001 - 1.0e-5)
                    dc > 0.0 || continue
                    j_sum += Float64(endo[ix, iy, iz]) * J_max * dc / (K50 + dc)
                end
                cum_hazard += (j_sum / n_str_vox) * A_turbinate_um2 * m.dt_abm
                if cum_hazard >= 1.0
                    neu_onset_h = t
                end
            end
            n_neu_alive = count(a -> a.kind == TSC.NeutrophilKind && a.is_recruited && a.life == TSC.Alive,
                                allagents(m.abm))
            if n_neu_alive > neu_peak_n
                neu_peak_n = n_neu_alive
                neu_peak_h = t
            end
        end
        (neu_onset_h = neu_onset_h, neu_peak_h = neu_peak_h)
    end,

    # 16. Apical aerosol-pellicle challenge at reference low dose 55 FFU (EV825, EV826)
    :aerosol_inoculation => () -> begin
        iv = state_index(P0, "virus.vRNA")
        founders_estab = Int[]
        n_estab = 0
        n_trials = 0
        ace2_neg_hits = 0
        for patch_seed in 101:110
            m = initialize_model(U_REST, P0; domain = (310.0, 310.0, 200.0),
                                 stroma_height = 70.0, resident_density = 0.0,
                                 resident_nk_density = 0.0, seed = patch_seed)
            u_save = copy(m.ode_matrix)
            for rep in 1:40
                n_trials += 1
                copyto!(m.ode_matrix, u_save)
                for ag in m.epi_agents
                    ag.solve_ode = false
                end
                rng_rep = Xoshiro(patch_seed * 1000 + rep)
                res = inoculate_aerosol_pellicle!(m, P0; challenge_ffu = 55.0,
                                                  condition_on_establishment = false,
                                                  rng = rng_rep)
                for ag in m.epi_agents
                    if !ag.ace2_positive && m.ode_matrix[iv, ag.ode_slot] > 0.0
                        ace2_neg_hits += 1
                    end
                end
                if res.n_founders > 0
                    n_estab += 1
                    push!(founders_estab, res.n_founders)
                end
            end
        end
        ace2_neg_hits == 0 || error("Detected infection of ACE2-negative epithelial cell: $ace2_neg_hits")
        (
            estab_frac = n_estab / max(n_trials, 1),
            founder_bottleneck = isempty(founders_estab) ? NaN : mean(founders_estab),
        )
    end,
)

merge!(PROTOCOLS, SPATIAL_PROTOCOLS)
