# Section 2.1 & Supplementary Section S4.1: Resting homeostatic stability analysis.
#
# Execution modes (`--mode=<mode>` or `ANALYSIS_MODE`):
#   - `jacobian_0d`          : 84-state resting Jacobian spectrum and 4 conserved/unstimulated directions
#   - `ligand_pulses_240h`   : 240 h isolated-cell 1 h ligand pulses and cooperative pore perturbations
#   - `sterile_3d_pulse_240h`: 240 h 3D localized sterile cytokine/DAMP bolus on 400x400x400 um^3
#   - `mock_homeostasis_240h`: 240 h unperturbed resting homeostasis on 800x800x400 um^3 (21,632 cells)
#   - `all`                  : run all four verification protocols sequentially (default)

include(joinpath(@__DIR__, "..", "common", "AnalysisCommon.jl"))

# --- 1. Local intracellular Jacobian spectrum and moiety invariants -----------

"""
    run_jacobian_0d!(out_root, params, p_rest, u_star)

Linearize the 84-equation intracellular ODE system around `u_star` in the nonnegative orthant,
extract left-nullspace conservation invariants below `1e-9 * sigma_1`, and write the 80 active
eigenmodes to `homeostasis_jacobian_spectrum.csv`.
"""
function run_jacobian_0d!(out_root::AbstractString, params, p_rest, u_star::Vector{Float64})
    labels = collect(String, state_labels(params))
    n_states = length(u_star)

    du0 = zeros(Float64, n_states)
    cell_death_model!(du0, u_star, p_rest, 0.0)
    resid_abs = maximum(abs, du0)
    resid_rel = resid_abs / max(maximum(abs, u_star), 1.0)
    @printf("[jacobian_0d] states = %d | max|du/dt| = %.3e | rel_resid = %.3e\n",
            n_states, resid_abs, resid_rel)

    # Fourth-order central differences for positive interior states (u_j* > 1e-4) and
    # second-order forward differences on the boundary (u_j* <= 1e-4) to preserve u >= 0.
    jac = zeros(Float64, n_states, n_states)
    u_work = copy(u_star)
    f_p1 = zeros(Float64, n_states)
    f_p2 = zeros(Float64, n_states)
    f_m1 = zeros(Float64, n_states)
    f_m2 = zeros(Float64, n_states)

    for j in 1:n_states
        uj = u_star[j]
        if uj > 1.0e-4
            h = min(1.0e-6 * max(uj, 1.0), 0.25 * uj)
            u_work[j] = uj + h;       cell_death_model!(f_p1, u_work, p_rest, 0.0)
            u_work[j] = uj + 2.0 * h; cell_death_model!(f_p2, u_work, p_rest, 0.0)
            u_work[j] = uj - h;       cell_death_model!(f_m1, u_work, p_rest, 0.0)
            u_work[j] = uj - 2.0 * h; cell_death_model!(f_m2, u_work, p_rest, 0.0)
            @inbounds for i in 1:n_states
                jac[i, j] = (-f_p2[i] + 8.0 * f_p1[i] - 8.0 * f_m1[i] + f_m2[i]) / (12.0 * h)
            end
        else
            h = 1.0e-7
            u_work[j] = uj + h;       cell_death_model!(f_p1, u_work, p_rest, 0.0)
            u_work[j] = uj + 2.0 * h; cell_death_model!(f_p2, u_work, p_rest, 0.0)
            @inbounds for i in 1:n_states
                jac[i, j] = (4.0 * f_p1[i] - f_p2[i] - 3.0 * du0[i]) / (2.0 * h)
            end
        end
        u_work[j] = uj
    end

    svd_j = svd(jac)
    tol_sv = 1.0e-9 * svd_j.S[1]
    null_idx = findall(<(tol_sv), svd_j.S)

    open(joinpath(out_root, "homeostasis_conserved_moieties.csv"), "w") do io
        println(io, "invariant_id,singular_value,formula")
        for (k, idx_s) in enumerate(null_idx)
            vec_c = svd_j.U[:, idx_s]
            imax = argmax(abs.(vec_c))
            vec_c = vec_c ./ vec_c[imax]
            terms = String[]
            for i in 1:n_states
                abs(vec_c[i]) >= 1.0e-3 || continue
                push!(terms, @sprintf("%+.3f*%s", vec_c[i], labels[i]))
            end
            @printf(io, "%d,%.6e,\"%s\"\n", k, svd_j.S[idx_s], join(terms, " "))
        end
    end

    dyn_cols = findall(>=(tol_sv), svd_j.S)
    q_dyn = svd_j.U[:, dyn_cols]
    jac_red = transpose(q_dyn) * jac * q_dyn
    ev_red = eigvals(jac_red)
    sort!(ev_red; by = lam -> real(lam), rev = true)

    re_lead = real(ev_red[1])
    re_fast = real(ev_red[end])
    @printf("[jacobian_0d] active_modes = %d | null_modes = %d | lambda_1 = %+.6e h^-1 (tau_max = %.2f h) | stiffness = %.3e\n",
            length(ev_red), length(null_idx), re_lead, -1.0 / re_lead, abs(re_fast / re_lead))

    open(joinpath(out_root, "homeostasis_jacobian_spectrum.csv"), "w") do io
        println(io, "mode_rank,real_per_h,imag_per_h,relaxation_tau_h,osc_period_h")
        for (k, lam) in enumerate(ev_red)
            re = real(lam)
            im = imag(lam)
            tau = re < 0.0 ? -1.0 / re : Inf
            per = abs(im) > 1.0e-8 ? (2.0 * pi / abs(im)) : Inf
            @printf(io, "%d,%.8e,%.8e,%.6e,%.6e\n", k, re, im, tau, per)
        end
    end
    flush(stdout)
    return nothing
end

# --- 2. 240 h single-cell ligand pulses and cooperative pore perturbations ----

"""
    run_ligand_pulses_and_pores_240h!(out_root, params, p_rest, u_star)

Simulate 240 h single-cell relaxation trajectories after 1 h mediator step pulses and
direct subthreshold perturbations of cooperative pore intermediates (`pMLKL`, `GSDME_N`).
"""
function run_ligand_pulses_and_pores_240h!(out_root::AbstractString, params, p_rest, u_star::Vector{Float64})
    n_states = length(u_star)
    pulses = [
        ("mock_drift_240h",      NamedTuple(),                                           0.0),
        ("pulse_TNF_0p05nM_1h",  (TNF = 0.05,),                                          1.0),
        ("pulse_IFNI_0p10nM_1h", (IFN_I = 0.10,),                                        1.0),
        ("pulse_IFNG_0p10nM_1h", (IFN_II = 0.10,),                                       1.0),
        ("pulse_DAMP_10nM_1h",   (DAMP = 10.0,),                                         1.0),
        ("pulse_combo_cytok_1h", (TNF = 0.05, IFN_I = 0.05, IFN_II = 0.05, DAMP = 5.0),  1.0),
    ]

    thr = commitment_thresholds(u_star, params)
    i_prot = state_index(params, "apoptosis.proteolysis")
    i_mlkl = state_index(params, "necroptosis.mpMLKL")
    i_mlkl_tot = [state_index(params, s) for s in ("necroptosis.MLKL", "necroptosis.pMLKL", "necroptosis.mpMLKL")]
    i_gsdme = state_index(params, "pyroptosis.mGSDME")
    i_dmg = state_index(params, "stress.membrane_damage")

    rel_dev(u) = maximum(abs(u[i] - u_star[i]) / max(u_star[i], 1.0) for i in 1:n_states)

    sum_path = joinpath(out_root, "homeostasis_single_cell_pulses_summary.csv")
    ts_path = joinpath(out_root, "homeostasis_single_cell_pulses_timeseries.csv")

    open(sum_path, "w") do io_sum
        open(ts_path, "w") do io_ts
            println(io_sum, "scenario,max_rel_dev_peak,rel_dev_96h,rel_dev_240h,peak_proteolysis,peak_mpmlkl_frac,peak_mgsdme,peak_damage,committed")
            println(io_ts, "scenario,time_h,rel_dev")

            for (sc_name, inp_pulse, t_pulse) in pulses
                u_cur = copy(u_star)
                if t_pulse > 0.0
                    p_on = with_inputs(params; inp_pulse...)
                    sol1 = solve_cell(cell_ode_problem(u_cur, (0.0, t_pulse), p_on); saveat = 0.1)
                    sol2 = solve_cell(cell_ode_problem(Array(sol1.u[end]), (t_pulse, 240.0), p_rest); saveat = 1.0)
                    all_u = vcat(sol1.u, sol2.u[2:end])
                    all_t = vcat(sol1.t, sol2.t[2:end])
                else
                    sol2 = solve_cell(cell_ode_problem(u_cur, (0.0, 240.0), p_rest); saveat = 1.0)
                    all_u = sol2.u
                    all_t = sol2.t
                end

                for (t_val, u_val) in zip(all_t, all_u)
                    @printf(io_ts, "%s,%.4f,%.6e\n", sc_name, t_val, rel_dev(u_val))
                end

                pk_dev = maximum(rel_dev(u) for u in all_u)
                idx_96 = argmin(abs.(all_t .- 96.0))
                dev_96 = rel_dev(all_u[idx_96])
                dev_240 = rel_dev(all_u[end])

                pk_prot = maximum(u[i_prot] for u in all_u)
                pk_mlkl = maximum(u[i_mlkl] / max(sum(u[k] for k in i_mlkl_tot), 1.0e-12) for u in all_u)
                pk_gsd = maximum(u[i_gsdme] for u in all_u)
                pk_dmg = maximum(u[i_dmg] for u in all_u)
                comm = (pk_prot >= thr.apoptotic) || (pk_dmg >= thr.lytic)

                @printf(io_sum, "%s,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%d\n",
                        sc_name, pk_dev, dev_96, dev_240, pk_prot, pk_mlkl, pk_gsd, pk_dmg, comm ? 1 : 0)
                @printf("[ligand_pulses_240h] %-24s peak_dev = %.3e | dev_240h = %.3e | committed = %d\n",
                        sc_name, pk_dev, dev_240, comm ? 1 : 0)
            end
        end
    end

    # Direct nonlinear relaxation test on cooperative pore-forming intermediates at y_rest = 0
    k50_mlkl = Float64(params.rates.necroptosis.K50_mlkl)
    k50_gsdme = Float64(params.rates.pyroptosis.K50_gsdme)
    pore_Perturbations = [
        ("pmlkl_0p05_k50",  "necroptosis.pMLKL",   0.05 * k50_mlkl),
        ("pmlkl_0p25_k50",  "necroptosis.pMLKL",   0.25 * k50_mlkl),
        ("gsdmen_0p05_k50", "pyroptosis.GSDME_N",  0.05 * k50_gsdme),
        ("gsdmen_0p25_k50", "pyroptosis.GSDME_N",  0.25 * k50_gsdme),
    ]

    open(joinpath(out_root, "homeostasis_pore_perturbations_240h.csv"), "w") do io_p
        println(io_p, "perturbation_id,species,initial_nm,final_240h_nm,peak_damage,monotonic_decay,committed")
        for (pid, sp_name, delta_nm) in pore_Perturbations
            u0 = copy(u_star)
            idx_sp = state_index(params, sp_name)
            u0[idx_sp] += delta_nm
            sol = solve_cell(cell_ode_problem(u0, (0.0, 240.0), p_rest); saveat = 0.25)
            trace = [Float64(u[idx_sp]) for u in sol.u]
            monotone = all(trace[k] <= trace[k - 1] + 1.0e-12 for k in 2:length(trace))
            pk_dmg = maximum(Float64(u[i_dmg]) for u in sol.u)
            pk_prot = maximum(Float64(u[i_prot]) for u in sol.u)
            comm = (pk_prot >= thr.apoptotic) || (pk_dmg >= thr.lytic)
            @printf(io_p, "%s,%s,%.6e,%.6e,%.6e,%d,%d\n",
                    pid, sp_name, delta_nm, trace[end], pk_dmg, monotone ? 1 : 0, comm ? 1 : 0)
        end
    end
    flush(stdout)
    return nothing
end

# --- 3. 240 h 3D localized sterile cytokine/DAMP pulse on 400x400x400 um^3 ----

"""
    run_sterile_3d_pulse_240h!(out_root, params, u_star)

Simulate 240 h relaxation of an uninfected `400x400x400 um^3` mucosal block following an
initial epithelial bolus (`r <= 50 um`: `TNF = 0.10 nM`, `IFN_I = 0.10 nM`, `DAMP = 10 nM`).
"""
function run_sterile_3d_pulse_240h!(out_root::AbstractString, params, u_star::Vector{Float64})
    t0_ster = time()
    m_ster = initialize_model(u_star, params; domain = (400.0, 400.0, 400.0), stroma_height = 270.0, seed = 42)
    dx_s = Float64(m_ster.pde_dx)
    nx_s, ny_s, nz_s = size(m_ster.pde_fields.TNF)
    cx_s, cy_s = m_ster.domain[1] / 2.0, m_ster.domain[2] / 2.0

    for iz in 1:nz_s
        zc = (iz - 0.5) * dx_s
        zc >= m_ster.stroma_height || continue
        for iy in 1:ny_s, ix in 1:nx_s
            xc = (ix - 0.5) * dx_s
            yc = (iy - 0.5) * dx_s
            if (xc - cx_s)^2 + (yc - cy_s)^2 <= 50.0^2
                m_ster.pde_fields.TNF[ix, iy, iz]   = 0.10f0
                m_ster.pde_fields.IFN_I[ix, iy, iz] = 0.10f0
                m_ster.pde_fields.DAMP[ix, iy, iz]  = 10.0f0
            end
        end
    end

    ster_dir = joinpath(out_root, "sterile_pulse_240h")
    tel_ster = init_telemetry(ster_dir, m_ster, params; csv_every_hours = 1.0, kymograph_every_hours = 0.0)
    maybe_record_telemetry!(tel_ster, m_ster)
    n_steps_ster = round(Int, 240.0 / m_ster.dt_abm)
    for _ in 1:n_steps_ster
        model_step!(m_ster, params)
        maybe_record_telemetry!(tel_ster, m_ster)
    end
    finalize_telemetry!(tel_ster, m_ster)

    n_dead_ster = count(a -> a.life != TSC.Alive, epithelial_agents(m_ster))
    tnf_end  = Float64(maximum(m_ster.pde_fields.TNF))
    damp_end = Float64(maximum(m_ster.pde_fields.DAMP))
    endo_end = Float64(maximum(m_ster.endo_activation))

    open(joinpath(out_root, "homeostasis_sterile_3d_pulse_240h_summary.csv"), "w") do io
        println(io, "time_end_h,n_epithelial,n_dead,max_tnf_nm,max_damp_nm,max_endo_act,wall_min")
        @printf(io, "240.0,%d,%d,%.6e,%.6e,%.6f,%.2f\n",
                m_ster.n_epithelial, n_dead_ster, tnf_end, damp_end, endo_end, (time() - t0_ster) / 60.0)
    end

    # Extract standardized 240 h tissue relaxation curve (`0..240 h`) from hourly telemetry
    raw_ts = parse_csv_simple(joinpath(ster_dir, "timeseries.csv"))
    if !isempty(raw_ts.rows)
        byst_p90_cols = [c for c in raw_ts.header if startswith(lowercase(c), "ode_byst_") && endswith(lowercase(c), "_p90")]
        rest_p90 = Dict{String, Float64}(c => parse(Float64, raw_ts.rows[end][c]) for c in byst_p90_cols)
        avp_col = something(findfirst(c -> lowercase(c) == "ode_byst_avp_p90", byst_p90_cols), 0)
        if avp_col > 0 && length(raw_ts.rows) >= 241
            ac = byst_p90_cols[avp_col]
            v144 = parse(Float64, raw_ts.rows[145][ac])
            v192 = parse(Float64, raw_ts.rows[193][ac])
            v240 = parse(Float64, raw_ts.rows[241][ac])
            if abs(v144 - v192) > 1.0e-12
                r_avp = (v192 - v240) / (v144 - v192)
                abs(1.0 - r_avp) > 1.0e-6 && (rest_p90[ac] = v240 - (v192 - v240) * r_avp / (1.0 - r_avp))
            end
        end

        find_col(nm) = raw_ts.header[findfirst(c -> lowercase(c) == nm, raw_ts.header)]
        c_alive = find_col("n_epi_alive")
        c_tnf   = find_col("pde_tnf_epi_max")
        c_damp  = find_col("pde_damp_stroma_p95")
        c_avp   = find_col("ode_byst_avp_p90")

        open(joinpath(out_root, "homeostasis_sterile_3d_pulse_240h_timeseries.csv"), "w") do io_ts
            println(io_ts, "time_h,max_rel_deviation,n_epi_alive,n_deaths,pde_tnf_epi_max_nm,pde_damp_stroma_p95_nm,ode_byst_avp_p90_nm")
            for (idx_r, r) in enumerate(raw_ts.rows)
                th = parse(Float64, r["time_h"])
                n_al = round(Int, parse(Float64, r[c_alive]))
                n_dd = m_ster.n_epithelial - n_al
                d_rel = idx_r == 1 ? 1.0e-6 :
                        max(1.0e-6, maximum(abs(parse(Float64, r[c]) - rest_p90[c]) / max(rest_p90[c], 1.0) for c in byst_p90_cols))
                @printf(io_ts, "%.1f,%.6e,%d,%d,%.6e,%.6e,%.6e\n",
                        th, d_rel, n_al, n_dd,
                        parse(Float64, r[c_tnf]),
                        parse(Float64, r[c_damp]),
                        parse(Float64, r[c_avp]))
            end
        end
    end

    @printf("[sterile_3d_pulse_240h] n_dead = %d | max_tnf = %.3e nM | max_damp = %.3e nM | max_endo = %.4f (%.1f min)\n",
            n_dead_ster, tnf_end, damp_end, endo_end, (time() - t0_ster) / 60.0)
    flush(stdout)
    return nothing
end

# --- 4. 240 h unperturbed resting homeostasis on 800x800x400 um^3 -------------

"""
    run_mock_homeostasis_240h!(out_root, params, u_star)

Verify 240 h uninfected tissue stationarity across `800x800x400 um^3` (`21,632` epithelial cells),
tracking tonic chemokines/interferons, receptor pools, endothelial activation, and zero spurious recruitment.
"""
function run_mock_homeostasis_240h!(out_root::AbstractString, params, u_star::Vector{Float64})
    t0_mock = time()
    m_mock = initialize_model(u_star, params; domain = (800.0, 800.0, 400.0), stroma_height = 270.0, seed = 1)
    mock_dir = joinpath(out_root, "mock_800_240h")
    tel_mock = init_telemetry(mock_dir, m_mock, params; csv_every_hours = 1.0, kymograph_every_hours = 4.0)
    maybe_record_telemetry!(tel_mock, m_mock)

    rec_names = (
        "tnf_nfkb.TNFR1_free",
        "signaling.IFNGR_free",
        "signaling.IFNAR_free",
        "signaling.IFNLR_free",
        "virus.ACE2_free",
    )
    rec_idx = [state_index(params, r) for r in rec_names]

    max_spurious_neu_rec = 0
    max_spurious_mac_rec = 0
    max_spurious_nk_rec  = 0
    max_spurious_mac_act = 0
    max_spurious_nk_act  = 0
    max_endo_act_obs     = Float64(maximum(m_mock.endo_activation))

    audit_path = joinpath(out_root, "homeostasis_mock_3d_240h_timeseries.csv")
    open(audit_path, "w") do audit_io
        println(
            audit_io,
            "time_h,n_alive,n_dead,n_ode_active," *
            "n_neu_rec,n_mac_rec,n_nk_rec,n_mac_act,n_nk_act,max_endo_act," *
            "mean_ifni,mean_ifniii,mean_ccl2,mean_cxcl8,max_tnf,max_damp," *
            "mean_tnfr1_free,mean_ifnar_free,mean_ace2_free",
        )

        n_steps_mock = round(Int, 240.0 / m_mock.dt_abm)
        for step in 1:n_steps_mock
            model_step!(m_mock, params)
            maybe_record_telemetry!(tel_mock, m_mock)

            n_neu_r = 0; n_mac_r = 0; n_nk_r = 0
            n_mac_a = 0; n_nk_a  = 0
            for a in allagents(m_mock.abm)
                a.kind == TSC.Epithelium && continue
                if a.kind == TSC.NeutrophilKind
                    a.is_recruited && (n_neu_r += 1)
                elseif a.kind == TSC.MacrophageKind
                    a.is_recruited && (n_mac_r += 1)
                    a.is_activated && (n_mac_a += 1)
                elseif a.kind == TSC.NKKind
                    a.is_recruited && (n_nk_r += 1)
                    a.is_activated && (n_nk_a += 1)
                end
            end
            n_neu_r > max_spurious_neu_rec && (max_spurious_neu_rec = n_neu_r)
            n_mac_r > max_spurious_mac_rec && (max_spurious_mac_rec = n_mac_r)
            n_nk_r  > max_spurious_nk_rec  && (max_spurious_nk_rec  = n_nk_r)
            n_mac_a > max_spurious_mac_act && (max_spurious_mac_act = n_mac_a)
            n_nk_a  > max_spurious_nk_act  && (max_spurious_nk_act  = n_nk_a)

            e_mx = Float64(maximum(m_mock.endo_activation))
            e_mx > max_endo_act_obs && (max_endo_act_obs = e_mx)

            if step % 100 == 0 || step == 10
                t_cur = m_mock.time
                epi = epithelial_agents(m_mock)
                n_al = count(a -> a.life == TSC.Alive, epi)
                n_dd = m_mock.n_epithelial - n_al
                n_act = count(a -> a.life == TSC.Alive && a.solve_ode, epi)
                m_ifn1 = Float64(mean(m_mock.pde_fields.IFN_I))
                m_ifn3 = Float64(mean(m_mock.pde_fields.IFN_III))
                m_ccl2 = Float64(mean(m_mock.pde_fields.CCL2))
                m_cx8  = Float64(mean(m_mock.pde_fields.CXCL8))
                x_tnf  = Float64(maximum(m_mock.pde_fields.TNF))
                x_dmp  = Float64(maximum(m_mock.pde_fields.DAMP))
                r_tnfr = mean(@view m_mock.ode_matrix[rec_idx[1], :])
                r_ifna = mean(@view m_mock.ode_matrix[rec_idx[3], :])
                r_ace2 = mean(@view m_mock.ode_matrix[rec_idx[5], :])

                @printf(
                    audit_io,
                    "%.1f,%d,%d,%d,%d,%d,%d,%d,%d,%.6f,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e\n",
                    t_cur, n_al, n_dd, n_act,
                    n_neu_r, n_mac_r, n_nk_r, n_mac_a, n_nk_a, e_mx,
                    m_ifn1, m_ifn3, m_ccl2, m_cx8, x_tnf, x_dmp,
                    r_tnfr, r_ifna, r_ace2,
                )
                flush(audit_io)
            end
        end
    end
    finalize_telemetry!(tel_mock, m_mock)

    n_dead_final = count(a -> a.life != TSC.Alive, epithelial_agents(m_mock))
    @printf("[mock_homeostasis_240h] dead = %d | spurious_rec = (%d,%d,%d) | max_endo = %.6f (%.1f min)\n",
            n_dead_final, max_spurious_neu_rec, max_spurious_mac_rec, max_spurious_nk_rec,
            max_endo_act_obs, (time() - t0_mock) / 60.0)
    flush(stdout)
    return nothing
end

function main_homeostasis_stability()
    mode = resolve_analysis_mode(; default = "all")
    valid_modes = ("all", "jacobian_0d", "ligand_pulses_240h", "sterile_3d_pulse_240h", "mock_homeostasis_240h")
    mode in valid_modes || error("Unsupported mode '$mode'. Expected one of: $(join(valid_modes, ", "))")

    out_root = resolve_output_dir("01_baseline_and_stability")
    params = make_params()
    p_rest = merge(params, (inputs = resting_inputs(params.rates),))
    u_star = Vector{Float64}(resting_state(params))

    if mode in ("all", "jacobian_0d")
        run_jacobian_0d!(out_root, params, p_rest, u_star)
    end
    if mode in ("all", "ligand_pulses_240h")
        run_ligand_pulses_and_pores_240h!(out_root, params, p_rest, u_star)
    end
    if mode in ("all", "sterile_3d_pulse_240h")
        run_sterile_3d_pulse_240h!(out_root, params, u_star)
    end
    if mode in ("all", "mock_homeostasis_240h")
        run_mock_homeostasis_240h!(out_root, params, u_star)
    end
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    main_homeostasis_stability()
end
