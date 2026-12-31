# virus.jl — ACE2-mediated SARS-CoV-2 entry, viral RNA replication, assembly, and non-lytic export.

"""Evaluate ACE2 receptor trafficking, intracellular vRNA replication, and virion assembly/export."""
function virus_module!(du, u, p, t)
    v  = u.virus
    dv = du.virus

    s  = u.signaling
    q  = p.rates.virus
    qs = p.rates.signaling

    Vext   = p.inputs.V
    s_ace2 = q.s_ace2_basal * p.receptor.ace2_scale

    # --- ACE2 receptor trafficking ---
    tr = p.traces
    if tr === nothing
        f = receptor_fluxes(Vext, v.ACE2_free, v.V_ACE2, v.ACE2_int, s_ace2,
                            q.k_ace2_on, q.k_ace2_off, q.k_ace2_int,
                            q.f_ace2_rec, qs.k_endo_exit, q.k_ace2_deg,
                            q.k_ace2_ci)
        dv.ACE2_free += f.synthesis - f.decay - f.bind + f.unbind + f.recycle -
                        f.const_int
        dv.V_ACE2    += f.bind - f.unbind - f.internal - f.decay_L
        dv.ACE2_int  += f.internal + f.const_int - f.recycle - f.lyso
        r_entry = f.internal
    else
        r_entry = trace_at(tr, TRAJ_UPTAKE, PAIR_V, t)
    end

    # --- Viral genome replication, AVP restriction, and virion export ---
    k_rep_eff = (q.k_vrna_rep * q.K50_vrna_inhib_avp) / (q.K50_vrna_inhib_avp + s.AVP)

    r_replication = k_rep_eff * v.vRNA * (1.0 - v.vRNA / q.Kcap_vrna) *
                    hill(v.vRNA, q.K50_vrna_rep, q.n_vrna_rep)

    r_degradation = (q.k_vrna_deg + q.k_vrna_deg_avp * s.AVP) * v.vRNA
    r_assembly    = q.k_vir_asm * v.vRNA
    r_export      = q.k_vir_exp * v.V_assembled

    # --- ODEs ---
    dv.vRNA        += r_entry * q.f_vir_entry + r_replication - r_degradation - r_assembly
    dv.V_assembled += r_assembly - r_export

    return nothing
end
