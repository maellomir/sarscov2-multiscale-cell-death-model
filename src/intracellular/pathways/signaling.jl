# signaling.jl — Type I/II/III interferon receptor trafficking (`IFNAR`, `IFNGR`, `IFNLR`),
# `JAK-STAT1/STAT2-ISGF3` and `STAT1-IRF1` signaling, `ADAR1`, and `cGAMP-STING` / `MDA5` sensing.

"""Evaluate interferon receptor trafficking, STAT1/STAT2-ISGF3/IRF1 transcription, and cytosolic sensing."""
function signaling_module!(du, u, p, t)
    s  = u.signaling
    ds = du.signaling

    dtn = du.tnf_nfkb
    dc  = du.core
    dn  = du.necroptosis
    dpy = du.pyroptosis

    tn = u.tnf_nfkb
    v  = u.virus
    q  = p.rates.signaling

    # --- Interferon receptor trafficking ---
    tr = p.traces
    if tr === nothing
        fg = receptor_fluxes(p.inputs.IFN_II, s.IFNGR_free, s.aIFNGR, s.IFNGR_int,
                             q.s_ifngr_basal,
                             q.k_ifngr_on, q.k_ifngr_off, q.k_ifngr_int,
                             q.f_ifngr_rec, q.k_endo_exit, q.k_ifngr_deg,
                             q.k_ifngr_ci)
        ds.IFNGR_free += fg.synthesis - fg.decay - fg.bind + fg.unbind + fg.recycle -
                         fg.const_int
        ds.aIFNGR     += fg.bind - fg.unbind - fg.internal - fg.decay_L
        ds.IFNGR_int  += fg.internal + fg.const_int - fg.recycle - fg.lyso

        fa = receptor_fluxes(p.inputs.IFN_I, s.IFNAR_free, s.aIFNAR, s.aIFNAR_int,
                             q.s_ifnar_basal,
                             q.k_ifnar_on, q.k_ifnar_off, q.k_ifnar_int,
                             0.0, q.k_endo_exit, q.k_ifnar_deg,
                             q.k_ifnar_ci)
        lyso_ae = q.k_endo_exit * s.IFNAR_int
        ds.IFNAR_free += fa.synthesis - fa.decay - fa.bind + fa.unbind - fa.const_int
        ds.aIFNAR     += fa.bind - fa.unbind - fa.internal - fa.decay_L
        ds.aIFNAR_int += fa.internal - fa.lyso
        ds.IFNAR_int  += fa.const_int - lyso_ae

        fl = receptor_fluxes(p.inputs.IFN_III, s.IFNLR_free, s.aIFNLR, s.IFNLR_int,
                             q.s_ifnlr_basal,
                             q.k_ifnlr_on, q.k_ifnlr_off, q.k_ifnlr_int,
                             q.f_ifnlr_rec, q.k_endo_exit, q.k_ifnlr_deg)
        ds.IFNLR_free += fl.synthesis - fl.decay - fl.bind + fl.unbind + fl.recycle
        ds.aIFNLR     += fl.bind - fl.unbind - fl.internal - fl.decay_L
        ds.IFNLR_int  += fl.internal - fl.recycle - fl.lyso

        occ_ifngr = s.aIFNGR
        occ_ifnar = s.aIFNAR + s.aIFNAR_int
        occ_ifnlr = s.aIFNLR
    else
        occ_ifngr = trace_at(tr, TRAJ_BOUND, PAIR_IFNG, t)
        occ_ifnar = trace_at(tr, TRAJ_BOUND, PAIR_IFNI, t) +
                    trace_at(tr, TRAJ_INT, PAIR_IFNI, t)
        occ_ifnlr = trace_at(tr, TRAJ_BOUND, PAIR_IFNL, t)
    end

    # --- JAK-STAT1/STAT2, ISGF3, IRF1, ADAR1, and cytosolic sensors ---
    r_stat1_activation       = q.k_stat1_act_ifngr * occ_ifngr * s.STAT1
    r_ifnar_stat1_activation = q.k_stat1_act_ifnar * occ_ifnar * s.STAT1
    r_ifnar_stat2_activation = q.k_stat2_act_ifnar * occ_ifnar * s.STAT2
    r_ifnlr_stat1_activation = q.k_stat1_act_ifnlr * occ_ifnlr * s.STAT1
    r_ifnlr_stat2_activation = q.k_stat2_act_ifnlr * occ_ifnlr * s.STAT2

    r_stat1_synthesis    = q.s_stat1_basal
    r_stat1_degradation  = q.k_stat1_deg * s.STAT1
    r_pstat1_degradation = q.k_stat1_deg * s.pSTAT1
    r_stat2_synthesis    = q.s_stat2_basal
    r_stat2_degradation  = q.k_stat2_deg * s.STAT2
    r_pstat2_degradation = q.k_stat2_deg * s.pSTAT2

    r_pstat1_deactivation = q.k_pstat1_deact * s.pSTAT1
    r_pstat2_deactivation = q.k_pstat2_deact * s.pSTAT2

    r_irf1_basal_synthesis = q.s_irf1_basal
    r_irf1_synthesis       = q.k_irf1_syn_pstat1 * s.pSTAT1
    r_irf1_degradation     = q.k_irf1_deg * s.IRF1

    r_cyld_synthesis     = q.k_cyld_syn_irf1 * s.IRF1
    r_procasp8_synthesis = q.k_procasp8_syn_irf1 * s.IRF1
    r_mlkl_synthesis     = q.k_mlkl_syn_irf1 * s.IRF1

    virus_isgf3_block    = q.K50_isgf3_inhib_vrna / (q.K50_isgf3_inhib_vrna + v.vRNA)
    r_isgf3_assembly     = q.k_isgf3_asm * s.pSTAT1 * s.pSTAT2 * virus_isgf3_block
    r_isgf3_deactivation = q.k_isgf3_dis * s.aISGF3

    r_zbp1_synthesis  = q.k_zbp1_syn_isgf3 * s.aISGF3 + q.k_zbp1_syn_irf1 * s.IRF1
    r_adar1_synthesis = q.k_adar1_syn_isgf3 * s.aISGF3
    r_gsdme_synthesis = q.k_gsdme_syn_isgf3 * s.aISGF3 + q.k_gsdme_syn_irf1 * s.IRF1

    r_avp_induction = q.k_avp_syn_isgf3 * s.aISGF3 + q.k_avp_syn_irf1 * s.IRF1
    r_avp_decay     = q.k_avp_deg * s.AVP

    r_cgamp_entry     = q.k_cgamp_imp * p.inputs.cGAMP
    r_cgamp_clearance = q.k_cgamp_deg * s.cGAMP_int
    r_cgamp_synthesis = q.k_cgamp_syn_vrna * v.vRNA

    r_sting_activation     = q.k_sting_act_cgamp * s.cGAMP_int * s.STING
    r_sting_termination    = q.k_asting_deg * s.aSTING
    r_sting_ikk            = q.k_ikk_act_asting * s.aSTING * tn.IKK
    r_sting_adar1_turnover = q.k_adar1_deg_asting * s.aSTING * s.ADAR1

    r_mda5_induction    = q.k_mda5_syn_isgf3 * s.aISGF3
    r_mda5_degradation  = q.k_mda5_deg * s.MDA5
    r_amda5_degradation = q.k_mda5_deg * s.aMDA5
    r_mda5_activation   = q.k_mda5_act_vrna * v.vRNA * s.MDA5
    r_mda5_termination  = q.k_amda5_deact * s.aMDA5

    r_adar1_basal_synthesis = q.s_adar1_basal
    r_adar1_degradation     = q.k_adar1_deg * s.ADAR1

    r_sting_basal_synthesis = q.s_sting_basal
    r_sting_degradation     = q.k_sting_deg * s.STING

    # --- ODEs ---
    ds.STAT1  -= r_stat1_activation
    ds.pSTAT1 += r_stat1_activation

    ds.IRF1     += r_irf1_basal_synthesis + r_irf1_synthesis
    ds.IRF1     -= r_irf1_degradation
    dtn.CYLD    += r_cyld_synthesis
    dc.proCASP8 += r_procasp8_synthesis
    dn.MLKL     += r_mlkl_synthesis

    ds.STAT1  -= r_ifnar_stat1_activation
    ds.pSTAT1 += r_ifnar_stat1_activation
    ds.STAT1  -= r_ifnlr_stat1_activation
    ds.pSTAT1 += r_ifnlr_stat1_activation

    ds.STAT2  -= r_ifnar_stat2_activation
    ds.pSTAT2 += r_ifnar_stat2_activation
    ds.STAT2  -= r_ifnlr_stat2_activation
    ds.pSTAT2 += r_ifnlr_stat2_activation

    ds.pSTAT1 -= r_pstat1_deactivation
    ds.STAT1  += r_pstat1_deactivation
    ds.pSTAT2 -= r_pstat2_deactivation
    ds.STAT2  += r_pstat2_deactivation

    ds.pSTAT1 -= r_isgf3_assembly
    ds.pSTAT2 -= r_isgf3_assembly
    ds.aISGF3 += r_isgf3_assembly

    ds.aISGF3 -= r_isgf3_deactivation
    ds.STAT1  += r_stat1_synthesis
    ds.STAT1  -= r_stat1_degradation
    ds.pSTAT1 -= r_pstat1_degradation
    ds.STAT2  += r_stat2_synthesis
    ds.STAT2  -= r_stat2_degradation
    ds.pSTAT2 -= r_pstat2_degradation
    ds.STAT1  += r_isgf3_deactivation
    ds.STAT2  += r_isgf3_deactivation

    dn.ZBP1   += r_zbp1_synthesis
    dpy.GSDME += r_gsdme_synthesis

    ds.ADAR1 += r_adar1_basal_synthesis + r_adar1_synthesis
    ds.ADAR1 -= r_adar1_degradation

    ds.cGAMP_int += r_cgamp_entry
    ds.cGAMP_int += r_cgamp_synthesis
    ds.cGAMP_int -= r_cgamp_clearance

    ds.cGAMP_int -= r_sting_activation
    ds.STING     -= r_sting_activation
    ds.aSTING    += r_sting_activation

    ds.aSTING -= r_sting_termination
    ds.STING  += r_sting_basal_synthesis
    ds.STING  -= r_sting_degradation

    ds.MDA5  += r_mda5_induction + r_mda5_termination
    ds.MDA5  -= r_mda5_degradation + r_mda5_activation
    ds.aMDA5 += r_mda5_activation
    ds.aMDA5 -= r_mda5_termination + r_amda5_degradation

    dtn.IKK  -= r_sting_ikk
    dtn.aIKK += r_sting_ikk

    ds.ADAR1 -= r_sting_adar1_turnover

    ds.AVP += r_avp_induction
    ds.AVP -= r_avp_decay

    return nothing
end
