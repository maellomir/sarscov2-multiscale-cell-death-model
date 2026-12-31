# tnf_nfkb.jl — TNFR1 trafficking, Complex I cIAP/CYLD ubiquitination checkpoint,
# death-competent `rRIPK1` release, and `IKK-IkBalpha-NF-kB` survival feedback.

"""Evaluate TNFR1 Complex I ubiquitination/release and IKK-IkBalpha-NF-kB survival dynamics."""
function tnf_nfkb_module!(du, u, p, t)
    tn  = u.tnf_nfkb
    dtn = du.tnf_nfkb

    c   = u.core
    dc  = du.core
    dcs = du.caspase_switch

    q  = p.rates.tnf_nfkb
    qs = p.rates.signaling

    TNFext = p.inputs.TNF

    # --- TNFR1 trafficking and Complex I assembly ---
    tr = p.traces
    coupled = tr !== nothing
    if coupled
        occ_c1   = trace_at(tr, TRAJ_C1, PAIR_TNF, t)
        occ_c1ub = trace_at(tr, TRAJ_C1UB, PAIR_TNF, t)
        r_ripk1_recruitment = trace_at(tr, TRAJ_RECRUIT, PAIR_TNF, t)
    else
        f = receptor_fluxes(TNFext, tn.TNFR1_free, tn.aTNFR1, tn.TNFR1_int,
                            q.s_tnfr1_basal,
                            q.k_tnfr1_on, q.k_tnfr1_off, q.k_tnfr1_int,
                            q.f_tnfr1_rec, qs.k_endo_exit, q.k_tnfr1_deg,
                            q.k_tnfr1_ci)
        occ_c1   = tn.TNFR1_RIPK1
        occ_c1ub = tn.TNFR1_RIPK1_Ub
        r_ripk1_recruitment = q.k_ripk1_rec_tnfr1 * tn.aTNFR1 * c.RIPK1
    end

    # --- Reaction rates ---
    r_c1_turnover    = q.k_c1_dis    * occ_c1
    r_c1_ub_turnover = q.k_c1_ub_dis * occ_c1ub

    if !coupled
        r_ripk1_ubiquitination   = q.k_ripk1_ub_ciap   * occ_c1   * tn.cIAP
        r_ripk1_deubiquitination = q.k_ripk1_deub_cyld * occ_c1ub * tn.CYLD
    end

    r_ripk1_release = q.k_ripk1_rel_c1 * occ_c1

    r_ikb_nfkb_binding      = q.k_ikb_nfkb_on  * tn.IkB * tn.NFkB
    r_ikb_nfkb_dissociation = q.k_ikb_nfkb_off * tn.IkB_NFkB

    r_ikk_activation   = q.k_ikk_act_c1  * occ_c1ub * tn.IKK
    r_ikk_deactivation = q.k_aikk_deact  * tn.aIKK

    r_nfkb_activation = q.k_nfkb_act_aikk  * tn.aIKK  * tn.IkB_NFkB
    r_nfkb_recapture  = q.k_nfkb_recap_ikb * tn.aNFkB * tn.IkB

    r_ikb_synthesis   = q.k_ikb_syn_nfkb   * tn.aNFkB
    r_ciap_synthesis  = q.k_ciap_syn_nfkb  * tn.aNFkB
    r_flipl_synthesis = q.k_flipl_syn_nfkb * tn.aNFkB
    r_flips_synthesis = q.k_flips_syn_nfkb * tn.aNFkB

    r_ciap_basal_synthesis  = q.s_ciap_basal
    r_ciap_degradation      = q.k_ciap_deg * tn.cIAP
    r_rripk1_deactivation   = q.k_rripk1_deact * tn.rRIPK1
    r_ripk1_basal_synthesis = q.s_ripk1_basal
    r_ripk1_degradation     = q.k_ripk1_deg * c.RIPK1
    r_cyld_basal_synthesis  = q.s_cyld_basal
    r_cyld_degradation      = q.k_cyld_deg * tn.CYLD

    r_ikk_synthesis          = q.s_ikk_basal
    r_ikk_degradation        = q.k_ikk_deg  * tn.IKK
    r_aikk_degradation       = q.k_ikk_deg  * tn.aIKK
    r_nfkb_synthesis         = q.s_nfkb_basal
    r_nfkb_degradation       = q.k_nfkb_deg * tn.NFkB
    r_anfkb_degradation      = q.k_nfkb_deg * tn.aNFkB
    r_nfkb_bound_degradation = q.k_nfkb_deg * tn.IkB_NFkB

    r_ikb_basal_synthesis   = q.s_ikb_basal
    r_ikb_free_degradation  = q.k_ikb_deg       * tn.IkB
    r_ikb_bound_degradation = q.k_ikb_bound_deg * tn.IkB_NFkB

    # --- ODEs ---
    dc.RIPK1   -= r_ripk1_recruitment
    dtn.rRIPK1 += r_ripk1_release
    dc.RIPK1   += r_c1_turnover + r_c1_ub_turnover

    if !coupled
        dtn.TNFR1_free += f.synthesis - f.decay - f.bind + f.unbind + f.recycle -
                          f.const_int
        dtn.aTNFR1     += f.bind - f.unbind - f.internal - f.decay_L
        dtn.TNFR1_int  += f.internal + f.const_int - f.recycle - f.lyso

        dtn.aTNFR1         -= r_ripk1_recruitment
        dtn.TNFR1_RIPK1    += r_ripk1_recruitment

        dtn.TNFR1_RIPK1    -= r_ripk1_ubiquitination
        dtn.TNFR1_RIPK1_Ub += r_ripk1_ubiquitination

        dtn.TNFR1_RIPK1_Ub -= r_ripk1_deubiquitination
        dtn.TNFR1_RIPK1    += r_ripk1_deubiquitination

        dtn.TNFR1_RIPK1    -= r_ripk1_release
        dtn.TNFR1_RIPK1    -= r_c1_turnover
        dtn.TNFR1_RIPK1_Ub -= r_c1_ub_turnover

        dtn.TNFR1_int += r_ripk1_release + r_c1_turnover + r_c1_ub_turnover
    end

    dtn.NFkB     -= r_ikb_nfkb_binding
    dtn.IkB      -= r_ikb_nfkb_binding
    dtn.IkB_NFkB += r_ikb_nfkb_binding

    dtn.IkB_NFkB -= r_ikb_nfkb_dissociation
    dtn.NFkB     += r_ikb_nfkb_dissociation
    dtn.IkB      += r_ikb_nfkb_dissociation

    dtn.IKK  -= r_ikk_activation
    dtn.aIKK += r_ikk_activation
    dtn.aIKK -= r_ikk_deactivation
    dtn.IKK  += r_ikk_deactivation

    dtn.IkB_NFkB -= r_nfkb_activation
    dtn.aNFkB    += r_nfkb_activation

    dtn.aNFkB    -= r_nfkb_recapture
    dtn.IkB      -= r_nfkb_recapture
    dtn.IkB_NFkB += r_nfkb_recapture

    dtn.IkB   += r_ikb_synthesis
    dtn.cIAP  += r_ciap_synthesis
    dcs.FLIPL += r_flipl_synthesis
    dcs.FLIPS += r_flips_synthesis

    dtn.cIAP += r_ciap_basal_synthesis
    dtn.cIAP -= r_ciap_degradation

    dtn.rRIPK1 -= r_rripk1_deactivation
    dc.RIPK1   += r_rripk1_deactivation

    dc.RIPK1 += r_ripk1_basal_synthesis
    dc.RIPK1 -= r_ripk1_degradation

    dtn.CYLD += r_cyld_basal_synthesis
    dtn.CYLD -= r_cyld_degradation

    dtn.IkB      += r_ikb_basal_synthesis
    dtn.IkB      -= r_ikb_free_degradation
    dtn.IkB_NFkB -= r_ikb_bound_degradation
    dtn.IKK      += r_ikk_synthesis - r_ikk_degradation
    dtn.aIKK     -= r_aikk_degradation
    dtn.NFkB     += r_nfkb_synthesis - r_nfkb_degradation
    dtn.aNFkB    -= r_anfkb_degradation
    dtn.IkB_NFkB -= r_nfkb_bound_degradation
    dtn.IkB      += r_nfkb_bound_degradation
    dtn.NFkB     += r_ikb_bound_degradation

    return nothing
end
