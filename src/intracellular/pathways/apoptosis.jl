# apoptosis.jl — BID cleavage, BAX/BAK MOMP switch, apoptosome/caspase-9,
# XIAP buffering, executioner caspase-3, PARP1 cleavage, and cumulative proteolysis.

"""Evaluate BID/BAX/BAK MOMP activation, caspase-9/caspase-3, XIAP buffering, and proteolysis."""
function apoptosis_module!(du, u, p, t)
    a  = u.apoptosis
    da = du.apoptosis

    c  = u.core
    dc = du.core

    cs = u.caspase_switch
    q  = p.rates.apoptosis

    # --- BID cleavage, MOMP switch, apoptosome/caspase-3, and XIAP buffering ---
    r_acasp8_bid_cleavage   = q.k_bid_cleav_acasp8   * c.aCASP8_2     * a.BID
    r_flipl_bid_cleavage    = q.k_bid_cleav_flipl    * cs.CASP8_FLIPL * a.BID

    k50_momp_eff            = q.K50_momp * p.receptor.momp_scale
    r_baxbak_activation     = q.k_baxbak_act_tbid * hill(a.tBID, k50_momp_eff, q.n_momp) * a.BAXBAK
    r_casp9_activation      = q.k_casp9_act_momp     * a.aBAXBAK * a.CASP9
    r_casp3_activation      = q.k_casp3_act_acasp9   * a.aCASP9  * c.CASP3

    r_acasp8_casp3_cleavage = q.k_casp3_cleav_acasp8 * c.aCASP8_2     * c.CASP3
    r_flipl_casp3_cleavage  = q.k_casp3_cleav_flipl  * cs.CASP8_FLIPL * c.CASP3
    r_parp_cleavage         = q.k_parp_cleav_acasp3  * c.aCASP3       * a.PARP

    r_tbid_degradation      = q.k_tbid_deg      * a.tBID
    r_baxbak_synthesis      = q.s_baxbak_basal
    r_baxbak_degradation    = q.k_baxbak_deg    * a.BAXBAK
    r_abaxbak_degradation   = q.k_baxbak_deg    * a.aBAXBAK
    r_bid_basal_synthesis   = q.s_bid_basal
    r_bid_degradation       = q.k_bid_deg       * a.BID
    r_abaxbak_deactivation  = q.k_abaxbak_deact * a.aBAXBAK
    r_acasp9_inactivation   = q.k_acasp9_deg    * a.aCASP9
    r_casp9_basal_synthesis = q.s_casp9_basal
    r_casp9_degradation     = q.k_casp9_deg     * a.CASP9
    r_acasp3_inactivation   = q.k_acasp3_deg    * c.aCASP3

    r_xiap_casp3_binding    = q.k_xiap_casp3_on * c.aCASP3    * a.XIAP
    r_xiap_casp3_decay      = q.k_xiap_deg      * a.XIAP_CASP3
    r_xiap_casp3_unbind     = q.k_xiap_casp_off * a.XIAP_CASP3
    r_xiap_casp9_binding    = q.k_xiap_casp9_on * a.aCASP9    * a.XIAP
    r_xiap_casp9_decay      = q.k_xiap_deg      * a.XIAP_CASP9
    r_xiap_casp9_unbind     = q.k_xiap_casp_off * a.XIAP_CASP9

    r_xiap_neutralization   = q.k_xiap_deg_momp * a.aBAXBAK * a.XIAP
    r_xiap_casp3_release    = q.k_xiap_deg_momp * a.aBAXBAK * a.XIAP_CASP3
    r_xiap_casp9_release    = q.k_xiap_deg_momp * a.aBAXBAK * a.XIAP_CASP9

    r_xiap_basal_synthesis  = q.s_xiap_basal
    r_xiap_degradation      = q.k_xiap_deg   * a.XIAP
    r_casp3_basal_synthesis = q.s_casp3_basal
    r_casp3_degradation     = q.k_casp3_deg  * c.CASP3
    r_parp_basal_synthesis  = q.s_parp_basal
    r_parp_degradation      = q.k_parp_deg   * a.PARP
    r_cparp_clearance       = q.k_cparp_deg  * a.cPARP

    r_proteolysis_gain      = q.k_prot_cleav_acasp3 * c.aCASP3
    r_proteolysis_loss      = q.k_prot_rec          * a.proteolysis

    # --- ODEs ---
    da.BID  -= r_acasp8_bid_cleavage + r_flipl_bid_cleavage
    da.tBID += r_acasp8_bid_cleavage + r_flipl_bid_cleavage

    da.BAXBAK  -= r_baxbak_activation
    da.aBAXBAK += r_baxbak_activation

    da.CASP9  -= r_casp9_activation
    da.aCASP9 += r_casp9_activation

    dc.CASP3  -= r_casp3_activation
    dc.aCASP3 += r_casp3_activation

    dc.CASP3  -= r_acasp8_casp3_cleavage + r_flipl_casp3_cleavage
    dc.aCASP3 += r_acasp8_casp3_cleavage + r_flipl_casp3_cleavage

    da.PARP  -= r_parp_cleavage
    da.cPARP += r_parp_cleavage

    da.tBID    -= r_tbid_degradation
    da.BAXBAK  += r_baxbak_synthesis - r_baxbak_degradation
    da.aBAXBAK -= r_abaxbak_degradation
    da.BID     += r_bid_basal_synthesis
    da.BID     -= r_bid_degradation

    da.aBAXBAK -= r_abaxbak_deactivation
    da.BAXBAK  += r_abaxbak_deactivation

    da.aCASP9 -= r_acasp9_inactivation
    da.CASP9  += r_casp9_basal_synthesis
    da.CASP9  -= r_casp9_degradation
    dc.aCASP3 -= r_acasp3_inactivation

    dc.aCASP3     -= r_xiap_casp3_binding
    da.XIAP       -= r_xiap_casp3_binding
    da.XIAP_CASP3 += r_xiap_casp3_binding

    da.XIAP_CASP3 -= r_xiap_casp3_decay
    dc.aCASP3     += r_xiap_casp3_decay

    da.XIAP_CASP3 -= r_xiap_casp3_unbind
    dc.aCASP3     += r_xiap_casp3_unbind
    da.XIAP       += r_xiap_casp3_unbind

    da.XIAP_CASP3 -= r_xiap_casp3_release
    dc.aCASP3     += r_xiap_casp3_release

    da.aCASP9     -= r_xiap_casp9_binding
    da.XIAP       -= r_xiap_casp9_binding
    da.XIAP_CASP9 += r_xiap_casp9_binding

    da.XIAP_CASP9 -= r_xiap_casp9_decay
    da.aCASP9     += r_xiap_casp9_decay

    da.XIAP_CASP9 -= r_xiap_casp9_unbind
    da.aCASP9     += r_xiap_casp9_unbind
    da.XIAP       += r_xiap_casp9_unbind

    da.XIAP_CASP9 -= r_xiap_casp9_release
    da.aCASP9     += r_xiap_casp9_release

    da.XIAP -= r_xiap_neutralization
    da.XIAP += r_xiap_basal_synthesis
    da.XIAP -= r_xiap_degradation

    dc.CASP3 += r_casp3_basal_synthesis
    dc.CASP3 -= r_casp3_degradation

    da.PARP += r_parp_basal_synthesis
    da.PARP -= r_parp_degradation

    da.proteolysis += r_proteolysis_gain
    da.proteolysis -= r_proteolysis_loss

    da.cPARP -= r_cparp_clearance

    return nothing
end
