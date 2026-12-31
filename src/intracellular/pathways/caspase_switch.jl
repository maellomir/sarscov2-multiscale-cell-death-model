# caspase_switch.jl — FADD death-platform assembly (`RIPK1_FADD`), competitive
# `proCASP8` / `cFLIP_L` / `cFLIP_S` rheostat, and proteolytic cleavage of `RIPK1`/`RIPK3`.

"""Evaluate FADD platform assembly, caspase-8/cFLIP activation, and RIPK1/RIPK3 cleavage."""
function caspase_switch_module!(du, u, p, t)
    cs  = u.caspase_switch
    dcs = du.caspase_switch

    c  = u.core
    dc = du.core

    tn  = u.tnf_nfkb
    dtn = du.tnf_nfkb

    n  = u.necroptosis
    dn = du.necroptosis

    q  = p.rates.caspase_switch

    # --- Reaction rates ---
    r_fadd_recruitment      = q.k_fadd_rec_rripk1 * tn.rRIPK1 * cs.FADD
    r_zbp1_fadd_recruitment = q.k_fadd_rec_azbp1  * n.aZBP1_RIPK1 * cs.FADD

    r_casp8_platform = q.k_casp8_plat_on  * cs.RIPK1_FADD * c.proCASP8^2
    r_casp8_flipl    = q.k_casp8_flipl_on * cs.RIPK1_FADD * c.proCASP8 * cs.FLIPL
    r_casp8_flips    = q.k_casp8_flips_on * cs.RIPK1_FADD * c.proCASP8 * cs.FLIPS

    r_casp8_activation         = q.k_casp8_act       * cs.CASP8_platform
    r_casp8_flipl_dissociation = q.k_casp8_flipl_off * cs.CASP8_FLIPL
    r_casp8_flips_dissociation = q.k_casp8_flips_off * cs.CASP8_FLIPS

    r_flipl_rripk1_cleavage  = q.k_ripk1_cleav_flipl  * cs.CASP8_FLIPL * tn.rRIPK1
    r_flipl_cripk1_cleavage  = q.k_ripk1_cleav_flipl  * cs.CASP8_FLIPL * c.RIPK1
    r_flipl_ripk3_cleavage   = q.k_ripk3_cleav_flipl  * cs.CASP8_FLIPL * c.RIPK3
    r_acasp8_rripk1_cleavage = q.k_ripk1_cleav_acasp8 * c.aCASP8_2     * tn.rRIPK1
    r_acasp8_cripk1_cleavage = q.k_ripk1_cleav_acasp8 * c.aCASP8_2     * c.RIPK1
    r_acasp8_ripk3_cleavage  = q.k_ripk3_cleav_acasp8 * c.aCASP8_2     * c.RIPK3

    r_fadd_synthesis           = q.s_fadd_basal
    r_fadd_degradation         = q.k_fadd_deg     * cs.FADD
    r_flipl_basal_synthesis    = q.s_flipl_basal
    r_flipl_degradation        = q.k_flipl_deg    * cs.FLIPL
    r_flips_basal_synthesis    = q.s_flips_basal
    r_flips_degradation        = q.k_flips_deg    * cs.FLIPS
    r_procasp8_basal_synthesis = q.s_procasp8_basal
    r_procasp8_degradation     = q.k_procasp8_deg * c.proCASP8
    r_acasp8_inactivation      = q.k_acasp8_deg   * c.aCASP8_2
    r_ripk1_fadd_termination   = q.k_ripk1_fadd_dis * cs.RIPK1_FADD

    # --- ODEs ---
    dtn.rRIPK1     -= r_fadd_recruitment
    dcs.FADD       += r_fadd_synthesis - r_fadd_degradation
    dcs.FADD       -= r_fadd_recruitment
    dcs.RIPK1_FADD += r_fadd_recruitment

    dn.aZBP1_RIPK1 -= r_zbp1_fadd_recruitment
    dcs.FADD       -= r_zbp1_fadd_recruitment
    dcs.RIPK1_FADD += r_zbp1_fadd_recruitment

    dcs.RIPK1_FADD -= r_casp8_platform
    dcs.RIPK1_FADD -= r_casp8_flipl
    dcs.RIPK1_FADD -= r_casp8_flips

    dc.proCASP8        -= 2.0 * r_casp8_platform
    dcs.CASP8_platform += r_casp8_platform

    dc.proCASP8     -= r_casp8_flipl
    dcs.FLIPL       -= r_casp8_flipl
    dcs.CASP8_FLIPL += r_casp8_flipl

    dc.proCASP8     -= r_casp8_flips
    dcs.FLIPS       -= r_casp8_flips
    dcs.CASP8_FLIPS += r_casp8_flips

    dcs.CASP8_FLIPL -= r_casp8_flipl_dissociation
    dcs.RIPK1_FADD  += r_casp8_flipl_dissociation
    dc.proCASP8     += r_casp8_flipl_dissociation
    dcs.FLIPL       += r_casp8_flipl_dissociation

    dcs.CASP8_FLIPS -= r_casp8_flips_dissociation
    dcs.RIPK1_FADD  += r_casp8_flips_dissociation
    dc.proCASP8     += r_casp8_flips_dissociation
    dcs.FLIPS       += r_casp8_flips_dissociation

    dcs.CASP8_platform -= r_casp8_activation
    dcs.RIPK1_FADD     += r_casp8_activation
    dc.aCASP8_2        += r_casp8_activation

    dtn.rRIPK1 -= r_flipl_rripk1_cleavage
    dc.RIPK1   -= r_flipl_cripk1_cleavage
    dc.RIPK3   -= r_flipl_ripk3_cleavage

    dtn.rRIPK1 -= r_acasp8_rripk1_cleavage
    dc.RIPK1   -= r_acasp8_cripk1_cleavage
    dc.RIPK3   -= r_acasp8_ripk3_cleavage

    dcs.FLIPL += r_flipl_basal_synthesis
    dcs.FLIPL -= r_flipl_degradation
    dcs.FLIPS += r_flips_basal_synthesis
    dcs.FLIPS -= r_flips_degradation

    dc.proCASP8 += r_procasp8_basal_synthesis
    dc.proCASP8 -= r_procasp8_degradation

    dc.aCASP8_2 -= r_acasp8_inactivation

    dcs.RIPK1_FADD -= r_ripk1_fadd_termination
    dc.RIPK1       += r_ripk1_fadd_termination
    dcs.FADD       += r_ripk1_fadd_termination

    return nothing
end
