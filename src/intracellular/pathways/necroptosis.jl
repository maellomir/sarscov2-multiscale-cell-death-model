# necroptosis.jl — Endogenous Z-RNA sensing (`ZBP1` vs `ADAR1`), dual-route
# `RIPK1-RIPK3` necrosome assembly (`_Z` and `_R`), and `MLKL` pore insertion.

"""Evaluate Z-RNA/ADAR1/ZBP1 sensing, RIPK1-RIPK3 necrosome assembly, and MLKL pore insertion."""
function necroptosis_module!(du, u, p, t)
    n  = u.necroptosis
    dn = du.necroptosis

    c  = u.core
    dc = du.core

    tn  = u.tnf_nfkb
    dtn = du.tnf_nfkb

    s = u.signaling
    v = u.virus
    q = p.rates.necroptosis

    # --- Z-RNA sensing, necrosome assembly, and MLKL pore insertion ---
    r_zna_production  = q.k_zna_syn_vrna   * v.vRNA
    r_zna_degradation = q.k_zna_deg        * n.ZNA
    r_zbp1_activation = q.k_zbp1_act_zna   * n.ZNA * n.ZBP1
    r_adar1_editing   = q.k_zna_edit_adar1 * n.ZNA * s.ADAR1

    r_ripk1_recruitment    = q.k_ripk1_rec_azbp1  * n.aZBP1       * c.RIPK1
    r_seed_necrosome       = q.k_snec_seed_azbp1  * n.aZBP1_RIPK1 * c.RIPK3
    r_ripk1_seed_necrosome = q.k_snec_seed_rripk1 * tn.rRIPK1     * c.RIPK3

    r_active_necrosome_Z = q.k_anec_act * n.sNecrosome_Z * c.RIPK3
    r_active_necrosome_R = q.k_anec_act * n.sNecrosome_R * c.RIPK3

    ripk3_in_necrosomes = n.sNecrosome_Z + n.sNecrosome_R +
                          q.N_ripk3_anec * (n.aNecrosome_Z + n.aNecrosome_R)
    r_mlkl_phosphorylation = q.k_mlkl_act_anec * n.MLKL * ripk3_in_necrosomes
    r_mlkl_membrane        = cooperative_assembly(q.k_pmlkl_ins, n.pMLKL,
                                                  q.K50_mlkl, q.n_mlkl)

    r_zbp1_degradation      = q.k_zbp1_deg * n.ZBP1
    r_azbp1_degradation     = q.k_zbp1_deg * n.aZBP1
    r_azbp1_ripk1_breakdown = q.k_zbp1_deg * n.aZBP1_RIPK1

    r_anecrosome_deactivation_Z = q.k_anec_dis * n.aNecrosome_Z
    r_anecrosome_deactivation_R = q.k_anec_dis * n.aNecrosome_R

    r_ripk3_basal_synthesis = q.s_ripk3_basal
    r_ripk3_degradation     = q.k_ripk3_deg  * c.RIPK3
    r_mlkl_basal_synthesis  = q.s_mlkl_basal
    r_mlkl_degradation      = q.k_mlkl_deg   * n.MLKL
    r_mpmlkl_clearance      = q.k_mpmlkl_deg * n.mpMLKL

    # --- ODEs ---
    dn.ZNA += r_zna_production
    dn.ZNA -= r_zna_degradation
    dn.ZNA -= r_adar1_editing

    dn.ZBP1  -= r_zbp1_activation
    dn.aZBP1 += r_zbp1_activation
    dn.aZBP1 -= r_ripk1_recruitment

    dn.ZBP1        -= r_zbp1_degradation
    dn.aZBP1       -= r_azbp1_degradation
    dn.aZBP1_RIPK1 -= r_azbp1_ripk1_breakdown
    dc.RIPK1       += r_azbp1_ripk1_breakdown

    dc.RIPK1       -= r_ripk1_recruitment
    dn.aZBP1_RIPK1 += r_ripk1_recruitment
    dn.aZBP1_RIPK1 -= r_seed_necrosome

    dtn.rRIPK1      -= r_ripk1_seed_necrosome
    dc.RIPK3        -= r_ripk1_seed_necrosome
    dn.sNecrosome_R += r_ripk1_seed_necrosome

    dc.RIPK3        -= r_seed_necrosome
    dn.sNecrosome_Z += r_seed_necrosome

    dc.RIPK3        -= (q.N_ripk3_anec - 1.0) * (r_active_necrosome_Z + r_active_necrosome_R)
    dn.sNecrosome_Z -= r_active_necrosome_Z
    dn.aNecrosome_Z += r_active_necrosome_Z
    dn.sNecrosome_R -= r_active_necrosome_R
    dn.aNecrosome_R += r_active_necrosome_R

    dn.aNecrosome_Z -= r_anecrosome_deactivation_Z
    dn.aNecrosome_R -= r_anecrosome_deactivation_R
    dc.RIPK1        += r_anecrosome_deactivation_Z + r_anecrosome_deactivation_R
    dc.RIPK3        += q.N_ripk3_anec * (r_anecrosome_deactivation_Z + r_anecrosome_deactivation_R)
    dn.ZBP1         += r_anecrosome_deactivation_Z

    dn.MLKL   -= r_mlkl_phosphorylation
    dn.pMLKL  += r_mlkl_phosphorylation
    dn.pMLKL  -= r_mlkl_membrane
    dn.mpMLKL += r_mlkl_membrane

    dc.RIPK3 += r_ripk3_basal_synthesis
    dc.RIPK3 -= r_ripk3_degradation
    dn.MLKL  += r_mlkl_basal_synthesis
    dn.MLKL  -= r_mlkl_degradation

    dn.mpMLKL -= r_mpmlkl_clearance

    return nothing
end
