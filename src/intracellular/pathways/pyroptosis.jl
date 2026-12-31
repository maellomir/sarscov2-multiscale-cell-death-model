# pyroptosis.jl — Caspase-3-mediated `GSDME` cleavage, cooperative plasma
# membrane pore insertion (`mGSDME`), and endocytic pore clearance.

"""Evaluate caspase-3 cleavage of GSDME and cooperative mGSDME pore insertion."""
function pyroptosis_module!(du, u, p, t)
    py  = u.pyroptosis
    dpy = du.pyroptosis

    c = u.core
    q = p.rates.pyroptosis

    # --- GSDME cleavage and plasma membrane pore insertion ---
    r_gsdme_cleavage        = q.k_gsdme_cleav_acasp3 * c.aCASP3 * py.GSDME
    r_gsdme_membrane        = cooperative_assembly(q.k_gsdme_ins, py.GSDME_N,
                                                   q.K50_gsdme, q.n_gsdme)
    r_gsdme_basal_synthesis = q.s_gsdme_basal
    r_gsdme_degradation     = q.k_gsdme_deg  * py.GSDME
    r_mgsdme_clearance      = q.k_mgsdme_deg * py.mGSDME

    # --- ODEs ---
    dpy.GSDME   += r_gsdme_basal_synthesis
    dpy.GSDME   -= r_gsdme_cleavage
    dpy.GSDME_N += r_gsdme_cleavage
    dpy.GSDME_N -= r_gsdme_membrane
    dpy.mGSDME  += r_gsdme_membrane
    dpy.GSDME   -= r_gsdme_degradation
    dpy.mGSDME  -= r_mgsdme_clearance

    return nothing
end
