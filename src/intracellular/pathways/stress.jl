# stress.jl — DAMP-induced intracellular ROS, NK-delivered granzyme B cleavage,
# and plasma membrane perforation/repair balance.

"""Evaluate DAMP-induced ROS signaling, granzyme B cleavage, and membrane perforation dynamics."""
function stress_module!(du, u, p, t)
    st  = u.stress
    dst = du.stress

    n  = u.necroptosis
    py = u.pyroptosis

    dtn = du.tnf_nfkb
    da  = du.apoptosis
    dc  = du.core

    tn = u.tnf_nfkb
    a  = u.apoptosis
    c  = u.core

    q  = p.rates.stress
    qn = p.rates.necroptosis
    qp = p.rates.pyroptosis

    DAMPext = p.inputs.DAMP

    V_epi = Float64(p.rates.epithelium.V_epi)
    copies_per_nM = COPIES_PER_UM3_PER_NM * V_epi
    membrane_area_nm2 = sphere_area(sphere_radius(V_epi)) * 1.0e6

    pores_mlkl  = n.mpMLKL * copies_per_nM / qn.N_mlkl_pore
    pores_gsdme = py.mGSDME * copies_per_nM / qp.N_gsdme_pore
    perforated  = (pores_mlkl * qn.A_mlkl_pore +
                   pores_gsdme * qp.A_gsdme_pore) / membrane_area_nm2

    # --- Reaction rates ---
    r_ros_production      = q.s_ros_damp * hill(DAMPext, q.K50_ros_damp, q.n_ros_damp)
    r_ros_clearance       = q.k_ros_deg * st.ROS

    r_ikk_ros             = q.k_ikk_act_ros * st.ROS * tn.IKK
    r_baxbak_ros          = q.k_baxbak_act_ros * hill(st.ROS, q.K50_baxbak_ros, q.n_baxbak_ros) * a.BAXBAK

    r_gzmb_decay          = q.k_gzmb_deg * st.GZMB
    r_gzmb_casp3_cleavage = q.k_casp3_cleav_gzmb * st.GZMB * c.CASP3
    r_gzmb_bid_cleavage   = q.k_bid_cleav_gzmb * st.GZMB * a.BID

    r_mem_damage          = q.k_mem_rec * perforated
    r_mem_repair          = q.k_mem_rec * st.membrane_damage

    # --- ODEs ---
    dst.ROS += r_ros_production
    dst.ROS -= r_ros_clearance

    dtn.IKK  -= r_ikk_ros
    dtn.aIKK += r_ikk_ros

    da.BAXBAK  -= r_baxbak_ros
    da.aBAXBAK += r_baxbak_ros

    dst.GZMB  -= r_gzmb_decay
    dc.CASP3  -= r_gzmb_casp3_cleavage
    dc.aCASP3 += r_gzmb_casp3_cleavage

    da.BID    -= r_gzmb_bid_cleavage
    da.tBID   += r_gzmb_bid_cleavage

    dst.membrane_damage += q.k_mem_rec * (perforated - st.membrane_damage)

    return nothing
end
