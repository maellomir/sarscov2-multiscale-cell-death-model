# state.jl — Layout of the 84-variable epithelial intracellular state vector.

"""
    state_template(rates, receptor)
    state_template(p)

Analytical initial guess of the 84-variable intracellular state vector from basal
synthesis and turnover rates (`s_*_basal / k_*_deg` for cytosolic pools and
`s_*_basal / (k_*_deg + k_*_ci * (1 - f_*_rec))` for surface receptors).
"""
function state_template(rates::NamedTuple, receptor::NamedTuple)
    rv, rs, rt = rates.virus, rates.signaling, rates.tnf_nfkb
    rc, rn, ra = rates.caspase_switch, rates.necroptosis, rates.apoptosis

    ACE2_local = (rv.s_ace2_basal /
                  (rv.k_ace2_deg + rv.k_ace2_ci * (1.0 - rv.f_ace2_rec))) * receptor.ace2_scale

    return ComponentArray(
        virus = (
            vRNA        = 0.0,
            V_assembled = 0.0,
            ACE2_free   = ACE2_local,
            V_ACE2      = 0.0,
            ACE2_int    = (rv.k_ace2_ci / rs.k_endo_exit) * ACE2_local,
        ),

        stress = (
            ROS             = 0.0,
            GZMB            = 0.0,
            membrane_damage = 0.0,
        ),

        signaling = (
            cGAMP_int  = 0.0,
            STING      = rs.s_sting_basal / rs.k_sting_deg,
            aSTING     = 0.0,

            MDA5       = 0.0,
            aMDA5      = 0.0,

            IFNGR_free = rs.s_ifngr_basal /
                (rs.k_ifngr_deg + rs.k_ifngr_ci * (1.0 - rs.f_ifngr_rec)),
            aIFNGR     = 0.0,
            IFNGR_int  = (rs.k_ifngr_ci / rs.k_endo_exit) *
                (rs.s_ifngr_basal /
                 (rs.k_ifngr_deg + rs.k_ifngr_ci * (1.0 - rs.f_ifngr_rec))),

            IFNAR_free = rs.s_ifnar_basal / (rs.k_ifnar_deg + rs.k_ifnar_ci),
            aIFNAR     = 0.0,
            aIFNAR_int = 0.0,
            IFNAR_int  = (rs.k_ifnar_ci / rs.k_endo_exit) *
                (rs.s_ifnar_basal / (rs.k_ifnar_deg + rs.k_ifnar_ci)),

            IFNLR_free = rs.s_ifnlr_basal / rs.k_ifnlr_deg,
            aIFNLR     = 0.0,
            IFNLR_int  = 0.0,

            STAT1      = rs.s_stat1_basal / rs.k_stat1_deg,
            pSTAT1     = 0.0,
            STAT2      = rs.s_stat2_basal / rs.k_stat2_deg,
            pSTAT2     = 0.0,

            aISGF3     = 0.0,
            IRF1       = 0.0,
            ADAR1      = 0.0,
            AVP        = 0.0,
        ),

        core = (
            RIPK1    = rt.s_ripk1_basal / rt.k_ripk1_deg,
            RIPK3    = rn.s_ripk3_basal / rn.k_ripk3_deg,
            proCASP8 = rc.s_procasp8_basal / rc.k_procasp8_deg,
            aCASP8_2 = 0.0,
            CASP3    = ra.s_casp3_basal / ra.k_casp3_deg,
            aCASP3   = 0.0,
        ),

        tnf_nfkb = (
            TNFR1_free     = rt.s_tnfr1_basal /
                (rt.k_tnfr1_deg + rt.k_tnfr1_ci * (1.0 - rt.f_tnfr1_rec)),
            aTNFR1         = 0.0,
            TNFR1_int      = (rt.k_tnfr1_ci / rs.k_endo_exit) *
                (rt.s_tnfr1_basal /
                 (rt.k_tnfr1_deg + rt.k_tnfr1_ci * (1.0 - rt.f_tnfr1_rec))),
            TNFR1_RIPK1    = 0.0,
            TNFR1_RIPK1_Ub = 0.0,
            rRIPK1         = 0.0,
            cIAP           = rt.s_ciap_basal / rt.k_ciap_deg,
            CYLD           = rt.s_cyld_basal / rt.k_cyld_deg,
            IKK            = rt.s_ikk_basal / rt.k_ikk_deg,
            aIKK           = 0.0,
            IkB            = rt.s_ikb_basal / rt.k_ikb_deg,
            NFkB           = rt.s_nfkb_basal / rt.k_nfkb_deg,
            IkB_NFkB       = 0.0,
            aNFkB          = 0.0,
        ),

        caspase_switch = (
            FADD           = rc.s_fadd_basal / rc.k_fadd_deg,
            RIPK1_FADD     = 0.0,
            CASP8_platform = 0.0,
            FLIPL          = rc.s_flipl_basal / rc.k_flipl_deg,
            FLIPS          = rc.s_flips_basal / rc.k_flips_deg,
            CASP8_FLIPL    = 0.0,
            CASP8_FLIPS    = 0.0,
        ),

        necroptosis = (
            ZNA          = 0.0,
            ZBP1         = 0.0,
            aZBP1        = 0.0,
            aZBP1_RIPK1  = 0.0,
            sNecrosome_Z = 0.0,
            aNecrosome_Z = 0.0,
            sNecrosome_R = 0.0,
            aNecrosome_R = 0.0,
            MLKL         = rn.s_mlkl_basal / rn.k_mlkl_deg,
            pMLKL        = 0.0,
            mpMLKL       = 0.0,
        ),

        apoptosis = (
            XIAP        = ra.s_xiap_basal / ra.k_xiap_deg,
            XIAP_CASP3  = 0.0,
            XIAP_CASP9  = 0.0,
            proteolysis = 0.0,
            BID         = ra.s_bid_basal / ra.k_bid_deg,
            tBID        = 0.0,
            BAXBAK      = ra.s_baxbak_basal / ra.k_baxbak_deg,
            aBAXBAK     = 0.0,
            CASP9       = ra.s_casp9_basal / ra.k_casp9_deg,
            aCASP9      = 0.0,
            PARP        = ra.s_parp_basal / ra.k_parp_deg,
            cPARP       = 0.0,
        ),

        pyroptosis = (
            GSDME   = rates.pyroptosis.s_gsdme_basal / rates.pyroptosis.k_gsdme_deg,
            GSDME_N = 0.0,
            mGSDME  = 0.0,
        ),
    )
end

state_template(p::NamedTuple) = state_template(p.rates, p.receptor)

"""Default state-vector template for axis and label queries."""
init_state() = state_template(default_rates(), (ace2_scale = 1.0,))

"""String labels of all 84 state variables in linear index order."""
state_labels(p::NamedTuple) = ComponentArrays.labels(state_template(p))
state_labels() = ComponentArrays.labels(init_state())

"""Linear index of a state variable by qualified name (e.g., `"apoptosis.cPARP"`)."""
function state_index(p::NamedTuple, name::AbstractString)
    i = findfirst(==(name), state_labels(p))
    i === nothing && throw(ArgumentError("unknown state variable: $name"))
    return i
end
