# Unified registry of calibrated parameters (`FREE_PARAMETERS`: 83 Stage 1
# intracellular + 16 Stage 2 tissue), literature parameter/ratio constraints
# (`PARAMETER_LIMITS`), search bounds (`FIT_BOX`), and decoupled Stage 1
# sensitivity-screened calibration blocks (`FIT_BLOCKS`).

if !isdefined(@__MODULE__, :Expected)
    include(joinpath(@__DIR__, "..", "validation", "benchmark_common.jl"))
end

# --- Direct empirical parameter & ratio constraints (`Limit`) -----------------

const PARAMETER_LIMITS = Limit[
    # Necroptosis
    Limit("k_zna_deg", :necroptosis, "1/h", 0.204, 2.77, "EV278, EV279, EV280",
          "Three cellular RNA decay analogs; default is their mean"),
    Limit("k_zbp1_deg", :necroptosis, "1/h", 0.0284, 0.0534, "EV276, EV277"),
    Limit("k_zbp1_act_zna", :necroptosis, "1/(nM*h)", 0.0, 0.0298, "EV275",
          "Upper bound from ZBP1 association with Z-DNA"),
    Limit("k_anec_dis", :necroptosis, "1/h", 0.186, 0.186, "EV268"),
    Limit("k_ripk3_deg", :necroptosis, "1/h", 0.0673, 0.0673, "EV274"),
    Limit("k_mlkl_deg", :necroptosis, "1/h", 0.0248, 0.0614, "EV269, EV270"),
    Limit("k_mpmlkl_deg", :necroptosis, "1/h", 0.09, 0.173, "EV271, EV272",
          "ESCRT-III clearance rate spanning human and murine measurements"),
    Limit("n_mlkl", :necroptosis, "dimensionless", 1.5, 4.0, "EV282, EV283",
          "Bounded below by liposome permeabilization cooperativity and above by tetramer stoichiometry"),
    Limit("N_ripk3_anec", :necroptosis, "RIPK3/RIPK1", 1.0, 3.0, "EV266"),
    Limit("A_mlkl_pore", :necroptosis, "nm^2", 12.57, 12.57, "EV262",
          "4 nm effective pore lumen diameter from osmoprotectant sizing"),
    Limit("N_mlkl_pore", :necroptosis, "molecules/pore", 4.0, 4.0, "EV265"),

    # Pyroptosis
    Limit("n_gsdme", :pyroptosis, "dimensionless", 2.35, 2.52, "EV382",
          "Hill slope of GSDME-N liposome release dose-response"),
    Limit("k_gsdme_deg", :pyroptosis, "1/h", 0.046961, 0.2133, "EV378, EV379, EV380",
          "Union of human epithelial SILAC turnover and murine CHX-chase bounds"),
    Limit("k_mgsdme_deg", :pyroptosis, "1/h", 0.3553, 0.3553, "EV381"),
    Limit("A_gsdme_pore", :pyroptosis, "nm^2", 254.5, 254.5, "EV375",
          "Cryo-EM 28-mer pore with 18 nm inner lumen diameter"),
    Limit("N_gsdme_pore", :pyroptosis, "molecules/pore", 27.5, 27.5, "EV376"),
    Limit("k_gsdme_cleav_acasp3", :pyroptosis, "1/(nM*h)", 0.00137, 0.00137, "EV377",
          "Purified recombinant caspase-3 catalytic cleavage of GSDME"),

    # Apoptosis
    Limit("n_momp", :apoptosis, "dimensionless", 2.0, 3.9, "EV337",
          "BAX/BAK pore assembly cooperativity"),
    Limit("k_casp3_deg", :apoptosis, "1/h", 0.0243, 0.0611, "EV320, EV321"),
    Limit("k_parp_deg", :apoptosis, "1/h", 0.0201, 0.0422, "EV324, EV325"),
    Limit("k_xiap_deg_momp", :apoptosis, "1/(nM*h)", 1174.0, 1174.0, "EV336"),
    Limit("k_bid_cleav_acasp8", :apoptosis, "1/(nM*h)", 0.037, 0.037, "EV314"),
    Limit("k_bid_cleav_flipl", :apoptosis, "1/(nM*h)", 0.0015, 0.0015, "EV315",
          "Catalytic activity of non-cleavable procaspase-8:cFLIP_L heterodimer on BID"),
    Limit("k_casp3_cleav_acasp8", :apoptosis, "1/(nM*h)", 0.012, 0.012, "EV318"),
    Limit("k_casp3_cleav_flipl", :apoptosis, "1/(nM*h)", 0.000576, 0.000576, "EV319",
          "Direct Type I cleavage of procaspase-3 by procaspase-8:cFLIP_L heterodimer"),
    Limit("k_parp_cleav_acasp3", :apoptosis, "1/(nM*h)", 0.29, 0.29, "EV323"),
    Limit("k_xiap_casp_off", :apoptosis, "1/h", 8.64, 8.64, "EV333"),
    Limit("k_bid_deg", :apoptosis, "1/h", 0.0384, 0.0467, "EV316"),
    Limit("k_baxbak_deg", :apoptosis, "1/h", 0.0441, 0.0498, "EV313"),
    Limit("k_casp9_deg", :apoptosis, "1/h", 0.0638, 0.0849, "EV322"),
    Limit("k_xiap_deg", :apoptosis, "1/h", 0.0665, 0.11, "EV334, EV335"),
    Limit("K50_momp", :apoptosis, "nM", 3.7, 22.0, "EV309",
          "Range across physiological mitochondrial membrane densities"),
    Limit("k_acasp3_deg", :apoptosis, "1/h", 0.0866, 0.0866, "EV311",
          "8 h functional half-life of active caspase-3 at 37 C"),
    Limit("k_casp3_act_acasp9", :apoptosis, "1/(nM*h)", 0.0014, Inf, "EV317",
          "Lower bound from free caspase-9 without Apaf-1 holoenzyme enhancement"),
    Limit("k_acasp9_deg", :apoptosis, "1/h", 4.16, 100.0, "EV312",
          "Lower bound from apoptosome proteolytic inactivation half-time <10 min"),
    Limit("k_tbid_deg", :apoptosis, "1/h", 0.462, 10.0, "EV329",
          "Lower bound from truncated tBID half-life <90 min"),
    Limit("k_abaxbak_deact", :apoptosis, "1/h", 0.0, 1.386, "EV310",
          "Upper bound from active mitochondrial pore retention >=30 min"),
    Limit("k_xiap_casp3_on", :apoptosis, "1/(nM*h)", 9360.0, 9360.0, "EV330"),
    Limit("k_xiap_casp9_on", :apoptosis, "1/(nM*h)", 9360.0, 9360.0, "EV330",
          "Matched to XIAP association kinetics on caspase-3"),
    Limit("k_prot_cleav_acasp3", :apoptosis, "1/(nM*h)", 0.0018, 0.72, "EV326",
          "Empirical range across 180 endogenous caspase-3 substrates"),
    Limit("k_prot_rec", :apoptosis, "1/h", 0.0, 0.0488, "EV327, EV328",
          "Upper bound from dividing-cell proteome turnover"),

    # Stress, epithelium, and macrophage bounds
    Limit("k_mem_rec", :stress, "1/h", 0.375, 0.5, "EV393"),
    Limit("k_casp3_cleav_gzmb", :stress, "1/(nM*h)", 0.00828, 0.00828, "EV390"),
    Limit("k_bid_cleav_gzmb", :stress, "1/(nM*h)", 0.01908, 0.01908, "EV389"),
    Limit("tau_epi_rupture_min", :epithelium, "h", 1.0, 1.0, "EV467"),
    Limit("tau_epi_rupture_max", :epithelium, "h", 3.0, 3.0, "EV466"),
    Limit("K50_mac_act_damp", :macrophage, "nM", 12.05, 803.4, "EV501, EV502, EV503, EV504",
          "Dynamic range of disulfide HMGB1 dose-response curves on primary human macrophages"),

    # Caspase-8 switch
    Limit("k_acasp8_deg", :caspase_switch, "1/h", 1.89, 5.7, "EV235, EV236"),
    Limit("k_fadd_deg", :caspase_switch, "1/h", 0.0814, 0.0873, "EV237"),
    Limit("k_procasp8_deg", :caspase_switch, "1/h", 0.0289, 0.0629, "EV246, EV247"),
    Limit("k_flipl_deg", :caspase_switch, "1/h", 0.2868, 0.4621, "EV238, EV239, EV240, EV241, EV242"),
    Limit("k_flips_deg", :caspase_switch, "1/h", 0.5545, 1.2232, "EV243, EV244, EV245"),
    Limit("k_ripk1_cleav_acasp8", :caspase_switch, "1/(nM*h)", 0.00068, 0.0022, "EV249, EV248"),
    Limit("k_ripk1_cleav_flipl", :caspase_switch, "1/(nM*h)", 0.000576, 0.000576, "EV250"),
    Limit("k_ripk3_cleav_flipl", :caspase_switch, "1/(nM*h)", 0.000576, 0.000576, "EV250"),

    # TNFR1 and NF-kB
    Limit("k_c1_dis", :tnf_nfkb, "1/h", 4.09, Inf, "EV158",
          "Lower bound from 14.7 min membrane RIPK1 puncta lifetime"),
    Limit("k_ripk1_deub_cyld", :tnf_nfkb, "1/(nM*h)", 0.000396, Inf, "EV175",
          "Lower bound from isolated CYLD catalytic domain on minimal diubiquitin"),
    Limit("k_tnfr1_on", :tnf_nfkb, "1/(nM*h)", 54.0, 78.0, "EV181"),
    Limit("k_tnfr1_off", :tnf_nfkb, "1/h", 0.72, 1.8, "EV180"),
    Limit("k_ripk1_deg", :tnf_nfkb, "1/h", 0.0877, 0.0959, "EV173, EV174"),
    Limit("k_ciap_deg", :tnf_nfkb, "1/h", 0.1175, 0.228, "EV159"),
    Limit("k_cyld_deg", :tnf_nfkb, "1/h", 0.0676, 0.0855, "EV050"),
    Limit("k_ikk_deg", :tnf_nfkb, "1/h", 0.0455, 0.0552, "EV168"),
    Limit("k_nfkb_deg", :tnf_nfkb, "1/h", 0.0451, 0.0771, "EV171"),
    Limit("k_tnfr1_int", :tnf_nfkb, "1/h", 3.024, 9.0, "EV179"),
    Limit("k_ikb_nfkb_on", :tnf_nfkb, "1/(nM*h)", 11.88, 21.6, "EV166, EV167"),
    Limit("k_ikb_nfkb_off", :tnf_nfkb, "1/h", 0.504, 0.828, "EV164, EV165"),
    Limit("k_nfkb_recap_ikb", :tnf_nfkb, "1/(nM*h)", 8.28, 8.28, "EV172"),
    Limit("k_nfkb_act_aikk", :tnf_nfkb, "1/(nM*h)", 0.0, 0.338, "EV169, EV170",
          "Upper bound from catalytic IkB phosphorylation efficiency"),
    Limit("k_ikb_deg", :tnf_nfkb, "1/h", 0.0, 8.0, "EV163"),
    Limit("k_ikb_bound_deg", :tnf_nfkb, "1/h", 0.0, 0.198, "EV161"),

    # Interferon JAK-STAT, cGAS-STING, and antiviral signaling
    Limit("k_avp_deg", :signaling, "1/h", 0.00825, 0.014, "EV047, EV048"),
    Limit("k_ifnar_on", :signaling, "1/(nM*h)", 16.56, 180.0, "EV074, EV075"),
    Limit("k_ifngr_on", :signaling, "1/(nM*h)", 2.88, 26.28, "EV086, EV087"),
    Limit("k_ifnlr_on", :signaling, "1/(nM*h)", 0.07668, 0.07668, "EV096"),
    Limit("k_ifnar_off", :signaling, "1/h", 18.0, 27.72, "EV071, EV072"),
    Limit("k_ifngr_off", :signaling, "1/h", 0.72, 18.0, "EV083, EV084"),
    Limit("k_ifnar_deg", :signaling, "1/h", 0.035, 0.2323, "EV067, EV068"),
    Limit("k_ifnlr_deg", :signaling, "1/h", 0.0718, 1.0507, "EV088, EV089"),
    Limit("k_ifnar_int", :signaling, "1/h", 0.864, 2.808, "EV070"),
    Limit("k_ifngr_int", :signaling, "1/h", 8.32, 10.4, "EV082"),
    Limit("k_ifnlr_int", :signaling, "1/h", 9.951, 9.951, "EV090"),
    Limit("k_endo_exit", :signaling, "1/h", 2.0794, 27.2727,
          "EV054, EV055, EV056, EV057, EV058, EV059, EV060"),
    Limit("k_irf1_deg", :signaling, "1/h", 0.5776, 0.5776, "EV097"),
    Limit("k_adar1_deg", :signaling, "1/h", 0.0485, 0.0593, "EV040"),
    Limit("k_mda5_deg", :signaling, "1/h", 0.087, 0.2577, "EV103, EV104"),
    Limit("k_stat1_deg", :signaling, "1/h", 0.0843, 0.0999, "EV110"),
    Limit("k_stat2_deg", :signaling, "1/h", 0.1447, 0.2009, "EV111"),
    Limit("k_sting_deg", :signaling, "1/h", 0.0509, 0.0662, "EV112"),
    Limit("k_isgf3_dis", :signaling, "1/h", 1.39, 4.16, "EV102",
          "Nuclear ISGF3 DNA residence time 10-30 min"),
    Limit("k_amda5_deact", :signaling, "1/h", 0.0, 41.6, "EV044",
          "Upper bound from mobile MDA5 dissociation on 2012 bp dsRNA"),
    Limit("k_stat1_act_ifnlr", :signaling, "dimensionless", 0.3333, 0.3333, "EV109",
          "1:3 STAT1 phosphorylation ratio of IFNLR relative to IFNAR",
          over = "k_stat1_act_ifnar"),
    Limit("k_stat2_act_ifnlr", :signaling, "dimensionless", 0.3333, 0.3333, "EV109",
          "1:3 STAT2 phosphorylation ratio of IFNLR relative to IFNAR",
          over = "k_stat2_act_ifnar"),
    Limit("k_cgamp_deg", :signaling, "1/h", 0.0, 0.035, "EV049",
          "Upper bound from >20 h stability of intracellular cGAMP in human cytosol"),

    # Viral entry and replication
    Limit("k_vrna_deg", :virus, "1/h", 0.0866, 0.1155, "EV013",
          "Intracellular vRNA half-life 6-8 h after RdRp inhibition"),
    Limit("Kcap_vrna", :virus, "copies/cell", 1.0e7, 1.0e7, "EV001",
          "Single-cell vRNA carrying capacity with 3x optical calibration tolerance";
          tol = 3.0),
    Limit("f_vir_inf", :virus, "dimensionless", 0.05, 1.0, "EV006"),
    Limit("f_vir_entry", :virus, "dimensionless", 0.1, 0.27, "EV004, EV005"),
    Limit("k_ace2_off", :virus, "1/h", 10.8, 54.0, "EV011"),
    Limit("k_ace2_int", :virus, "1/h", 1.0, 4.4375, "EV009, EV010"),
    Limit("k_ace2_deg", :virus, "1/h", 0.3466, 0.6931, "EV008"),
]

const LIMITS = PARAMETER_LIMITS

# --- Search interval (`FIT_BOX`) resolution -----------------------------------

const DECLARED_BOUNDS = param_bounds()
const DECLARED = DECLARED_BOUNDS

"""Declared wide physical bounds `(lo, hi)` from `ModelParameters.param_bounds()`, or `nothing`."""
function declared_box(group::Symbol, name::Symbol)
    hasproperty(DECLARED_BOUNDS, group) || return nothing
    g = getproperty(DECLARED_BOUNDS, group)
    hasproperty(g, name) || return nothing
    v = getproperty(g, name)
    return (Float64(v[1]), Float64(v[2]))
end

"""Direct empirical parameter bound `(lo / tol, hi * tol)` from `PARAMETER_LIMITS` (excluding ratio constraints)."""
function limit_box(group::Symbol, name::Symbol)
    for l in PARAMETER_LIMITS
        l.group === group && Symbol(l.name) === name && isempty(l.over) &&
            return (l.lo / l.tol, l.hi * l.tol)
    end
    return nothing
end

"""
Effective calibration search interval `[b_min, b_max]` for `(group, name)`:
declared physical bounds for `:stub` parameters, or the intersection of declared
physical bounds with direct `Limit` intervals for `:frame` parameters.
"""
function search_box(group::Symbol, name::Symbol, kind::Symbol)
    d = declared_box(group, name)
    kind === :stub && return d
    l = limit_box(group, name)
    l === nothing && return nothing
    lo, hi = l
    if d !== nothing
        lo = max(lo, d[1])
        hi = min(hi, d[2])
    end
    (isfinite(lo) && isfinite(hi) && lo <= hi) || return nothing
    return (lo, hi)
end

"""Return all `Limit` entries (including ratio limits) referencing at least one `(group, name)` in `params`."""
relevant_limits(params) = Limit[l for l in PARAMETER_LIMITS if any(
    (l.group === g && Symbol(l.name) === n) ||
    (l.group === g && !isempty(l.over) && Symbol(l.over) === n)
    for (g, n) in params)]

# --- Calibrated parameter registries (Stage 1 intracellular + Stage 2 tissue) -

"""Stage 1 calibrated intracellular ODE parameters (`83` total: `67` `:stub` + `16` `:frame`)."""
const STAGE1_FREE_PARAMETERS = Tuple{Symbol, Symbol, Symbol}[
    (:tnf_nfkb, :f_tnfr1_rec, :stub),
    (:tnf_nfkb, :k_aikk_deact, :stub),
    (:tnf_nfkb, :k_c1_dis, :frame),
    (:tnf_nfkb, :k_c1_ub_dis, :stub),
    (:tnf_nfkb, :k_ciap_syn_nfkb, :stub),
    (:tnf_nfkb, :k_flipl_syn_nfkb, :stub),
    (:tnf_nfkb, :k_flips_syn_nfkb, :stub),
    (:tnf_nfkb, :k_ikb_syn_nfkb, :stub),
    (:tnf_nfkb, :k_ikk_act_c1, :stub),
    (:tnf_nfkb, :k_nfkb_act_aikk, :frame),
    (:tnf_nfkb, :k_ripk1_rec_tnfr1, :stub),
    (:tnf_nfkb, :k_ripk1_rel_c1, :stub),
    (:tnf_nfkb, :k_ripk1_ub_ciap, :stub),
    (:tnf_nfkb, :k_rripk1_deact, :stub),
    (:tnf_nfkb, :k_tnfr1_int, :frame),
    (:necroptosis, :K50_mlkl, :stub),
    (:necroptosis, :k_mlkl_act_anec, :stub),
    (:necroptosis, :k_mpmlkl_deg, :frame),
    (:necroptosis, :k_pmlkl_ins, :stub),
    (:necroptosis, :k_ripk1_rec_azbp1, :stub),
    (:necroptosis, :k_snec_seed_azbp1, :stub),
    (:necroptosis, :k_snec_seed_rripk1, :stub),
    (:necroptosis, :k_zna_syn_vrna, :stub),
    (:necroptosis, :n_mlkl, :frame),
    (:caspase_switch, :k_casp8_act, :stub),
    (:caspase_switch, :k_casp8_flipl_off, :stub),
    (:caspase_switch, :k_casp8_flipl_on, :stub),
    (:caspase_switch, :k_casp8_flips_off, :stub),
    (:caspase_switch, :k_casp8_flips_on, :stub),
    (:caspase_switch, :k_casp8_plat_on, :stub),
    (:caspase_switch, :k_fadd_rec_azbp1, :stub),
    (:caspase_switch, :k_fadd_rec_rripk1, :stub),
    (:caspase_switch, :k_ripk1_fadd_dis, :stub),
    (:apoptosis, :k_abaxbak_deact, :frame),
    (:apoptosis, :k_acasp9_deg, :frame),
    (:apoptosis, :k_baxbak_act_tbid, :stub),
    (:apoptosis, :k_casp3_act_acasp9, :frame),
    (:apoptosis, :k_casp9_act_momp, :stub),
    (:apoptosis, :k_cparp_deg, :stub),
    (:apoptosis, :k_prot_cleav_acasp3, :frame),
    (:apoptosis, :k_prot_rec, :frame),
    (:apoptosis, :k_tbid_deg, :frame),
    (:apoptosis, :k_xiap_deg_momp, :frame),
    (:pyroptosis, :K50_gsdme, :stub),
    (:pyroptosis, :k_gsdme_ins, :stub),
    (:pyroptosis, :n_gsdme, :frame),
    (:stress, :K50_baxbak_ros, :stub),
    (:stress, :K50_ros_damp, :stub),
    (:stress, :k_baxbak_act_ros, :stub),
    (:stress, :k_gzmb_deg, :stub),
    (:stress, :k_ikk_act_ros, :stub),
    (:stress, :k_ros_deg, :stub),
    (:stress, :n_baxbak_ros, :stub),
    (:stress, :n_ros_damp, :stub),
    (:stress, :s_ros_damp, :stub),
    (:signaling, :K50_isgf3_inhib_vrna, :stub),
    (:signaling, :k_adar1_deg_asting, :stub),
    (:signaling, :k_amda5_deact, :frame),
    (:signaling, :k_asting_deg, :stub),
    (:signaling, :k_avp_syn_irf1, :stub),
    (:signaling, :k_avp_syn_isgf3, :stub),
    (:signaling, :k_cgamp_deg, :frame),
    (:signaling, :k_cgamp_imp, :stub),
    (:signaling, :k_cgamp_syn_vrna, :stub),
    (:signaling, :k_ikk_act_asting, :stub),
    (:signaling, :k_isgf3_asm, :stub),
    (:signaling, :k_isgf3_dis, :frame),
    (:signaling, :k_mda5_act_vrna, :stub),
    (:signaling, :k_pstat2_deact, :stub),
    (:signaling, :k_stat1_act_ifnar, :stub),
    (:signaling, :k_stat1_act_ifngr, :stub),
    (:signaling, :k_stat1_act_ifnlr, :stub),
    (:signaling, :k_stat2_act_ifnar, :stub),
    (:signaling, :k_sting_act_cgamp, :stub),
    (:signaling, :k_zbp1_syn_irf1, :stub),
    (:signaling, :k_zbp1_syn_isgf3, :stub),
    (:virus, :K50_vrna_inhib_avp, :stub),
    (:virus, :K50_vrna_rep, :stub),
    (:virus, :k_vir_asm, :stub),
    (:virus, :k_vir_exp, :stub),
    (:virus, :k_vrna_deg_avp, :stub),
    (:virus, :k_vrna_rep, :stub),
    (:virus, :n_vrna_rep, :stub),
]

const FREE = STAGE1_FREE_PARAMETERS

"""Stage 2 transport and transcriptional cooperativity parameters calibrated on uninfected spatial transport (`4` total)."""
const STAGE2_TRANSPORT_PARAMETERS = Tuple{Symbol, Symbol, Symbol}[
    (:epithelium, :k_cgamp_gj, :stub),
    (:epithelium, :k_cxcl10_coop_nfkb, :stub),
    (:extracellular, :C_hs_ecm, :stub),
    (:extracellular, :D_cxcl10, :stub),
]

"""Stage 2 leukocyte, chemotaxis, and endothelial prior parameters audited in 3D mucosal scans (`12` total)."""
const STAGE2_IMMUNE_PRIOR_PARAMETERS = Tuple{Symbol, Symbol, Symbol}[
    (:macrophage, :K50_mac_act_damp, :frame),
    (:macrophage, :m_mac_il12_sec, :stub),
    (:nk, :tau_nk_half, :stub),
    (:nk, :K50_nk_recog_ros, :stub),
    (:nk, :n_nk_recog_ros, :stub),
    (:neutrophil, :Q_neu_fms, :stub),
    (:neutrophil, :tau_neu_vital_min, :stub),
    (:neutrophil, :tau_neu_vital_max, :stub),
    (:mechanics, :K50_chemotaxis, :stub),
    (:extracellular, :k_endo_act, :stub),
    (:extracellular, :K50_endo_tnf, :stub),
    (:extracellular, :K50_endo_damp, :stub),
]

"""Unified registry of all 99 calibrated parameters (`83` Stage 1 + `4` Stage 2 transport + `12` Stage 2 immune priors)."""
const FREE_PARAMETERS = vcat(
    [(module_key = g, param = n, kind = k, stage = :stage1_intracellular) for (g, n, k) in STAGE1_FREE_PARAMETERS],
    [(module_key = g, param = n, kind = k, stage = :stage2_transport)     for (g, n, k) in STAGE2_TRANSPORT_PARAMETERS],
    [(module_key = g, param = n, kind = k, stage = :stage2_immune_prior)  for (g, n, k) in STAGE2_IMMUNE_PRIOR_PARAMETERS],
)

length(FREE_PARAMETERS) == 99 ||
    error("Expected 99 calibrated parameters in FREE_PARAMETERS, found $(length(FREE_PARAMETERS))")

"""Dictionary mapping every `(module, param)` in `FREE_PARAMETERS` to its effective search box `(b_min, b_max)`."""
const FIT_BOX = let d = Dict{Tuple{Symbol, Symbol}, Tuple{Float64, Float64}}()
    for entry in FREE_PARAMETERS
        bx = search_box(entry.module_key, entry.param, entry.kind)
        bx === nothing && error("Missing search_box for $(entry.module_key).$(entry.param) ($(entry.kind))")
        d[(entry.module_key, entry.param)] = bx
    end
    d
end

# --- Decoupled Stage 1 calibration blocks from 1.3-fold sensitivity screening -

const FIT_BLOCKS = [
    # Group G1: 1 parameter, 1 responsive benchmark (TNF-induced cFLIP_L synthesis fold gain)
    (id = "G1",
     params = [(:tnf_nfkb, :k_flipl_syn_nfkb, :stub)],
     rows = ["flipl_synthesis_fold_tnf"]),

    # Group G3: 59 coupled parameters across IFN/JAK-STAT, viral RNA sensing, TNFR1/NF-kB, and cell death
    (id = "G3",
     params = [
         (:apoptosis, :k_abaxbak_deact, :frame),
         (:apoptosis, :k_acasp9_deg, :frame),
         (:apoptosis, :k_baxbak_act_tbid, :stub),
         (:apoptosis, :k_casp3_act_acasp9, :frame),
         (:apoptosis, :k_casp9_act_momp, :stub),
         (:apoptosis, :k_cparp_deg, :stub),
         (:apoptosis, :k_prot_cleav_acasp3, :frame),
         (:apoptosis, :k_tbid_deg, :frame),
         (:apoptosis, :k_xiap_deg_momp, :frame),
         (:caspase_switch, :k_casp8_act, :stub),
         (:caspase_switch, :k_casp8_flips_on, :stub),
         (:caspase_switch, :k_casp8_plat_on, :stub),
         (:caspase_switch, :k_fadd_rec_rripk1, :stub),
         (:caspase_switch, :k_ripk1_fadd_dis, :stub),
         (:necroptosis, :K50_mlkl, :stub),
         (:necroptosis, :k_mlkl_act_anec, :stub),
         (:necroptosis, :k_mpmlkl_deg, :frame),
         (:necroptosis, :k_pmlkl_ins, :stub),
         (:necroptosis, :k_snec_seed_rripk1, :stub),
         (:necroptosis, :k_zna_syn_vrna, :stub),
         (:necroptosis, :n_mlkl, :frame),
         (:signaling, :K50_isgf3_inhib_vrna, :stub),
         (:signaling, :k_adar1_deg_asting, :stub),
         (:signaling, :k_asting_deg, :stub),
         (:signaling, :k_avp_syn_irf1, :stub),
         (:signaling, :k_avp_syn_isgf3, :stub),
         (:signaling, :k_cgamp_imp, :stub),
         (:signaling, :k_cgamp_syn_vrna, :stub),
         (:signaling, :k_ikk_act_asting, :stub),
         (:signaling, :k_isgf3_asm, :stub),
         (:signaling, :k_isgf3_dis, :frame),
         (:signaling, :k_pstat2_deact, :stub),
         (:signaling, :k_stat1_act_ifnar, :stub),
         (:signaling, :k_stat1_act_ifngr, :stub),
         (:signaling, :k_stat2_act_ifnar, :stub),
         (:signaling, :k_sting_act_cgamp, :stub),
         (:signaling, :k_zbp1_syn_irf1, :stub),
         (:signaling, :k_zbp1_syn_isgf3, :stub),
         (:stress, :K50_baxbak_ros, :stub),
         (:stress, :k_baxbak_act_ros, :stub),
         (:stress, :k_ikk_act_ros, :stub),
         (:tnf_nfkb, :f_tnfr1_rec, :stub),
         (:tnf_nfkb, :k_aikk_deact, :stub),
         (:tnf_nfkb, :k_c1_dis, :frame),
         (:tnf_nfkb, :k_c1_ub_dis, :stub),
         (:tnf_nfkb, :k_ciap_syn_nfkb, :stub),
         (:tnf_nfkb, :k_flips_syn_nfkb, :stub),
         (:tnf_nfkb, :k_ikb_syn_nfkb, :stub),
         (:tnf_nfkb, :k_ikk_act_c1, :stub),
         (:tnf_nfkb, :k_nfkb_act_aikk, :frame),
         (:tnf_nfkb, :k_ripk1_rec_tnfr1, :stub),
         (:tnf_nfkb, :k_ripk1_rel_c1, :stub),
         (:tnf_nfkb, :k_ripk1_ub_ciap, :stub),
         (:tnf_nfkb, :k_tnfr1_int, :frame),
         (:virus, :K50_vrna_inhib_avp, :stub),
         (:virus, :K50_vrna_rep, :stub),
         (:virus, :k_vir_asm, :stub),
         (:virus, :k_vir_exp, :stub),
         (:virus, :k_vrna_rep, :stub),
     ],
     rows = [
         "k50_mlkl_to_peak_pmlkl_ratio", "adar1_retention_under_cgamp", "avp_protection_plateau",
         "burst_size", "bypass_cleavage_extent", "casp3_to_death_granzyme",
         "cgamp_half_sting_activation", "ciap_recovery_after_depletion", "ciap_versus_xiap_loss",
         "complex_i_peak_time", "cxcl10_ratio_ifn_ii_vs_virus", "cxcl10_residual_ifnar_block",
         "cxcl10_residual_no_stat1", "cxcl8_released_share_4h", "cyld_fold_ifn_ii",
         "dose_shifts_delay", "dose_spares_switch", "effector_switch_duration",
         "flips_synthesis_fold_tnf", "gsdme_fold_ifn_i", "gzmb_to_casp3_delay",
         "ikb_depletion_extent", "ikb_half_depletion_time", "ikb_minimum_time",
         "irf1_peak_time_ifn_ii", "isgf3_peak_time", "mpmlkl_hotspot_accumulation_time",
         "marker_peak_cparp", "mlkl_fold_ifn_ii", "momp_delay_xiap_response",
         "necroptosis_lysis_prevented_late", "nfkb_peak_time_virus", "nfkb_return_after_pulse",
         "peak_assembled_particles", "pmlkl_timecourse_necroptosis", "procasp8_fold_ifn_ii",
         "pstat1_fraction_no_dephosphorylation", "pstat1_fraction_peak", "pstat1_peak_time",
         "ripk1_fraction_in_complex_i", "ripk3_per_ripk1_necrosome", "ros_aikk_fraction_of_tnf",
         "ros_lethal_threshold", "tbid_fraction_at_momp", "time_gzmb_to_momp",
         "time_momp_to_cparp", "time_momp_to_effector_onset", "time_mpmlkl_to_death",
         "time_stimulus_to_acasp3", "time_stimulus_to_active_ripk1",
         "time_stimulus_to_mature_necrosome", "time_stimulus_to_pmlkl", "time_to_aikk_peak",
         "time_to_commitment_viral", "time_to_commitment_granzyme", "time_to_half_anfkb",
         "time_vrna_plateau", "tnf_ec50_ikb", "tnf_pulse_vs_continuous",
         "tnfr1_surface_minimum", "tnfr1_surface_recovery", "zbp1_fold_infection",
         "zna_fold_without_adar1",
     ]),

    # Group G2: 4 parameters, 1 responsive benchmark (extracellular DAMP -> cytosolic ROS steady state)
    (id = "G2",
     params = [
         (:stress, :K50_ros_damp, :stub),
         (:stress, :k_ros_deg, :stub),
         (:stress, :n_ros_damp, :stub),
         (:stress, :s_ros_damp, :stub),
     ],
     rows = ["ros_under_damp_1ug"]),
]

"""The 19 Stage 1 parameters locally insensitive on 1.3-fold screening and subsequently profiled in identifiability and global sensitivity analyses."""
const STAGE1_LOCALLY_FLAT_PARAMETERS = Tuple{Symbol, Symbol, Symbol}[
    (:apoptosis, :k_prot_rec, :frame),
    (:caspase_switch, :k_casp8_flipl_off, :stub),
    (:caspase_switch, :k_casp8_flipl_on, :stub),
    (:caspase_switch, :k_casp8_flips_off, :stub),
    (:caspase_switch, :k_fadd_rec_azbp1, :stub),
    (:necroptosis, :k_ripk1_rec_azbp1, :stub),
    (:necroptosis, :k_snec_seed_azbp1, :stub),
    (:pyroptosis, :K50_gsdme, :stub),
    (:pyroptosis, :k_gsdme_ins, :stub),
    (:pyroptosis, :n_gsdme, :frame),
    (:signaling, :k_amda5_deact, :frame),
    (:signaling, :k_cgamp_deg, :frame),
    (:signaling, :k_mda5_act_vrna, :stub),
    (:signaling, :k_stat1_act_ifnlr, :stub),
    (:stress, :k_gzmb_deg, :stub),
    (:stress, :n_baxbak_ros, :stub),
    (:tnf_nfkb, :k_rripk1_deact, :stub),
    (:virus, :k_vrna_deg_avp, :stub),
    (:virus, :n_vrna_rep, :stub),
]
