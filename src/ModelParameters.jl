# ModelParameters.jl — Parameter registry, geometric/stereological relations,
# admissible bounds (`param_bounds`), and default values (`default_rates`)
# shared across the intracellular (`Intracellular`) and tissue (`Tissue`) scales.

module ModelParameters

export COPIES_PER_UM3_PER_NM, HMGB1_MOLAR_MASS, TNF_MOLAR_MASS,
       CXCL10_MOLAR_MASS, IL12_MOLAR_MASS, IFNG_DIMER_MOLAR_MASS,
       HISTO_SECTION_THICKNESS_UM, NEU_SERIAL_SLICE_HITS, MAC_NUCLEUS_DIAMETER_UM,
       cell_body_volume, sphere_radius, sphere_area, lattice_spacing,
       epithelial_layer_count, cytoplasm_to_interstitial, cell_to_interstitial,
       abercrombie_section_density, neutrophil_section_density,
       apical_clearance_velocity, kon_ace2_derived, virion_clearance_volume,
       tonic_ifn1_nM, tonic_ifn3_nM,
       param_bounds, default_rates, pde_field_properties,
       no_inputs, resting_inputs, merge_nt, validate_rates

# --- Physical conversion constants and stereological reference values ---------

"""Molecules per um^3 at 1 nM concentration (`N_A * 1e-9 mol/L * 1e-15 L/um^3`)."""
const COPIES_PER_UM3_PER_NM = 0.602214076

"""Molar mass of human HMGB1, g/mol (UniProt P09429)."""
const HMGB1_MOLAR_MASS = 24894.0

"""Molar mass of soluble homotrimeric human TNF-alpha, g/mol (`3 * 17350`, UniProt P01375)."""
const TNF_MOLAR_MASS = 52050.0

"""Molar mass of mature human CXCL10 (IP-10), g/mol (UniProt P02778)."""
const CXCL10_MOLAR_MASS = 8700.0

"""Molar mass of heterodimeric human IL-12p70, g/mol."""
const IL12_MOLAR_MASS = 70000.0

"""Molar mass of homodimeric human IFN-gamma, g/mol."""
const IFNG_DIMER_MOLAR_MASS = 34000.0

"""Standard paraffin histological section thickness for mucosal stereology, um."""
const HISTO_SECTION_THICKNESS_UM = 2.0

"""Mean serial 2-um section hits per polymorphonuclear neutrophil."""
const NEU_SERIAL_SLICE_HITS = 3.23

"""Tissue macrophage nuclear diameter for Abercrombie section-density conversion, um."""
const MAC_NUCLEUS_DIAMETER_UM = 8.33

# --- Geometric, compartmental, and stereological relations --------------------

"""Volume of a sphere of radius `R` (um), in um^3."""
cell_body_volume(R::Real) = (4.0 / 3.0) * π * Float64(R)^3

"""Equivalent sphere radius for a cell of volume `V_um3` (um^3), in um."""
sphere_radius(V_um3::Real) = cbrt(3.0 * Float64(V_um3) / (4π))

"""Surface area of a sphere of radius `R_um` (um), in um^2."""
sphere_area(R_um::Real) = 4π * Float64(R_um)^2

"""Cubic epithelial lattice spacing `1 / sqrt(rho_epi_2d)`, in um."""
lattice_spacing(r::NamedTuple = default_rates()) = sqrt(1.0 / Float64(r.mechanics.rho_epi_2d))

"""Number of epithelial cell layers from epithelial thickness and planar cell density."""
epithelial_layer_count(r::NamedTuple = default_rates()) =
    round(Int, Float64(r.mechanics.L_epi) / lattice_spacing(r))

"""
    cytoplasm_to_interstitial(phi) -> Float64

Convert intracellular epithelial concentration (`V_cell = (1 - phi) * V_site`)
to interstitial fluid concentration (`phi * V_site`) via `(1 - phi) / phi`.
"""
cytoplasm_to_interstitial(phi::Real) = (1.0 - Float64(phi)) / Float64(phi)

"""
    cell_to_interstitial(V_cell_um3, V_site_um3, phi) -> Float64

Convert concentration inside a cell of volume `V_cell_um3` to interstitial
fluid concentration in a tissue site of volume `V_site_um3`: `V_cell_um3 / (phi * V_site_um3)`.
"""
cell_to_interstitial(V_cell_um3::Real, V_site_um3::Real, phi::Real) =
    Float64(V_cell_um3) / (Float64(phi) * Float64(V_site_um3))

"""
    abercrombie_section_density(n_per_mm3, diameter_um; section_um = HISTO_SECTION_THICKNESS_UM) -> Float64

Convert volumetric cell density `N_V` (cells/mm^3) to histological section profile
density `N_A = N_V * (T + D)` (cells/mm^2) via Abercrombie's formula.
"""
abercrombie_section_density(n_per_mm3::Real, diameter_um::Real;
                            section_um::Real = HISTO_SECTION_THICKNESS_UM) =
    Float64(n_per_mm3) * (Float64(section_um) + Float64(diameter_um)) * 1.0e-3

"""
    neutrophil_section_density(n_per_mm3; section_um = HISTO_SECTION_THICKNESS_UM, slice_hits = NEU_SERIAL_SLICE_HITS) -> Float64

Convert volumetric neutrophil density (cells/mm^3) to histological section profile
density (cells/mm^2) using empirical serial-section hits per cell.
"""
neutrophil_section_density(n_per_mm3::Real;
                           section_um::Real = HISTO_SECTION_THICKNESS_UM,
                           slice_hits::Real = NEU_SERIAL_SLICE_HITS) =
    Float64(n_per_mm3) * (Float64(section_um) * Float64(slice_hits)) * 1.0e-3

# --- Internal reference values for assembling `default_rates()` ---------------

const _DEFAULT_PHI_POROSITY = 0.162
const _DEFAULT_EPI_SURF_DENSITY = 4.171e-3
const _DEFAULT_LATTICE_SPACING_UM = sqrt(1.0 / _DEFAULT_EPI_SURF_DENSITY)
const _DEFAULT_EPI_THICKNESS_UM = 129.0
const _DEFAULT_SITE_VOL_UM3 = _DEFAULT_LATTICE_SPACING_UM^3
const _DEFAULT_V_EPI_UM3 = _DEFAULT_SITE_VOL_UM3 * (1.0 - _DEFAULT_PHI_POROSITY)
const _DEFAULT_R_EPI_UM = sphere_radius(_DEFAULT_V_EPI_UM3)
const _DEFAULT_A_EPI_UM2 = sphere_area(_DEFAULT_R_EPI_UM)
const _DEFAULT_COPIES_PER_NM = COPIES_PER_UM3_PER_NM * _DEFAULT_V_EPI_UM3

const _DEFAULT_V_NEU_UM3 = 299.0
const _DEFAULT_V_NK_UM3  = 143.8
const _DEFAULT_V_MAC_UM3 = 1470.0

const _DEFAULT_HMGB1_EPI_NM = (8.9e6 / 6.02214076e23) / (_DEFAULT_V_EPI_UM3 * 1e-15) * 1e9
const _DEFAULT_HMGB1_NEU_NM = (1.506664e6 / 6.02214076e23) / (_DEFAULT_V_NEU_UM3 * 1e-15) * 1e9

const _DEFAULT_MAC_TNF_MAX_FG_H = 1.07
const _DEFAULT_MAC_TNF_MAX_NM_H =
    _DEFAULT_MAC_TNF_MAX_FG_H * 1e-15 / TNF_MOLAR_MASS / (_DEFAULT_V_MAC_UM3 * 1e-15) * 1e9
const _DEFAULT_MAC_DAMP_HILL = 2.1
const _DEFAULT_MAC_TNF_SHARE = 0.0186

const _DEFAULT_CCL2_PER_CXCL8 = 0.0291
const _DEFAULT_CXCL8_BASAL_EPI = 18.9
const _DEFAULT_CCL2_BASAL_EPI = 0.30
const _DEFAULT_K_CXCL8_EPI_NFKB = 5.93

const _DEFAULT_IFN_I_K_DEG   = 0.0289
const _DEFAULT_IFN_III_K_DEG = 0.09904
const _DEFAULT_K_IFN1_SEC    = 2.11
const _DEFAULT_IFN3_PER_IFN1 = 17.5
const _DEFAULT_AISGF3_REST_NM = 0.0184442

const _DEFAULT_ACE2_SURF_DENSITY = 1.5
const _DEFAULT_SALIVARY_FLOW_ML_MIN = 0.28
const _DEFAULT_ORAL_AREA_CM2 = 214.7
const _DEFAULT_DIFFUSION_HINDRANCE = 5.7
const _DEFAULT_C_HS_ECM = 25.0
const _DEFAULT_VIRION_D_UM2_H = sqrt(0.012 * 0.17) * 3600.0
const _DEFAULT_CAPTURE_RADIUS_UM = 0.001
const _DEFAULT_ENDOSOME_EXIT = 2.281

# --- Tonic interferon steady-state balance and Berg-Purcell virion capture ----

function _ifn_receptor_uptake_params(s_R::Float64, k_on::Float64, k_off::Float64,
                                     k_int::Float64, f_rec::Float64,
                                     k_turn::Float64, k_ci::Float64)
    f_lyso = 1.0 - f_rec
    loss_b = k_turn + f_lyso * k_int
    (k_on <= 0.0 || s_R <= 0.0 || loss_b <= 0.0) && return (0.0, 1.0)
    denom_b = k_off + k_turn + k_int
    k0 = k_turn + f_lyso * k_ci
    K_rec = (k0 * denom_b) / (loss_b * k_on)
    V_rec = s_R * (k_turn + k_int) / loss_b
    return (V_rec, K_rec)
end

function _solve_tonic_ifn_nM(q::Float64, kd_cell::Float64, V_rec::Float64, K_rec::Float64)
    q <= 0.0 && return 0.0
    b = kd_cell * K_rec + V_rec - q
    disc = b * b + 4.0 * kd_cell * q * K_rec
    return max(0.0, (-b + sqrt(max(0.0, disc))) / (2.0 * kd_cell))
end

const _DEFAULT_IFN1_UPTAKE_VK = let
    s_R = 0.173 * sqrt(0.396 * 750.0 / _DEFAULT_COPIES_PER_NM)
    k_turn = 0.173 / sqrt(1.443 * 1.266)
    _ifn_receptor_uptake_params(s_R, 180.0, 18.0, 2.808, 0.0, k_turn, 0.173 - k_turn)
end

const _DEFAULT_IFN3_UPTAKE_VK = let
    s_R = 1.0507 * 500.0 / _DEFAULT_COPIES_PER_NM
    k_on = 2.13e4 * 3600.0 / 1.0e9
    _ifn_receptor_uptake_params(s_R, k_on, k_on * 15.7, 9.951, 0.43, 1.0507, 0.0)
end

const _DEFAULT_Q_BASAL_IFN1_NM_H = let C = 0.0019,
    kd = _DEFAULT_IFN_I_K_DEG * _DEFAULT_PHI_POROSITY / (1.0 - _DEFAULT_PHI_POROSITY),
    (V_rec, K_rec) = _DEFAULT_IFN1_UPTAKE_VK
    kd * C + V_rec * C / (K_rec + C)
end

const _DEFAULT_Q_BASAL_IFN3_NM_H = let C = 0.0135,
    kd = _DEFAULT_IFN_III_K_DEG * _DEFAULT_PHI_POROSITY / (1.0 - _DEFAULT_PHI_POROSITY),
    (V_rec, K_rec) = _DEFAULT_IFN3_UPTAKE_VK
    kd * C + V_rec * C / (K_rec + C)
end

"""
    tonic_ifn1_nM(r = default_rates()) -> Float64

Resting epithelial interstitial `IFN_I` concentration (nM) balancing constitutive
secretion `s_ifn_i_epi_basal`, extracellular decay `k_ifn_i_deg`, and `IFNAR` uptake.
"""
function tonic_ifn1_nM(r::NamedTuple = default_rates())
    sig = r.signaling
    V_rec, K_rec = _ifn_receptor_uptake_params(
        Float64(sig.s_ifnar_basal), Float64(sig.k_ifnar_on), Float64(sig.k_ifnar_off),
        Float64(sig.k_ifnar_int), 0.0,
        Float64(sig.k_ifnar_deg), Float64(sig.k_ifnar_ci))
    phi = Float64(r.mechanics.f_porosity)
    kd = Float64(r.extracellular.k_ifn_i_deg) * phi / (1.0 - phi)
    return _solve_tonic_ifn_nM(Float64(r.epithelium.s_ifn_i_epi_basal), kd, V_rec, K_rec)
end

"""
    tonic_ifn3_nM(r = default_rates()) -> Float64

Resting epithelial interstitial `IFN_III` concentration (nM) balancing constitutive
secretion `s_ifn_iii_epi_basal`, extracellular decay `k_ifn_iii_deg`, and `IFNLR` uptake.
"""
function tonic_ifn3_nM(r::NamedTuple = default_rates())
    sig = r.signaling
    V_rec, K_rec = _ifn_receptor_uptake_params(
        Float64(sig.s_ifnlr_basal), Float64(sig.k_ifnlr_on), Float64(sig.k_ifnlr_off),
        Float64(sig.k_ifnlr_int), Float64(sig.f_ifnlr_rec),
        Float64(sig.k_ifnlr_deg), 0.0)
    phi = Float64(r.mechanics.f_porosity)
    kd = Float64(r.extracellular.k_ifn_iii_deg) * phi / (1.0 - phi)
    return _solve_tonic_ifn_nM(Float64(r.epithelium.s_ifn_iii_epi_basal), kd, V_rec, K_rec)
end

"""
    apical_clearance_velocity(; flow_ml_min, area_cm2) -> Float64

Apical salivary washout mass-transfer velocity (um/h) computed from whole-mouth
salivary flow rate and oral mucosal surface area.
"""
function apical_clearance_velocity(; flow_ml_min::Float64 = _DEFAULT_SALIVARY_FLOW_ML_MIN,
                                     area_cm2::Float64 = _DEFAULT_ORAL_AREA_CM2)
    return flow_ml_min / area_cm2 * 1.0e4 * 60.0
end

"""
    virion_clearance_volume(; D_virion, a, N, s) -> Float64

Diffusion-limited fluid volume cleared of virions per cell per hour under the
Berg-Purcell capture law (`4pi * D * a * Ns / (Ns + pi * a)`), in um^3/h.
"""
function virion_clearance_volume(; D_virion::Float64 = _DEFAULT_VIRION_D_UM2_H,
                                   a::Float64 = _DEFAULT_R_EPI_UM,
                                   N::Float64 = _DEFAULT_ACE2_SURF_DENSITY * _DEFAULT_A_EPI_UM2,
                                   s::Float64 = _DEFAULT_CAPTURE_RADIUS_UM)
    return 4π * D_virion * a * (N * s) / (N * s + π * a)
end

"""
    kon_ace2_derived(; D_virion, a, N, s, phi) -> Float64
    kon_ace2_derived(r::NamedTuple) -> Float64

Effective virion association rate per surface ACE2 receptor (nM^-1 h^-1) derived
from the Berg-Purcell capture rate (`virion_clearance_volume`).
"""
function kon_ace2_derived(; D_virion::Float64 = _DEFAULT_VIRION_D_UM2_H,
                            a::Float64 = _DEFAULT_R_EPI_UM,
                            N::Float64 = _DEFAULT_ACE2_SURF_DENSITY * _DEFAULT_A_EPI_UM2,
                            s::Float64 = _DEFAULT_CAPTURE_RADIUS_UM,
                            phi::Float64 = _DEFAULT_PHI_POROSITY)
    k = virion_clearance_volume(; D_virion, a, N, s)
    return k * COPIES_PER_UM3_PER_NM * phi / N
end

function kon_ace2_derived(r::NamedTuple)
    r_epi = sphere_radius(r.epithelium.V_epi)
    area  = sphere_area(r_epi)
    return kon_ace2_derived(; D_virion = Float64(r.extracellular.D_v),
                              a = r_epi,
                              N = Float64(r.virus.rho_ace2_surf) * area,
                              s = Float64(r.virus.R_ace2_capture),
                              phi = Float64(r.mechanics.f_porosity))
end

# --- Admissible parameter bounds ----------------------------------------------

"""
    param_bounds()

Admissible physiological and numerical bounds for model parameters checked by `validate_rates`.
"""
function param_bounds()
    return (
        virus = (
            rho_ace2_surf = (0.1, 20.0),
            R_ace2_capture = (1.0e-4, 0.05),
            s_ace2_basal = (0.0, 1.0e5),
            k_ace2_deg = (0.05, 2.0),
            k_ace2_on = (0.001, 100.0),
            k_ace2_off = (0.005, 300.0),
            k_ace2_int = (0.02, 20.0),
            k_ace2_ci = (0.0, 5.0),
            f_ace2_rec = (0.0, 1.0),
            f_vir_entry = (1.0e-4, 1.0),
            k_vrna_rep = (0.03, 3.0),
            Kcap_vrna = (10.0, 1.0e8),
            K50_vrna_rep = (0.1, 10.0),
            n_vrna_rep = (2, 6),
            K50_vrna_inhib_avp = (0.01, 1.0e5),
            k_vrna_deg = (0.01, 1.0),
            k_vrna_deg_avp = (0.0, 1.5),
            k_vir_asm = (1.0e-3, 1.0),
            k_vir_exp = (0.01, 5.0),
            f_vir_inf = (0.02, 1.0),
        ),
        signaling = (
            k_endo_exit = (1.5, 60.0),
            s_ifnar_basal = (0.0, 10.0),
            k_ifnar_deg = (0.004, 0.50),
            k_ifnar_on = (0.1, 500.0),
            k_ifnar_off = (0.05, 200.0),
            k_ifnar_int = (0.01, 20.0),
            k_ifnar_ci = (0.0, 5.0),
            s_ifngr_basal = (0.0, 10.0),
            k_ifngr_deg = (0.004, 0.50),
            k_ifngr_on = (0.1, 500.0),
            k_ifngr_off = (0.05, 200.0),
            k_ifngr_int = (0.01, 20.0),
            k_ifngr_ci = (0.0, 5.0),
            f_ifngr_rec = (0.0, 1.0),
            s_ifnlr_basal = (0.0, 10.0),
            k_ifnlr_deg = (0.004, 10.0),
            k_ifnlr_on = (0.01, 500.0),
            k_ifnlr_off = (0.05, 200.0),
            k_ifnlr_int = (0.01, 50.0),
            f_ifnlr_rec = (0.0, 1.0),
            s_stat1_basal = (0.0, 200.0),
            k_stat1_deg = (0.01, 0.5),
            k_stat1_act_ifngr = (0.1, 60.0),
            k_stat1_act_ifnar = (0.1, 10.0),
            k_stat1_act_ifnlr = (0.1, 10.0),
            k_pstat1_deact = (0.24, 6.0),
            s_stat2_basal = (0.0, 50.0),
            k_stat2_deg = (0.01, 0.5),
            k_stat2_act_ifnar = (0.1, 10.0),
            k_stat2_act_ifnlr = (0.1, 10.0),
            k_pstat2_deact = (3.4, 6.0),
            k_isgf3_asm = (0.05, 5.0),
            k_isgf3_dis = (1.39, 4.16),
            K50_isgf3_inhib_vrna = (1.0e2, 1.0e7),
            s_irf1_basal = (0.0, 5.0),
            k_irf1_syn_pstat1 = (0.001, 50.0),
            k_irf1_deg = (0.5, 2.1),
            k_cyld_syn_irf1 = (0.016, 10.0),
            k_procasp8_syn_irf1 = (0.016, 10.0),
            k_mlkl_syn_irf1 = (0.0, 60.0),
            k_zbp1_syn_isgf3 = (0.0005, 50.0),
            k_zbp1_syn_irf1 = (0.016, 2.0),
            k_gsdme_syn_isgf3 = (0.0, 2000.0),
            k_gsdme_syn_irf1 = (0.0, 2000.0),
            k_avp_syn_isgf3 = (0.0005, 50.0),
            k_avp_syn_irf1 = (0.0, 0.3),
            k_avp_deg = (0.001, 0.014),
            s_adar1_basal = (0.0, 10.0),
            k_adar1_syn_isgf3 = (0.01, 1000.0),
            k_adar1_deg = (0.004, 0.10),
            k_adar1_deg_asting = (0.01, 0.3),
            k_cgamp_imp = (0.01, 0.25),
            k_cgamp_syn_vrna = (0.0, 1.0),
            k_cgamp_deg = (0.0, 0.035),
            s_sting_basal = (0.0, 10.0),
            k_sting_deg = (0.006, 0.15),
            k_sting_act_cgamp = (0.05, 5.0),
            k_asting_deg = (0.1, 1.0),
            k_ikk_act_asting = (0.0, 10.0),
            k_mda5_syn_isgf3 = (0.0, 500.0),
            k_mda5_deg = (0.006, 0.30),
            k_mda5_act_vrna = (0.0, 1.0),
            k_amda5_deact = (0.1, 1.0),
        ),
        tnf_nfkb = (
            s_tnfr1_basal = (0.0, 10.0),
            k_tnfr1_deg = (0.006, 2.0),
            k_tnfr1_on = (0.15, 200.0),
            k_tnfr1_off = (0.05, 5.0),
            k_tnfr1_int = (0.01, 20.0),
            k_tnfr1_ci = (0.0, 5.0),
            f_tnfr1_rec = (0.0, 1.0),
            s_ripk1_basal = (0.0, 25.0),
            k_ripk1_deg = (0.004, 0.10),
            k_ripk1_rec_tnfr1 = (0.01, 10.0),
            k_ripk1_ub_ciap = (0.05, 20.0),
            k_ripk1_deub_cyld = (0.000396, 2.0),
            k_ripk1_rel_c1 = (0.14, 15.0),
            k_c1_dis = (0.1, 5.0),
            k_c1_ub_dis = (0.1, 5.0),
            k_rripk1_deact = (0.1, 2.5),
            s_ciap_basal = (0.0, 10),
            k_ciap_syn_nfkb = (0.01, 2.0),
            k_ciap_deg = (0.006, 0.3),
            s_cyld_basal = (0.0, 10.0),
            k_cyld_deg = (0.004, 0.10),
            s_ikk_basal = (0.0, 20.0),
            k_ikk_deg = (0.01, 0.5),
            k_ikk_act_c1 = (0.05, 100.0),
            k_aikk_deact = (0.14, 60.0),
            s_ikb_basal = (0.0, 90.72),
            k_ikb_syn_nfkb = (0.1, 50.0),
            k_ikb_deg = (0.2, 20.0),
            k_ikb_bound_deg = (0.001, 1.0),
            s_nfkb_basal = (0.0, 50.0),
            k_nfkb_deg = (0.01, 0.5),
            k_ikb_nfkb_on = (0.1, 30.0),
            k_ikb_nfkb_off = (0.04, 1.0),
            k_nfkb_act_aikk = (0.15, 15.0),
            k_nfkb_recap_ikb = (0.1, 10.0),
            k_flipl_syn_nfkb = (0.0001, 0.25),
            k_flips_syn_nfkb = (0.01, 0.25),
        ),
        caspase_switch = (
            s_fadd_basal = (0.0, 20.0),
            k_fadd_deg = (0.01, 0.5),
            k_fadd_rec_rripk1 = (0.03, 3.0),
            k_fadd_rec_azbp1 = (0.0, 3.0),
            k_ripk1_fadd_dis = (0.14, 3.5),
            s_procasp8_basal = (0.0, 200.0),
            k_procasp8_deg = (0.004, 0.10),
            k_acasp8_deg = (1.0, 12.0),
            s_flipl_basal = (0.0, 10),
            k_flipl_deg = (0.25, 0.8),
            s_flips_basal = (0.0, 10.0),
            k_flips_deg = (0.4, 1.2),
            k_casp8_plat_on = (0.00025, 0.1),
            k_casp8_act = (0.2, 5.0),
            k_casp8_flipl_on = (0.00025, 0.2),
            k_casp8_flipl_off = (0.14, 3.5),
            k_casp8_flips_on = (0.00025, 0.2),
            k_casp8_flips_off = (0.14, 3.5),
            k_ripk1_cleav_acasp8 = (0.0, 5.0),
            k_ripk1_cleav_flipl = (0.0, 2.0),
            k_ripk3_cleav_acasp8 = (0.0, 5.0),
            k_ripk3_cleav_flipl = (0.0, 2.0),
        ),
        necroptosis = (
            k_zna_syn_vrna = (1.0e-8, 0.05),
            k_zna_deg = (0.07, 3.0),
            k_zna_edit_adar1 = (0.005, 0.5),
            k_zbp1_deg = (0.006, 0.15),
            k_zbp1_act_zna = (0.01, 1.0),
            k_ripk1_rec_azbp1 = (0.01, 1.0),
            s_ripk3_basal = (0.0, 60.0),
            k_ripk3_deg = (0.004, 0.10),
            k_snec_seed_azbp1 = (0.001, 1.0),
            k_snec_seed_rripk1 = (0.005, 2.0),
            k_anec_act = (1.0e-5, 1.0),
            N_ripk3_anec = (1.0, 4.0),
            k_anec_dis = (0.04, 7.0),
            s_mlkl_basal = (0.0, 50.0),
            k_mlkl_deg = (0.004, 0.10),
            k_mlkl_act_anec = (0.02, 6.0),
            k_pmlkl_ins = (0.02, 3.5),
            K50_mlkl = (0.1, 20.0),
            n_mlkl = (2, 6),
            k_mpmlkl_deg = (0.005, 0.5),
            N_mlkl_pore = (2.0, 16.0),
            A_mlkl_pore = (1.0, 20.0),
        ),
        apoptosis = (
            s_bid_basal = (0.0, 10),
            k_bid_deg = (0.006, 0.15),
            k_bid_cleav_acasp8 = (0.001, 20.0),
            k_bid_cleav_flipl = (0.0, 20.0),
            k_tbid_deg = (0.07, 50.0),
            s_baxbak_basal = (0.0, 50.0),
            k_baxbak_deg = (0.01, 0.5),
            k_baxbak_act_tbid = (0.015, 15.0),
            k_abaxbak_deact = (0.002, 1.0),
            K50_momp = (0.005, 50.0),
            n_momp = (2, 6),
            s_casp9_basal = (0.0, 50.0),
            k_casp9_deg = (0.004, 0.10),
            k_casp9_act_momp = (0.02, 500.0),
            k_acasp9_deg = (0.14, 20.0),
            s_casp3_basal = (0.0, 150.0),
            k_casp3_deg = (0.004, 0.10),
            k_casp3_act_acasp9 = (0.0005, 2.0),
            k_casp3_cleav_acasp8 = (0.0, 1.0),
            k_casp3_cleav_flipl = (0.0, 1.0),
            k_acasp3_deg = (0.02, 5.0),
            s_xiap_basal = (0.0, 20.0),
            k_xiap_deg = (0.004, 0.10),
            k_xiap_casp3_on = (0.0, 1.0e5),
            k_xiap_casp9_on = (0.0, 1.0e5),
            k_xiap_casp_off = (0.01, 200.0),
            k_xiap_deg_momp = (0.0, 1.0e4),
            s_parp_basal = (0.0, 300.0),
            k_parp_deg = (0.004, 0.10),
            k_parp_cleav_acasp3 = (0.015, 1.5),
            k_cparp_deg = (0.005, 2.5),
            k_prot_cleav_acasp3 = (0.001, 2.0),
            k_prot_rec = (0.004, 0.5),
        ),
        pyroptosis = (
            s_gsdme_basal = (0.0, 200.0),
            k_gsdme_deg = (0.004, 0.5),
            k_gsdme_cleav_acasp3 = (0.0005, 0.005),
            k_gsdme_ins = (0.02, 3.5),
            K50_gsdme = (0.05, 10.0),
            n_gsdme = (2, 6),
            k_mgsdme_deg = (0.005, 0.5),
            N_gsdme_pore = (20.0, 40.0),
            A_gsdme_pore = (100.0, 500.0),
        ),
        stress = (
            s_ros_damp = (0.0, 1.0e8),
            K50_ros_damp = (0.5, 500.0),
            n_ros_damp = (2, 6),
            k_ros_deg = (0.1, 1.0e5),
            k_ikk_act_ros = (0.0, 5.0),
            k_baxbak_act_ros = (0.0, 5.0),
            K50_baxbak_ros = (0.05, 5000.0),
            n_baxbak_ros = (2, 6),
            k_gzmb_deg = (0.005, 10.0),
            k_bid_cleav_gzmb = (0.0, 5.0),
            k_casp3_cleav_gzmb = (0.0, 5.0),
            k_mem_rec = (0.1, 20.0),
            theta_mem_crit = (1.0e-6, 1.0e-3),
        ),
        epithelium = (
            V_epi = (500.0, 1.0e4),
            f_epi_ace2 = (0.0, 0.5),
            m_epi_momp_spread = (0.0, 1.5),
            k_cgamp_gj = (0.0, 5.0),
            s_ifn_i_epi_basal = (0.0, 10.0),
            s_ifn_iii_epi_basal = (0.0, 10.0),
            k_ifn_i_epi_sec = (0.0, 50.0),
            k_ifn_iii_epi_sec = (0.0, 50.0),
            s_ccl2_epi_basal = (0.0, 100.0),
            s_cxcl8_epi_basal = (0.0, 1000.0),
            k_ccl2_epi_sec_nfkb = (0.0, 200.0),
            k_cxcl8_epi_sec_nfkb = (0.0, 200.0),
            k_ccl2_epi_rel = (0.01, 100.0),
            k_cxcl8_epi_rel = (0.01, 100.0),
            k_cxcl10_epi_sec_isgf3 = (0.0, 200.0),
            k_cxcl10_epi_sec_irf1 = (0.0, 200.0),
            k_cxcl10_epi_sec_amda5 = (0.0, 400.0),
            k_cxcl10_epi_sec_nfkb = (0.0, 200.0),
            k_cxcl10_coop_nfkb = (0.0, 100.0),
            k_damp_epi_sec_ros = (0.0, 10.0),
            K50_damp_sec_ros = (1.0, 1.0e4),
            Q_epi_fms = (0.0, 5.67e5),
            tau_epi_fms_rel = (0.1, 24.0),
            Q_epi_damp = (0.0, 1e6),
            tau_epi_damp_rel = (0.5, 48.0),
            tau_epi_rupture_min = (0.1, 12.0),
            tau_epi_rupture_max = (0.1, 24.0),
            k_corpse_deg = (0.005, 1.0),
        ),
        macrophage = (
            V_mac = (300.0, 5000.0),
            f_mac_res = (0.0, 0.2),
            J_mac_extrav = (0.0, 1.0),
            K50_mac_extrav = (0.01, 100.0),
            tau_mac_half = (0.5, 500.0),
            v_mac_rec = (0.0, 500.0),
            v_mac_rec_act = (0.0, 500.0),
            v_mac_res_act = (0.0, 500.0),
            tau_mac_persist = (0.005, 5.0),
            f_mac_bias = (0.0, 1.0),
            Kd_mac_ccl2 = (0.01, 1.0e3),
            Kd_mac_fms = (1.0, 1.0e6),
            K50_mac_act_damp = (1.0, 5000.0),
            n_mac_act_damp = (0.5, 6.0),
            tau_mac_act = (0.01, 100.0),
            K50_mac_prime_ifn_ii = (0.0001, 100.0),
            m_mac_tnf_prime = (1.0, 50.0),
            tau_mac_prime = (0.01, 100.0),
            s_mac_sec_gain = (0.0, 50000.0),
            m_mac_ccl2_sec = (0.0, 20.0),
            m_mac_tnf_sec = (0.0, 20.0),
            m_mac_il12_sec = (0.0, 20.0),
            m_mac_il18_sec = (0.0, 20.0),
            m_mac_cxcl10_sec = (0.0, 20.0),
            Q_mac_il18 = (0.0, 1.0e4),
            k_phago_uptake = (100.0, 5.0e4),
            k_phago_digest = (10.0, 5.0e3),
            m_mac_spare_mem = (1.5, 12.0),
            tau_mac_effero = (0.0, 120.0),
            m_mac_cxcl8_effero = (0.0, 10.0),
            m_mac_tnf_effero = (0.0, 10.0),
            m_mac_ccl2_effero = (0.0, 10.0),
            u_mac_ifn_ii = (0.0, 1000.0),
            K50_mac_up_ifn_ii = (1.0e-4, 100.0),
            u_mac_ccl2 = (0.0, 1000.0),
            K50_mac_up_ccl2 = (1.0e-4, 100.0),
            u_mac_damp = (0.0, 100000.0),
            K50_mac_up_damp = (1.0, 5000.0),
        ),
        nk = (
            V_nk = (50.0, 1000.0),
            f_nk_res = (0.0, 0.2),
            J_nk_extrav = (0.0, 1.0),
            K50_nk_extrav = (0.01, 100.0),
            tau_nk_half = (0.5, 500.0),
            v_nk_rest = (0.0, 500.0),
            v_nk_act = (0.0, 500.0),
            v_nk_res = (0.0, 500.0),
            v_nk_res_act = (0.0, 500.0),
            tau_nk_persist = (0.005, 5.0),
            f_nk_bias = (0.0, 1.0),
            Kd_nk_cxcl10 = (0.01, 1.0e3),
            k_nk_lic_il12_18 = (0.0, 100.0),
            K50_nk_lic_il12_18 = (0.001, 100.0),
            k_nk_lic_il15 = (0.0, 100.0),
            f_nk_il15_isgf3 = (0.0, 10.0),
            s_ifn_ii_nk_sec = (0.0, 1.0e5),
            Q_nk_gzmb = (0.0, 500.0),
            tau_nk_gzmb_cd = (0.0, 12.0),
            K50_nk_recog_ros = (0.001, 1000.0),
            n_nk_recog_ros = (0.5, 6.0),
            u_nk_il12_18 = (0.0, 10000.0),
            K50_nk_up_il12_18 = (1.0e-4, 100.0),
            u_nk_cxcl10 = (0.0, 100000.0),
        ),
        neutrophil = (
            V_neu = (100.0, 1500.0),
            J_neu_extrav = (0.0, 1.0),
            K50_neu_extrav = (0.01, 100.0),
            tau_neu_half = (0.5, 500.0),
            v_neu_mig = (0.0, 500.0),
            tau_neu_persist = (0.005, 5.0),
            f_neu_bias = (0.0, 1.0),
            Kd_neu_cxcl8 = (0.01, 1.0e3),
            m_neu_spare_mem = (1.5, 12.0),
            s_cxcl8_neu_sec = (0.0, 10000.0),
            Q_neu_fms = (0.0, 50.0),
            K50_neu_net_damp = (0.0, 1000.0),
            n_neu_net_damp = (0.1, 20.0),
            tau_neu_net_floor = (0.0, 24.0),
            tau_neu_net_scale = (0.0, 100.0),
            m_neu_net_spread = (0.1, 20.0),
            tau_neu_vital_min = (0.0, 24.0),
            tau_neu_vital_max = (0.0, 24.0),
            Q_neu_damp = (0.0, 1e6),
            tau_neu_damp_rel = (0.1, 100.0),
            u_neu_cxcl8 = (0.0, 100000.0),
            K50_neu_up_cxcl8 = (1.0e-4, 1000.0),
            u_neu_damp = (0.0, 1000000.0),
            K50_neu_up_damp = (1.0, 5000.0),
        ),
        mechanics = (
            f_porosity = (0.05, 0.5),
            rho_epi_2d = (1.0e-3, 0.02),
            L_epi = (30.0, 400.0),
            L_stroma = (20.0, 600.0),
            k_rep_epi = (0.5, 600.0),
            k_rep_epi_apop = (0.0, 600.0),
            k_rep_mac = (0.5, 100.0),
            k_rep_neu = (0.5, 100.0),
            k_rep_nk = (0.1, 100.0),
            k_adh_epi = (0.0, 50.0),
            k_adh_imm = (0.0, 50.0),
            m_adh_range_epi = (1.0, 2.0),
            m_adh_range_imm = (1.0, 2.0),
            f_adh_epi_imm = (0.0, 1.0),
            f_adh_mac_mac = (0.0, 1.0),
            K50_chemotaxis = (1.0e-5, 1.0),
        ),
        extracellular = (
            m_diff_hindrance = (1.0, 20.0),
            k_apical_clear = (0.0, 1.0e6),
            k_basal_clear = (0.0, 10.0),
            C_hs_ecm = (0.0, 500.0),
            D_v = (10.0, 2000.0),
            D_tnf = (1.0e4, 2.0e6),
            D_ifn_i = (1.0e3, 2.0e6),
            D_ifn_ii = (1.0e4, 2.0e6),
            D_ifn_iii = (1.0e3, 2.0e6),
            D_damp = (1.0e3, 2.0e6),
            D_ccl2 = (100.0, 2.0e6),
            D_cxcl8 = (100.0, 2.0e6),
            D_cxcl10 = (100.0, 2.0e6),
            D_il12_18 = (1.0e3, 2.0e6),
            D_fms = (1.0e5, 5.0e6),
            k_v_deg = (0.0, 10.0),
            k_tnf_deg = (0.0, 10.0),
            k_ifn_i_deg = (0.0, 10.0),
            k_ifn_ii_deg = (0.0, 10.0),
            k_ifn_iii_deg = (0.0, 10.0),
            k_damp_deg = (0.0, 10.0),
            k_ccl2_deg = (0.0, 20.0),
            k_cxcl8_deg = (0.0, 20.0),
            k_cxcl10_deg = (0.0, 20.0),
            k_il12_18_deg = (0.0, 10.0),
            k_fms_deg = (0.0, 50.0),
            f_endo_basal = (0.0, 1.0),
            k_endo_act = (0.01, 10.0),
            K50_endo_tnf = (1.0e-4, 10.0),
            K50_endo_damp = (0.01, 200.0),
            L_saliva_film = (1.0, 200.0),
            D_v_saliva = (10.0, 5.0e4),
            k_pellicle_desq = (0.01, 10.0),
        ),
        numerical = (
            n_mechanics_substeps = (1, 64),
            n_diffusion_substeps = (1, 64),
            theta_cgamp_wake = (1.0e-6, 1.0),
            theta_v_wake = (1.0e-8, 1.0),
            theta_tnf_wake = (1.0e-8, 1.0),
            theta_ifn_ii_wake = (1.0e-8, 1.0),
            theta_damp_wake = (1.0e-6, 10.0),
            m_ifn_wake_tonic = (1.01, 20.0),
            endo_basal_rel_tol = (0.0, 1.0),
            endo_basal_abs_tol = (0.0, 1.0),
            gap_junction_contact_slack = (0.0, 10.0),
            k_boundary = (0.5, 1200.0),
        ),
    )
end

# --- Default parameter values (`default_rates`) -------------------------------

"""
    default_rates()

Baseline fixed and calibrated parameter values across all 14 biophysical modules
plus the `numerical` configuration block.
"""
function default_rates()
    return (
        virus = (
            # ACE2 surface trafficking and Berg-Purcell virion capture
            rho_ace2_surf = _DEFAULT_ACE2_SURF_DENSITY,
            R_ace2_capture = _DEFAULT_CAPTURE_RADIUS_UM,
            s_ace2_basal = _DEFAULT_ACE2_SURF_DENSITY * _DEFAULT_A_EPI_UM2 *
                ((log(2) / 1.5) + 0.25 * _DEFAULT_ENDOSOME_EXIT * (1.0 - 0.43)),
            k_ace2_deg = log(2) / 1.5,
            k_ace2_on = kon_ace2_derived(),
            k_ace2_off = 32.4,
            k_ace2_int = -log(1.0 - 1508.0 / 1692.0) / 0.5,
            k_ace2_ci = 0.25 * _DEFAULT_ENDOSOME_EXIT,
            f_ace2_rec = 0.43,
            f_vir_entry = 0.27,
            # Viral RNA replication, AVP restriction, and virion assembly/export
            k_vrna_rep = 1.415,
            Kcap_vrna = 1.0e7,
            K50_vrna_rep = 1.0,
            n_vrna_rep = 2,
            K50_vrna_inhib_avp = 1.0,
            k_vrna_deg = 0.099,
            k_vrna_deg_avp = 0.02,
            k_vir_asm = 0.0025,
            k_vir_exp = 0.30,
            f_vir_inf = 0.185,
        ),
        signaling = (
            # Shared endosomal exit and IFNAR / IFNGR / IFNLR trafficking
            k_endo_exit = _DEFAULT_ENDOSOME_EXIT,
            s_ifnar_basal = 0.173 * sqrt(0.396 * 750.0 /
                                      (COPIES_PER_UM3_PER_NM * _DEFAULT_V_EPI_UM3)),
            k_ifnar_deg = 0.173 / sqrt(1.443 * 1.266),
            k_ifnar_on = 180.0,
            k_ifnar_off = 18.0,
            k_ifnar_int = 2.808,
            k_ifnar_ci = 0.173 - 0.173 / sqrt(1.443 * 1.266),
            s_ifngr_basal = cbrt(0.347 * 0.231 * 0.1386) * 1.174,
            k_ifngr_deg = cbrt(0.347 * 0.231 * 0.1386) / sqrt(2.069 * 1.426),
            k_ifngr_on = 26.28,
            k_ifngr_off = 18.0,
            k_ifngr_int = 9.24,
            k_ifngr_ci = (cbrt(0.347 * 0.231 * 0.1386) -
                cbrt(0.347 * 0.231 * 0.1386) / sqrt(2.069 * 1.426)) / 0.57,
            f_ifngr_rec = 0.43,
            s_ifnlr_basal = 1.0507 * 500.0 /
                                      (COPIES_PER_UM3_PER_NM * _DEFAULT_V_EPI_UM3),
            k_ifnlr_deg = 1.0507,
            k_ifnlr_on = 2.13e4 * 3600.0 / 1.0e9,
            k_ifnlr_off = (2.13e4 * 3600.0 / 1.0e9) * 15.7,
            k_ifnlr_int = 9.951,
            f_ifnlr_rec = 0.43,
            # JAK-STAT1/STAT2 activation, ISGF3 assembly, and IRF1 induction
            s_stat1_basal = 302.5 * (log(2.0) / 7.58),
            k_stat1_deg = log(2.0) / 7.58,
            k_stat1_act_ifngr = 7.475,
            k_stat1_act_ifnar = 1.0,
            k_stat1_act_ifnlr = 1.0 / 3.0,
            k_pstat1_deact = 1.4336,
            s_stat2_basal = 19.11 * (log(2.0) / 4.12),
            k_stat2_deg = log(2.0) / 4.12,
            k_stat2_act_ifnar = 1.0,
            k_stat2_act_ifnlr = 1.0 / 3.0,
            k_pstat2_deact = 3.4,
            k_isgf3_asm = 0.5,
            k_isgf3_dis = 2.77,
            K50_isgf3_inhib_vrna = 1.0e5,
            s_irf1_basal = 0.8 * 0.19 * (log(2.0) / 1.2),
            k_irf1_syn_pstat1 = 0.2 * 0.19 * (log(2.0) / 1.2) / 1.420589,
            k_irf1_deg = log(2.0) / 1.2,
            # ISGF3- and IRF1-regulated antiviral and cell death effectors
            k_cyld_syn_irf1 = 0.1374 * 6.60 * (log(2.0) / 9.18) / 0.19,
            k_procasp8_syn_irf1 = 0.1374 * 126.0 * (log(2.0) / 12.37) / 0.19,
            k_mlkl_syn_irf1 = 0.1374 * 147.2 * (log(2.0) / 12.67) / 0.19,
            k_zbp1_syn_isgf3 = 0.085 / _DEFAULT_AISGF3_REST_NM,
            k_zbp1_syn_irf1 = 0.92,
            k_gsdme_syn_isgf3 = 245.8 * (log(2.0) / 14.76) / _DEFAULT_AISGF3_REST_NM * 0.04,
            k_gsdme_syn_irf1 = 245.8 * (log(2.0) / 14.76) / 0.19 * 0.10,
            k_avp_syn_isgf3 = 0.00083 / _DEFAULT_AISGF3_REST_NM,
            k_avp_syn_irf1 = (0.0096942 - 0.00083) / 0.19,
            k_avp_deg = 0.012,
            # ADAR1 homeostasis and cytosolic cGAMP-STING / MDA5 sensing
            s_adar1_basal = 0.1 * 15.65 * (log(2.0) / 12.98),
            k_adar1_syn_isgf3 = 0.9 * 15.65 * (log(2.0) / 12.98) / _DEFAULT_AISGF3_REST_NM,
            k_adar1_deg = log(2.0) / 12.98,
            k_adar1_deg_asting = 0.075,
            k_cgamp_imp = 0.085,
            k_cgamp_syn_vrna = 5.0e-4,
            k_cgamp_deg = 0.035,
            s_sting_basal = 7.4 * (log(2.0) / 12.05),
            k_sting_deg = log(2.0) / 12.05,
            k_sting_act_cgamp = 0.5,
            k_asting_deg = 0.35,
            k_ikk_act_asting = 0.0235,
            k_mda5_syn_isgf3 = 1.2596 * (log(2.0) / 3.04) / _DEFAULT_AISGF3_REST_NM,
            k_mda5_deg = log(2.0) / 3.04,
            k_mda5_act_vrna = 0.35 / 1.0e4,
            k_amda5_deact = 0.35,
        ),
        tnf_nfkb = (
            # TNFR1 trafficking, Complex I assembly, and cIAP/CYLD ubiquitination switch
            s_tnfr1_basal = (6800.0 / (COPIES_PER_UM3_PER_NM * _DEFAULT_V_EPI_UM3)) * 0.3466,
            k_tnfr1_deg = 0.3466 - 0.18991 * (1.0 - 0.66),
            k_tnfr1_on = 64.8,
            k_tnfr1_off = 1.26,
            k_tnfr1_int = 5.758,
            k_tnfr1_ci = 0.18991,
            f_tnfr1_rec = 0.66,
            s_ripk1_basal = 84.0 * (log(2.0) / 7.23),
            k_ripk1_deg = log(2.0) / 7.23,
            k_ripk1_rec_tnfr1 = 0.25,
            k_ripk1_ub_ciap = 4.6,
            k_ripk1_deub_cyld = 0.000396,
            k_ripk1_rel_c1 = 3.5,
            k_c1_dis = 4.09,
            k_c1_ub_dis = 1.4,
            k_rripk1_deact = 0.5,
            s_ciap_basal = sqrt(14.58 * 22.0) * (log(2.0) / 4.47),
            k_ciap_syn_nfkb = 1.29,
            k_ciap_deg = log(2.0) / 4.47,
            s_cyld_basal = 0.8626 * 6.60 * (log(2.0) / 9.18),
            k_cyld_deg = log(2.0) / 9.18,
            # IKK-IkBalpha-NF-kB survival feedback and cFLIP transcription
            s_ikk_basal = sqrt(37.97 * 33.47) * (log(2.0) / 13.89),
            k_ikk_deg = log(2.0) / 13.89,
            k_ikk_act_c1 = 17.5,
            k_aikk_deact = 16.0,
            s_ikb_basal = 65.1,
            k_ikb_syn_nfkb = 2.5,
            k_ikb_deg = 2.0e-3 * 3600.0,
            k_ikb_bound_deg = 1.0e-6 * 3600.0,
            s_nfkb_basal = 85.2 * (log(2.0) / 12.18),
            k_nfkb_deg = log(2.0) / 12.18,
            k_ikb_nfkb_on = 11.88,
            k_ikb_nfkb_off = 0.504,
            k_nfkb_act_aikk = 0.338,
            k_nfkb_recap_ikb = 8.28,
            k_flipl_syn_nfkb = 0.00022,
            k_flips_syn_nfkb = 0.0385,
        ),
        caspase_switch = (
            # FADD death platform assembly, CASP8/cFLIP_L/cFLIP_S rheostat, and RIPK1/RIPK3 cleavage
            s_fadd_basal = sqrt(41.42 * 130000.0 / 1867.0) * (log(2.0) / 8.23),
            k_fadd_deg = log(2.0) / 8.23,
            k_fadd_rec_rripk1 = 0.06,
            k_fadd_rec_azbp1 = 0.000145,
            k_ripk1_fadd_dis = 0.80,
            s_procasp8_basal = 0.8626 * 126.0 * (log(2.0) / 12.37),
            k_procasp8_deg = log(2.0) / 12.37,
            k_acasp8_deg = 1.89,
            s_flipl_basal = 0.05392,
            k_flipl_deg = 0.3153,
            s_flips_basal = 0.23387,
            k_flips_deg = 0.8235,
            k_casp8_plat_on = 0.00028,
            k_casp8_act = 0.2,
            k_casp8_flipl_on = 0.0035,
            k_casp8_flipl_off = 0.16,
            k_casp8_flips_on = 0.077,
            k_casp8_flips_off = 0.14,
            k_ripk1_cleav_acasp8 = 0.0022,
            k_ripk1_cleav_flipl = 0.000576,
            k_ripk3_cleav_acasp8 = 0.0022,
            k_ripk3_cleav_flipl = 0.000576,
        ),
        necroptosis = (
            # Z-RNA/ADAR1/ZBP1 sensing, RIPK1-RIPK3 necrosome assembly, and MLKL pore insertion
            k_zna_syn_vrna = 1.8e-7,
            k_zna_deg = 1.08,
            k_zna_edit_adar1 = 0.15,
            k_zbp1_deg = 0.0534,
            k_zbp1_act_zna = 0.0298,
            k_ripk1_rec_azbp1 = 0.5,
            s_ripk3_basal = 245.0 * (log(2.0) / 10.3),
            k_ripk3_deg = log(2.0) / 10.3,
            k_snec_seed_azbp1 = 0.006,
            k_snec_seed_rripk1 = 0.00798,
            k_anec_act = log(0.82 / 0.28) / 2.0 / 245.0,
            N_ripk3_anec = 2.675,
            k_anec_dis = 0.186,
            s_mlkl_basal = 0.8626 * 147.2 * (log(2.0) / 12.67),
            k_mlkl_deg = log(2.0) / 12.67,
            k_mlkl_act_anec = 0.0265,
            k_pmlkl_ins = 2.0995,
            K50_mlkl = 8.3,
            n_mlkl = 2.45,
            k_mpmlkl_deg = 0.0956,
            N_mlkl_pore = 4.0,
            A_mlkl_pore = pi * (4.0 / 2)^2,
        ),
        apoptosis = (
            # BID/BAX/BAK MOMP switch, apoptosome/caspase-9, caspase-3, XIAP, PARP1, and proteolysis
            s_bid_basal = 227.35 * (log(2.0) / 16.43),
            k_bid_deg = log(2.0) / 16.43,
            k_bid_cleav_acasp8 = 0.037,
            k_bid_cleav_flipl = 0.0015,
            k_tbid_deg = 0.65,
            s_baxbak_basal = 261.2 * (log(2.0) / 14.82),
            k_baxbak_deg = log(2.0) / 14.82,
            k_baxbak_act_tbid = 0.36,
            k_abaxbak_deact = 1.0,
            K50_momp = 7.8,
            n_momp = sqrt(2.0 * 3.9),
            s_casp9_basal = 29.35 * (log(2.0) / 9.51),
            k_casp9_deg = log(2.0) / 9.51,
            k_casp9_act_momp = 300.0,
            k_acasp9_deg = 4.16,
            s_casp3_basal = 133.6 * (log(2.0) / 11.35),
            k_casp3_deg = log(2.0) / 11.35,
            k_casp3_act_acasp9 = 0.46,
            k_casp3_cleav_acasp8 = 0.012,
            k_casp3_cleav_flipl = 0.000576,
            k_acasp3_deg = 0.0866,
            s_xiap_basal = 12.4 * (log(2.0) / sqrt(7.30 * 10.43)),
            k_xiap_deg = log(2.0) / sqrt(7.30 * 10.43),
            k_xiap_casp3_on = 9360.0,
            k_xiap_casp9_on = 9360.0,
            k_xiap_casp_off = 8.64,
            k_xiap_deg_momp = 1120.0,
            s_parp_basal = 361.0 * (log(2.0) / 16.44),
            k_parp_deg = log(2.0) / 16.44,
            k_parp_cleav_acasp3 = 0.3,
            k_cparp_deg = 1.85,
            k_prot_cleav_acasp3 = 0.055,
            k_prot_rec = 0.02,
        ),
        pyroptosis = (
            # Caspase-3-mediated GSDME cleavage and plasma membrane pore insertion
            s_gsdme_basal = 245.8 * (log(2.0) / 14.76) * (1.0 - 0.04 - 0.10),
            k_gsdme_deg = log(2.0) / 14.76,
            k_gsdme_cleav_acasp3 = 0.00137,
            k_gsdme_ins = 0.8,
            K50_gsdme = 0.3,
            n_gsdme = 2.4,
            k_mgsdme_deg = 0.3553,
            N_gsdme_pore = 27.5,
            A_gsdme_pore = pi * (18.0 / 2)^2,
        ),
        stress = (
            # DAMP-induced ROS, NK-delivered granzyme B, and plasma membrane repair
            s_ros_damp = 4.0e5,
            K50_ros_damp = 250.0,
            n_ros_damp = 2,
            k_ros_deg = 2500.0,
            k_ikk_act_ros = 1.0e-4,
            k_baxbak_act_ros = 1.6e-7,
            K50_baxbak_ros = 250.0,
            n_baxbak_ros = 6,
            k_gzmb_deg = 0.08,
            k_bid_cleav_gzmb = 0.01908,
            k_casp3_cleav_gzmb = 0.00828,
            k_mem_rec = 0.43,
            theta_mem_crit = 2.573e-4,
        ),
        epithelium = (
            # Epithelial geometry, ACE2/MOMP heterogeneity, gap-junction cGAMP, secretion, and post-death release
            V_epi = _DEFAULT_V_EPI_UM3,
            f_epi_ace2 = 0.4651,
            m_epi_momp_spread = 0.25 * log(22.0 / 3.7),
            k_cgamp_gj = 0.44,
            s_ifn_i_epi_basal = _DEFAULT_Q_BASAL_IFN1_NM_H,
            s_ifn_iii_epi_basal = _DEFAULT_Q_BASAL_IFN3_NM_H,
            k_ifn_i_epi_sec = _DEFAULT_K_IFN1_SEC,
            k_ifn_iii_epi_sec = _DEFAULT_K_IFN1_SEC * _DEFAULT_IFN3_PER_IFN1,
            s_ccl2_epi_basal = _DEFAULT_CCL2_BASAL_EPI,
            s_cxcl8_epi_basal = _DEFAULT_CXCL8_BASAL_EPI,
            k_ccl2_epi_sec_nfkb = _DEFAULT_K_CXCL8_EPI_NFKB * _DEFAULT_CCL2_PER_CXCL8,
            k_cxcl8_epi_sec_nfkb = _DEFAULT_K_CXCL8_EPI_NFKB,
            k_ccl2_epi_rel = 0.64,
            k_cxcl8_epi_rel = 0.64,
            k_cxcl10_epi_sec_isgf3 = 22.0,
            k_cxcl10_epi_sec_irf1 = 4.04,
            k_cxcl10_epi_sec_amda5 = 0.0153,
            k_cxcl10_epi_sec_nfkb = 0.0451,
            k_cxcl10_coop_nfkb = 25.6,
            k_damp_epi_sec_ros = 0.09,
            K50_damp_sec_ros = 88.0,
            Q_epi_fms = 1.408e5,
            tau_epi_fms_rel = 1.5,
            Q_epi_damp = _DEFAULT_HMGB1_EPI_NM,
            tau_epi_damp_rel = 1.82,
            tau_epi_rupture_min = 1.0,
            tau_epi_rupture_max = 3.0,
            tau_epi_sec_nec = ((4.65, 0.200), (9.30, 0.158),
                               (13.95, 0.201), (18.60, 0.140),
                               (23.25, 0.063), (27.90, 0.091),
                               (32.55, 0.072), (37.20, 0.058),
                               (41.85, 0.016)),
            k_corpse_deg = 0.0389,
        ),
        macrophage = (
            # Resident/recruited macrophage pools, chemotaxis, DAMP/IFN-gamma activation, efferocytosis, and uptake
            V_mac = _DEFAULT_V_MAC_UM3,
            f_mac_res = 0.0044,
            J_mac_extrav = 0.0003394,
            K50_mac_extrav = 3.5,
            tau_mac_half = 24.0,
            v_mac_rec = 275.0,
            v_mac_rec_act = 198.0,
            v_mac_res_act = 13.0,
            tau_mac_persist = 0.0211,
            f_mac_bias = 0.17,
            Kd_mac_ccl2 = 1.5,
            Kd_mac_fms = 3470.0,
            K50_mac_act_damp = 20.0,
            n_mac_act_damp = _DEFAULT_MAC_DAMP_HILL,
            tau_mac_act = 6.6,
            K50_mac_prime_ifn_ii = 1.3,
            m_mac_tnf_prime = 2.88,
            tau_mac_prime = 12.0,
            s_mac_sec_gain = _DEFAULT_MAC_TNF_MAX_NM_H / _DEFAULT_MAC_TNF_SHARE,
            m_mac_ccl2_sec = 14.274 * _DEFAULT_MAC_TNF_SHARE,
            m_mac_tnf_sec = _DEFAULT_MAC_TNF_SHARE,
            m_mac_il12_sec = 8.7e-6,
            m_mac_il18_sec = 0.1356 * _DEFAULT_MAC_TNF_SHARE,
            m_mac_cxcl10_sec = 0.194,
            Q_mac_il18 = 37.5,
            k_phago_uptake = 3400.0,
            k_phago_digest = 249.0,
            m_mac_spare_mem = 4.56,
            tau_mac_effero = 24.0,
            m_mac_cxcl8_effero = 0.1,
            m_mac_tnf_effero = 0.5,
            m_mac_ccl2_effero = 1.5,
            u_mac_ifn_ii = 6.8,
            K50_mac_up_ifn_ii = 6.9,
            u_mac_ccl2 = 23.7,
            K50_mac_up_ccl2 = 0.034,
            u_mac_damp = 959.0,
            K50_mac_up_damp = 347.0,
        ),
        nk = (
            # Resident/recruited NK cells, dual-pathway licensing, IFN-gamma secretion, and granzyme B cytotoxicity
            V_nk = _DEFAULT_V_NK_UM3,
            f_nk_res = 0.00137,
            J_nk_extrav = 4.28e-6,
            K50_nk_extrav = 4.0,
            tau_nk_half = 27.8,
            v_nk_rest = 57.0,
            v_nk_act = 312.0,
            v_nk_res = 48.0,
            v_nk_res_act = 86.0,
            tau_nk_persist = 0.0158,
            f_nk_bias = 0.1825,
            Kd_nk_cxcl10 = 0.04,
            k_nk_lic_il12_18 = 2.5,
            K50_nk_lic_il12_18 = 1.0,
            k_nk_lic_il15 = 0.0833,
            f_nk_il15_isgf3 = 0.65,
            s_ifn_ii_nk_sec = 1131.0,
            Q_nk_gzmb = 34.0,
            tau_nk_gzmb_cd = 1.0,
            K50_nk_recog_ros = 300.0,
            n_nk_recog_ros = 1.0,
            N_nk_hits_rest = ((0, 0, 0.75), (1, 2, 0.99), (3, 8, 1.0)),
            N_nk_hits_act = ((0, 0, 0.49), (1, 2, 0.80),
                             (3, 4, 0.944), (5, 7, 1.0)),
            u_nk_il12_18 = 22.3,
            K50_nk_up_il12_18 = 0.45,
            u_nk_cxcl10 = 23.4,
        ),
        neutrophil = (
            # CXCL8-driven extravasation, chemotaxis, autocrine CXCL8 amplification, phagocytosis, and NETosis
            V_neu = _DEFAULT_V_NEU_UM3,
            J_neu_extrav = 0.0005564,
            K50_neu_extrav = 3.2,
            tau_neu_half = 18.4,
            v_neu_mig = 270.0,
            tau_neu_persist = 0.0175,
            f_neu_bias = 0.375,
            Kd_neu_cxcl8 = 1.3,
            m_neu_spare_mem = 2.6,
            s_cxcl8_neu_sec = 227.9,
            Q_neu_fms = 5.0,
            K50_neu_net_damp = 0.745,
            n_neu_net_damp = 1.6,
            tau_neu_net_floor = 0.0833,
            tau_neu_net_scale = 0.727,
            m_neu_net_spread = 2.39,
            tau_neu_vital_min = 1.0,
            tau_neu_vital_max = 4.0,
            Q_neu_damp = _DEFAULT_HMGB1_NEU_NM,
            tau_neu_damp_rel = 8.0,
            u_neu_cxcl8 = 1300.0,
            K50_neu_up_cxcl8 = 4.6,
            u_neu_damp = 7390.0,
            K50_neu_up_damp = 347.0,
        ),
        mechanics = (
            # Tissue porosity, epithelial/stromal architecture, repulsion/adhesion stiffnesses, and chemotaxis
            f_porosity = _DEFAULT_PHI_POROSITY,
            rho_epi_2d = _DEFAULT_EPI_SURF_DENSITY,
            L_epi = _DEFAULT_EPI_THICKNESS_UM,
            L_stroma = 270.0,
            k_rep_epi = 310.0,
            k_rep_epi_apop = 113.0,
            k_rep_mac = 50.0,
            k_rep_neu = 10.3,
            k_rep_nk = 3.2,
            k_adh_epi = 5.6,
            k_adh_imm = 5.6,
            m_adh_range_epi = 1.09,
            m_adh_range_imm = 1.09,
            f_adh_epi_imm = 0.60,
            f_adh_mac_mac = 0.042,
            K50_chemotaxis = 0.002,
        ),
        extracellular = (
            # Effective diffusion, ECM heparan sulfate binding, decay, boundary clearance, and endothelial activation
            m_diff_hindrance = _DEFAULT_DIFFUSION_HINDRANCE,
            k_apical_clear = apical_clearance_velocity(),
            k_basal_clear = 0.168,
            C_hs_ecm = _DEFAULT_C_HS_ECM,
            D_v = _DEFAULT_VIRION_D_UM2_H,
            D_tnf = 110.0 * 3600,
            D_ifn_i = 180.0 / _DEFAULT_DIFFUSION_HINDRANCE * 3600,
            D_ifn_ii = 106.0 * 3600,
            D_ifn_iii = 180.0 / _DEFAULT_DIFFUSION_HINDRANCE * 3600,
            D_damp = 73.0 / _DEFAULT_DIFFUSION_HINDRANCE * 3600,
            D_ccl2 = (141.5 / _DEFAULT_DIFFUSION_HINDRANCE * 3600) / (1.0 + _DEFAULT_C_HS_ECM / 0.070),
            D_cxcl8 = (111.0 / _DEFAULT_DIFFUSION_HINDRANCE * 3600) / (1.0 + _DEFAULT_C_HS_ECM / 2.5),
            D_cxcl10 = (111.0 / _DEFAULT_DIFFUSION_HINDRANCE * 3600) / 2.093,
            D_il12_18 = 68.0 / _DEFAULT_DIFFUSION_HINDRANCE * 3600,
            D_fms = 434.0 * 3600,
            k_v_deg = 0.2236,
            k_tnf_deg = 0.030274,
            k_ifn_i_deg = _DEFAULT_IFN_I_K_DEG,
            k_ifn_ii_deg = 0.001356,
            k_ifn_iii_deg = _DEFAULT_IFN_III_K_DEG,
            k_damp_deg = 0.0648,
            k_ccl2_deg = 0.0096,
            k_cxcl8_deg = 0.174,
            k_cxcl10_deg = 0.81,
            k_il12_18_deg = 0.019,
            k_fms_deg = 2.9706,
            f_endo_basal = 0.20,
            k_endo_act = 0.45,
            K50_endo_tnf = 0.02,
            K50_endo_damp = 4.0,
            L_saliva_film = 29.7,
            D_v_saliva = 0.60 * 2.0 * 3600.0,
            k_pellicle_desq = 1.0 / 2.7,
        ),
        numerical = (
            n_mechanics_substeps = 32,
            n_diffusion_substeps = 16,
            theta_cgamp_wake = 1.0e-3,
            theta_v_wake = 1.0e-4,
            theta_tnf_wake = 1.0e-4,
            theta_ifn_ii_wake = 1.0e-4,
            theta_damp_wake = 1.0e-2,
            m_ifn_wake_tonic = 2.0,
            endo_basal_rel_tol = 1.0e-4,
            endo_basal_abs_tol = 1.0e-5,
            gap_junction_contact_slack = 2.0,
            k_boundary = 620.0,
            L_domain = (800.0, 800.0, 400.0),
        ),
    )
end

# --- Extracellular PDE field properties and parameter utilities ---------------

"""
    pde_field_properties(ex = default_rates().extracellular)

Return `(D, k_deg)` pairs (um^2/h and h^-1) for all 11 diffusible extracellular fields,
accounting for variations in `m_diff_hindrance` and ECM heparan sulfate (`C_hs_ecm`).
"""
function pde_field_properties(ex::NamedTuple = default_rates().extracellular)
    h_scale = ex.m_diff_hindrance == _DEFAULT_DIFFUSION_HINDRANCE ? 1.0 :
              _DEFAULT_DIFFUSION_HINDRANCE / ex.m_diff_hindrance
    d_h(d) = h_scale == 1.0 ? d : d * h_scale

    hs_ccl2 = ex.C_hs_ecm == _DEFAULT_C_HS_ECM ? 1.0 :
              (1.0 + _DEFAULT_C_HS_ECM / 0.070) / (1.0 + ex.C_hs_ecm / 0.070)
    hs_cxcl8 = ex.C_hs_ecm == _DEFAULT_C_HS_ECM ? 1.0 :
               (1.0 + _DEFAULT_C_HS_ECM / 2.5) / (1.0 + ex.C_hs_ecm / 2.5)
    hs_cxcl10 = ex.C_hs_ecm == _DEFAULT_C_HS_ECM ? 1.0 :
                4.5 / (1.0 + ex.C_hs_ecm * (3.5 / _DEFAULT_C_HS_ECM))

    return (
        V       = (D = ex.D_v,                            k_deg = ex.k_v_deg),
        TNF     = (D = ex.D_tnf,                          k_deg = ex.k_tnf_deg),
        IFN_I   = (D = d_h(ex.D_ifn_i),                   k_deg = ex.k_ifn_i_deg),
        IFN_III = (D = d_h(ex.D_ifn_iii),                 k_deg = ex.k_ifn_iii_deg),
        IFN_II  = (D = ex.D_ifn_ii,                       k_deg = ex.k_ifn_ii_deg),
        DAMP    = (D = d_h(ex.D_damp),                    k_deg = ex.k_damp_deg),
        CCL2    = (D = d_h(ex.D_ccl2) * hs_ccl2,          k_deg = ex.k_ccl2_deg),
        CXCL10  = (D = d_h(ex.D_cxcl10) * hs_cxcl10,      k_deg = ex.k_cxcl10_deg),
        CXCL8   = (D = d_h(ex.D_cxcl8) * hs_cxcl8,        k_deg = ex.k_cxcl8_deg),
        IL12_18 = (D = d_h(ex.D_il12_18),                 k_deg = ex.k_il12_18_deg),
        FMS     = (D = ex.D_fms,                          k_deg = ex.k_fms_deg),
    )
end

"""Zero extracellular ligand and juxtacrine inputs for an isolated epithelial cell."""
no_inputs() = (V = 0.0, TNF = 0.0, IFN_I = 0.0, IFN_II = 0.0, IFN_III = 0.0,
               cGAMP = 0.0, DAMP = 0.0)

"""Homeostatic tonic interferon inputs of the resting epithelial sheet."""
resting_inputs(r::NamedTuple = default_rates()) =
    merge(no_inputs(), (IFN_I = tonic_ifn1_nM(r), IFN_III = tonic_ifn3_nM(r)))

"""
    merge_nt(base, patch)

Recursively overlay nested `NamedTuple` `patch` onto `base`, throwing `ArgumentError`
on unknown keys.
"""
function merge_nt(base::NamedTuple, patch::NamedTuple)
    out = base
    for k in keys(patch)
        v = getfield(patch, k)
        haskey(base, k) || throw(ArgumentError("unknown parameter: $k"))
        b = getfield(base, k)
        out = merge(out, NamedTuple{(k,)}((b isa NamedTuple && v isa NamedTuple ? merge_nt(b, v) : v,)))
    end
    return out
end

"""Validate that all numeric parameters in `rates` lie within `param_bounds()`."""
function validate_rates(rates::NamedTuple, bounds::NamedTuple = param_bounds())
    bad = String[]
    for grp in keys(bounds)
        haskey(rates, grp) || continue
        rg, bg = getfield(rates, grp), getfield(bounds, grp)
        for k in keys(bg)
            haskey(rg, k) || continue
            v = getfield(rg, k)
            lo, hi = getfield(bg, k)
            (lo <= v <= hi) || push!(bad, "$grp.$k = $v outside [$lo, $hi]")
        end
    end
    isempty(bad) || throw(ArgumentError("parameters outside admissible bounds:\n  " * join(bad, "\n  ")))
    return nothing
end

end # module ModelParameters
