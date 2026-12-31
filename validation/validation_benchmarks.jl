# Held-out independent validation benchmarks (`role = :valid`) organized by
# Manuscript Validation Scenarios V1 through V6 (39 quantitative intervals +
# 3D mucosal interstitial diagnostic readouts), evaluated with all parameters frozen.

if !isdefined(@__MODULE__, :Expected)
    include(joinpath(@__DIR__, "benchmark_common.jl"))
end
if !isdefined(@__MODULE__, :INTRACELLULAR_PROTOCOLS)
    include(joinpath(@__DIR__, "protocols_intracellular.jl"))
end
if !isdefined(@__MODULE__, :SPATIAL_PROTOCOLS)
    include(joinpath(@__DIR__, "protocols_spatial.jl"))
end

const VALIDATION_QUANTITATIVE_BENCHMARKS = Obs[

    # ==========================================================================
    # Scenario V1: Three-dimensional infected human mucosa (14 benchmarks)
    # ==========================================================================

    Obs("peak_v_time",
        "V1: 3D mucosal infection and immune infiltration",
        [:tissue_3d], "h",
        r -> r[:tissue_3d].v_mean_peak_t,
        span(72.0, 148.0, "EV812, EV813";
             note = "Time from focal inoculation to peak domain-averaged extracellular viral concentration");
        role = :valid, scenario = "V1", scale = :spatial,
        label = "Time to peak viral load"),

    Obs("permissiveness_classes",
        "V1: 3D mucosal infection and immune infiltration",
        [:tissue_3d], "%",
        r -> r[:tissue_3d].perm_low,
        point(60.0, "EV029, EV030, EV031, EV032"; factor = 1.6,
              note = "Peak percentage of live vRNA-positive epithelial cells restricted to <100 copies/cell by paracrine IFN (24-72 h)");
        role = :valid, scenario = "V1", scale = :spatial,
        label = "Interferon-restricted infected share"),

    Obs("p_infected_given_necroptosis",
        "V1: 3D mucosal infection and immune infiltration",
        [:tissue_3d], "fraction",
        r -> r[:tissue_3d].p_inf_necro,
        span(0.80, 1.00, "EV298, EV299";
             note = "Fraction of necroptotic epithelial cells carrying productive viral load (vRNA >= K50_vrna_rep) at commitment");
        role = :valid, scenario = "V1", scale = :spatial,
        label = "Infected fraction in necroptosis"),

    Obs("p_infected_given_apoptosis",
        "V1: 3D mucosal infection and immune infiltration",
        [:tissue_3d], "fraction",
        r -> r[:tissue_3d].p_inf_apo,
        span(0.0, 0.60, "EV364, EV365";
             note = "Fraction of apoptotic epithelial cells carrying productive viral load at commitment (predominantly uninfected bystanders)");
        role = :valid, scenario = "V1", scale = :spatial,
        label = "Infected fraction in apoptosis"),

    Obs("damp_inflamed_tissue",
        "V1: 3D mucosal infection and immune infiltration",
        [:tissue_3d], "nM",
        r -> r[:tissue_3d].peak_val[:DAMP],
        span(72.3, 417.8, "EV794";
             note = "Peak interstitial HMGB1/DAMP concentration within the inflamed mucosal lesion");
        role = :valid, scenario = "V1", scale = :spatial,
        label = "Peak interstitial DAMP"),

    Obs("ifn_ii_onset_mucosa",
        "V1: 3D mucosal infection and immune infiltration",
        [:tissue_3d], "d",
        r -> r[:tissue_3d].ifng_onset_d,
        span(2.79, 4.53, "EV800";
             note = "Onset of mucosal IFN-gamma secretion upon licensed NK and activated macrophage convergence");
        role = :valid, scenario = "V1", scale = :spatial,
        label = "Mucosal IFN-gamma onset time"),

    Obs("neutrophil_onset_after_insult",
        "V1: 3D mucosal infection and immune infiltration",
        [:acute_mucosal_bolus], "h",
        r -> r[:acute_mucosal_bolus].neu_onset_h,
        span(0.1, 6.0, "EV694";
             note = "Time to first extravasated neutrophil across a 14.6 mm^2 coronal mucosal section after acute bolus challenge");
        role = :valid, scenario = "V1", scale = :spatial,
        label = "Neutrophil arrival (acute bolus)"),

    Obs("neutrophil_peak_time",
        "V1: 3D mucosal infection and immune infiltration",
        [:acute_mucosal_bolus], "h",
        r -> r[:acute_mucosal_bolus].neu_peak_h,
        point(24.0, "EV695"; factor = 2.0,
              note = "Time to peak viable recruited neutrophil count following acute synchronous intranasal inoculation");
        role = :valid, scenario = "V1", scale = :spatial,
        label = "Neutrophil peak time (acute bolus)"),

    Obs("neutrophil_tissue_density",
        "V1: 3D mucosal infection and immune infiltration",
        [:tissue_3d], "cells/mm^2",
        r -> r[:tissue_3d].neu_na_96,
        span(18.5, 178.0, "EV696, EV697, EV698, EV699, EV700";
             note = "Stereological neutrophil density on 2 um histological sections at 96 h");
        role = :valid, scenario = "V1", scale = :spatial,
        label = "Neutrophil section density (96 h)"),

    Obs("macrophage_onset_after_insult",
        "V1: 3D mucosal infection and immune infiltration",
        [:tissue_3d], "h",
        r -> r[:tissue_3d].mac_onset_h,
        span(4.0, 120.0, "EV586, EV587";
             note = "Arrival time of first recruited monocyte-derived macrophage in the infected mucosa");
        role = :valid, scenario = "V1", scale = :spatial,
        label = "Macrophage arrival time"),

    Obs("macrophage_peak_time",
        "V1: 3D mucosal infection and immune infiltration",
        [:tissue_3d], "h",
        r -> r[:tissue_3d].mac_peak_h,
        point(48.0, "EV588"; factor = 2.5,
              note = "Time of maximum recruited macrophage population in the infected mucosa");
        role = :valid, scenario = "V1", scale = :spatial,
        label = "Macrophage peak time"),

    Obs("nk_onset_after_insult",
        "V1: 3D mucosal infection and immune infiltration",
        [:tissue_3d], "h",
        r -> r[:tissue_3d].nk_onset_h,
        span(48.0, 120.0, "EV648, EV649";
             note = "Arrival time of first recruited NK cell in the infected mucosa");
        role = :valid, scenario = "V1", scale = :spatial,
        label = "NK cell arrival time"),

    Obs("nk_peak_time",
        "V1: 3D mucosal infection and immune infiltration",
        [:tissue_3d], "h",
        r -> r[:tissue_3d].nk_peak_h,
        span(72.0, 144.0, "EV650, EV651";
             note = "Time of maximum recruited NK cell population in the infected mucosa");
        role = :valid, scenario = "V1", scale = :spatial,
        label = "NK cell peak time"),

    Obs("immune_arrival_order",
        "V1: 3D mucosal infection and immune infiltration",
        [:tissue_3d], "binary",
        r -> r[:tissue_3d].order_ok,
        span(1.0, 1.0, "EV742";
             note = "Binary ordering indicator equal to 1 when neutrophil arrival precedes both macrophage and NK waves");
        role = :valid, scenario = "V1", scale = :spatial,
        label = "Neutrophil arrival before Mac and NK"),

    # ==========================================================================
    # Scenario V2: Pathway knockouts in infected epithelium (6 benchmarks)
    # ==========================================================================

    Obs("ali_lysis_reduction_mlkl_blockade",
        "V2: Genetic and pharmacological blockades",
        [:ali_mlkl_blockade], "fraction",
        r -> r[:ali_mlkl_blockade].lysis_reduction,
        span(0.52, 0.85, "EV286";
             note = "Fractional reduction in cumulative lysed cells at 144 h under MLKL membrane insertion blockade in polarized ALI sheets");
        role = :valid, scenario = "V2", scale = :spatial,
        label = "Lysis reduction (MLKL blockade)"),

    Obs("ali_viral_shedding_gain_mlkl_blockade",
        "V2: Genetic and pharmacological blockades",
        [:ali_mlkl_blockade], "fold",
        r -> r[:ali_mlkl_blockade].shedding_gain,
        span(3.5, 10.0, "EV018";
             note = "Fold increase in cumulative apical virion shedding over 120 h under MLKL blockade in polarized ALI sheets");
        role = :valid, scenario = "V2", scale = :spatial,
        label = "Apical shedding gain (MLKL blockade)"),

    Obs("ali_viral_load_gain_jak_blockade",
        "V2: Genetic and pharmacological blockades",
        [:ali_jak_blockade], "fold",
        r -> r[:ali_jak_blockade].late_v_gain,
        span(3.5, 25.0, "EV133";
             note = "Fold increase in late (72-96 h) extracellular viral titer during low-MOI spread under JAK1/2 STAT1/2 blockade");
        role = :valid, scenario = "V2", scale = :spatial,
        label = "Viral load gain (JAK1/2 blockade)"),

    Obs("tissue_death_reduction_sting_blockade",
        "V2: Genetic and pharmacological blockades",
        [:tissue_3d, :tissue_3d_sting_inh], "fraction",
        r -> 1.0 - r[:tissue_3d_sting_inh].n_dead / max(r[:tissue_3d].n_dead, 1),
        span(0.50, 0.93, "EV152, EV153";
             note = "Fractional reduction in cumulative 3D mucosal cell deaths at 120 h under pharmacological STING blockade");
        role = :valid, scenario = "V2", scale = :spatial,
        label = "3D cell death reduction (STING blockade)"),

    Obs("nk_depletion_fraction",
        "V2: Genetic and pharmacological blockades",
        [:nk_il15_loss], "fraction",
        r -> r[:nk_il15_loss].loss_frac,
        span(0.75, 0.90, "EV645";
             note = "Fractional loss of licensed effector NK cells upon epithelial IL-15 trans-presentation blockade");
        role = :valid, scenario = "V2", scale = :spatial,
        label = "Licensed NK loss (IL-15 blockade)"),

    Obs("nfkb_retention_partial_ciap_loss",
        "V2: Genetic and pharmacological blockades",
        [:tnf_ciap_mono, :tnf_cont], "fraction",
        r -> (b0 = start(r[:tnf_cont], "tnf_nfkb.aNFkB");
              (at(r[:tnf_ciap_mono], "tnf_nfkb.aNFkB", 0.25) - start(r[:tnf_ciap_mono], "tnf_nfkb.aNFkB")) /
              max(at(r[:tnf_cont], "tnf_nfkb.aNFkB", 0.25) - b0, 1e-30)),
        span(0.68, 0.88, "EV220";
             note = "Retained fraction of 15 min TNF-induced aNFkB gain upon 89.45% monovalent IAP antagonist depletion of cIAP");
        role = :valid, scenario = "V2", scale = :intracellular,
        label = "NF-kB retention (partial cIAP loss)"),

    # ==========================================================================
    # Scenario V3: Viral load regimes and innate RNA sensing (5 benchmarks)
    # ==========================================================================

    Obs("necroptosis_fraction_gain_high_vs_low_vl",
        "V3: Viral load regimes and RNA sensing",
        [:necro_vl_regimes], "fold",
        r -> r[:necro_vl_regimes].gain,
        span(1.84, 2.49, "EV293";
             note = "Fold increase in necroptotic share of infected epithelial cells at 72 h between high and low viral load regimes");
        role = :valid, scenario = "V3", scale = :spatial,
        label = "Necroptosis gain (high/low viral load)"),

    Obs("neutrophil_density_virus_sensitivity",
        "V3: Viral load regimes and RNA sensing",
        [:neu_virus_sensitivity], "log-log",
        r -> r[:neu_virus_sensitivity].slope,
        point(0.13, "EV689"; factor = 3.0,
              note = "Sublinear log-log slope of day-4 neutrophil infiltration across a two-decade change in viral load");
        role = :valid, scenario = "V3", scale = :spatial,
        label = "Neutrophil scaling with viral titer"),

    Obs("mda5_ratio_ifn_i_vs_ifn_iii",
        "V3: Viral load regimes and RNA sensing",
        [:ifn1, :ifnl_25ng], "fold",
        r -> at(r[:ifn1], "signaling.MDA5", 24.0) /
             max(at(r[:ifnl_25ng], "signaling.MDA5", 24.0), 1e-30),
        point(6.05, "EV146"; factor = 2.0,
              note = "Ratio of 24 h cellular MDA5 abundance under equimolar 1.25 nM IFN-I vs IFN-III");
        role = :valid, scenario = "V3", scale = :intracellular,
        label = "MDA5 induction ratio (IFN-I/IFN-III)"),

    Obs("ifn_onset_after_replication",
        "V3: Viral load regimes and RNA sensing",
        [:virus], "h",
        r -> ifn_onset_after_replication(r[:virus]; horizon = 24.0),
        point(7.0, "EV479"; factor = 2.0,
              note = "Delay from viral RNA replication start to 10% of 24 h innate sensor (aSTING + aMDA5) activation");
        role = :valid, scenario = "V3", scale = :intracellular,
        label = "Innate RNA sensor onset lag"),

    Obs("viral_necroptosis_death_time",
        "V3: Viral load regimes and RNA sensing",
        [:virus_necro], "h",
        r -> tcross(r[:virus_necro], "stress.membrane_damage",
                    r[:virus_necro].p.rates.stress.theta_mem_crit),
        span(24.0, 72.0, "EV307, EV829";
             note = "Time to lytic membrane rupture via STING-mediated ADAR1 loss and Z-RNA accumulation in infected epithelium");
        role = :valid, scenario = "V3", scale = :intracellular,
        label = "Viral necroptosis time under IFN-I"),

    # ==========================================================================
    # Scenario V4: Cytokine synergy and bystander survival (4 benchmarks)
    # ==========================================================================

    Obs("survival_fraction",
        "V4: Cytokine synergy and bystander survival",
        [:tnf_ifng_survival], "%",
        r -> r[:tnf_ifng_survival].surv_pct,
        span(22.0, 55.0, "EV481";
             note = "Viable epithelial cell percentage at 72 h under combined TNF + IFN-gamma (10 ng/mL each) relative to TNF alone");
        role = :valid, scenario = "V4", scale = :spatial,
        label = "Epithelial survival (TNF + IFN-gamma)"),

    Obs("tnf_ifn_i_pyroptosis_time",
        "V4: Cytokine synergy and bystander survival",
        [:tnf_ifn1_72h], "h",
        r -> tcross(r[:tnf_ifn1_72h], "stress.membrane_damage",
                    r[:tnf_ifn1_72h].p.rates.stress.theta_mem_crit),
        span(48.0, 72.0, "EV387";
             note = "Time to caspase-3/GSDME lytic membrane threshold under combined TNF (0.392 nM) + IFN-I (1.0 nM)");
        role = :valid, scenario = "V4", scale = :intracellular,
        label = "Bystander pyroptosis time (TNF + IFN-I)"),

    Obs("cxcl10_synergy_virus_ifn_ii",
        "V4: Cytokine synergy and bystander survival",
        [:cxcl10_virus_ifng, :cxcl10_virus, :cxcl10_ifng], "fold",
        r -> cxcl10_rate_end(r[:cxcl10_virus_ifng]) /
             max(cxcl10_rate_end(r[:cxcl10_virus]) + cxcl10_rate_end(r[:cxcl10_ifng]), 1e-30),
        point(2.2, "EV477"; factor = 1.6,
              note = "Supra-additive ratio of 24 h CXCL10 secretion under combined virus + IFN-gamma to sum of individual stimuli");
        role = :valid, scenario = "V4", scale = :intracellular,
        label = "CXCL10 synergy (virus + IFN-gamma)"),

    Obs("irf1_fold_ifn_ii",
        "V4: Cytokine synergy and bystander survival",
        [:ifng], "fold",
        r -> fold(r[:ifng], "signaling.IRF1", 24.0),
        span(8.0, 25.0, "EV141, EV142";
             note = "Fold induction of intracellular IRF1 protein after 24 h continuous IFN-gamma exposure");
        role = :valid, scenario = "V4", scale = :intracellular,
        label = "IRF1 fold induction under IFN-gamma"),

    # ==========================================================================
    # Scenario V5: Apical inoculation, recruitment, and transport (7 benchmarks)
    # ==========================================================================

    Obs("aerosol_founder_bottleneck",
        "V5: Apical inoculation, recruitment, and transport",
        [:aerosol_inoculation], "virions",
        r -> r[:aerosol_inoculation].founder_bottleneck,
        span(1.0, 2.0, "EV825";
             note = "Conditional mean founder count among established infections at reference 55 FFU apical challenge");
        role = :valid, scenario = "V5", scale = :spatial,
        label = "Initial viral entry count (55 FFU)"),

    Obs("aerosol_establishment_fraction",
        "V5: Apical inoculation, recruitment, and transport",
        [:aerosol_inoculation], "fraction",
        r -> r[:aerosol_inoculation].estab_frac,
        point(0.5294, "EV826"; factor = 1.5,
              note = "Fraction of 400 stochastic 55 FFU (10 TCID50) apical challenges establishing productive infection");
        role = :valid, scenario = "V5", scale = :spatial,
        label = "Infection rate at 55 FFU"),

    Obs("neutrophil_extravasation_latency",
        "V5: Apical inoculation, recruitment, and transport",
        [:extravasation], "h",
        r -> r[:extravasation].t_neu,
        span(0.1, 1.0, "EV690, EV691, EV692, EV693";
             note = "Mean delay to first recruited neutrophil under inflamed vascular CXCL8 = 0.08 nM");
        role = :valid, scenario = "V5", scale = :spatial,
        label = "Neutrophil recruitment delay"),

    Obs("macrophage_extravasation_latency",
        "V5: Apical inoculation, recruitment, and transport",
        [:extravasation], "h",
        r -> r[:extravasation].t_mac,
        span(1.0, 4.2, "EV584, EV585";
             note = "Mean delay to first recruited monocyte/macrophage under inflamed vascular CCL2 = 0.06 nM");
        role = :valid, scenario = "V5", scale = :spatial,
        label = "Macrophage recruitment delay"),

    Obs("nk_extravasation_latency",
        "V5: Apical inoculation, recruitment, and transport",
        [:extravasation], "h",
        r -> r[:extravasation].t_nk,
        span(12.0, 18.0, "EV646";
             note = "Mean delay to first recruited NK cell under inflamed vascular CXCL10 = 0.85 nM");
        role = :valid, scenario = "V5", scale = :spatial,
        label = "NK cell recruitment delay"),

    Obs("ccl2_decay_length",
        "V5: Apical inoculation, recruitment, and transport",
        [:chemokine_decay], "um",
        r -> r[:chemokine_decay].ccl2,
        span(29.0, 43.0, "EV785";
             note = "Stationary 1/e decay length of excess CCL2 across uninfected vascularized mucosa with CCR2 scavenging");
        role = :valid, scenario = "V5", scale = :spatial,
        label = "Stromal CCL2 decay length"),

    Obs("corpse_clearance_time",
        "V5: Apical inoculation, recruitment, and transport",
        [:corpse_clearance], "min",
        r -> r[:corpse_clearance].minutes,
        span(12.0, 22.7, "EV582, EV583";
             note = "Time from initial macrophage contact to complete engulfment of an apoptotic epithelial cell");
        role = :valid, scenario = "V5", scale = :spatial,
        label = "Apoptotic cell engulfment time"),

    # ==========================================================================
    # Scenario V6: Executioner redirection and NK licensing (3 benchmarks)
    # ==========================================================================

    Obs("death_mode_at_stimulus",
        "V6: Executioner redirection and NK licensing",
        [:virus_necro_mlkl0], "a.u.",
        r -> peak(r[:virus_necro_mlkl0], "apoptosis.proteolysis"),
        span(1.0, 100.0, "EV288, EV830";
             note = "Redirection of infected epithelial death from necroptosis to caspase-3 apoptosis (proteolysis >= 1) upon MLKL blockade");
        role = :valid, scenario = "V6", scale = :intracellular,
        label = "Apoptotic proteolysis (MLKL blockade)"),

    Obs("cflip_per_fadd",
        "V6: Executioner redirection and NK licensing",
        [:tnf_min], "mol/mol",
        r -> disc_composition(r[:tnf_min].sol(0.25), r[:tnf_min].p).flip_per_fadd,
        point(0.1, "EV259"; factor = 3.0,
              note = "Molar ratio of total cFLIP (L + S) to FADD across Complex II species at 15 min under TNF");
        role = :valid, scenario = "V6", scale = :intracellular,
        label = "cFLIP/FADD ratio in Complex II"),

    Obs("nk_ifn_ii_onset",
        "V6: Executioner redirection and NK licensing",
        [:nk_ifng], "h",
        r -> r[:nk_ifng].t_onset,
        point(6.0, "EV647"; factor = 2.0,
              note = "Delay to IFN-gamma secretion onset for an NK cell adjacent to an activated macrophage in 5 ng/mL IL-12/18");
        role = :valid, scenario = "V6", scale = :spatial,
        label = "NK cell IFN-gamma onset (IL-12/18)"),
]

length(VALIDATION_QUANTITATIVE_BENCHMARKS) == 39 ||
    error("Expected exactly 39 quantitative validation benchmarks, found $(length(VALIDATION_QUANTITATIVE_BENCHMARKS))")

# --- Held-out 3D mucosal interstitial & species-comparative diagnostics -------

const VALIDATION_QUALITATIVE_BENCHMARKS = Obs[
    Obs("macrophage_tissue_density",
        "Diagnostic: 3D mucosal interstitial and lavage readouts",
        [:tissue_3d], "cells/mm^2",
        r -> r[:tissue_3d].mac_na_96,
        nomeasure("EV589, EV590";
                  note = "Abercrombie section density of human-parameterized mucosal macrophages at 96 h (published post-infection counts come from Syrian hamsters with 10-25x higher baseline macrophage density)");
        role = :valid, scenario = "DIAG", scale = :spatial),

    Obs("cxcl10_rise_over_baseline",
        "Diagnostic: 3D mucosal interstitial and lavage readouts",
        [:tissue_3d], "fold",
        r -> r[:tissue_3d].cxcl10_rise,
        nomeasure("EV790";
                  note = "Peak local interstitial CXCL10 fold rise over baseline (EV790 measured in diluted macaque bronchoalveolar lavage)");
        role = :valid, scenario = "DIAG", scale = :spatial),

    Obs("peak_ccl2",
        "Diagnostic: 3D mucosal interstitial and lavage readouts",
        [:tissue_3d], "nM",
        r -> r[:tissue_3d].peak_val[:CCL2],
        nomeasure("EV805";
                  note = "Peak undiluted interstitial CCL2 concentration (EV805 measured in diluted nasal lavage)");
        role = :valid, scenario = "DIAG", scale = :spatial),

    Obs("peak_cxcl10",
        "Diagnostic: 3D mucosal interstitial and lavage readouts",
        [:tissue_3d], "pg/mL",
        r -> r[:tissue_3d].peak_val[:CXCL10] * CXCL10_MOLAR_MASS,
        nomeasure("EV806, EV807";
                  note = "Peak undiluted interstitial CXCL10 concentration (EV806, EV807 measured in diluted airway lavage)");
        role = :valid, scenario = "DIAG", scale = :spatial),

    Obs("peak_damp",
        "Diagnostic: 3D mucosal interstitial and lavage readouts",
        [:tissue_3d], "nM",
        r -> r[:tissue_3d].peak_val[:DAMP],
        nomeasure("EV794, EV808";
                  note = "Peak interstitial HMGB1/DAMP concentration (undiluted interstitial window evaluated in damp_inflamed_tissue)");
        role = :valid, scenario = "DIAG", scale = :spatial),

    Obs("peak_ifn_i",
        "Diagnostic: 3D mucosal interstitial and lavage readouts",
        [:tissue_3d], "nM",
        r -> r[:tissue_3d].peak_val[:IFN_I],
        nomeasure("EV809";
                  note = "Peak undiluted interstitial IFN-I concentration (EV809 measured in buffered nasal swab eluate)");
        role = :valid, scenario = "DIAG", scale = :spatial),

    Obs("peak_ifn_ii",
        "Diagnostic: 3D mucosal interstitial and lavage readouts",
        [:tissue_3d], "nM",
        r -> r[:tissue_3d].peak_val[:IFN_II],
        nomeasure("EV810";
                  note = "Peak undiluted interstitial IFN-gamma concentration (EV810 measured in buffered nasal swab eluate)");
        role = :valid, scenario = "DIAG", scale = :spatial),

    Obs("peak_tnf",
        "Diagnostic: 3D mucosal interstitial and lavage readouts",
        [:tissue_3d], "nM",
        r -> r[:tissue_3d].peak_val[:TNF],
        nomeasure("EV811";
                  note = "Peak undiluted interstitial TNF concentration (EV811 measured in diluted nasal lavage)");
        role = :valid, scenario = "DIAG", scale = :spatial),
]

const VALIDATION_BENCHMARKS = vcat(VALIDATION_QUANTITATIVE_BENCHMARKS, VALIDATION_QUALITATIVE_BENCHMARKS)
