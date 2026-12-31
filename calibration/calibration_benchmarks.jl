# Stage 1 and Stage 2 calibration benchmarks (`role = :calib` and `:nomeasure`):
#   - 69 cellular ODE intervals (`STAGE1_CELLULAR_BENCHMARKS`, indices 1..69)
#   - 3 uninfected spatial transport intervals (`STAGE2_TRANSPORT_BENCHMARKS`, indices 70..72)
#   - 3 leukocyte-free viral replication intervals (`STAGE1_MONOCULTURE_BENCHMARKS`, indices 73..75)
#   - 9 uninfected resting homeostasis baselines (`RESTING_BASELINE_BENCHMARKS`, Table S11)
#   - 27 qualitative pathway & diagnostic checks (`CALIBRATION_QUALITATIVE_BENCHMARKS`)
# Zero `:valid` validation observables are included in this module.

if !isdefined(@__MODULE__, :Expected)
    include(joinpath(@__DIR__, "..", "validation", "benchmark_common.jl"))
end
if !isdefined(@__MODULE__, :INTRACELLULAR_PROTOCOLS)
    include(joinpath(@__DIR__, "..", "validation", "protocols_intracellular.jl"))
end
if !isdefined(@__MODULE__, :SPATIAL_PROTOCOLS)
    include(joinpath(@__DIR__, "..", "validation", "protocols_spatial.jl"))
end
if !isdefined(@__MODULE__, :PARAMETER_LIMITS)
    include(joinpath(@__DIR__, "calibration_parameters.jl"))
end

# --- Stage 1 cellular ODE calibration intervals (69 benchmarks, J_1..J_69) ----

const STAGE1_CELLULAR_BENCHMARKS = Obs[

    # Block A: Necroptosis and pyroptosis (14)
    Obs("time_stimulus_to_active_ripk1", "Necroptosis and pyroptosis", [:tsi], "h",
        r -> t_sum_detectable(r[:tsi], ACTIVE_RIPK1_FORMS, ALL_RIPK1_FORMS, 0.05),
        point(1.5, "EV303"; factor = 2.0,
              note = "First positive pS166-RIPK1 band across active RIPK1 forms (>=5% of total RIPK1)");
        scenario = "CAL", scale = :intracellular, label = "Active RIPK1 onset"),

    Obs("time_stimulus_to_mature_necrosome", "Necroptosis and pyroptosis", [:tsi], "h",
        r -> t_sum_detectable(r[:tsi], MATURE_NECROSOME_FORMS, ["core.RIPK3"; NECROSOME_FORMS],
                              0.01 / r[:tsi].p.rates.necroptosis.N_ripk3_anec),
        point(3.0, "EV304"; factor = 2.0,
              note = "First positive phospho-RIPK3 band in mature necrosomes (>=1% of total RIPK3)");
        scenario = "CAL", scale = :intracellular, label = "Mature necrosome onset"),

    Obs("time_stimulus_to_pmlkl", "Necroptosis and pyroptosis", [:tsi], "h",
        r -> time_to_pmlkl(r[:tsi].sol, r[:tsi].p; frac = 0.05),
        span(1.5, 4.5, "EV305, EV306";
             note = "Detection of total phospho-MLKL (pMLKL + mpMLKL) above 5% of total MLKL");
        scenario = "CAL", scale = :intracellular, label = "Phosphorylated MLKL onset"),

    Obs("time_mpmlkl_to_death", "Necroptosis and pyroptosis", [:tsi], "h",
        r -> (crit = r[:tsi].p.rates.stress.theta_mem_crit;
              t_onset = tcross(r[:tsi], "stress.membrane_damage", 0.60 * crit);
              tcross(r[:tsi], "stress.membrane_damage", crit) - t_onset),
        span(1.0, 3.0, "EV302";
             note = "Lag from focal Annexin V+ membrane damage hotspots to plasma membrane rupture");
        scenario = "CAL", scale = :intracellular, label = "Membrane pMLKL to lysis lag"),

    Obs("pmlkl_timecourse_necroptosis", "Necroptosis and pyroptosis", [:tsi], "",
        r -> sum_at(r[:tsi], PMLKL_FORMS, 3.0) / max(sum_at(r[:tsi], PMLKL_FORMS, 6.0), 1e-30),
        span(0.05, 0.80, "EV300";
             note = "Continued accumulation of total pMLKL between 3 h and 6 h");
        scenario = "CAL", scale = :intracellular, label = "Ratio of 3 h to 6 h pMLKL"),

    Obs("ripk3_per_ripk1_necrosome", "Necroptosis and pyroptosis", [:tsi], "mol/mol",
        r -> necrosome_composition(r[:tsi].sol(7.0), r[:tsi].p).ripk3_per_ripk1,
        span(2.0, 4.0, "EV301";
             note = "Molar RIPK3:RIPK1 stoichiometry across necrosome assemblies at 7 h");
        scenario = "CAL", scale = :intracellular, label = "Necrosome RIPK3:RIPK1 ratio"),

    Obs("k50_mlkl_to_peak_pmlkl_ratio", "Necroptosis and pyroptosis", [:tsi], "",
        r -> r[:tsi].p.rates.necroptosis.K50_mlkl / max(peak(r[:tsi], "necroptosis.pMLKL"), 1e-30),
        point(0.76, "EV264"; factor = 1.5,
              note = "Ratio of half-maximal membrane insertion threshold K50_mlkl to peak cytosolic pMLKL");
        scenario = "CAL", scale = :intracellular, label = "Cytosolic pMLKL threshold ratio (K0.5)"),

    Obs("mpmlkl_hotspot_accumulation_time", "Necroptosis and pyroptosis", [:tsi], "h",
        r -> t_detectable(r[:tsi], "necroptosis.mpMLKL", MLKL_FORMS, 0.25),
        span(4.5, 6.0, "EV273";
             note = "Time for membrane-inserted mpMLKL hotspots to reach 25% of total MLKL in HT-29 cells");
        scenario = "CAL", scale = :intracellular, label = "Membrane pMLKL accumulation onset"),

    Obs("time_to_commitment_viral", "Necroptosis and pyroptosis", [:virus], "h",
        r -> death_time(r[:virus]),
        span(47.0, 56.0, "EV486";
             note = "Intrinsic cytopathic lifetime of an isolated infected epithelial cell without exogenous IFN or leukocytes");
        scenario = "CAL", scale = :intracellular, label = "Viral death commitment time"),

    Obs("mlkl_fold_ifn_ii", "Necroptosis and pyroptosis", [:ifng], "fold",
        r -> fold(r[:ifng], "necroptosis.MLKL", 24.0),
        span(1.5, 2.5, "EV053, EV292";
             note = "Fold induction of cellular MLKL protein after 24 h continuous IFN-gamma exposure");
        scenario = "CAL", scale = :intracellular, label = "MLKL induction by IFN-gamma"),

    Obs("zna_fold_without_adar1", "Necroptosis and pyroptosis", [:virus_ifn, :virus_ifn_noadar], "fold",
        r -> at(r[:virus_ifn_noadar], "necroptosis.ZNA", 24.0) /
             max(at(r[:virus_ifn], "necroptosis.ZNA", 24.0), 1e-30),
        span(2.0, 8.0, "EV281";
             note = "Fold gain in intracellular Z-RNA at 24 h upon loss of ADAR1 editing");
        scenario = "CAL", scale = :intracellular, label = "Z-RNA gain upon ADAR1 loss"),

    Obs("necroptosis_lysis_prevented_late", "Necroptosis and pyroptosis", [:tsi, :tsi_nsa_5h], "%",
        r -> 100.0 * (1.0 - at(r[:tsi_nsa_5h], "necroptosis.mpMLKL", 7.5) /
                            max(at(r[:tsi], "necroptosis.mpMLKL", 7.5), 1e-30)),
        span(32.49, 72.49, "EV294, EV295";
             note = "Percentage reduction in 7.5 h membrane mpMLKL upon blocking MLKL insertion at 5 h (necrosulfonamide)");
        scenario = "CAL", scale = :intracellular, label = "Rescue by late MLKL blockade"),

    Obs("gsdme_fold_ifn_i", "Necroptosis and pyroptosis", [:ifn1_72h], "fold",
        r -> fold(r[:ifn1_72h], "pyroptosis.GSDME", 72.0),
        point(1.466, "EV063"; factor = 1.3,
              note = "Fold induction of cellular GSDME protein after 72 h IFN-I stimulation");
        scenario = "CAL", scale = :intracellular, label = "GSDME induction by IFN-I"),

    Obs("time_gsdme_n_to_lysis", "Necroptosis and pyroptosis", [:gzmb], "min",
        r -> (crit = r[:gzmb].p.rates.stress.theta_mem_crit;
              t_n = t_sum_detectable(r[:gzmb], CLEAVED_GSDME_FORMS, GSDME_FORMS, 0.05);
              (tcross(r[:gzmb], "stress.membrane_damage", crit) - t_n) * MIN_PER_H),
        span(15.0, 360.0, "EV384, EV385, EV386, EV827";
             note = "Lag from detectable cleaved GSDME (>=5% of total pool) to lytic membrane rupture");
        scenario = "CAL", scale = :intracellular, label = "Cleaved GSDME to lysis lag"),

    # Block B: Extrinsic, mitochondrial, and granzyme B apoptosis (15)
    Obs("time_stimulus_to_acasp3", "Extrinsic, mitochondrial, and granzyme B apoptosis", [:tnf_chx], "min",
        r -> t_detectable(r[:tnf_chx], "core.aCASP3", CASP3_FORMS, 0.05) * MIN_PER_H,
        span(215.0, 612.0, "EV372, EV373";
             note = "Delay from sensitized TNF stimulus to effector caspase-3 onset (>=5% of pool)");
        scenario = "CAL", scale = :intracellular, label = "Effector caspase-3 onset"),

    Obs("time_momp_to_effector_onset", "Extrinsic, mitochondrial, and granzyme B apoptosis", [:tnf_chx], "min",
        r -> (t_cparp_frac(r[:tnf_chx], 0.05) - momp_time(r[:tnf_chx])) * MIN_PER_H,
        span(0.0, 15.0, "EV369, EV370, EV371";
             note = "Rapid onset of PARP substrate cleavage (5% cPARP) following MOMP");
        scenario = "CAL", scale = :intracellular, label = "MOMP to effector onset lag"),

    Obs("momp_delay_xiap_response", "Extrinsic, mitochondrial, and granzyme B apoptosis", [:tnf_chx, :tnf_xiap], "fold",
        r -> (d0 = t_detectable(r[:tnf_chx], "core.aCASP3", CASP3_FORMS, 0.05) -
                   momp_time(r[:tnf_chx]);
              d1 = t_detectable(r[:tnf_xiap], "core.aCASP3", CASP3_FORMS, 0.05) -
                   momp_time(r[:tnf_xiap]);
              d1 / max(d0, 1e-30)),
        point(3.0, "EV362"; factor = 2.0,
              note = "Fold prolongation of post-MOMP effector onset delay under 5x XIAP overexpression");
        scenario = "CAL", scale = :intracellular, label = "XIAP delay of effector onset"),

    Obs("effector_switch_duration", "Extrinsic, mitochondrial, and granzyme B apoptosis", [:tnf_chx], "min",
        r -> cparp_switch_duration(r[:tnf_chx], 0.1, 0.9) * MIN_PER_H,
        span(15.0, 40.0, "EV358, EV359";
             note = "Snap-action transition duration from 10% to 90% cleaved PARP after MOMP");
        scenario = "CAL", scale = :intracellular, label = "Effector switch duration"),

    Obs("dose_shifts_delay", "Extrinsic, mitochondrial, and granzyme B apoptosis", [:tnf_lo, :tnf_hi], "fold",
        r -> (d_lo = t_detectable(r[:tnf_lo], "core.aCASP3", CASP3_FORMS, 0.05);
              d_hi = t_detectable(r[:tnf_hi], "core.aCASP3", CASP3_FORMS, 0.05);
              d_lo / max(d_hi, 1e-30)),
        span(4.0, 5.0, "EV356";
             note = "Fold shortening of variable pre-MOMP delay across a 500x TNF dose increase (0.5 vs 250 pM)");
        scenario = "CAL", scale = :intracellular, label = "Dose shift of MOMP delay"),

    Obs("dose_spares_switch", "Extrinsic, mitochondrial, and granzyme B apoptosis", [:tnf_lo, :tnf_hi], "fold",
        r -> (s_lo = cparp_switch_duration(r[:tnf_lo], 0.1, 0.9);
              s_hi = cparp_switch_duration(r[:tnf_hi], 0.1, 0.9);
              s_lo / max(s_hi, 1e-30)),
        point(1.0, "EV357"; factor = 1.5,
              note = "Dose invariance of the 10%->90% cPARP executioner switch duration across 0.5 vs 250 pM TNF");
        scenario = "CAL", scale = :intracellular, label = "Dose invariance of switch"),

    Obs("bypass_cleavage_extent", "Extrinsic, mitochondrial, and granzyme B apoptosis", [:tnf_bypass], "",
        r -> frac_at(r[:tnf_bypass], ["apoptosis.cPARP"], PARP_FORMS, 24.0),
        span(0.10, 0.35, "EV355";
             note = "Partial Type I PARP cleavage fraction at 24 h when MOMP is blocked and XIAP is reduced 10-fold");
        scenario = "CAL", scale = :intracellular, label = "Direct Type I PARP cleavage"),

    Obs("translation_block_speedup", "Extrinsic, mitochondrial, and granzyme B apoptosis", [:tnf_fine, :tnf_chx], "fold",
        r -> momp_time(r[:tnf_fine]) / max(momp_time(r[:tnf_chx]), 1e-30),
        span(2.43 / 2.0, Inf, "EV374";
             note = "Acceleration of MOMP onset upon translational blockade (Inf when cells survive TNF alone)");
        scenario = "CAL", scale = :intracellular, label = "Translation-block speedup of MOMP"),

    Obs("time_gzmb_to_momp", "Extrinsic, mitochondrial, and granzyme B apoptosis", [:gzmb], "min",
        r -> t_detectable(r[:gzmb], "apoptosis.aBAXBAK", BAXBAK_FORMS, 0.05) * MIN_PER_H,
        span(15.0, 60.0, "EV410, EV411";
             note = "Delay from granzyme B delivery to active mitochondrial aBAXBAK (>=5% of pool)");
        scenario = "CAL", scale = :intracellular, label = "Granzyme B to MOMP delay"),

    Obs("gzmb_to_casp3_delay", "Extrinsic, mitochondrial, and granzyme B apoptosis", [:gzmb], "min",
        r -> t_detectable(r[:gzmb], "core.aCASP3", CASP3_FORMS, 0.05) * MIN_PER_H,
        point(6.0, "EV403"; factor = 2.0,
              note = "Delay from granzyme B delivery to active caspase-3 onset (>=5% of pool)");
        scenario = "CAL", scale = :intracellular, label = "Granzyme B to caspase-3 delay"),

    Obs("casp3_to_death_granzyme", "Extrinsic, mitochondrial, and granzyme B apoptosis", [:gzmb], "min",
        r -> (tcross(r[:gzmb], "apoptosis.proteolysis", 1.0) -
              t_detectable(r[:gzmb], "core.aCASP3", CASP3_FORMS, 0.05)) * MIN_PER_H,
        point(10.0, "EV402"; factor = 2.0,
              note = "Lag from 5% caspase-3 activation to apoptotic proteolysis commitment under granzyme B");
        scenario = "CAL", scale = :intracellular, label = "Caspase-3 to commitment lag"),

    Obs("time_to_commitment_granzyme", "Extrinsic, mitochondrial, and granzyme B apoptosis", [:gzmb], "min",
        r -> tcross(r[:gzmb], "apoptosis.proteolysis", 1.0) * MIN_PER_H,
        span(10.0, 28.0, "EV490";
             note = "Total time from cytotoxic granzyme B hit to apoptotic commitment");
        scenario = "CAL", scale = :intracellular, label = "Granzyme B commitment time"),

    Obs("time_momp_to_cparp", "Extrinsic, mitochondrial, and granzyme B apoptosis", [:tnf_chx], "min",
        r -> (t_cparp_frac(r[:tnf_chx], 0.5) - momp_time(r[:tnf_chx])) * MIN_PER_H,
        span(0.0, 20.0, "EV367, EV368";
             note = "Lag from MOMP onset to 50% cellular PARP cleavage");
        scenario = "CAL", scale = :intracellular, label = "MOMP to 50% cPARP lag"),

    Obs("tbid_fraction_at_momp", "Extrinsic, mitochondrial, and granzyme B apoptosis", [:tnf_chx], "",
        r -> (t = momp_time(r[:tnf_chx]); isfinite(t) ?
              frac_at(r[:tnf_chx], ["apoptosis.tBID"], BID_FORMS, t) : NaN),
        span(0.0, 0.05, "EV366";
             note = "Sub-stoichiometric cleaved tBID fraction (<5% of BID pool) required to trigger MOMP");
        scenario = "CAL", scale = :intracellular, label = "Truncated tBid share at MOMP"),

    Obs("marker_peak_cparp", "Extrinsic, mitochondrial, and granzyme B apoptosis", [:tnf_chx], "",
        r -> frac_at(r[:tnf_chx], ["apoptosis.cPARP"], PARP_FORMS, 4.5),
        span(0.80, 1.00, "EV361";
             note = "Cleaved PARP fraction (>=80% of total PARP) at 4.5 h of sensitized TNF apoptosis");
        scenario = "CAL", scale = :intracellular, label = "Cleaved PARP fraction at 4.5 h"),

    # Block E: Oxidative stress, caspase-8 switch, and TNFR1/NF-kB (23)
    Obs("procasp8_fold_ifn_ii", "Oxidative stress, caspase-8 switch, and TNFR1/NF-kB", [:ifng], "fold",
        r -> fold(r[:ifng], "core.proCASP8", 24.0),
        span(1.3, 3.0, "EV052";
             note = "Fold induction of procaspase-8 after 24 h continuous IFN-gamma exposure");
        scenario = "CAL", scale = :intracellular, label = "Procaspase-8 induction by IFN-gamma"),

    Obs("tnf_ec50_ikb", "Oxidative stress, caspase-8 switch, and TNFR1/NF-kB", [:tnf_ec50_scan], "pM",
        tnf_ec50_ikb,
        span(1.0, 4.0, "EV230";
             note = "Trimeric TNF EC50 (pM) for half-maximal IkB depletion within 2 h");
        scenario = "CAL", scale = :intracellular, label = "TNF EC50 for IkB loss"),

    Obs("tnf_pulse_vs_continuous", "Oxidative stress, caspase-8 switch, and TNFR1/NF-kB", [:tnf_pulse, :tnf_cont], "",
        r -> ikb_depletion_from_rest(r[:tnf_pulse]; tmax = 1.0) /
             max(ikb_depletion_from_rest(r[:tnf_cont]; tmax = 1.0), 1e-30),
        span(0.25, 0.85, "EV231";
             note = "Ratio of 1 h IkB depletion after a 30 s TNF pulse relative to continuous TNF");
        scenario = "CAL", scale = :intracellular, label = "Pulse-to-continuous TNF response"),

    Obs("tnfr1_surface_minimum", "Oxidative stress, caspase-8 switch, and TNFR1/NF-kB", [:tnf_fine], "%",
        r -> 100 * sum_at(r[:tnf_fine], TNFR1_SURFACE, 1.0) /
                   max(sum_at(r[:tnf_fine], TNFR1_SURFACE, 0.0), 1e-30),
        point(50.0, "EV233"; factor = 1.3,
              note = "Remaining surface TNFR1 percentage at 1 h relative to resting baseline");
        scenario = "CAL", scale = :intracellular, label = "Surface TNFR1 minimum"),

    Obs("tnfr1_surface_recovery", "Oxidative stress, caspase-8 switch, and TNFR1/NF-kB", [:tnf_fine], "%",
        r -> 100 * sum_at(r[:tnf_fine], TNFR1_SURFACE, 8.0) /
                   max(sum_at(r[:tnf_fine], TNFR1_SURFACE, 0.0), 1e-30),
        point(75.0, "EV234"; factor = 1.3,
              note = "Recovered surface TNFR1 percentage at 8 h relative to resting baseline");
        scenario = "CAL", scale = :intracellular, label = "Surface TNFR1 recovery at 8 h"),

    Obs("ikb_depletion_extent", "Oxidative stress, caspase-8 switch, and TNFR1/NF-kB", [:tnf_min], "%",
        r -> 100 * ikb_depletion_from_rest(r[:tnf_min]; tmax = 1.0),
        span(60.0, 100.0, "EV208, EV209, EV210, EV211, EV212";
             note = "Maximal percentage depletion of total cellular IkB within 1 h under TNF");
        scenario = "CAL", scale = :intracellular, label = "Maximal IkB depletion"),

    Obs("ikb_half_depletion_time", "Oxidative stress, caspase-8 switch, and TNFR1/NF-kB", [:tnf_min], "min",
        r -> t_sum_falls_to(r[:tnf_min], IKB_FORMS, 0.5) * MIN_PER_H,
        span(5.0, 12.0, "EV213, EV214";
             note = "Time for total cellular IkB to fall to 50% of resting baseline under TNF");
        scenario = "CAL", scale = :intracellular, label = "IkB half-depletion time"),

    Obs("ikb_minimum_time", "Oxidative stress, caspase-8 switch, and TNFR1/NF-kB", [:tnf_min], "min",
        r -> min_sum_time_until(r[:tnf_min], IKB_FORMS, 1.0) * MIN_PER_H,
        span(15.0, 53.0, "EV215, EV216, EV217";
             note = "Time to minimum total IkB abundance within the first hour of TNF exposure");
        scenario = "CAL", scale = :intracellular, label = "Time to IkB minimum"),

    Obs("nfkb_return_after_pulse", "Oxidative stress, caspase-8 switch, and TNFR1/NF-kB", [:tnf_pulse], "",
        r -> (b0 = start(r[:tnf_pulse], "tnf_nfkb.aNFkB");
              pk = peak(r[:tnf_pulse], "tnf_nfkb.aNFkB");
              (at(r[:tnf_pulse], "tnf_nfkb.aNFkB", 2.0) - b0) / max(pk - b0, 1e-30)),
        span(0.0, 0.5, "EV221";
             note = "Residual fraction of peak induced aNFkB remaining at 2 h after a 30 s TNF pulse");
        scenario = "CAL", scale = :intracellular, label = "Residual NF-kB after pulse"),

    Obs("complex_i_peak_time", "Oxidative stress, caspase-8 switch, and TNFR1/NF-kB", [:tnf_min], "min",
        r -> peak_sum_time_until(r[:tnf_min], C1_FORMS, 0.5) * MIN_PER_H,
        span(5.0, 20.0, "EV204, EV205";
             note = "Time to peak membrane TNFR1 Complex I abundance within 30 min");
        scenario = "CAL", scale = :intracellular, label = "TNFR1 Complex I peak time"),

    Obs("time_to_aikk_peak", "Oxidative stress, caspase-8 switch, and TNFR1/NF-kB", [:tnf_min], "min",
        r -> peaktime_until(r[:tnf_min], "tnf_nfkb.aIKK", 0.5) * MIN_PER_H,
        span(5.0, 20.0, "EV224, EV225, EV226";
             note = "Time to peak active IKK abundance within 30 min of TNF exposure");
        scenario = "CAL", scale = :intracellular, label = "Active IKK peak time"),

    Obs("time_to_half_anfkb", "Oxidative stress, caspase-8 switch, and TNFR1/NF-kB", [:tnf_min], "min",
        r -> (b0 = start(r[:tnf_min], "tnf_nfkb.aNFkB");
              pk = peak_until(r[:tnf_min], "tnf_nfkb.aNFkB", 0.5);
              tcross(r[:tnf_min], "tnf_nfkb.aNFkB", b0 + 0.5 * (pk - b0)) * MIN_PER_H),
        span(7.0, 13.0, "EV227, EV228";
             note = "Time to reach 50% of peak induced aNFkB within 30 min of TNF exposure");
        scenario = "CAL", scale = :intracellular, label = "Half-maximal NF-kB onset"),

    Obs("ciap_recovery_after_depletion", "Oxidative stress, caspase-8 switch, and TNFR1/NF-kB", [:ciap_recov], "h",
        r -> tcross(r[:ciap_recov], "tnf_nfkb.cIAP",
                    0.5 * U_REST[state_index(r[:ciap_recov].p, "tnf_nfkb.cIAP")]),
        span(0.0, 1.0, "EV202";
             note = "Time under TNF to restore 50% of resting cIAP starting from complete depletion");
        scenario = "CAL", scale = :intracellular, label = "cIAP recovery after depletion"),

    Obs("ripk1_fraction_in_complex_i", "Oxidative stress, caspase-8 switch, and TNFR1/NF-kB", [:tnf_min], "",
        r -> peak_sum_until(r[:tnf_min], C1_FORMS, 0.25) /
             max(sum_at(r[:tnf_min], RIPK1_FORMS, 0.0), 1e-30),
        span(0.0, 0.093, "EV222";
             note = "Stoichiometric ceiling of cellular RIPK1 recruited into Complex I within 15 min");
        scenario = "CAL", scale = :intracellular, label = "RIPK1 share in Complex I"),

    Obs("ciap_versus_xiap_loss", "Oxidative stress, caspase-8 switch, and TNFR1/NF-kB", [:tnf_ciap0, :tnf_xiap0], "fold",
        r -> frac_at(r[:tnf_ciap0], ["apoptosis.cPARP"], PARP_FORMS, 4.0) /
             max(frac_at(r[:tnf_xiap0], ["apoptosis.cPARP"], PARP_FORMS, 4.0), 1e-30),
        span(1.0, Inf, "EV203";
             note = "Greater 4 h PARP cleavage upon cIAP loss than upon XIAP loss under TNF");
        scenario = "CAL", scale = :intracellular, label = "cIAP-to-XIAP knockout cPARP ratio"),

    Obs("tnf_alone_death_time", "Oxidative stress, caspase-8 switch, and TNFR1/NF-kB", [:tnf_48h], "h",
        r -> death_time(r[:tnf_48h]),
        span(48.0, Inf, "EV229";
             note = "Viability of unprimed epithelial cells over 48 h continuous TNF alone");
        scenario = "CAL", scale = :intracellular, label = "Survival under TNF alone"),

    Obs("cyld_fold_ifn_ii", "Oxidative stress, caspase-8 switch, and TNFR1/NF-kB", [:ifng], "fold",
        r -> fold(r[:ifng], "tnf_nfkb.CYLD", 24.0),
        span(1.3, 3.0, "EV051";
             note = "Fold induction of CYLD protein after 24 h continuous IFN-gamma exposure");
        scenario = "CAL", scale = :intracellular, label = "CYLD induction by IFN-gamma"),

    Obs("nfkb_peak_time_virus", "Oxidative stress, caspase-8 switch, and TNFR1/NF-kB", [:virus], "h",
        r -> peaktime_until(r[:virus], "tnf_nfkb.aNFkB", 36.0),
        span(12.0, 36.0, "EV219";
             note = "Time to peak NF-kB activation over 0-36 h of viral replication");
        scenario = "CAL", scale = :intracellular, label = "Viral NF-kB peak time"),

    Obs("flipl_synthesis_fold_tnf", "Oxidative stress, caspase-8 switch, and TNFR1/NF-kB", [:tnf_fine], "fold",
        r -> (q = r[:tnf_fine].p.rates;
              b = q.caspase_switch.s_flipl_basal;
              k = q.tnf_nfkb.k_flipl_syn_nfkb;
              (b + k * at(r[:tnf_fine], "tnf_nfkb.aNFkB", 4.0)) /
              max(b + k * at(r[:tnf_fine], "tnf_nfkb.aNFkB", 0.0), 1e-30)),
        point(2.0, "EV206"; factor = 2.0,
              note = "Fold gain in total cFLIP_L synthesis rate at 4 h under TNF relative to resting baseline");
        scenario = "CAL", scale = :intracellular, label = "cFLIP_L synthesis gain"),

    Obs("flips_synthesis_fold_tnf", "Oxidative stress, caspase-8 switch, and TNFR1/NF-kB", [:tnf_fine], "fold",
        r -> (q = r[:tnf_fine].p.rates;
              b = q.caspase_switch.s_flips_basal;
              k = q.tnf_nfkb.k_flips_syn_nfkb;
              (b + k * at(r[:tnf_fine], "tnf_nfkb.aNFkB", 4.0)) /
              max(b + k * at(r[:tnf_fine], "tnf_nfkb.aNFkB", 0.0), 1e-30)),
        point(6.0, "EV207"; factor = 2.0,
              note = "Fold gain in total cFLIP_S synthesis rate at 4 h under TNF relative to resting baseline");
        scenario = "CAL", scale = :intracellular, label = "cFLIP_S synthesis gain"),

    Obs("ros_lethal_threshold", "Oxidative stress, caspase-8 switch, and TNFR1/NF-kB", [:ros_scan], "nM",
        ros_lethal_threshold,
        span(35.0, 300.0, "EV407";
             note = "Minimal sustained cytosolic H2O2-equivalent concentration inducing apoptosis within 48 h");
        scenario = "CAL", scale = :intracellular, label = "Lethal sustained ROS threshold"),

    Obs("ros_aikk_fraction_of_tnf", "Oxidative stress, caspase-8 switch, and TNFR1/NF-kB", [:ros_6670, :tnf_cont], "",
        r -> at(r[:ros_6670], "tnf_nfkb.aIKK", 1.0) /
             max(peak_until(r[:tnf_cont], "tnf_nfkb.aIKK", 1.0), 1e-30),
        span(0.01, 0.25, "EV406, EV405";
             note = "Sub-maximal IKK activation at 1 h under 6670 nM cytosolic H2O2 relative to peak TNF-induced aIKK");
        scenario = "CAL", scale = :intracellular, label = "ROS-to-TNF active IKK ratio"),

    Obs("ros_under_damp_1ug", "Oxidative stress, caspase-8 switch, and TNFR1/NF-kB", [:damp_40], "nM",
        r -> at(r[:damp_40], "stress.ROS", 24.0),
        span(1.0, 25.0, "EV409, EV408, EV407";
             note = "Sublethal steady-state cytosolic ROS under 1 ug/mL (40.2 nM) extracellular HMGB1");
        scenario = "CAL", scale = :intracellular, label = "Cytosolic ROS under HMGB1"),

    # Block F: JAK-STAT, cGAS-STING, and antiviral signaling (14)
    Obs("pstat1_peak_time", "JAK-STAT, cGAS-STING, and antiviral signaling", [:ifng_min], "min",
        r -> peak_sum_time_until(r[:ifng_min], PSTAT1_FORMS, 6.0) * MIN_PER_H,
        point(60.0, "EV151"; factor = 3.0,
              note = "Time to peak total phosphorylated STAT1 (pSTAT1 + aISGF3) within 6 h");
        scenario = "CAL", scale = :intracellular, label = "pSTAT1 peak time"),

    Obs("pstat1_fraction_peak", "JAK-STAT, cGAS-STING, and antiviral signaling", [:ifng_min], "",
        r -> peak_sum_until(r[:ifng_min], PSTAT1_FORMS, 1.0) /
             max(sum_at(r[:ifng_min], STAT1_FORMS, 0.0), 1e-30),
        span(0.30, 0.60, "EV149, EV150";
             note = "Peak phosphorylated fraction of total STAT1 within 1 h under IFN-gamma");
        scenario = "CAL", scale = :intracellular, label = "Peak phosphorylated STAT1 share"),

    Obs("pstat1_fraction_no_dephosphorylation", "JAK-STAT, cGAS-STING, and antiviral signaling", [:ifng_nodephos], "",
        r -> peak_sum_until(r[:ifng_nodephos], PSTAT1_FORMS, 1.0) /
             max(sum_at(r[:ifng_nodephos], STAT1_FORMS, 0.0), 1e-30),
        point(0.722, "EV148"; factor = 1.4,
              note = "Elevated phosphorylated STAT1 fraction within 1 h when pSTAT1 phosphatase is blocked");
        scenario = "CAL", scale = :intracellular, label = "pSTAT1 share without phosphatase"),

    Obs("irf1_peak_time_ifn_ii", "JAK-STAT, cGAS-STING, and antiviral signaling", [:ifng], "h",
        r -> peaktime_until(r[:ifng], "signaling.IRF1", 8.0),
        span(2.0, 6.0, "EV143";
             note = "Time to peak intracellular IRF1 protein within 8 h of IFN-gamma exposure");
        scenario = "CAL", scale = :intracellular, label = "IRF1 peak time under IFN-gamma"),

    Obs("isgf3_peak_time", "JAK-STAT, cGAS-STING, and antiviral signaling", [:ifn1_min], "min",
        r -> peaktime_until(r[:ifn1_min], "signaling.aISGF3", 12.0) * MIN_PER_H,
        span(30.0, 60.0, "EV144, EV145";
             note = "Time to initial active ISGF3 peak under IFN-I stimulation");
        scenario = "CAL", scale = :intracellular, label = "Active ISGF3 peak time"),

    Obs("cgamp_half_sting_activation", "JAK-STAT, cGAS-STING, and antiviral signaling", [:cgamp_scan], "nM",
        cgamp_half_response,
        point(20.0, "EV138"; factor = 3.0,
              note = "Extracellular cGAMP EC50 (nM) for half-maximal peak aSTING activation");
        scenario = "CAL", scale = :intracellular, label = "cGAMP EC50 for STING"),

    Obs("adar1_retention_under_cgamp", "JAK-STAT, cGAS-STING, and antiviral signaling", [:cgamp_24h], "",
        r -> at(r[:cgamp_24h], "signaling.ADAR1", 24.0) /
             max(start(r[:cgamp_24h], "signaling.ADAR1"), 1e-30),
        span(0.20, 0.50, "EV132";
             note = "Retained fraction of resting ADAR1 after 24 h exposure to 100 ng/mL (148.3 nM) cGAMP");
        scenario = "CAL", scale = :intracellular, label = "ADAR1 retention under cGAMP"),

    Obs("avp_protection_plateau", "JAK-STAT, cGAS-STING, and antiviral signaling", [:ifn1_long], "h",
        r -> avp_protection_plateau(r[:ifn1_long]; horizon = 24.0),
        span(4.0, 10.0, "EV136, EV137";
             note = "Time to reach 90% of maximal 24 h antiviral replication suppression under IFN-I");
        scenario = "CAL", scale = :intracellular, label = "Antiviral protection onset"),

    Obs("avp_peak_time", "JAK-STAT, cGAS-STING, and antiviral signaling", [:ifn1_long], "",
        r -> (b0 = start(r[:ifn1_long], "signaling.AVP");
              (at(r[:ifn1_long], "signaling.AVP", 16.0) - b0) /
              max(at(r[:ifn1_long], "signaling.AVP", 32.0) - b0, 1e-30)),
        span(0.3, 1.0, "EV134, EV135";
             note = "Ratio of induced AVP effector gain at 16 h to that at 32 h under IFN-I");
        scenario = "CAL", scale = :intracellular, label = "Antiviral effector gain ratio"),

    Obs("zbp1_fold_infection", "JAK-STAT, cGAS-STING, and antiviral signaling", [:virus_ifn], "fold",
        r -> peak_sum_until(r[:virus_ifn], ZBP1_FORMS, 48.0) /
             max(sum_at(r[:virus_ifn], ZBP1_FORMS, 0.0), 1e-30),
        point(5.1, "EV154"; factor = 2.0,
              note = "Peak fold increase in total cellular ZBP1 over 48 h infection under IFN-I");
        scenario = "CAL", scale = :intracellular, label = "ZBP1 induction in infection"),

    Obs("cxcl10_ratio_ifn_ii_vs_virus", "JAK-STAT, cGAS-STING, and antiviral signaling",
        [:cxcl10_ifng, :cxcl10_virus], "fold",
        r -> cxcl10_rate_end(r[:cxcl10_ifng]) / max(cxcl10_rate_end(r[:cxcl10_virus]), 1e-30),
        span(1.1, 1.2, "EV430";
             note = "Ratio of 24 h CXCL10 secretion rate under saturating IFN-gamma to viral infection");
        scenario = "CAL", scale = :intracellular, label = "CXCL10 ratio (IFN-gamma / virus)"),

    Obs("cxcl10_residual_ifnar_block", "JAK-STAT, cGAS-STING, and antiviral signaling",
        [:cxcl10_virus_ifnar0, :cxcl10_virus], "",
        r -> cxcl10_rate_end(r[:cxcl10_virus_ifnar0]) / max(cxcl10_rate_end(r[:cxcl10_virus]), 1e-30),
        span(0.05, 0.37, "EV475, EV436, EV476, EV437";
             note = "Residual fraction of virus-induced 24 h CXCL10 secretion under IFNAR blockade");
        scenario = "CAL", scale = :intracellular, label = "Residual CXCL10 under IFNAR block"),

    Obs("cxcl10_residual_no_stat1", "JAK-STAT, cGAS-STING, and antiviral signaling",
        [:cxcl10_virus_stat10, :cxcl10_virus], "",
        r -> cxcl10_rate_end(r[:cxcl10_virus_stat10]) / max(cxcl10_rate_end(r[:cxcl10_virus]), 1e-30),
        point(0.045, "EV431"; factor = 2.0,
              note = "Residual fraction of virus-induced 24 h CXCL10 secretion without ISGF3/IRF1 transcription");
        scenario = "CAL", scale = :intracellular, label = "Residual CXCL10 without STAT1"),

    Obs("cxcl8_released_share_4h", "JAK-STAT, cGAS-STING, and antiviral signaling", [:tnf_day], "",
        r -> cxcl8_released_share_4h(r[:tnf_day]),
        span(0.01, 0.17, "EV478";
             note = "Fraction of 16 h induced CXCL8 exocytosis released within the first 4 h under TNF");
        scenario = "CAL", scale = :intracellular, label = "Early CXCL8 release share"),

    # Block C: Viral replication kinetics (3)
    Obs("burst_size", "Viral replication kinetics", [:virus], "virions/cell",
        r -> virions_released(r[:virus]),
        span(5900.0, 1.0e6, "EV019, EV020";
             note = "Cumulative non-lytic virions exported over the infected cell lifetime");
        scenario = "CAL", scale = :intracellular, label = "Lifetime virion output"),

    Obs("peak_assembled_particles", "Viral replication kinetics", [:virus], "virions/cell",
        r -> peak_until(r[:virus], "virus.V_assembled", death_time(r[:virus])),
        point(1.0e5, "EV028"; factor = 10.0,
              note = "Peak intracellular assembled virion content prior to cell death");
        scenario = "CAL", scale = :intracellular, label = "Peak assembled virions"),

    Obs("time_vrna_plateau", "Viral replication kinetics", [:virus], "h",
        r -> tcross(r[:virus], "virus.vRNA", 0.9 * peak_until(r[:virus], "virus.vRNA", 48.0)),
        point(24.0, "EV034"; factor = 1.5,
              note = "Time for intracellular vRNA to reach 90% of its 48 h replication plateau");
        scenario = "CAL", scale = :intracellular, label = "Time to vRNA plateau"),
]

length(STAGE1_CELLULAR_BENCHMARKS) == 69 ||
    error("Expected 69 Stage 1 cellular benchmarks, found $(length(STAGE1_CELLULAR_BENCHMARKS))")

# --- Stage 2 uninfected chemokine & cGAMP spatial transport intervals (3, J_70..J_72)

const STAGE2_TRANSPORT_BENCHMARKS = Obs[
    Obs("sting_activation_wave_speed", "Spatial transport, eclipse, and viral restriction",
        [:sp_sting_wave], "um/h",
        r -> r[:sp_sting_wave].speed,
        span(10.0, 20.0, "EV480";
             note = "Gap-junction cGAMP -> 5% aSTING front speed beyond 25 um on an uninfected monolayer");
        scenario = "CAL", scale = :spatial, label = "Intercellular STING wave speed"),

    Obs("cxcl8_decay_length", "Spatial transport, eclipse, and viral restriction",
        [:sp_chemokine_decay], "um",
        r -> r[:sp_chemokine_decay].cxcl8,
        span(50.0, 200.0, "EV791, EV792";
             note = "Stationary 1/e decay length of excess CXCL8 across uninfected vascularized mucosa");
        scenario = "CAL", scale = :spatial, label = "Stromal CXCL8 decay length"),

    Obs("cxcl10_decay_length", "Spatial transport, eclipse, and viral restriction",
        [:sp_chemokine_decay], "um",
        r -> r[:sp_chemokine_decay].cxcl10,
        point(100.0, "EV787"; factor = 2.0,
              note = "Stationary 1/e decay length of excess CXCL10 across uninfected vascularized mucosa");
        scenario = "CAL", scale = :spatial, label = "Stromal CXCL10 decay length"),
]

# --- Stage 1 leukocyte-free viral eclipse & replication intervals (3, J_73..J_75)

const STAGE1_MONOCULTURE_BENCHMARKS = Obs[
    Obs("eclipse_time", "Spatial transport, eclipse, and viral restriction",
        [:sp_viral_patch], "h",
        r -> r[:sp_viral_patch].t_eclipse,
        span(0.2, 4.0, "EV021";
             note = "Viral eclipse duration until extracellular virions exceed 1e-7 virions/voxel in leukocyte-free epithelium");
        scenario = "CAL", scale = :spatial, label = "Viral eclipse duration"),

    Obs("vrna_accumulation_slowdown", "Spatial transport, eclipse, and viral restriction",
        [:sp_viral_patch], "fold",
        r -> r[:sp_viral_patch].slowdown,
        point(4.7, "EV036"; factor = 2.5,
              note = "Ratio of day-1 (8-24 h) to day-2 (24-48 h) vRNA accumulation rate");
        scenario = "CAL", scale = :spatial, label = "Late vRNA replication slowdown"),

    Obs("ifn_vrna_reduction", "Spatial transport, eclipse, and viral restriction",
        [:sp_viral_patch], "fold",
        r -> r[:sp_viral_patch].ifn_reduction,
        span(10.0, 20.0, "EV023, EV024";
             note = "Fold suppression of 24 h intracellular vRNA following 24 h IFN-I (0.05 nM) pretreatment");
        scenario = "CAL", scale = :spatial, label = "IFN-I suppression of vRNA"),
]

"""All 72 Stage 1 calibration intervals (69 cellular ODE + 3 leukocyte-free viral replication)."""
const STAGE1_BENCHMARKS = vcat(STAGE1_CELLULAR_BENCHMARKS, STAGE1_MONOCULTURE_BENCHMARKS)

"""All 75 quantitative calibration intervals in exact `J_1..J_75` Jacobian column order."""
const CALIBRATION_QUANTITATIVE_BENCHMARKS = vcat(
    STAGE1_CELLULAR_BENCHMARKS,
    STAGE2_TRANSPORT_BENCHMARKS,
    STAGE1_MONOCULTURE_BENCHMARKS,
)

length(CALIBRATION_QUANTITATIVE_BENCHMARKS) == 75 ||
    error("Expected 75 quantitative calibration benchmarks, found $(length(CALIBRATION_QUANTITATIVE_BENCHMARKS))")

# --- Uninfected homeostatic resting baselines (9 baselines, Supplementary Table S11)

const RESTING_BASELINE_BENCHMARKS = Obs[
    Obs("zbp1_rest", "Uninfected resting baselines", [:resting_mucosa], "nM",
        r -> r[:resting_mucosa].zbp1_nM,
        nomeasure("EV308";
                  note = "Tonic-IFN-supported intracellular ZBP1 baseline in quiescent epithelial cells"),
        scenario = "REST", scale = :intracellular, label = "Resting epithelial ZBP1"),

    Obs("ros_rest", "Uninfected resting baselines", [:resting_mucosa], "nM",
        r -> r[:resting_mucosa].ros_nM,
        nomeasure("EV408";
                  note = "Sublethal cytoplasmic H2O2-equivalent baseline in quiescent epithelial cells"),
        scenario = "REST", scale = :intracellular, label = "Resting cytosolic ROS"),

    Obs("ifn_i_rest", "Uninfected resting baselines", [:resting_mucosa], "pg/mL",
        r -> r[:resting_mucosa].ifn_i_pg_ml,
        nomeasure("EV462, EV797";
                  note = "Tonic type I interferon concentration in uninfected epithelial mucosa (20 kDa)"),
        scenario = "REST", scale = :spatial, label = "Resting mucosal IFN-I"),

    Obs("ifn_ii_rest", "Uninfected resting baselines", [:resting_mucosa], "nM",
        r -> r[:resting_mucosa].ifn_ii_nM,
        nomeasure("EV801, EV802";
                  note = "Quiescent mucosal IFN-gamma reference ceiling in uninfected tissue"),
        scenario = "REST", scale = :spatial, label = "Resting mucosal IFN-gamma"),

    Obs("ifn_iii_rest", "Uninfected resting baselines", [:resting_mucosa], "pg/mL",
        r -> r[:resting_mucosa].ifn_iii_pg_ml,
        nomeasure("EV463";
                  note = "Tonic type III interferon concentration in uninfected 3D epithelial slab (20 kDa)"),
        scenario = "REST", scale = :spatial, label = "Resting mucosal IFN-III"),

    Obs("ccl2_rest", "Uninfected resting baselines", [:resting_mucosa], "pg/mL",
        r -> r[:resting_mucosa].ccl2_pg_ml,
        nomeasure("EV786";
                  note = "Undiluted interstitial CCL2 equilibrium concentration in uninfected mucosa (8.6 kDa)"),
        scenario = "REST", scale = :spatial, label = "Resting tissue CCL2"),

    Obs("cxcl8_rest", "Uninfected resting baselines", [:resting_mucosa], "pg/mL",
        r -> r[:resting_mucosa].cxcl8_pg_ml,
        nomeasure("EV793";
                  note = "Undiluted interstitial CXCL8 equilibrium concentration in uninfected mucosa (8.4 kDa)"),
        scenario = "REST", scale = :spatial, label = "Resting tissue CXCL8"),

    Obs("cxcl10_rest", "Uninfected resting baselines", [:resting_mucosa], "pg/mL",
        r -> r[:resting_mucosa].cxcl10_pg_ml,
        nomeasure("EV788, EV789";
                  note = "Quiescent tissue CXCL10 baseline in uninfected mucosa (8.7 kDa)"),
        scenario = "REST", scale = :spatial, label = "Resting tissue CXCL10"),

    Obs("damp_rest", "Uninfected resting baselines", [:resting_mucosa], "nM",
        r -> r[:resting_mucosa].damp_nM,
        nomeasure("EV795, EV796";
                  note = "Absence of extracellular HMGB1/DAMPs in healthy uninfected mucosa"),
        scenario = "REST", scale = :spatial, label = "Resting extracellular DAMP"),
]

# --- Unmeasured cellular diagnostics & qualitative pathway checks (19 + 8 = 27)

const CALIBRATION_INTRA_DIAGNOSTICS = Obs[
    Obs("necrosome_total", "Diagnostic (no empirical window)", [:tsi], "nM",
        r -> peak_sum(r[:tsi], NECROSOME_FORMS),
        nomeasure("EV296, EV297"; note = "Peak total necrosome concentration under TSI");
        scenario = "DIAG", scale = :intracellular, label = "Necrosome total"),

    Obs("fraction_ripk1_in_necrosomes", "Diagnostic (no empirical window)", [:tsi], "pool_fraction",
        r -> pool_fractions(r[:tsi].sol(2.0), r[:tsi].p).RIPK1_in_necrosomes,
        nomeasure("EV290"; note = "Fraction of cellular RIPK1 in necrosomes at 2 h");
        scenario = "DIAG", scale = :intracellular, label = "Fraction RIPK1 in necrosomes"),

    Obs("fraction_ripk3_in_necrosomes", "Diagnostic (no empirical window)", [:tsi], "pool_fraction",
        r -> pool_fractions(r[:tsi].sol(2.0), r[:tsi].p).RIPK3_in_necrosomes,
        nomeasure("EV291"; note = "Fraction of cellular RIPK3 in necrosomes at 2 h");
        scenario = "DIAG", scale = :intracellular, label = "Fraction RIPK3 in necrosomes"),

    Obs("fraction_mlkl_membrane", "Diagnostic (no empirical window)", [:tsi], "pool_fraction",
        r -> pool_fractions(r[:tsi].sol(2.0), r[:tsi].p).MLKL_membrane,
        nomeasure("EV289"; note = "Membrane-inserted fraction of MLKL at 2 h");
        scenario = "DIAG", scale = :intracellular, label = "Fraction MLKL membrane"),

    Obs("zbp1_sensor_fraction_in_necrosomes", "Diagnostic (no empirical window)", [:virus_necro], "fraction",
        r -> (z = sum_at(r[:virus_necro], ["necroptosis.sNecrosome_Z", "necroptosis.aNecrosome_Z"], 48.0);
              rr = sum_at(r[:virus_necro], ["necroptosis.sNecrosome_R", "necroptosis.aNecrosome_R"], 48.0);
              z / max(z + rr, 1e-30)),
        nomeasure(; note = "ZBP1 sensor-branch share in necrosomes at 48 h of viral infection");
        scenario = "DIAG", scale = :intracellular, label = "ZBP1 sensor-branch share in necrosomes"),

    Obs("membrane_mlkl_fraction_infected", "Diagnostic (no empirical window)", [:virus_necro], "pool_fraction",
        r -> maximum(at(r[:virus_necro], "necroptosis.mpMLKL", t) /
                     max(sum_at(r[:virus_necro], MLKL_FORMS, t), 1e-30)
                     for t in r[:virus_necro].sol.t),
        nomeasure(; note = "Peak membrane pMLKL pool fraction in infected cells");
        scenario = "DIAG", scale = :intracellular, label = "Membrane pMLKL pool fraction in infected cells"),

    Obs("necroptosis_to_pyroptosis_pore_ratio", "Diagnostic (no empirical window)", [:virus_necro], "ratio",
        r -> (pf = perforated_fraction(r[:virus_necro].sol(48.0), r[:virus_necro].p);
              pf.mlkl / max(pf.gsdme, 1e-30)),
        nomeasure(; note = "Ratio of MLKL to GSDME perforated membrane area at 48 h of viral infection");
        scenario = "DIAG", scale = :intracellular, label = "Necroptotic-to-pyroptotic membrane pore ratio"),

    Obs("cleaved_caspase3_pool_fraction", "Diagnostic (no empirical window)", [:tnf_chx], "pool_fraction",
        r -> maximum((at(r[:tnf_chx], "core.aCASP3", t) +
                      at(r[:tnf_chx], "apoptosis.XIAP_CASP3", t)) /
                     max(sum_at(r[:tnf_chx], CASP3_FORMS, t), 1e-30)
                     for t in r[:tnf_chx].sol.t),
        nomeasure(; note = "Total cleaved caspase-3 (free + XIAP-bound) fraction of pool");
        scenario = "DIAG", scale = :intracellular, label = "Cleaved caspase-3 fraction of total pool"),

    Obs("free_active_caspase3_pool_fraction", "Diagnostic (no empirical window)", [:tnf_chx], "pool_fraction",
        r -> maximum(at(r[:tnf_chx], "core.aCASP3", t) /
                     max(sum_at(r[:tnf_chx], CASP3_FORMS, t), 1e-30)
                     for t in r[:tnf_chx].sol.t),
        nomeasure(; note = "Free XIAP-unbound active caspase-3 fraction of pool");
        scenario = "DIAG", scale = :intracellular, label = "Free XIAP-unbound active caspase-3 fraction"),

    Obs("momp_duration", "Diagnostic (no empirical window)", [:tnf_chx], "min",
        r -> span_between(r[:tnf_chx], "apoptosis.aBAXBAK", 0.1, 0.9) * MIN_PER_H,
        nomeasure("EV363"; note = "10%->90% rise time of active aBAXBAK"),
        scenario = "DIAG", scale = :intracellular, label = "MOMP duration"),

    Obs("time_stimulus_to_ripk1_fadd", "Diagnostic (no empirical window)", [:tsi], "min",
        r -> t_sum_detectable(r[:tsi], FADD_RIPK1_FORMS, FADD_FORMS, 0.05) * MIN_PER_H,
        nomeasure("EV260, EV261"; note = "Time to 5% FADD recruitment into RIPK1 complexes"),
        scenario = "DIAG", scale = :intracellular, label = "Time stimulus to RIPK1:FADD"),

    Obs("perforated_fraction", "Diagnostic (no empirical window)", [:tsi], "area_fraction",
        r -> maximum(perforated_fraction(u, r[:tsi].p).total for u in r[:tsi].sol.u),
        nomeasure("EV404"; note = "Peak perforated fraction of plasma membrane surface area under TSI"),
        scenario = "DIAG", scale = :intracellular, label = "Perforated fraction"),

    Obs("nfkb_activity_mean_24h", "Diagnostic (no empirical window)", [:virus], "pool_fraction",
        r -> (v = series(r[:virus], "tnf_nfkb.aNFkB"); t = r[:virus].sol.t;
              acc = 0.0;
              for k in 2:length(t)
                  t[k - 1] >= 24.0 && break
                  t_end = min(t[k], 24.0)
                  v_end = t[k] <= 24.0 ? v[k] : at(r[:virus], "tnf_nfkb.aNFkB", 24.0)
                  acc += 0.5 * (v[k - 1] + v_end) * (t_end - t[k - 1])
              end;
              (acc / 24.0) / max(sum_at(r[:virus], NFKB_FORMS, 0.0), 1e-30)),
        nomeasure("EV218"; note = "Time-averaged active NF-kB pool fraction over 0-24 h of viral infection"),
        scenario = "DIAG", scale = :intracellular, label = "Mean 24 h NF-kB activity"),

    Obs("apoptosis_peak_stress_level", "Diagnostic (no empirical window)", [:ros_scan], "nM",
        ros_level_of_max_casp3,
        nomeasure("EV400, EV401"; note = "Cytosolic ROS concentration yielding maximal caspase-3 activation"),
        scenario = "DIAG", scale = :intracellular, label = "Apoptosis peak stress level"),

    Obs("irf1_decline_under_ifn_ii", "Diagnostic (no empirical window)", [:ifng], "fractional_decline",
        r -> (pk = peak(r[:ifng], "signaling.IRF1");
              (pk - at(r[:ifng], "signaling.IRF1", 24.0)) / max(pk, 1e-30)),
        nomeasure("EV140"; note = "Fractional decline of IRF1 from peak to 24 h under continuous IFN-gamma"),
        scenario = "DIAG", scale = :intracellular, label = "IRF1 decline under IFN-gamma"),

    Obs("cgamp_peak_intracellular", "Diagnostic (no empirical window)", [:virus], "nM",
        r -> peak(r[:virus], "signaling.cGAMP_int"),
        nomeasure("EV139"; note = "Peak intracellular cGAMP concentration during isolated viral infection"),
        scenario = "DIAG", scale = :intracellular, label = "Peak intracellular cGAMP"),

    Obs("mda5_rise_time", "Diagnostic (no empirical window)", [:ifn1], "h",
        r -> (b0 = start(r[:ifn1], "signaling.MDA5");
              b24 = at(r[:ifn1], "signaling.MDA5", 24.0);
              tcross(r[:ifn1], "signaling.MDA5", b0 + 0.5 * (b24 - b0))),
        nomeasure("EV147"; note = "Time to half-maximal 24 h MDA5 protein induction under IFN-I"),
        scenario = "DIAG", scale = :intracellular, label = "MDA5 rise time"),

    Obs("infected_cell_lifetime", "Diagnostic (no empirical window)", [:virus], "h",
        r -> death_time(r[:virus]),
        nomeasure("EV025, EV026"; note = "Isolated infected epithelial lifetime prior to immune clearance"),
        scenario = "DIAG", scale = :intracellular, label = "Infected cell lifetime"),

    Obs("production_to_content_ratio", "Diagnostic (no empirical window)", [:virus], "fold",
        r -> virions_released(r[:virus]) /
             max(peak_until(r[:virus], "virus.V_assembled", death_time(r[:virus])), 1e-30),
        nomeasure("EV033"; note = "Ratio of cumulative exported virions to peak intracellular virion content"),
        scenario = "DIAG", scale = :intracellular, label = "Production to content ratio"),
]

const CALIBRATION_QUALITATIVE_CHECKS = Obs[
    Obs("resting_viability_96h", "Qualitative pathway checks", [:rest], "binary",
        r -> isinf(death_time(r[:rest])) ? 1.0 : 0.0,
        nomeasure(; note = "Unperturbed resting cell remains viable over 96 h (death_time == Inf)");
        scenario = "QUAL", scale = :intracellular),

    Obs("resting_low_apoptotic_drive", "Qualitative pathway checks", [:rest], "fraction",
        r -> final(r[:rest], "apoptosis.proteolysis") / max(commitment_thresholds(U_REST, r[:rest].p).apoptotic, 1e-12),
        nomeasure(; note = "Resting apoptotic commitment ratio remains <0.05"),
        scenario = "QUAL", scale = :intracellular),

    Obs("resting_low_lytic_drive", "Qualitative pathway checks", [:rest], "fraction",
        r -> final(r[:rest], "stress.membrane_damage") / max(commitment_thresholds(U_REST, r[:rest].p).lytic, 1e-12),
        nomeasure(; note = "Resting lytic membrane commitment ratio remains <0.05"),
        scenario = "QUAL", scale = :intracellular),

    Obs("ace2_surface_depletion_infection", "Qualitative pathway checks", [:virus], "fraction",
        r -> at(r[:virus], "virus.ACE2_free", 24.0) / max(start(r[:virus], "virus.ACE2_free"), 1e-30),
        nomeasure("EV016, EV017"; note = "Surface ACE2 downregulation during productive infection"),
        scenario = "QUAL", scale = :intracellular),

    Obs("virion_assembly_onset_virus", "Qualitative pathway checks", [:virus], "h",
        r -> tcross(r[:virus], "virus.V_assembled", 1.0),
        nomeasure("EV035"; note = "Earliest intracellular assembly of >=1 virion"),
        scenario = "QUAL", scale = :intracellular),

    Obs("ifn_i_transcriptional_driver_virus", "Qualitative pathway checks", [:virus], "nM",
        r -> peak(r[:virus], "signaling.aSTING") + peak(r[:virus], "signaling.aMDA5"),
        nomeasure("EV037, EV038, EV039, EV798, EV799"; note = "Activation of innate IFN-I/III drivers in infected cells"),
        scenario = "QUAL", scale = :intracellular),

    Obs("ifn_iii_autocrine_signaling_intact", "Qualitative pathway checks", [:cxcl10_virus], "nM",
        r -> peak(r[:cxcl10_virus], "signaling.aISGF3"),
        nomeasure("EV803, EV804"; note = "ISGF3 activation under combined viral + autocrine IFN-I/III signaling"),
        scenario = "QUAL", scale = :intracellular),

    Obs("tnf_nfkb_activation_virus", "Qualitative pathway checks", [:virus], "nM",
        r -> peak(r[:virus], "tnf_nfkb.aNFkB") - start(r[:virus], "tnf_nfkb.aNFkB"),
        nomeasure("EV814"; note = "Positive NF-kB induction during viral replication"),
        scenario = "QUAL", scale = :intracellular),
]

const CALIBRATION_QUALITATIVE_BENCHMARKS = vcat(CALIBRATION_INTRA_DIAGNOSTICS, CALIBRATION_QUALITATIVE_CHECKS)

"""Cellular benchmarks evaluated during Stage 1 sensitivity screening (`69` quantitative + `19` diagnostic)."""
const ENTRIES = vcat(STAGE1_CELLULAR_BENCHMARKS, CALIBRATION_INTRA_DIAGNOSTICS)

"""Complete calibration benchmark registry (zero `:valid` leakage)."""
const CALIBRATION_BENCHMARKS = vcat(
    CALIBRATION_QUANTITATIVE_BENCHMARKS,
    RESTING_BASELINE_BENCHMARKS,
    CALIBRATION_QUALITATIVE_BENCHMARKS,
)

all(e -> e.role !== :valid, CALIBRATION_BENCHMARKS) ||
    error("Held-out validation (:valid) leakage detected inside CALIBRATION_BENCHMARKS!")
