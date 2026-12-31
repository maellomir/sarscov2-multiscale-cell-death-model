# Data Dictionary (`release_code/results/`)

This directory contains all standardized numerical output tables and trajectory caches backing the Main Manuscript (Results Sections 2.1–2.6, Tables 1–6, Figures 3–15) and Supporting Information (Supplementary Sections S2–S5, Supplementary Tables S1–S23, Supplementary Figures S1–S15).

## Formatting and Naming Conventions

1. **Column naming**: Every CSV header strictly follows lowercase `snake_case` (`^[a-z][a-z0-9_]*$`).
2. **Missing / undefined conditional values**: Conditional ratios that are mathematically undefined on a given replicate (for example, `p_inf_given_apo` when zero cells underwent apoptosis in that run) are encoded as empty strings `""`. One-sided unbounded limits or real eigenmode oscillation periods (`imag_per_h == 0`) are encoded as `Inf`.
3. **Summary statistic suffixes**: Multi-seed summary tables append standard suffixes to base observable names:
   - `_mean`, `_sd`, `_sem`: sample mean, sample standard deviation, and standard error of the mean across finite replicates.
   - `_median`, `_q25`, `_q75`: median ($50\text{th}$ percentile) and interquartile range ($25\text{th}$ and $75\text{th}$ percentiles).
   - `_p05`, `_p95`: $5\text{th}$ and $95\text{th}$ percentiles.
   - `_rel_pct_median`, `_rel_pct_q25`, `_rel_pct_q75`: paired common-random-number (CRN) relative percentage change $100 \cdot (y - y_{\mathrm{ref}}) / y_{\mathrm{ref}}$ relative to the matched reference condition.
4. **Physical units**:
   - Time: hours (`_h`, `time_h`, `onset_h`, `peak_h`), minutes (`_min`), seconds (`wall_s`, `wall_seconds`), days (`_d`).
   - Length / area / volume: micrometers (`_um`), square millimeters (`_mm2`), cubic micrometers (`_um3`).
   - Concentration / molar amount: nanomolar (`_nm` or PDE fields `TNF`, `IFN_I`, `IFN_III`, `IFN_II`, `DAMP`, `CCL2`, `CXCL10`, `CXCL8`, `IL12_18`, `FMS`, which are stored in $\mathrm{nM}$ unless explicitly suffixed `_pm` for picomolar or `_pg_ml`), femtomole-hours (`_fmol_auc`), infectious virions / copies (`V` field in virions/voxel or `v_tot_virions_auc` in virion$\cdot\mathrm{h}$), focus-forming units (`_ffu`).
   - Histological section density: cells per $\mathrm{mm}^2$ on $2\;\mu\mathrm{m}$ sections (`_na_96`, `_na_120`, stereologically converted via Abercrombie nuclear diameter or empirical neutrophil serial-slice hits).

---

## 1. `01_baseline_and_stability/` — Resting Stability, Solver Convergence, and Baseline Low-Dose Infection
*(Manuscript Results Section 2.2; Materials and Methods 4.7.1–4.7.2; Supplementary Section S4.1; Figures 4, 5, S5, S6; Table S15)*

| File | Rows × Cols | Description and Key Columns |
| :--- | :---: | :--- |
| `homeostasis_conserved_moieties.csv` | `4 × 3` | Structural conservation laws of the resting 84-ODE intracellular network: `invariant_id`, `singular_value`, algebraic `formula`. |
| `homeostasis_jacobian_spectrum.csv` | `80 × 5` | Eigenvalue spectrum of the 84-ODE Jacobian linearized around $\mathbf{y}_{\mathrm{rest}}$ across all 80 active modes ($\sigma > 10^{-9}$): `mode_rank` ($1=$ slowest to $80=$ fastest), `real_per_h` ($\mathrm{h}^{-1}$, all $< 0$), `imag_per_h` ($\mathrm{h}^{-1}$), `relaxation_tau_h` ($-1/\operatorname{Re}\lambda_k$, $\mathrm{h}$), `osc_period_h` ($\mathrm{h}$). |
| `homeostasis_single_cell_pulses_summary.csv` | `6 × 9` | $240\;\mathrm{h}$ recovery of isolated resting epithelial cells following transient $1\;\mathrm{h}$ cytokine pulses or direct pore-intermediate perturbations: `scenario`, `max_rel_dev_peak`, `rel_dev_96h`, `rel_dev_240h`, `peak_proteolysis`, `peak_mpmlkl_frac`, `peak_mgsdme`, `peak_damage`, `committed` ($0/1$). |
| `homeostasis_single_cell_pulses_timeseries.csv` | `1,491 × 3` | Continuous $0$–$240\;\mathrm{h}$ relative state deviation trajectories for each single-cell perturbation (`scenario`, `time_h`, `rel_dev`; Figure S5B). |
| `homeostasis_sterile_3d_pulse_240h_timeseries.csv` | `241 × 7` | $240\;\mathrm{h}$ relaxation of an uninfected $400 \times 400 \times 400\;\mu\mathrm{m}^3$ mucosal block ($5{,}408$ epithelial cells) after a central ($r \le 50\;\mu\mathrm{m}$) sterile mediator pulse: `time_h`, `max_rel_deviation`, `n_epi_alive`, `n_deaths`, `pde_tnf_epi_max_nm`, `pde_damp_stroma_p95_nm`, `ode_byst_avp_p90_nm` (Figure S5C). |
| `homeostasis_mock_3d_240h_timeseries.csv` | `25 × 19` | Unperturbed $240\;\mathrm{h}$ ($10\;\mathrm{d}$) resting homeostasis verification on the full $800 \times 800 \times 400\;\mu\mathrm{m}^3$ domain ($21{,}632$ epithelial cells, $V = 0$): `time_h`, `n_alive`, `n_dead`, `n_ode_active`, recruited/activated leukocyte counts (`n_neu_rec`, `n_mac_rec`, `n_nk_rec`, `n_mac_act`, `n_nk_act`), `max_endo_act`, mean/max extracellular fields ($\mathrm{nM}$), and mean free surface receptors (molecules/cell). |
| `baseline_100seeds_replicates.csv` | `100 × 78` | Per-replicate endpoints across $100$ productive $120\;\mathrm{h}$ baseline mucosal infections ($800 \times 800 \times 400\;\mu\mathrm{m}^3$, $55\;\mathrm{FFU}$ apical salivary film, $\ge 1$ productive entry): `seed`, `n_founders`, `n_inoculated`, `n_epithelial` ($21{,}632$), survival and cumulative deaths at $96\;\mathrm{h}$ and $120\;\mathrm{h}$ (`alive_120h`, `survival_frac_120h`, `n_deaths`), pathway and infection-state attribution (`n_necroptosis`, `n_apoptosis`, `n_pyroptosis`, `n_secondary_necrosis`, `n_necro_inf`, `n_necro_byst`, `n_apo_inf`, `n_apo_byst`, `n_pyro_inf`, `n_pyro_byst`, `p_inf_given_necro`, `p_inf_given_apo`, `p_inf_given_pyro`), intracellular virion content at death (`median_v_necro`, `median_v_apo`, `median_v_pyro`), $90\text{th}$-percentile lesion radii (`r90_inf_peak_um`, `r90_dead_120h_um`, $\mu\mathrm{m}$), peak extracellular fields (`peak_v`..`peak_fms`, `peak_stroma_damp_p95_nm`), leukocyte arrival/peak/section-density metrics (`neu_*`, `mac_*`, `nk_*`, `immune_order_ok`), IFN-restricted low-permissiveness fraction (`perm_low_pct_grid_max`, `%`), and runtime (`wall_seconds`). |
| `baseline_100seeds_summary_stats.csv` | `77 × 10` | Ensemble summary statistics across all 77 endpoint metrics of `baseline_100seeds_replicates.csv`: `metric`, `n_valid`, `mean`, `sd`, `sem`, `median`, `q25`, `q75`, `min`, `max`. |
| `baseline_ensemble_timeseries.csv` | `241 × 2,066` | High-resolution $0$–$120\;\mathrm{h}$ ($\Delta t = 0.5\;\mathrm{h}$) ensemble time courses (`_mean`, `_sd`, `_median`, `_q25`, `_q75` across $n=100$ seeds) for epithelial states (`n_epi_*`), cumulative death modes (`cum_*`), lesion radii (`plaque_r90_*_um`), leukocyte populations (`n_mac_*`, `n_nk_*`, `n_neu_*`), all 11 PDE fields across epithelial/apical/stromal zones (`pde_*`), and intracellular ODE species stratified by infected (`ode_inf_*`) vs bystander (`ode_byst_*`) cells (Figure 4). |
| `baseline_radial_kymographs.json` | JSON | Radially and depth-binned spatiotemporal profiles (`times_h`: $0..120\;\mathrm{h}$; `r_um`: $25$ radial annuli $7.5..367.5\;\mu\mathrm{m}$; `z_pde_um`) averaged across the $100$ baseline simulations for Figure 5 (`fig_r2_radial_kymographs`). |
| `numerical_convergence_full800_summary.csv` | `6 × 39` | Summary across 6 numerical solver configurations (`ref_baseline`, `strict_ode_100x`, `fine_pde_sub_2x`, `strict_wake_10x`, `half_dt_abm_0p05h`, `fine_mesh_ref6` with $163.9\times 10^6$ voxels) $\times 8$ shared CRN seeds on $800 \times 800 \times 400\;\mu\mathrm{m}^3$ ($55\;\mathrm{FFU}$), including paired CRN relative differences (`_rel_pct_*`; Figure S6, Table S15). |
| `numerical_convergence_full800_replicates.csv` | `48 × 47` | Individual replicate outcomes ($6\text{ solver arms} \times 8\text{ seeds} = 48$ runs) backing `numerical_convergence_full800_summary.csv`. |

---

## 2. `02_calibration_and_validation/` — Parameterization, Sequential Calibration, and Independent Validation
*(Manuscript Results Section 2.3.1; Materials and Methods 4.6; Supplementary Sections S2, S3, S5.3; Figures 6, 7, S2–S4, S7; Tables 1, S9–S14, S23)*

| File | Rows × Cols | Description and Key Columns |
| :--- | :---: | :--- |
| `parameter_catalog_385params.csv` | `385 × 23` | Complete catalog of all 385 biophysical parameters across 14 modules: `module_code`, `module_title`, `parameter_id`, `latex_symbol`, `parameter_name`, `unit`, `model_value`, `status_code`, `parameterization_status` (`direct`, `derived`, `calibrated`), `primary_range_lower`, `primary_range_upper`, `primary_range_meaning`, empirical literature ranges (`empirical_range_*`), `benchmark_target_corridor`, `prior_box_bounds`, `derivation_formula_or_calibration_target`, `evidence_card_ids`, `bibtex_citekeys` (Supplementary Table S23). |
| `calibration_and_validation_observables.csv` | `141 × 16` | Master evaluation table of all 141 simulated observables: `75` calibration intervals (`role = calib`, `scenario_id = CAL`), `39` held-out validation intervals (`role = valid`, `scenario_id = V1..V6`), and `27` unmeasured diagnostic readouts (`role = nomeasure`, `scenario_id = DIAG`). Columns: `scenario_id`, `role`, `scale` (`intracellular` / `spatial`), `pathway_group`, `obs_id`, `observable_label`, `model_val`, `lo`, `hi`, `unit`, normalized window coordinate `z_norm` ($[-1, +1]$ inside target interval), `norm_mode`, `status` (`PASS` / `DIAGNOSTIC`), `ev_cards`, `citekeys`, `bio_system` (Figures 7, S7; Tables S10–S14). |
| `calibration_perturbation_screening_83params.csv` | `83 × 5` | Stage 1 local $1.3$-fold sensitivity screening partitioning the 83 intracellular calibrated parameters into 3 decoupled optimization blocks (`G1`, `G2`, `G3`, $64$ sensitive parameters) and `19` locally flat constants (`INS`): `calibration_group`, `module_code`, `parameter_id`, `max_elasticity`, `benchmark_dominance_share` (Figure S4B). |

---

## 3. `03_identifiability_and_sensitivity/` — Identifiability, Global Sensitivity, and Outcome Regimes
*(Manuscript Results Sections 2.3.2 and 2.4; Materials and Methods 4.7.3–4.7.4; Supplementary Sections S4.2 and S4.3; Figures 8–11, S8–S11; Tables 3, 4, S16–S18; S3 File `interactive_phase_3d.html`)*

### 3A. Practical and Predictive Identifiability

| File | Rows × Cols | Description and Key Columns |
| :--- | :---: | :--- |
| `identifiability_master_99params.csv` | `99 × 19` | Master identifiability classification across all 99 calibrated parameters (`87` profiled via nonlinear re-optimization on the 75 calibration benchmarks + `12` leukocyte/endothelial constants scanned in 3D mucosa): `param_idx`, `axis_id`, `stage`, `module`, `module_label`, `param`, `status_code`, `eval_mode`, baseline `v0`, search bounds (`box_lo`, `box_hi`), frozen bounds (`froz_lo`, `froz_hi`), feasible profile bounds (`prof_lo`, `prof_hi`, `span_ratio`), `ident_class` (`two_sided_data`, `lower_bounded`, `upper_bounded`, `prior_bounded`, `compensatory_plateau`, `locally_flat`), `limiting_gates`, `compensators_or_3d` (Figures 8, S8; Table 3). |
| `identifiability_module_breakdown.csv` | `14 × 10` | Per-module counts of identifiability classes across all 99 calibrated parameters (Supplementary Table S16). |
| `identifiability_reopt_87params.csv` | `87 × 26` | Detailed nonlinear profile re-optimization summary for all 87 Stage 1/2 parameters (`froz_lo/hi`, `reopt_data_lo/hi`, `reopt_tot_lo/hi`, `max_j_frozen`, `max_j_reopt`, `limiting_benchmarks`, `edge_compensators`). |
| `identifiability_profiles/axis_01..87_profile.csv` | `87 files` (`~15–45 × 30` each) | Complete step-by-step frozen (`j_frozen`, `n_fail_frozen`, `worst_frozen`) and re-optimized (`j_reopt`, `j_total_with_prior`, `n_fail_reopt`, `worst_reopt`, `max_comp_param`, `max_comp_fold`) profile likelihood curves across $\theta_j \in [b_{\min,j}, b_{\max,j}]$ (Figures 8C, S9). |
| `identifiability_immune_12params_bounds.csv` | `12 × 15` | Feasible bounds for the 12 Stage 2 leukocyte and endothelial parameters evaluated across 1,056 3D mucosal runs against Scenario `V1` benchmarks. |
| `identifiability_immune_12params_scans.csv` | `740 × 16` | Per-grid-point 3D mucosal ensemble scan results ($12$ seeds/point on $150 \times 150 \times 300\;\mu\mathrm{m}^3$, $\mathrm{MOI}=2$) for the 12 Stage 2 immune parameters: `param_idx`, `module`, `param`, `v0`, `val`, `n_seeds`, `ens_gates_pass`, `ens_max_miss`, `ens_sum_miss`, `ens_worst_gate`, `deaths_mean`, `deaths_sd`. |
| `identifiability_halton_audit_summary.csv` | `3 × 10` | Joint calibration constraint audit across $450$ Halton vectors ($150$ each at $\pm 10\%$, $\pm 30\%$, and $0.25$–$4\times$ around $\boldsymbol{\theta}_0$): `cloud_mode`, `n_samples`, `n_viable_homeostasis`, `n_pass_all_75`, `pass_rate_pct`, `min_n_fail`, `median_n_fail`, `p90_n_fail`, `min_j`, `median_j`. |
| `identifiability_halton_450vectors.csv` | `450 × 9` | Per-vector calibration benchmark failure counts (`n_fail_75`) and logarithmic loss (`j_sum_miss_75`) across all 450 Halton audit vectors (Figure 8B). |
| `identifiability_predictive_ensemble_small3d.csv` | `24 × 22` | Predictive equivalence test across 24 maximally separated feasible parameter vectors ($J_{\mathrm{prof}} = 0$) on $150 \times 150 \times 300\;\mu\mathrm{m}^3$ ($\mathrm{MOI}=2$, $12$ seeds/vector $= 288$ runs). |
| `identifiability_predictive_ensemble_full800.csv` | `24 × 21` | Predictive equivalence test across the same 24 maximally separated feasible parameter vectors on the full $800 \times 800 \times 400\;\mu\mathrm{m}^3$ mucosal domain ($55\;\mathrm{FFU}$, $8$ seeds/vector $= 192$ runs; Figure 8D). |

### 3B. Global Sensitivity, Outcome Regimes, and Phase Maps

| File | Rows × Cols | Description and Key Columns |
| :--- | :---: | :--- |
| `sensitivity_viability_and_robustness_summary.csv` | `2 × 11` | Resting homeostasis viability and benchmark retention across the narrow ($\pm 30\%$, $N=350$) and wide ($0.25$–$4\times$, $N=650$) Halton parameter clouds (Figure 9A). |
| `sensitivity_viability_drivers.csv` | `99 × 3` | Mann–Whitney rank-biserial correlation (`rb_nonviable_vs_viable`) of all 99 calibrated parameters with loss of resting uninfected homeostasis. |
| `sensitivity_ensemble_means.csv` | `1,000 × 40` | 10-seed 3D mucosal ensemble means ($150 \times 150 \times 300\;\mu\mathrm{m}^3$, $\mathrm{MOI}=2$, $10{,}000$ runs) for every Halton vector (`sample_id = 1..1000`), including 4D $K$-means `regime` (`rapid_containment`, `focal_clearance`, `viral_persistence`, `hyperinflammatory`), `death_arch`, `v_retention_ratio` ($V_{120}/V_{\mathrm{peak}}$), `survival_frac_mean`, death attribution means, `auc_v_mean`, `stroma_damp_p95_mean`, and Scenario `V1` benchmark readouts (`gate_*`; Figures 9–11). |
| `sensitivity_sample_trajectories.csv` | `10,000 × 6` | Mean temporal trajectories (`time_h` $\in \{12, 24, 36, 48, 60, 72, 84, 96, 108, 120\}\;\mathrm{h}$) per `sample_id`: `pde_v_mean`, `stroma_damp_p95_nm`, `cum_deaths_mean` (Figure 10). |
| `sensitivity_prcc_endpoints.csv` | `792 × 6` | Partial Rank Correlation Coefficients (`prcc`), Student `t_stat`, two-sided `p_val`, and Benjamini–Hochberg `fdr_q` across all 99 parameters for 8 key endpoint observables on the wide viable cloud (Figure 9B, Table S17). |
| `sensitivity_prcc_dynamic_trajectories.csv` | `5,940 × 6` | Time-resolved $\mathrm{PRCC}(t)$ and `fdr_q` trajectories ($12$–$120\;\mathrm{h}$) across all 99 parameters for 6 observables (`cum_deaths`, `ode_byst_AVP_mean`, `ode_inf_mpMLKL_mean`, `pde_IFN_III_mean`, `pde_V_mean`, `stroma_DAMP_p95`; Figure 9C,D). |
| `sensitivity_outcome_regimes_summary.csv` | `4 × 9` | Summary of the 4 unsupervised $K$-means infection outcome regimes across narrow and wide Halton clouds (Table 4). |
| `sensitivity_regime_switch_drivers.csv` | `99 × 6` | Rank-biserial correlation drivers (`rb_step1_lytic_vs_rapid`, `rb_step2_collapse_vs_focal`, `rb_stroma_switch`, `rb_hyperinflammatory_vs_contained`) separating outcome regimes (Figure 10, Table S18). |
| `sensitivity_death_modalities_by_regime.csv` | `4 × 15` | Cell death pathway composition and dominant execution architecture across the 4 outcome regimes (Figure 11). |
| `sensitivity_death_switch_prcc.csv` | `297 × 7` | PRCC and `fdr_q` across all 99 parameters for death-pathway switching metrics (`bystander_apoptosis_count`, `infected_apoptosis_share`, `secondary_necrosis_count`; Figure 11). |
| `sensitivity_full800_regime_bridge_summary.csv` | `8 × 39` | Verification of all 4 outcome regimes on the full $800 \times 800 \times 400\;\mu\mathrm{m}^3$ mucosal domain at $55$ and $500\;\mathrm{FFU}$. |
| `sensitivity_full800_regime_bridge_replicates.csv` | `640 × 47` | All $640$ full-domain ($800 \times 800 \times 400\;\mu\mathrm{m}^3$) 3D runs ($80$ parameter sets $\times$ $2$ doses $\times$ $4$ seeds) backing `sensitivity_full800_regime_bridge_summary.csv`. |
| `regime_2d_phase_diagrams_summary.csv` | `450 × 15` | Pairwise 2D parameter phase planes (`plane`, grid indices `ix`, `iy`, `log2_x`, `log2_y`, `scale_x`, `scale_y`, `survival_pct`, `auc_v`, `v_ret`, `byst_apo_pct`, `necroptosis_pct`, `regime`; Figure S10). |
| `regime_3d_phase_cube_summary.csv` | `729 × 17` | Full $9 \times 9 \times 9$ three-dimensional parameter phase cube across viral replication, IFN signaling, and death threshold axes (`ix, iy, iz`, `scale_x, scale_y, scale_z`, `regime`; S3 File `interactive_phase_3d.html`). |
| `pyroptosis_kinetic_gate_summary.csv` | `6 × 3` | Rank-biserial drivers (`rank_biserial`, `mann_whitney_p`) of primary $\mathrm{GSDME}$ pyroptosis emergence (Figure S11). |
| `pyroptosis_isogenic_3d_summary.csv` | `4 × 15` | $2 \times 2$ factorial isogenic 3D mucosal test ($48$ runs) dissecting the kinetic competition between caspase-3/$\mathrm{GSDME}$ cleavage and necroptotic execution (`pyroptosis_clean_race.json` and `pyroptosis_triple_phase2d.json` store the paired single-cell ODE race and 2D commitment boundary curves for Figure S11). |

---

## 4. `04_perturbations_and_therapy/` — Pathway Perturbations, Epistasis, and Therapeutic Timing
*(Manuscript Results Section 2.5; Materials and Methods 4.7.5; Supplementary Section S4.4; Figures 12, S12, S13; Tables 5, S19)*

| File | Rows × Cols | Description and Key Columns |
| :--- | :---: | :--- |
| `perturbations_conditions_summary.csv` | `1,354 × 282` | Complete summary across all 1,354 perturbation conditions on $800 \times 800 \times 400\;\mu\mathrm{m}^3$ ($55$ or $1{,}000\;\mathrm{FFU}$, $n=5$ paired CRN seeds/condition): 25 graded single-pathway blockades ($\eta \in [0, 1]$ in $5\%$ steps), 300 complete double knockouts, 6 pairwise $6 \times 6$ drug/pathway combination surfaces, and 8 timed clinical regimens initiated at $t_{\mathrm{start}} \in \{0, 12, 24, 36, 48, 60, 72\}\;\mathrm{h}$ (`cond_id`, `substage`, `cond_code`, `dose_ffu`, `branch_a`, `eta_a`, `branch_b`, `eta_b`, `rx_code`, `t_start_h`, plus `_mean/_sd/_sem/_median/_q25/_q75` across 45 cellular, viral, cytokine, and leukocyte observables). |
| `perturbations_replicates_6755runs.csv` | `6,755 × 61` | All $6{,}755$ individual 3D mucosal simulation runs ($1{,}354\text{ conditions} \times 5\text{ CRN seeds}$, plus matched baseline seeds) backing `perturbations_conditions_summary.csv` (including efferocytic clearance `n_phago_cleared`). |
| `perturbations_epistasis_300pairs_d55.csv` | `300 × 17` | Additive epistasis analysis across all $\binom{25}{2} = 300$ complete double knockouts at $55\;\mathrm{FFU}$: `branch_a`, `branch_b`, `cond_code`, `log10_v_wt`, `log10_v_a`, `log10_v_b`, `log10_v_ab`, `eps_log10_v`, `deaths_wt`, `deaths_a`, `deaths_b`, `deaths_ab`, `expected_deaths`, `eps_deaths` (Figure 12B, Table S19). |
| `perturbations_epistasis_26pairs_d1000.csv` | `26 × 17` | Targeted high-dose ($1{,}000\;\mathrm{FFU}$) double-knockout epistasis checks across key inflammatory and executioner pairs. |
| `perturbations_infected_cell_survival_km.csv` | `2,546 × 8` | Right-continuous Kaplan–Meier survival step curves of productively infected epithelial cells (`cond_code`, `step_index`, `duration_infected_h`, `survival_pct`, `truncated`, `t_cut_h`, `s_cut_pct`, `n_cells_total`; Figure 12C). |

---

## 5. `05_spatial_scaling_and_variants/` — Spatial Domain Scaling, Inoculum Dispersion, and Viral Strain Kinetics
*(Manuscript Results Section 2.6.1; Materials and Methods 4.7.5; Supplementary Section S4.5; Figures 13, S14; Tables 6, S20; S2 and S3 Videos)*

| File | Rows × Cols | Description and Key Columns |
| :--- | :---: | :--- |
| `spatial_scaling_conditions_summary.csv` | `58 × 171` | Summary across all 58 spatial scaling, multisite dispersion, inter-lesion spacing, and $5 \times 5$ viral strain kinetics conditions (`l_xy_um` from $200$ to $3{,}200\;\mu\mathrm{m}$, up to $342{,}792$ epithelial cells; `n_foci` $1$–$25$; `spacing_d_um` $60$–$880\;\mu\mathrm{m}$; `rep_mult` $0.55$–$1.80\times$; `evasion_mult` $0.20$–$6.0\times$). |
| `spatial_scaling_replicates_299runs.csv` | `299 × 75` | All $299$ individual 3D simulation runs ($n = 4$–$8$ seeds/condition) backing `spatial_scaling_conditions_summary.csv`. |
| `spatial_scaling_front_trajectories_l1600.csv` | `60 × 22` | Radially tracked $90\text{th}$-percentile wavefront radii (`r_invaded_p90_um_*`, `r_dead_p90_um_*`, `r_avp_p90_um_*`, `r_ifn3_um_*`) over $0$–$120\;\mathrm{h}$ on the $1{,}600 \times 1{,}600 \times 400\;\mu\mathrm{m}^3$ domain ($84{,}872$ epithelial cells; Figure 13A). |
| `spatial_scaling_strain_wavefront_race.csv` | `25 × 8` | Wavefront velocities (`v_virus_um_h_median`, `v_avp_um_h_median`), viral-to-antiviral speed ratio (`xi_12_60h_median`), cumulative deaths, and virion AUC across the $5 \times 5$ viral replication $\times$ $\mathrm{ISGF3}$ inhibition grid (Figure 13C,D, Figure S14). |
| `spatial_scaling_nk_gzmb_plasticity.csv` | `4 × 10` | Spatial zonation of $\mathrm{NK}$ granzyme B killing outcomes (`apo_frac_pct`, `pyro_frac_pct`, `necro_frac_pct`) by distance (`r_lo_um`, `r_hi_um`) from the lesion center. |

---

## 6. `06_heterogeneity_and_priming/` — Intercellular Protein Variability and Basal Interferon Priming
*(Manuscript Results Section 2.6.2; Materials and Methods 4.7.5; Supplementary Section S4.5; Figures 14, 15, S15; Tables 6, S20; S4 and S5 Videos)*

| File | Rows × Cols | Description and Key Columns |
| :--- | :---: | :--- |
| `heterogeneity_conditions_summary.csv` | `124 × 156` | Summary across all 124 host heterogeneity and priming conditions on $800 \times 800 \times 400\;\mu\mathrm{m}^3$ ($55$, $500$, or $1{,}000\;\mathrm{FFU}$): mean-preserving truncated lognormal CV sweeps (`cv_frac` $\in [0, 0.40]$ across all 20 proteins or isolated `IFN` / `DEATH` / receptor modules), preactivated epithelial sentinel subsets (`sentinel_frac` $2\%$–$10\%$), uniform basal IFN scaling (`tonic_mult` $0$–$10\times$), $\mathrm{STING}$-driven $\mathrm{ADAR1}$ loss, $\mathrm{ESCRT\text{-}III}$ / membrane repair scaling (`mem_rec_mult`), and macrophage $\mathrm{IFN\text{-}I}$ (`alpha_mac_ifn1`) or $\mathrm{STING}\to\mathrm{CXCL10}$ (`beta_sting_cxcl10`) controls. |
| `heterogeneity_replicates_754runs.csv` | `754 × 62` | All $754$ individual 3D simulation runs ($n = 5$–$8$ paired seeds/condition) backing `heterogeneity_conditions_summary.csv`. |
