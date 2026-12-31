# Multiscale Hybrid Model of Regulated Cell Death During SARS-CoV-2 Infection

Standalone source code, primary literature parameterization database, simulation and analysis pipelines, figure generation scripts, and standardized numerical results accompanying the manuscript:

> **A multiscale hybrid model of regulated cell death during SARS-CoV-2 infection**

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25831145.svg)](https://doi.org/10.5281/zenodo.25831145)

**Interactive online viewers (GitHub Pages):**
- [Multicellular tissue architecture diagram (Figure 1, S1 File)](https://maellomir.github.io/sarscov2-multiscale-cell-death-model/interactive_agent_scheme.html)
- [Intracellular signaling and cell death network (Figure 2, S2 File)](https://maellomir.github.io/sarscov2-multiscale-cell-death-model/interactive_scheme.html)
- [Interactive 3D outcome regime map (Figure 10, S3 File)](https://maellomir.github.io/sarscov2-multiscale-cell-death-model/interactive_phase_3d.html)

---

## Overview

This repository implements a three-dimensional multiscale hybrid model of acute SARS-CoV-2 infection in human stratified oropharyngeal mucosa over $0$–$120\;\mathrm{h}$ ($5\;\mathrm{days}$), integrating three coupled biological scales:

1. **Intracellular signaling and cell death network (`src/intracellular/`)**: $84$ ordinary differential equations (ODEs) per active epithelial cell governing receptor binding and endosomal trafficking, viral RNA replication and virion assembly, pathogen sensing ($\mathrm{MDA5}$, $\mathrm{cGAS}$–$\mathrm{STING}$), type I/II/III interferon signaling ($\mathrm{ISGF3}$, $\mathrm{IRF1}$, $\mathrm{ADAR1}$, antiviral effectors), $\mathrm{TNFR1}$/$\mathrm{NF\text{-}}\kappa\mathrm{B}$ Complex I/II regulation, and competitive execution of **necroptosis** ($\mathrm{ZBP1}$/$\mathrm{RIPK1}$/$\mathrm{RIPK3}$/$\mathrm{MLKL}$), **apoptosis** ($\mathrm{CASP8}$, $\mathrm{BID}$/$\mathrm{BAX\text{-}BAK}$ MOMP, $\mathrm{CASP9}$/$\mathrm{CASP3}$/$\mathrm{XIAP}$), and **pyroptosis** ($\mathrm{CASP3}$–$\mathrm{GSDME}$).
2. **Cellular agent-based tissue dynamics (`src/tissue/`)**: Stratified mucosal architecture ($21{,}632$ epithelial cells on the baseline $800 \times 800 \times 400\;\mu\mathrm{m}^3$ domain; up to $342{,}792$ cells on $3{,}200 \times 3{,}200 \times 400\;\mu\mathrm{m}^3$ domains), juxtacrine transfer of $\mathrm{cGAMP}$ through gap junctions, endothelial activation, microvascular extravasation, 3D chemotaxis, efferocytosis, and effector functions of resident and recruited macrophages, natural killer ($\mathrm{NK}$) cells, and neutrophils (including neutrophil extracellular trap formation, NETosis).
3. **Extracellular microenvironment (`src/tissue/pde_solver.jl`, `field_coupling.jl`)**: $11$ three-dimensional reaction-diffusion partial differential equation (PDE) fields ($V$, $\mathrm{IFN\text{-}I}$, $\mathrm{IFN\text{-}II}$, $\mathrm{IFN\text{-}III}$, $\mathrm{TNF}$, $\mathrm{DAMP}$, $\mathrm{CCL2}$, $\mathrm{CXCL8}$, $\mathrm{CXCL10}$, $\mathrm{IL\text{-}12/18}$, and find-me signals $\mathrm{FMS}$) solved with an unconditionally stable backward-Euler 3D LOD operator-splitting solver coupled to substepped receptor and ligand exchange.

Of the $385$ biophysical model parameters across $14$ modules (`src/ModelParameters.jl`), $286$ ($74.3\%$) are fixed prior to fitting from primary experimental measurements and resting steady-state relations curated in `data/evidence/evidence.sqlite` ($830$ evidence records across $525$ peer-reviewed studies and $25$ digitized datasets), and the remaining $99$ are estimated via sequential two-stage calibration without using three-dimensional infected mucosal data. Without refitting, the model reproduces all $45$ predefined independent validation benchmarks across Scenarios `V1`–`V6`.

---

## Repository Structure

```text
release_code/
├── Project.toml                        # Julia package dependencies
├── Manifest.toml                       # Exact pinned Julia dependency graph
├── requirements.txt                    # Python dependencies for postprocessing and figures
├── LICENSE                             # MIT open-source license
├── CITATION.cff                        # Citation metadata
├── src/                                # Core Julia multiscale model
│   ├── Sarscov2CellDeathModel.jl       # Top-level module loader (ModelParameters, Intracellular, Tissue)
│   ├── ModelParameters.jl              # All 385 biophysical parameters, derived relations, and bounds
│   ├── intracellular/                  # 84-state stiff ODE system, pathways, and observables
│   └── tissue/                         # 3D ABM, 11-field 3D LOD PDE solver, and receptor-field coupling
├── calibration/                        # Sequential two-stage calibration (Materials and Methods 4.6.2, Supplementary Section S3.1)
│   ├── calibration_parameters.jl       # Search bounds, 99 free parameters, and Stage 1 decoupled blocks
│   ├── calibration_benchmarks.jl       # 75 quantitative calibration intervals plus homeostasis and qualitative checks
│   ├── run_sensitivity_blocks.jl       # Local 1.3-fold perturbation screening for block decomposition
│   └── run_calibration.jl              # Two-stage lexicographic coordinate-descent calibration pipeline
├── validation/                         # Held-out independent validation suite (Results 2.3.1, Supplementary Section S3.2)
│   ├── benchmark_common.jl             # Observable scoring engine and 3D tissue test harness
│   ├── protocols_intracellular.jl      # Cellular and monoculture experimental protocols
│   ├── protocols_spatial.jl            # 3D mucosal, vascular, and transport protocols
│   ├── validation_benchmarks.jl        # All 45 held-out validation benchmarks (Scenarios V1–V6)
│   └── run_validation_suite.jl         # Evaluates Scenarios V1–V6 without refitting and exports CSV
├── analyses/                           # Simulation and statistical pipelines organized by analysis module
│   ├── common/                         # Common Julia (AnalysisCommon.jl) and Python (analysis_stats.py) utilities
│   ├── 01_baseline_and_stability/      # Resting stability, solver convergence, and 100-seed 55 FFU baseline
│   ├── 03_identifiability_and_sensitivity/ # Profile re-optimization and Halton PRCC and regime phase maps
│   ├── 04_perturbations_and_therapy/   # 25-pathway graded blockades, 300 double knockouts, and timed therapy
│   ├── 05_spatial_scaling_and_variants/ # Domain scaling (up to 3.2 mm), multisite dispersion, and 5x5 variant grid
│   └── 06_heterogeneity_and_priming/   # Lognormal protein variability, primed subsets, and basal IFN sweeps
├── figures/                            # Standalone vector figure, interactive HTML, and 3D video builders
│   ├── plot_style.py                   # SVG plotting primitives (Newt and Paul Tol Muted) and CSV loaders
│   ├── generate_all_figures.py         # Regenerates all 2D Main and Supplementary figures from results/
│   ├── fig_*.py                        # Modular figure scripts by manuscript topic
│   ├── build_interactive_viewers.py    # Builds S1–S3 File interactive SBGN and 3D phase-cube HTML viewers
│   ├── build_sbgn_viewers.py           # SBGN Process Description diagram parser and interactive HTML engine
│   ├── schemes/                        # SBGN Process Description .drawio sources and bundled vector SVGs
│   └── three_d/                        # Pure-Julia multithreaded 3D ray caster and S1–S5 Video compositor
├── data/                               # Primary literature database and digitized benchmark series
│   └── evidence/
│       ├── evidence.sqlite             # Relational SQLite database (525 sources, 830 cards, 536 targets)
│       ├── schema.sql                  # Complete SQLite DDL schema and integrity constraints
│       └── datasets/                   # 25 digitized experimental time-course, dose, and count CSVs (DS01–DS25)
└── results/                            # Standardized snake_case CSV and JSON outputs backing every figure and table
    ├── DATA_DICTIONARY.md              # Complete documentation of all result tables, columns, and units
    ├── 01_baseline_and_stability/      # Results 2.2 and Supplementary Section S4.1 outputs
    ├── 02_calibration_and_validation/  # Results 2.3.1 and Supplementary Sections S2, S3, and S5.3 outputs
    ├── 03_identifiability_and_sensitivity/ # Results 2.3.2, 2.4, and Supplementary Sections S4.2 and S4.3 outputs
    ├── 04_perturbations_and_therapy/   # Results 2.5 and Supplementary Section S4.4 outputs
    ├── 05_spatial_scaling_and_variants/ # Results 2.6.1 and Supplementary Section S4.5 outputs
    └── 06_heterogeneity_and_priming/   # Results 2.6.2 and Supplementary Section S4.5 outputs
```

---

## Environment Setup

### 1. Julia Environment (`Julia 1.12+`)
All simulations use the exact pinned dependencies in `Project.toml` and `Manifest.toml` (`Agents.jl`, `OrdinaryDiffEqRosenbrock.jl` [`Rodas5P`], `SteadyStateDiffEq.jl`, `ComponentArrays.jl`, `StaticArrays.jl`, `WriteVTK.jl`):

```bash
cd release_code
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'
```

Use multithreading (`-t auto` or `-t 32` on multicore compute nodes) when running 3D tissue simulations so active epithelial ODEs, 3D LOD diffusion sweeps, and 3D ray casting execute in parallel.

### 2. Python Environment (`Python 3.11+`)
Postprocessing, statistical analyses, vector figure rendering, and video compositing use lightweight standard scientific Python packages together with `librsvg` (`rsvg-convert`) and `ffmpeg`:

```bash
cd release_code
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
```

Ensure `rsvg-convert` (`librsvg2-bin` on Debian/Ubuntu, `librsvg` on macOS or conda) is on `PATH` for PDF and 300 DPI PNG conversion from vector SVG plates, and `ffmpeg` is available when compositing MP4 videos. Pre-exported vector SVGs are bundled in `figures/schemes/`, so all 2D figures and interactive HTML viewers build without requiring the desktop `draw.io` application.

---

## Reproducing Manuscript Figures from Precomputed Results

All final aggregated and replicate-level simulation tables are archived in `results/` (documented in [`results/DATA_DICTIONARY.md`](results/DATA_DICTIONARY.md)). Every 2D Main Figure (Figures 4–14), Supplementary Figure (Supplementary Figures S1–S15), and interactive HTML viewer (`S1–S3 File`) can be regenerated directly from `results/` and `data/` in under one minute without re-running 3D simulations:

```bash
# Render all 2D Main and Supplementary vector figures (.svg, .pdf, .png) into figures/output/
python3 figures/generate_all_figures.py --out-dir figures/output

# Build standalone S1–S3 File interactive HTML viewers (add --static-schemes for Main Figures 1 and 2)
python3 figures/build_interactive_viewers.py --target all --static-schemes --out-dir figures/output
```

Individual figure modules can also be run separately:
- `python3 figures/fig_baseline_and_stability.py` — Main Figures 4 and 5; Supplementary Figures S5 and S6
- `python3 figures/fig_calibration_and_validation.py` — Main Figures 6 and 7; Supplementary Figures S1, S2, S3, S4, and S7
- `python3 figures/fig_identifiability.py` — Main Figure 8; Supplementary Figures S8 and S9
- `python3 figures/fig_sensitivity_and_regimes.py` — Main Figures 9, 10, and 11; Supplementary Figures S10 and S11
- `python3 figures/fig_perturbations_and_timing.py` — Main Figure 12; Supplementary Figures S12 and S13
- `python3 figures/fig_scaling_and_heterogeneity.py` — Main Figures 13 and 14; Supplementary Figures S14 and S15

---

## Reproducing Calibration, Validation, and Simulation Campaigns

Large 3D ensembles support SLURM array parallelization via `CLUSTER_TASK_ID` (`1..N`) and `CLUSTER_RESULTS_DIR`, as well as standalone CLI execution.

### 1. Calibration and Independent Validation (`02_calibration_and_validation`)
```bash
# Stage 1 local perturbation screening (identifies decoupled optimization blocks)
julia --project=. -t auto calibration/run_sensitivity_blocks.jl

# Two-stage parameter calibration (75 cellular, monoculture, and uninfected transport intervals)
julia --project=. -t auto calibration/run_calibration.jl

# Independent validation across all 6 held-out scenarios (V1–V6, 45 benchmarks, zero refitting)
julia --project=. -t auto validation/run_validation_suite.jl
```

### 2. Resting Stability, Baseline Low-Dose Infection, and Solver Convergence (`01_baseline_and_stability`)
```bash
# Jacobian spectrum, 240 h ligand pulses, 3D sterile pulse, and 240 h uninfected homeostasis
julia --project=. -t auto analyses/01_baseline_and_stability/run_homeostasis_stability.jl --mode=all

# 400 unfiltered inoculation trials and 100 productive 120 h 55 FFU mucosal runs
CLUSTER_TASK_ID=1 julia --project=. -t auto analyses/01_baseline_and_stability/run_baseline_infection.jl

# 6 solver configurations x 8 paired CRN seeds on 800x800x400 um^3
CLUSTER_TASK_ID=1 julia --project=. -t auto analyses/01_baseline_and_stability/run_numerical_convergence.jl
```

### 3. Practical and Predictive Identifiability and Global Parameter Sensitivity (`03_identifiability_and_sensitivity`)
```bash
# Nonlinear profile re-optimization (87 axes), 450 Halton checks, 12 immune scans, and 24-set 3D ensemble
julia --project=. -t auto analyses/03_identifiability_and_sensitivity/run_identifiability_analysis.jl --mode=reopt_profiles

# Global sensitivity: 1,000 Halton vectors x 10 seeds (10,000 3D blocks) and 640 full-domain regime checks
CLUSTER_TASK_ID=1 julia --project=. -t auto analyses/03_identifiability_and_sensitivity/run_global_sensitivity.jl

# Pairwise 2D phase grids, 9x9x9 3D phase cube, and 2x2 isogenic 3D pyroptosis gate
CLUSTER_TASK_ID=1 julia --project=. -t auto analyses/03_identifiability_and_sensitivity/run_regime_phase_maps.jl --mode=phase_2d
```

### 4. Pathway Perturbations, Double-Knockout Epistasis, and Therapeutic Timing (`04_perturbations_and_therapy`)
```bash
# 1,354 perturbation, double-knockout, synergy-surface, and timed-regimen conditions x 5 CRN seeds (6,755 runs)
CLUSTER_TASK_ID=1 julia --project=. -t auto analyses/04_perturbations_and_therapy/run_perturbations_and_timing.jl
```

### 5. Spatial Domain Scaling, Multisite Dispersion, and Viral Strain Grid (`05_spatial_scaling_and_variants`)
```bash
# 58 domain-size (200..3,200 um), multisite dispersion, spacing, and 5x5 viral replication x ISGF3 evasion conditions (299 runs)
CLUSTER_TASK_ID=1 julia --project=. -t auto analyses/05_spatial_scaling_and_variants/run_spatial_scaling_and_strains.jl
```

### 6. Intercellular Protein Variability and Basal Interferon Priming (`06_heterogeneity_and_priming`)
```bash
# 124 lognormal variability, preactivated subset, uniform basal IFN, and membrane repair conditions (754 runs)
CLUSTER_TASK_ID=1 julia --project=. -t auto analyses/06_heterogeneity_and_priming/run_heterogeneity_and_priming.jl
```

### 7. 3D Mucosal Snapshots (Main Figures 3 and 15) and Supporting Videos (`S1`–`S5 Video`)
```bash
# Render synchronized 3D cell and leukocyte scenes, 8-field PDE streams, and RGBA stills for tasks 1..5
julia --project=. -t 32 figures/three_d/run_supporting_videos_and_stills.jl 1

# Stitch 1920x1080 H.264 MP4 Supporting Videos (S1–S5) and assemble Main Figures 3 and 15
python3 figures/three_d/compose_supporting_videos.py \
    --job-dir figures/output/supporting_videos \
    --out-dir figures/output/videos \
    --figures-dir figures/output
```

---

## License

This repository is released under the **MIT License** (see [`LICENSE`](LICENSE)).

## Citation

If you use this model, database, or analysis code, please cite the accompanying manuscript (or use the GitHub **Cite this repository** button powered by [`CITATION.cff`](CITATION.cff)):

> Miroshnichenko M.I., Akberdin I.R. (2026). *A multiscale hybrid model of regulated cell death during SARS-CoV-2 infection*.
