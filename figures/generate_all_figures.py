#!/usr/bin/env python3
"""
Master convenience runner invoking all standalone 2D publication figure scripts
sequentially into a single output directory (default: release_code/figures/output).

Reproduces all Main Figures (Figs. 4–14) and Supplementary Figures (Figs. S1–S15)
directly from standardized tables in release_code/results/ and release_code/data/.
"""

from __future__ import annotations

import argparse
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent

FIGURE_PIPELINE: list[tuple[str, str, list[str]]] = [
    (
        "fig_baseline_and_stability.py",
        "Section 2.2 — Baseline Spatiotemporal Dynamics, Kymographs, Stability & Convergence",
        [
            "fig_r1_baseline_spatiotemporal",
            "fig_r2_radial_kymographs",
            "fig_s2_homeostasis_stability",
            "fig_s2b_numerical_convergence",
        ],
    ),
    (
        "fig_calibration_and_validation.py",
        "Section 2.3.1 — Evidence Grounding, Calibration Pipeline & Independent Validation",
        [
            "fig_r2b_evidence_grounding",
            "fig_s2b_evidence_coverage_atlas",
            "fig_v1_validation_windows",
            "fig_v2_calibration_windows",
            "fig_s3_calibration_pipeline",
            "fig_s1_macrostep_schedule",
            "fig_s2_evidence_database_schema",
        ],
    ),
    (
        "fig_identifiability.py",
        "Section 2.3.2 — Practical and Predictive Identifiability",
        [
            "fig_r3_identifiability_overview",
            "fig_s3_identifiability_atlas_99params",
            "fig_s3b_profile_bowls_gallery",
        ],
    ),
    (
        "fig_sensitivity_and_regimes.py",
        "Section 2.4 — Global Sensitivity, Outcome Regimes & Phase Maps",
        [
            "fig_r4_robustness_and_prcc",
            "fig_r5_virtual_tissue_phenotypes",
            "fig_r6_cell_death_landscape",
            "fig_s3c_regime_phase_map",
            "fig_s3d_pyroptosis_kinetic_gate",
        ],
    ),
    (
        "fig_perturbations_and_timing.py",
        "Section 2.5 — Pathway Perturbations, Epistasis & Therapeutic Timing",
        [
            "fig_r7_perturbation_and_epistasis",
            "fig_s4_graded_efficiency_25branches",
            "fig_s5_synergy_surfaces_and_timing",
        ],
    ),
    (
        "fig_scaling_and_heterogeneity.py",
        "Section 2.6 — Spatial Domain Scaling, Viral Strain Kinetics & Host Heterogeneity",
        [
            "fig_r8_spatial_scaling_and_coalescence",
            "fig_r9_mosaicism_and_sentinels",
            "fig_s6_strain_phase_and_foci",
            "fig_s7_mosaicism_and_lytic_controls",
        ],
    ),
]


def run_all_figures(out_dir: Path, include_viewers: bool = False) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    t0_all = time.monotonic()

    for idx, (script_name, title, expected_stems) in enumerate(FIGURE_PIPELINE, start=1):
        script_path = HERE / script_name
        if not script_path.is_file():
            raise FileNotFoundError(f"Missing figure script: {script_path}")

        print(f"[{idx}/{len(FIGURE_PIPELINE)}] {title} ({script_name})")
        t0 = time.monotonic()
        subprocess.run(
            [sys.executable, str(script_path), "--out-dir", str(out_dir)],
            check=True,
        )
        dt = time.monotonic() - t0

        missing: list[str] = []
        for stem in expected_stems:
            for ext in (".svg", ".pdf", ".png"):
                p = out_dir / f"{stem}{ext}"
                if not p.is_file() or p.stat().st_size == 0:
                    missing.append(f"{stem}{ext}")
        if missing:
            raise RuntimeError(f"{script_name} finished without expected outputs: {', '.join(missing)}")
        print(f"    Verified {len(expected_stems)} figures in {dt:.1f} s")

    if include_viewers:
        viewer_script = HERE / "build_interactive_viewers.py"
        print("[Viewers] S1–S3 File Interactive HTML Viewers (build_interactive_viewers.py)")
        subprocess.run(
            [sys.executable, str(viewer_script), "--target", "all", "--out-dir", str(out_dir)],
            check=True,
        )

    total_s = time.monotonic() - t0_all
    total_figs = sum(len(stems) for _, _, stems in FIGURE_PIPELINE)
    print(f"Completed all {total_figs} publication figures in {total_s:.1f} s -> {out_dir}")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Generate all 2D Main and Supplementary publication figures into --out-dir."
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=HERE / "output",
        help="Target output directory for generated .svg, .pdf, and .png figures (default: release_code/figures/output).",
    )
    parser.add_argument(
        "--with-viewers",
        action="store_true",
        help="Also build S1–S3 File standalone HTML viewers via build_interactive_viewers.py.",
    )
    args = parser.parse_args()
    run_all_figures(args.out_dir.resolve(), include_viewers=args.with_viewers)


if __name__ == "__main__":
    main()
