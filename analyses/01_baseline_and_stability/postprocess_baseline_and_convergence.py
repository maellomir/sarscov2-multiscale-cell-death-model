#!/usr/bin/env python3
"""
Statistical postprocessing for Section 2.1 (Baseline low-dose mucosal infection)
and Supplementary Section S4.1 (Full-domain numerical convergence verification).

Produces standardized lowercase snake_case CSV outputs matching `DATA_DICTIONARY.md`:
  - `baseline_100seeds_replicates.csv`
  - `baseline_100seeds_summary_stats.csv`
  - `baseline_ensemble_timeseries.csv`
  - `numerical_convergence_full800_replicates.csv`
  - `numerical_convergence_full800_summary.csv`
"""

from __future__ import annotations

import argparse
import math
import sys
from collections import defaultdict
from pathlib import Path

COMMON_DIR = Path(__file__).resolve().parent.parent / "common"
if str(COMMON_DIR) not in sys.path:
    sys.path.insert(0, str(COMMON_DIR))

from analysis_stats import (  # noqa: E402
    finite_vals,
    get_val,
    load_task_table,
    read_csv_rows,
    sfloat,
    sint,
    summary_stats,
    to_snake_case,
    write_csv_rows,
)

ARM_META: dict[int, tuple[str, str]] = {
    1: ("ref_baseline", "Baseline (dt=6m, ref=4)"),
    2: ("strict_ode_100x", "Strict ODE (1e-11/1e-9)"),
    3: ("fine_pde_sub_2x", "Fine PDE (32 LOD/step)"),
    4: ("strict_wake_10x", "Strict wake (0.1x thr)"),
    5: ("half_dt_abm_0p05h", "Half step (dt=3m)"),
    6: ("fine_mesh_ref6", "Fine 3D mesh (ref=6, 163.9M)"),
}

CONVERGENCE_METRICS = (
    "n_deaths",
    "r90_invaded_peak_um",
    "v_tot_virions_auc",
    "ifn_iii_fmol_auc",
    "wall_s",
)


def collect_baseline_seed_dirs(baseline_dir: Path) -> list[Path]:
    """Locate per-seed directories (`seed_001`..`seed_100` or numeric array dirs `1`..`100`)."""
    if not baseline_dir.is_dir():
        return []
    seed_dirs: list[tuple[int, Path]] = []
    for d in baseline_dir.iterdir():
        if not d.is_dir():
            continue
        if d.name.startswith("seed_") and d.name[5:].isdigit():
            seed_dirs.append((int(d.name[5:]), d))
        elif d.name.isdigit():
            seed_dirs.append((int(d.name), d))
    seed_dirs.sort(key=lambda x: x[0])
    return [p for _, p in seed_dirs]


def postprocess_baseline_ensemble(baseline_dir: Path, out_dir: Path) -> None:
    """Aggregate 100-seed baseline mucosal infection summaries and half-hourly time series."""
    seed_dirs = collect_baseline_seed_dirs(baseline_dir)
    by_seed: dict[int, dict[str, str]] = {}

    for raw_candidate in (
        baseline_dir / "baseline_100seeds_replicates.csv",
        baseline_dir / "baseline_100seeds_raw.csv",
        baseline_dir / "stage2b_baseline_100seeds_raw.csv",
    ):
        if raw_candidate.is_file():
            for r in read_csv_rows(raw_candidate, normalize_keys=True):
                sd = sint(r.get("seed"), -1)
                if sd >= 1:
                    by_seed[sd] = r

    for sd_dir in seed_dirs:
        sp = sd_dir / "summary_seed.csv"
        if sp.is_file():
            for r in read_csv_rows(sp, normalize_keys=True):
                sd = sint(r.get("seed"), -1)
                if sd >= 1:
                    by_seed[sd] = r

    if not by_seed:
        return

    ordered_rows = [by_seed[k] for k in sorted(by_seed)]
    raw_cols = list(ordered_rows[0].keys())
    write_csv_rows(out_dir / "baseline_100seeds_replicates.csv", raw_cols, ordered_rows)

    stat_rows: list[dict[str, object]] = []
    for col in raw_cols:
        if col == "seed":
            continue
        vals = finite_vals(sfloat(r.get(col)) for r in ordered_rows)
        st = summary_stats(vals)
        stat_rows.append(
            {
                "metric": to_snake_case(col),
                "n_valid": int(st["n"]),
                "mean": st["mean"],
                "sd": (0.0 if int(st["n"]) <= 1 and vals else st["sd"]),
                "sem": (0.0 if int(st["n"]) <= 1 and vals else st["sem"]),
                "median": st["median"],
                "q25": st["q25"],
                "q75": st["q75"],
                "min": min(vals) if vals else math.nan,
                "max": max(vals) if vals else math.nan,
            }
        )
    write_csv_rows(
        out_dir / "baseline_100seeds_summary_stats.csv",
        ["metric", "n_valid", "mean", "sd", "sem", "median", "q25", "q75", "min", "max"],
        stat_rows,
    )

    # Aggregate half-hourly time series across all seed directories containing `timeseries.csv`
    ts_by_time: dict[float, dict[str, list[float]]] = defaultdict(lambda: defaultdict(list))
    ts_cols_order: list[str] = []
    for sd_dir in seed_dirs:
        tp = sd_dir / "timeseries.csv"
        if not tp.is_file():
            continue
        trows = read_csv_rows(tp, normalize_keys=True)
        if not trows:
            continue
        if not ts_cols_order:
            ts_cols_order = [c for c in trows[0].keys() if c != "time_h"]
        for tr in trows:
            th = round(sfloat(tr.get("time_h")), 4)
            if not math.isfinite(th):
                continue
            bucket = ts_by_time[th]
            for c in ts_cols_order:
                v = sfloat(tr.get(c))
                if math.isfinite(v):
                    bucket[c].append(v)

    if ts_by_time and ts_cols_order:
        ts_out_cols = ["time_h"]
        for c in ts_cols_order:
            ts_out_cols.extend([f"{c}_mean", f"{c}_sd", f"{c}_median", f"{c}_q25", f"{c}_q75"])
        ts_out_rows: list[dict[str, object]] = []
        for th in sorted(ts_by_time):
            row_t: dict[str, object] = {"time_h": th}
            bucket = ts_by_time[th]
            for c in ts_cols_order:
                st = summary_stats(bucket.get(c, []))
                row_t[f"{c}_mean"] = st["mean"]
                row_t[f"{c}_sd"] = st["sd"]
                row_t[f"{c}_median"] = st["median"]
                row_t[f"{c}_q25"] = st["q25"]
                row_t[f"{c}_q75"] = st["q75"]
            ts_out_rows.append(row_t)
        write_csv_rows(out_dir / "baseline_ensemble_timeseries.csv", ts_out_cols, ts_out_rows)


def postprocess_numerical_convergence(conv_dir: Path, out_dir: Path) -> None:
    """Aggregate 6 solver arms x 8 paired CRN seeds on the full 800x800x400 um^3 domain."""
    rows: list[dict[str, str]] = []
    for candidate_name, wrk_suf in (
        ("numerical_convergence_full800_replicates.csv", "conv_seeds"),
        ("numerical_convergence_seeds.csv", "conv_seeds"),
        ("stage2c4_full800_seeds.csv", "2c4_seeds"),
    ):
        rows, _, _ = load_task_table(conv_dir, candidate_name, wrk_suf, normalize_keys=True)
        if rows:
            break

    conv_rows = [r for r in rows if str(get_val(r, "unit_kind", "conv2c")) == "conv2c"]
    if not conv_rows:
        return

    conv_map: dict[tuple[int, int], dict[str, str]] = {}
    for r in conv_rows:
        aid = sint(get_val(r, "arm_id"), -1)
        sd = sint(get_val(r, "seed"), -1)
        if aid >= 1 and sd >= 1:
            conv_map[(aid, sd)] = r

    ordered_reps = [conv_map[k] for k in sorted(conv_map)]
    if ordered_reps and (conv_dir.resolve() != out_dir.resolve() or not (out_dir / "numerical_convergence_full800_replicates.csv").is_file()):
        write_csv_rows(
            out_dir / "numerical_convergence_full800_replicates.csv",
            list(ordered_reps[0].keys()),
            ordered_reps,
        )

    summary_rows: list[dict[str, object]] = []
    for aid in sorted(ARM_META):
        acode, alabel = ARM_META[aid]
        sub = [conv_map[(aid, s)] for s in range(1, 9) if (aid, s) in conv_map]
        if not sub:
            continue
        rec: dict[str, object] = {
            "arm_id": aid,
            "arm_code": acode,
            "arm_label": alabel,
            "n_seeds": len(sub),
        }
        for m in CONVERGENCE_METRICS:
            st = summary_stats(sfloat(get_val(x, m)) for x in sub)
            rec[f"{m}_median"] = st["median"]
            rec[f"{m}_q25"] = st["q25"]
            rec[f"{m}_q75"] = st["q75"]
            rec[f"{m}_mean"] = st["mean"]

            rel_pcts: list[float] = []
            for s in range(1, 9):
                if (aid, s) in conv_map and (1, s) in conv_map:
                    v_a = sfloat(get_val(conv_map[(aid, s)], m))
                    v_0 = sfloat(get_val(conv_map[(1, s)], m))
                    if math.isfinite(v_a) and math.isfinite(v_0) and abs(v_0) > 1e-12:
                        rel_pcts.append(100.0 * (v_a - v_0) / v_0)
            rst = summary_stats(rel_pcts)
            rec[f"{m}_rel_pct_median"] = rst["median"]
            rec[f"{m}_rel_pct_q25"] = rst["q25"]
            rec[f"{m}_rel_pct_q75"] = rst["q75"]
        summary_rows.append(rec)

    if summary_rows:
        write_csv_rows(
            out_dir / "numerical_convergence_full800_summary.csv",
            list(summary_rows[0].keys()),
            summary_rows,
        )


def parse_args() -> argparse.Namespace:
    default_dir = Path(__file__).resolve().parent.parent.parent / "results" / "01_baseline_and_stability"
    parser = argparse.ArgumentParser(
        description="Aggregate Section 2.1 baseline mucosal ensemble and numerical convergence tables."
    )
    parser.add_argument(
        "--baseline-dir",
        type=Path,
        default=default_dir,
        help="Directory containing baseline seed subdirectories or replicate CSV.",
    )
    parser.add_argument(
        "--convergence-dir",
        type=Path,
        default=default_dir,
        help="Directory containing numerical_convergence_full800_replicates.csv or array task folders.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=default_dir,
        help="Output directory for aggregated summary CSV tables.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    postprocess_baseline_ensemble(args.baseline_dir, args.out_dir)
    postprocess_numerical_convergence(args.convergence_dir, args.out_dir)


if __name__ == "__main__":
    main()
