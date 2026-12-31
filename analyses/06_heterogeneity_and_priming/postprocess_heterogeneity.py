#!/usr/bin/env python3
"""
Statistical postprocessing for Results Section 2.6 (Intercellular protein variability,
preactivated epithelial subsets, basal interferon priming, and intracellular lytic/sensing
controls; Supplementary Section S4.5).

Aggregates replicate simulation outputs across all 124 conditions (754 runs) into lowercase
snake_case CSV summary tables matching `release_code/results/DATA_DICTIONARY.md`:
  - heterogeneity_conditions_summary.csv   (124 x 156)
  - heterogeneity_replicates_754runs.csv   (754 x 62)
  - heterogeneity_paired_fold_changes.csv  (124 rows, paired per-seed CRN fold-changes & Wilcoxon p-values)
"""

from __future__ import annotations

import argparse
import math
import sys
from collections import defaultdict
from pathlib import Path
from typing import Mapping, Sequence

COMMON_DIR = Path(__file__).resolve().parent.parent / "common"
if str(COMMON_DIR) not in sys.path:
    sys.path.insert(0, str(COMMON_DIR))

from analysis_stats import (  # noqa: E402
    average_ranks,
    benjamini_hochberg,
    get_val,
    load_task_table,
    read_csv_rows,
    sfloat,
    sint,
    summary_stats,
    to_snake_case,
    write_csv_rows,
)

RELEASE_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_RESULTS_DIR = RELEASE_ROOT / "results" / "06_heterogeneity_and_priming"

STAT_SUFFIXES: tuple[str, ...] = ("mean", "sd", "sem", "p05", "q25", "median", "q75", "p95")

REPLICATE_COLUMNS: tuple[str, ...] = (
    "cond_id",
    "substage",
    "cond_code",
    "dose_ffu",
    "mosaic_mode",
    "cv_frac",
    "sentinel_frac",
    "alpha_mac_ifn1",
    "beta_sting_cxcl10",
    "tonic_mult",
    "adar1_deg_mult",
    "mem_rec_mult",
    "seed",
    "n_founders",
    "n_inoculated",
    "n_ever_infected",
    "n_epithelial",
    "alive_96h",
    "alive_120h",
    "survival_frac_120h",
    "n_deaths",
    "n_necroptosis",
    "n_apoptosis",
    "n_pyroptosis",
    "n_secondary_necrosis",
    "n_cleared_corpses",
    "n_necro_inf",
    "n_necro_byst",
    "n_apo_inf",
    "n_apo_byst",
    "n_pyro_inf",
    "n_pyro_byst",
    "r90_invaded_peak_um",
    "commit_time_sd_h",
    "commit_time_iqr_h",
    "inf_lt_median_h",
    "v_tot_virions_peak",
    "v_tot_virions_auc",
    "ifn_iii_fmol_auc",
    "ifn_i_fmol_auc",
    "tnf_fmol_auc",
    "damp_fmol_auc",
    "cxcl10_fmol_auc",
    "peak_max_v",
    "peak_max_ifn_i",
    "peak_max_ifn_iii",
    "peak_max_cxcl10",
    "peak_max_tnf",
    "peak_max_damp",
    "focus_damp_p95_peak",
    "stroma_damp_p95_peak",
    "endo_act_peak",
    "neu_onset_h",
    "neu_peak_n",
    "neu_net_peak_n",
    "mac_onset_h",
    "mac_peak_n",
    "mac_act_peak_n",
    "nk_onset_h",
    "nk_peak_n",
    "nk_lic_peak_n",
    "wall_s",
)

SUMMARY_META_COLUMNS: tuple[str, ...] = (
    "cond_code",
    "n_seeds",
    "cond_id",
    "substage",
    "dose_ffu",
    "mosaic_mode",
    "cv_frac",
    "sentinel_frac",
    "alpha_mac_ifn1",
    "beta_sting_cxcl10",
    "tonic_mult",
    "mem_rec_mult",
)

SUMMARY_METRIC_COLUMNS: tuple[str, ...] = (
    "survival_frac_120h",
    "n_ever_infected",
    "n_deaths",
    "n_necroptosis",
    "n_apoptosis",
    "n_pyroptosis",
    "n_secondary_necrosis",
    "n_necro_byst",
    "n_apo_byst",
    "r90_invaded_peak_um",
    "commit_time_sd_h",
    "commit_time_iqr_h",
    "inf_lt_median_h",
    "v_tot_virions_auc",
    "cxcl10_fmol_auc",
    "ifn_i_fmol_auc",
    "stroma_damp_p95_peak",
    "nk_lic_peak_n",
)

PAIRED_FOLD_METRICS: tuple[str, ...] = (
    "v_tot_virions_auc",
    "n_deaths",
    "r90_invaded_peak_um",
    "stroma_damp_p95_peak",
    "commit_time_iqr_h",
    "cxcl10_fmol_auc",
    "ifn_i_fmol_auc",
    "nk_lic_peak_n",
)


def _discover_seed_rows(input_dir: Path) -> list[dict[str, str]]:
    """Load replicate rows from flat CSVs, numeric array task folders, or `task_*` folders."""
    candidates = (
        "heterogeneity_seeds.csv",
        "heterogeneity_replicates_754runs.csv",
        "stage7_seeds.csv",
    )
    for fname in candidates:
        rows, _, _ = load_task_table(
            input_dir,
            merged_filename=fname,
            worker_suffix="s7_seeds",
            allow_partial=True,
            normalize_keys=True,
        )
        if rows:
            return rows

    if input_dir.is_dir():
        collected: list[dict[str, str]] = []
        for tdir in sorted(p for p in input_dir.glob("task_*") if p.is_dir()):
            got = False
            for fname in candidates:
                fp = tdir / fname
                if fp.is_file() and fp.stat().st_size > 0:
                    collected.extend(read_csv_rows(fp, normalize_keys=True))
                    got = True
                    break
            if not got:
                for wp in sorted(tdir.glob("wrk_*_s7_seeds.csv")):
                    collected.extend(read_csv_rows(wp, normalize_keys=True))
        if collected:
            return collected
    return []


def load_heterogeneity_replicates(input_dir: Path) -> list[dict[str, object]]:
    """Load, normalize, deduplicate `(cond_code, seed)`, and sort replicate runs."""
    raw_rows = _discover_seed_rows(input_dir)
    dedup: dict[tuple[str, int], dict[str, object]] = {}
    for row in raw_rows:
        code = str(get_val(row, "cond_code", "")).strip()
        seed = sint(get_val(row, "seed"), -1)
        if not code or seed < 1:
            continue
        dedup[(code, seed)] = {to_snake_case(k): v for k, v in row.items()}

    return sorted(
        dedup.values(),
        key=lambda r: (sint(r.get("cond_id"), 0), str(r.get("cond_code", "")), sint(r.get("seed"), 0)),
    )


def aggregate_heterogeneity_conditions(seed_rows: Sequence[Mapping[str, object]]) -> list[dict[str, object]]:
    """Compute descriptive summary statistics across replicates for all 124 conditions (124 x 156)."""
    grouped: dict[str, list[Mapping[str, object]]] = defaultdict(list)
    for row in seed_rows:
        grouped[str(row["cond_code"])].append(row)

    out: list[dict[str, object]] = []
    for code, rlist in grouped.items():
        r0 = rlist[0]
        rec: dict[str, object] = {
            "cond_code": code,
            "n_seeds": len(rlist),
            "cond_id": sint(r0.get("cond_id")),
            "substage": str(r0.get("substage", "")),
            "dose_ffu": sfloat(r0.get("dose_ffu")),
            "mosaic_mode": str(r0.get("mosaic_mode", "")),
            "cv_frac": sfloat(r0.get("cv_frac")),
            "sentinel_frac": sfloat(r0.get("sentinel_frac")),
            "alpha_mac_ifn1": sfloat(r0.get("alpha_mac_ifn1")),
            "beta_sting_cxcl10": sfloat(r0.get("beta_sting_cxcl10")),
            "tonic_mult": sfloat(r0.get("tonic_mult")),
            "mem_rec_mult": sfloat(r0.get("mem_rec_mult")),
        }
        for mcol in SUMMARY_METRIC_COLUMNS:
            st = summary_stats(sfloat(r.get(mcol)) for r in rlist)
            for sk in STAT_SUFFIXES:
                rec[f"{mcol}_{sk}"] = st[sk]
        out.append(rec)

    out.sort(key=lambda r: (sint(r.get("cond_id")), str(r.get("cond_code", ""))))
    return out


def resolve_matched_wt_code(row: Mapping[str, object], available_codes: set[str]) -> str:
    """Resolve the matched wild-type baseline condition sharing identical CRN inoculation seeds."""
    substage = str(row.get("substage", "")).strip()
    dose = round(sfloat(row.get("dose_ffu"), 55.0))
    if substage == "7B_stealth_D1000" or dose == 1000:
        return "STEALTH_D1000_A000_B000"
    if substage == "7B_stealth_D55" and "STEALTH_D55_A000_B000" in available_codes:
        return "STEALTH_D55_A000_B000"
    if dose == 500:
        return "MOS_ALL_D500_CV00"
    return "MOS_ALL_D55_CV00"


def wilcoxon_signed_rank_two_sided(diffs: Sequence[float]) -> float:
    """Exact two-sided Wilcoxon signed-rank p-value (for n <= 20 non-zero pairs) with normal fallback."""
    nz = [float(d) for d in diffs if math.isfinite(d) and abs(d) > 1.0e-15]
    n = len(nz)
    if n == 0:
        return 1.0
    abs_d = [abs(d) for d in nz]
    ranks = average_ranks(abs_d, center=False)
    w_pos = sum(r for d, r in zip(nz, ranks) if d > 0.0)
    w_neg = sum(r for d, r in zip(nz, ranks) if d < 0.0)
    w_min = min(w_pos, w_neg)

    if n <= 20:
        has_ties = len(set(abs_d)) != n
        if not has_ties:
            # Exact subset-sum enumeration over 2^n signed rank combinations
            total_Exceed_or_eq = 0
            for mask in range(1 << n):
                s = 0.0
                for idx in range(n):
                    if (mask >> idx) & 1:
                        s += ranks[idx]
                if s <= w_min + 1.0e-12:
                    total_Exceed_or_eq += 1
            return min(1.0, 2.0 * total_Exceed_or_eq / float(1 << n))

    mu = 0.25 * n * (n + 1.0)
    var = sum(r * r for r in ranks) / 4.0
    if var <= 1.0e-15:
        return 1.0
    z = (abs(w_pos - mu) - 0.5) / math.sqrt(var)
    return 1.0 if z <= 0.0 else max(1.0e-300, math.erfc(z / math.sqrt(2.0)))


def compute_paired_wt_fold_changes(seed_rows: Sequence[Mapping[str, object]]) -> list[dict[str, object]]:
    """Compute paired per-seed CRN fold-changes and relative percentage shifts vs matched wild type."""
    grouped: dict[str, dict[int, Mapping[str, object]]] = defaultdict(dict)
    cond_order: list[str] = []
    seen_codes: set[str] = set()
    for row in seed_rows:
        cc = str(row["cond_code"])
        sd = sint(row["seed"])
        grouped[cc][sd] = row
        if cc not in seen_codes:
            seen_codes.add(cc)
            cond_order.append(cc)

    available_codes = set(grouped.keys())
    rows_out: list[dict[str, object]] = []
    pvals_v_auc: list[float] = []
    pvals_deaths: list[float] = []

    for code in cond_order:
        smap = grouped[code]
        r0 = smap[min(smap.keys())]
        ref_code = resolve_matched_wt_code(r0, available_codes)
        ref_map = grouped.get(ref_code, {})
        shared_seeds = sorted(sd for sd in smap if sd in ref_map)

        rec: dict[str, object] = {
            "cond_code": code,
            "wt_ref_code": ref_code,
            "n_paired_seeds": len(shared_seeds),
            "cond_id": sint(r0.get("cond_id")),
            "substage": str(r0.get("substage", "")),
            "dose_ffu": sfloat(r0.get("dose_ffu")),
            "mosaic_mode": str(r0.get("mosaic_mode", "")),
            "cv_frac": sfloat(r0.get("cv_frac")),
            "sentinel_frac": sfloat(r0.get("sentinel_frac")),
            "alpha_mac_ifn1": sfloat(r0.get("alpha_mac_ifn1")),
            "beta_sting_cxcl10": sfloat(r0.get("beta_sting_cxcl10")),
            "tonic_mult": sfloat(r0.get("tonic_mult")),
            "adar1_deg_mult": sfloat(r0.get("adar1_deg_mult", 1.0)),
            "mem_rec_mult": sfloat(r0.get("mem_rec_mult")),
        }

        for mcol in PAIRED_FOLD_METRICS:
            ratios: list[float] = []
            rel_pcts: list[float] = []
            log_diffs: list[float] = []
            for sd in shared_seeds:
                yv = sfloat(smap[sd].get(mcol))
                rv = sfloat(ref_map[sd].get(mcol))
                if math.isfinite(yv) and math.isfinite(rv) and rv > 0.0:
                    fc = yv / rv
                    ratios.append(fc)
                    rel_pcts.append(100.0 * (fc - 1.0))
                    if yv > 0.0:
                        log_diffs.append(math.log(fc))
                    else:
                        log_diffs.append(yv - rv)

            st_fc = summary_stats(ratios)
            st_pct = summary_stats(rel_pcts)
            rec[f"{mcol}_fc_mean"] = st_fc["mean"]
            rec[f"{mcol}_fc_sd"] = st_fc["sd"]
            rec[f"{mcol}_fc_median"] = st_fc["median"]
            rec[f"{mcol}_fc_q25"] = st_fc["q25"]
            rec[f"{mcol}_fc_q75"] = st_fc["q75"]
            rec[f"{mcol}_rel_pct_median"] = st_pct["median"]
            rec[f"{mcol}_rel_pct_q25"] = st_pct["q25"]
            rec[f"{mcol}_rel_pct_q75"] = st_pct["q75"]

            if mcol == "v_tot_virions_auc":
                p_w = wilcoxon_signed_rank_two_sided(log_diffs)
                rec["v_tot_virions_auc_wilcoxon_p"] = p_w
                pvals_v_auc.append(p_w)
            elif mcol == "n_deaths":
                p_w = wilcoxon_signed_rank_two_sided(log_diffs)
                rec["n_deaths_wilcoxon_p"] = p_w
                pvals_deaths.append(p_w)

        rows_out.append(rec)

    q_v = benjamini_hochberg(pvals_v_auc)
    q_d = benjamini_hochberg(pvals_deaths)
    for rec, qv, qd in zip(rows_out, q_v, q_d):
        rec["v_tot_virions_auc_fdr_q"] = qv
        rec["n_deaths_fdr_q"] = qd

    rows_out.sort(key=lambda r: (sint(r.get("cond_id")), str(r.get("cond_code", ""))))
    return rows_out


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Aggregate Section 2.6 intercellular protein variability and basal IFN priming simulations."
    )
    parser.add_argument(
        "--input-dir",
        type=Path,
        default=DEFAULT_RESULTS_DIR,
        help="Input directory containing raw task folders or merged replicate CSVs.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=DEFAULT_RESULTS_DIR,
        help="Output directory for lowercase snake_case summary CSVs.",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = build_arg_parser().parse_args(argv)
    input_dir = args.input_dir.resolve()
    out_dir = args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    seed_rows = load_heterogeneity_replicates(input_dir)
    if not seed_rows:
        raise FileNotFoundError(f"No Section 2.6 replicate rows found under {input_dir}")

    cond_summaries = aggregate_heterogeneity_conditions(seed_rows)
    paired_fc = compute_paired_wt_fold_changes(seed_rows)

    write_csv_rows(
        out_dir / "heterogeneity_replicates_754runs.csv",
        REPLICATE_COLUMNS,
        seed_rows,
        snake_case_headers=True,
    )

    summary_headers = list(SUMMARY_META_COLUMNS) + [
        f"{m}_{sk}" for m in SUMMARY_METRIC_COLUMNS for sk in STAT_SUFFIXES
    ]
    write_csv_rows(
        out_dir / "heterogeneity_conditions_summary.csv",
        summary_headers,
        cond_summaries,
        snake_case_headers=True,
    )

    if paired_fc:
        write_csv_rows(
            out_dir / "heterogeneity_paired_fold_changes.csv",
            list(paired_fc[0].keys()),
            paired_fc,
            snake_case_headers=True,
        )

    cv40_row = next((r for r in paired_fc if r["cond_code"] == "MOS_ALL_D55_CV40"), None)
    cv40_msg = ""
    if cv40_row is not None:
        cv40_msg = (
            f" (MOS_ALL_D55_CV40 paired virion AUC fold-change median="
            f"{sfloat(cv40_row['v_tot_virions_auc_fc_median']):.3f}x, "
            f"Wilcoxon p={sfloat(cv40_row['v_tot_virions_auc_wilcoxon_p']):.4g})"
        )

    print(
        f"[06_heterogeneity_and_priming] Aggregated {len(cond_summaries)} conditions across "
        f"{len(seed_rows)} replicate runs -> {out_dir}{cv40_msg}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
