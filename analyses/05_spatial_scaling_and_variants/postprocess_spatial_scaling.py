#!/usr/bin/env python3
"""
Statistical postprocessing for Results Section 2.5 (Spatial scaling, inoculum dispersion,
and viral strain kinetics; Supplementary Section S4.5).

Aggregates replicate simulation outputs across all 58 conditions (299 runs) into lowercase
snake_case CSV summary tables matching `release_code/results/DATA_DICTIONARY.md`:
  - spatial_scaling_conditions_summary.csv      (58 x 171)
  - spatial_scaling_replicates_299runs.csv      (299 x 75)
  - spatial_scaling_front_trajectories_l1600.csv (60 x 22, when radial front trajectories are present)
  - spatial_scaling_strain_wavefront_race.csv   (25 x 8)
  - spatial_scaling_nk_gzmb_plasticity.csv      (4 x 10, when NK granzyme B event logs are present)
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
    get_val,
    load_task_table,
    mann_whitney_u,
    read_csv_rows,
    sfloat,
    sint,
    summary_stats,
    to_snake_case,
    write_csv_rows,
)

RELEASE_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_RESULTS_DIR = RELEASE_ROOT / "results" / "05_spatial_scaling_and_variants"

REP_MULTS: tuple[float, ...] = (0.55, 0.75, 1.00, 1.35, 1.80)
EVA_MULTS: tuple[float, ...] = (0.20, 0.50, 1.00, 2.50, 6.00)

STAT_SUFFIXES: tuple[str, ...] = ("mean", "sd", "sem", "p05", "q25", "median", "q75", "p95")

REPLICATE_COLUMNS: tuple[str, ...] = (
    "cond_id",
    "tier",
    "substage",
    "cond_code",
    "l_xy_um",
    "l_z_um",
    "area_mm2",
    "mesh_ref",
    "pattern",
    "n_foci",
    "spacing_d_um",
    "total_ffu",
    "rep_mult",
    "evasion_mult",
    "sink_off",
    "seed",
    "n_founders",
    "n_inoculated",
    "n_epithelial",
    "alive_96h",
    "alive_120h",
    "survival_frac_120h",
    "n_deaths",
    "deaths_per_mm2",
    "deaths_per_focus",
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
    "r90_dead_120h_um",
    "v_invaded_um_h",
    "v_vpde_um_h",
    "v_ifn3_um_h",
    "v_avp_um_h",
    "v_tnf_um_h",
    "xi_wave_ratio",
    "v_tot_peak_t_h",
    "v_tot_virions_peak",
    "v_tot_virions_auc",
    "v_auc_per_mm2",
    "v_auc_per_focus",
    "ifn_iii_fmol_auc",
    "ifn_i_fmol_auc",
    "tnf_fmol_auc",
    "damp_fmol_auc",
    "cxcl10_fmol_auc",
    "peak_max_v",
    "peak_max_ifn_iii",
    "peak_max_tnf",
    "peak_max_damp",
    "stroma_damp_p95_peak",
    "focus_damp_p95_peak",
    "stroma_damp_gt20_um2",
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
    "n_gzmb_deaths",
    "n_gzmb_apo",
    "n_gzmb_pyro",
    "wall_s",
)

SUMMARY_META_COLUMNS: tuple[str, ...] = (
    "cond_code",
    "n_seeds",
    "cond_id",
    "substage",
    "l_xy_um",
    "area_mm2",
    "n_foci",
    "spacing_d_um",
    "total_ffu",
    "rep_mult",
    "evasion_mult",
)

SUMMARY_METRIC_COLUMNS: tuple[str, ...] = (
    "survival_frac_120h",
    "n_deaths",
    "deaths_per_mm2",
    "deaths_per_focus",
    "n_necroptosis",
    "n_apoptosis",
    "n_pyroptosis",
    "n_secondary_necrosis",
    "n_necro_byst",
    "n_apo_byst",
    "r90_invaded_peak_um",
    "r90_dead_120h_um",
    "v_invaded_um_h",
    "v_ifn3_um_h",
    "v_avp_um_h",
    "xi_wave_ratio",
    "v_tot_virions_auc",
    "stroma_damp_p95_peak",
    "mac_act_peak_n",
    "nk_lic_peak_n",
)


def _discover_table(
    input_dir: Path,
    candidate_filenames: Sequence[str],
    worker_suffix: str,
) -> list[dict[str, str]]:
    """Load and normalize rows from flat files, numeric array subdirectories, or `task_*` subdirectories."""
    for fname in candidate_filenames:
        rows, _, _ = load_task_table(
            input_dir,
            merged_filename=fname,
            worker_suffix=worker_suffix,
            allow_partial=True,
            normalize_keys=True,
        )
        if rows:
            return rows

    if input_dir.is_dir():
        collected: list[dict[str, str]] = []
        for tdir in sorted(p for p in input_dir.glob("task_*") if p.is_dir()):
            got = False
            for fname in candidate_filenames:
                fp = tdir / fname
                if fp.is_file() and fp.stat().st_size > 0:
                    collected.extend(read_csv_rows(fp, normalize_keys=True))
                    got = True
                    break
            if not got and worker_suffix:
                for wp in sorted(tdir.glob(f"wrk_*_{worker_suffix}.csv")):
                    collected.extend(read_csv_rows(wp, normalize_keys=True))
        if collected:
            return collected
    return []


def load_spatial_scaling_inputs(
    input_dir: Path,
    include_sink_off: bool = False,
) -> tuple[list[dict[str, object]], list[dict[str, str]], list[dict[str, str]]]:
    """Load replicate summaries, radial front trajectories, and NK granzyme B cell events."""
    raw_seeds = _discover_table(
        input_dir,
        candidate_filenames=(
            "spatial_scaling_seeds.csv",
            "spatial_scaling_replicates_299runs.csv",
            "stage6_seeds.csv",
        ),
        worker_suffix="s6_seeds",
    )
    raw_fronts = _discover_table(
        input_dir,
        candidate_filenames=(
            "spatial_scaling_fronts.csv",
            "stage6_fronts.csv",
        ),
        worker_suffix="s6_fronts",
    )
    raw_gzmb = _discover_table(
        input_dir,
        candidate_filenames=(
            "spatial_scaling_gzmb_cells.csv",
            "stage6_gzmb_cells.csv",
        ),
        worker_suffix="s6_gzmb_cells",
    )

    dedup_seeds: dict[tuple[str, int], dict[str, object]] = {}
    for row in raw_seeds:
        sub = str(get_val(row, "substage", "")).strip()
        if not include_sink_off and sub == "6C_sink_off":
            continue
        code = str(get_val(row, "cond_code", "")).strip()
        seed = sint(get_val(row, "seed"), -1)
        if not code or seed < 1:
            continue

        norm_row: dict[str, object] = {to_snake_case(k): v for k, v in row.items()}
        l_xy = sfloat(norm_row.get("l_xy_um"))
        area_mm2 = sfloat(norm_row.get("area_mm2"))
        if not math.isfinite(area_mm2) and math.isfinite(l_xy):
            area_mm2 = (l_xy * l_xy) * 1.0e-6
            norm_row["area_mm2"] = area_mm2
        n_foci = max(1, sint(norm_row.get("n_foci"), 1))
        n_deaths = sfloat(norm_row.get("n_deaths"))
        v_auc = sfloat(norm_row.get("v_tot_virions_auc"))

        if not math.isfinite(sfloat(norm_row.get("deaths_per_mm2"))) and math.isfinite(n_deaths) and area_mm2 > 0.0:
            norm_row["deaths_per_mm2"] = n_deaths / area_mm2
        if not math.isfinite(sfloat(norm_row.get("deaths_per_focus"))) and math.isfinite(n_deaths):
            norm_row["deaths_per_focus"] = n_deaths / n_foci
        if not math.isfinite(sfloat(norm_row.get("v_auc_per_mm2"))) and math.isfinite(v_auc) and area_mm2 > 0.0:
            norm_row["v_auc_per_mm2"] = v_auc / area_mm2
        if not math.isfinite(sfloat(norm_row.get("v_auc_per_focus"))) and math.isfinite(v_auc):
            norm_row["v_auc_per_focus"] = v_auc / n_foci

        dedup_seeds[(code, seed)] = norm_row

    ordered_seeds = sorted(
        dedup_seeds.values(),
        key=lambda r: (sint(r.get("cond_id"), 0), str(r.get("cond_code", "")), sint(r.get("seed"), 0)),
    )

    valid_codes = {str(r["cond_code"]) for r in ordered_seeds}
    dedup_fronts: dict[tuple[str, int, float], dict[str, str]] = {}
    for row in raw_fronts:
        code = str(get_val(row, "cond_code", "")).strip()
        if code not in valid_codes:
            continue
        seed = sint(get_val(row, "seed"), -1)
        th = round(sfloat(get_val(row, "time_h"), -1.0), 2)
        if seed >= 1 and th >= 0.0:
            dedup_fronts[(code, seed, th)] = row
    ordered_fronts = [dedup_fronts[k] for k in sorted(dedup_fronts.keys())]

    filtered_gzmb = [
        r for r in raw_gzmb
        if include_sink_off or str(get_val(r, "substage", "")).strip() != "6C_sink_off"
    ]

    return ordered_seeds, ordered_fronts, filtered_gzmb


def aggregate_spatial_conditions(seed_rows: Sequence[Mapping[str, object]]) -> list[dict[str, object]]:
    """Compute descriptive statistics across replicates for each of the 58 conditions."""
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
            "l_xy_um": sfloat(r0.get("l_xy_um")),
            "area_mm2": sfloat(r0.get("area_mm2")),
            "n_foci": sint(r0.get("n_foci")),
            "spacing_d_um": sfloat(r0.get("spacing_d_um")),
            "total_ffu": sfloat(r0.get("total_ffu")),
            "rep_mult": sfloat(r0.get("rep_mult")),
            "evasion_mult": sfloat(r0.get("evasion_mult")),
        }
        for mcol in SUMMARY_METRIC_COLUMNS:
            st = summary_stats(sfloat(r.get(mcol)) for r in rlist)
            for sk in STAT_SUFFIXES:
                rec[f"{mcol}_{sk}"] = st[sk]
        out.append(rec)

    out.sort(key=lambda r: (sint(r.get("cond_id")), str(r.get("cond_code", ""))))
    return out


def compute_paired_domain_invariance(seed_rows: Sequence[Mapping[str, object]]) -> list[dict[str, object]]:
    """Compute paired per-seed CRN ratios across lateral widths L = 200..3200 um relative to 800 um."""
    by_cs: dict[tuple[str, int], Mapping[str, object]] = {
        (str(r["cond_code"]), sint(r["seed"])): r for r in seed_rows
    }
    specs = (
        (200.0, 4, "SCALE_1F_L0200_ref4", "SCALE_1F_L0800_ref4"),
        (400.0, 4, "SCALE_1F_L0400_ref4", "SCALE_1F_L0800_ref4"),
        (800.0, 4, "SCALE_1F_L0800_ref4", "SCALE_1F_L0800_ref4"),
        (800.0, 3, "SCALE_1F_L0800_ref3", "SCALE_1F_L0800_ref3"),
        (1600.0, 4, "SCALE_1F_L1600_ref4", "SCALE_1F_L0800_ref4"),
        (2400.0, 4, "SCALE_1F_L2400_ref4", "SCALE_1F_L0800_ref4"),
        (3200.0, 3, "SCALE_1F_L3200_ref3", "SCALE_1F_L0800_ref3"),
    )
    metrics = ("n_deaths", "v_tot_virions_auc", "r90_invaded_peak_um", "r90_dead_120h_um")

    rows_out: list[dict[str, object]] = []
    for l_xy, mref, code, ref_code in specs:
        seeds = sorted(sd for (cc, sd) in by_cs if cc == code and (ref_code, sd) in by_cs)
        if not seeds:
            continue
        rec: dict[str, object] = {
            "cond_code": code,
            "ref_cond_code": ref_code,
            "l_xy_um": l_xy,
            "mesh_ref": mref,
            "n_paired_seeds": len(seeds),
        }
        for m in metrics:
            ratios = []
            for sd in seeds:
                cv = sfloat(by_cs[(code, sd)].get(m))
                rv = sfloat(by_cs[(ref_code, sd)].get(m))
                if math.isfinite(cv) and math.isfinite(rv) and rv > 0.0:
                    ratios.append(cv / rv)
            st = summary_stats(ratios)
            for sk in ("mean", "sd", "median", "q25", "q75"):
                rec[f"fc_{m}_{sk}"] = st[sk]
        rows_out.append(rec)
    return rows_out


def aggregate_front_trajectories(
    front_rows: Sequence[Mapping[str, str]],
    cond_code: str = "SCALE_1F_L1600_ref4",
) -> list[dict[str, object]]:
    """Aggregate radial wavefront trajectories R(t) across replicates for a focal condition."""
    by_t: dict[float, dict[int, Mapping[str, str]]] = defaultdict(dict)
    for row in front_rows:
        if str(get_val(row, "cond_code", "")).strip() != cond_code:
            continue
        th = round(sfloat(get_val(row, "time_h"), -1.0), 1)
        sd = sint(get_val(row, "seed"), -1)
        if th >= 0.0 and sd >= 1:
            by_t[th][sd] = row

    front_cols = ("r_invaded_p90_um", "r_dead_p90_um", "r_avp_p90_um", "r_ifn3_um")
    out: list[dict[str, object]] = []
    for th in sorted(by_t.keys()):
        slist = list(by_t[th].values())
        rec: dict[str, object] = {"time_h": th, "n_seeds": len(slist)}
        for col in front_cols:
            st = summary_stats(sfloat(get_val(x, col), 0.0) for x in slist)
            rec[f"{col}_mean"] = st["mean"]
            rec[f"{col}_sem"] = st["sem"]
            rec[f"{col}_median"] = st["median"]
            rec[f"{col}_q25"] = st["q25"]
            rec[f"{col}_q75"] = st["q75"]
        out.append(rec)
    return out


def compute_strain_wavefront_race(
    cond_summaries: Sequence[Mapping[str, object]],
    front_rows: Sequence[Mapping[str, str]],
) -> list[dict[str, object]]:
    """Summarize wavefront speeds and speed ratios Xi = v_V / v_AVP across the 5x5 viral strain grid."""
    cond_map = {str(r["cond_code"]): r for r in cond_summaries}
    by_fr_run: dict[tuple[str, int], list[tuple[float, float, float]]] = defaultdict(list)
    for row in front_rows:
        cc = str(get_val(row, "cond_code", "")).strip()
        sd = sint(get_val(row, "seed"), -1)
        if cc.startswith("STRAIN_") and sd >= 1:
            by_fr_run[(cc, sd)].append(
                (
                    sfloat(get_val(row, "time_h")),
                    sfloat(get_val(row, "r_invaded_p90_um")),
                    sfloat(get_val(row, "r_avp_p90_um")),
                )
            )

    wave_rows: list[dict[str, object]] = []
    for ir, rm in enumerate(REP_MULTS, 1):
        for ie, em in enumerate(EVA_MULTS, 1):
            cc = f"STRAIN_r{ir}_e{ie}"
            c_rec = cond_map.get(cc, {})
            vvs: list[float] = []
            vas: list[float] = []
            xis: list[float] = []
            for sd in range(1, 9):
                pts = sorted(by_fr_run.get((cc, sd), []))
                p1 = next((p for p in pts if abs(p[0] - 12.0) < 0.5), None)
                p2 = next((p for p in pts if abs(p[0] - 60.0) < 0.5), None)
                if p1 and p2:
                    vv = max(0.0, (p2[1] - p1[1]) / 48.0)
                    va = max(0.02, (p2[2] - p1[2]) / 48.0)
                    vvs.append(vv)
                    vas.append(va)
                    xis.append(vv / va)

            v_inv_med = sfloat(c_rec.get("v_invaded_um_h_median"))
            v_avp_med = sfloat(c_rec.get("v_avp_um_h_median"))
            xi_ols_med = sfloat(c_rec.get("xi_wave_ratio_median"))
            wave_rows.append(
                {
                    "cond_code": cc,
                    "rep_mult": rm,
                    "evasion_mult": em,
                    "v_virus_um_h_median": summary_stats(vvs)["median"] if vvs else v_inv_med,
                    "v_avp_um_h_median": summary_stats(vas)["median"] if vas else v_avp_med,
                    "xi_12_60h_median": summary_stats(xis)["median"] if xis else xi_ols_med,
                    "n_deaths_median": sfloat(c_rec.get("n_deaths_median")),
                    "v_auc_median": sfloat(c_rec.get("v_tot_virions_auc_median")),
                }
            )
    return wave_rows


def summarize_nk_gzmb_plasticity(gzmb_rows: Sequence[Mapping[str, str]]) -> list[dict[str, object]]:
    """Stratify NK cell granzyme B target kills across radial lesion zones."""
    gz_bins = (
        (0.0, 80.0, "Core (<80)"),
        (80.0, 140.0, "Inner (80-140)"),
        (140.0, 200.0, "Rim (140-200)"),
        (200.0, 500.0, "Halo (>200)"),
    )
    out: list[dict[str, object]] = []
    for lo, hi, label in gz_bins:
        sub = [g for g in gzmb_rows if lo <= sfloat(get_val(g, "r_center_um")) < hi]
        n_tot = len(sub)
        n_apo = sum(1 for g in sub if str(get_val(g, "death_mode", "")) == "Apoptosis")
        n_pyr = sum(1 for g in sub if str(get_val(g, "death_mode", "")) == "Pyroptosis")
        n_nec = sum(1 for g in sub if str(get_val(g, "death_mode", "")) == "Necroptosis")
        out.append(
            {
                "zone_label": label,
                "r_lo_um": lo,
                "r_hi_um": hi,
                "n_events": n_tot,
                "apo_frac_pct": 100.0 * n_apo / max(1, n_tot),
                "pyro_frac_pct": 100.0 * n_pyr / max(1, n_tot),
                "necro_frac_pct": 100.0 * n_nec / max(1, n_tot),
                "gsdme_tot_median": summary_stats(sfloat(get_val(g, "gsdme_total_at_commit")) for g in sub)["median"],
                "mgsdme_median": summary_stats(sfloat(get_val(g, "mgsdme_at_commit")) for g in sub)["median"],
                "acasp3_median": summary_stats(sfloat(get_val(g, "acasp3_at_commit")) for g in sub)["median"],
            }
        )
    return out


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Aggregate Section 2.5 spatial scaling, inoculum dispersion, and viral strain simulations."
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
    parser.add_argument(
        "--include-sink-off",
        action="store_true",
        help="Include exploratory cytokine receptor sink-off rows if present in raw inputs.",
    )
    parser.add_argument(
        "--emit-paired-invariance",
        action="store_true",
        help="Also emit spatial_scaling_paired_domain_invariance.csv with paired 200..3200 um CRN ratios.",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = build_arg_parser().parse_args(argv)
    input_dir = args.input_dir.resolve()
    out_dir = args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    seed_rows, front_rows, gzmb_rows = load_spatial_scaling_inputs(
        input_dir,
        include_sink_off=args.include_sink_off,
    )
    if not seed_rows:
        raise FileNotFoundError(f"No Section 2.5 replicate rows found under {input_dir}")

    cond_summaries = aggregate_spatial_conditions(seed_rows)
    paired_scaling = compute_paired_domain_invariance(seed_rows)
    wave_race = compute_strain_wavefront_race(cond_summaries, front_rows)

    write_csv_rows(
        out_dir / "spatial_scaling_replicates_299runs.csv",
        REPLICATE_COLUMNS,
        seed_rows,
        snake_case_headers=True,
    )

    summary_headers = list(SUMMARY_META_COLUMNS) + [
        f"{m}_{sk}" for m in SUMMARY_METRIC_COLUMNS for sk in STAT_SUFFIXES
    ]
    write_csv_rows(
        out_dir / "spatial_scaling_conditions_summary.csv",
        summary_headers,
        cond_summaries,
        snake_case_headers=True,
    )

    if args.emit_paired_invariance and paired_scaling:
        write_csv_rows(
            out_dir / "spatial_scaling_paired_domain_invariance.csv",
            list(paired_scaling[0].keys()),
            paired_scaling,
            snake_case_headers=True,
        )

    if wave_race:
        write_csv_rows(
            out_dir / "spatial_scaling_strain_wavefront_race.csv",
            list(wave_race[0].keys()),
            wave_race,
            snake_case_headers=True,
        )

    if front_rows:
        fronts_l1600 = aggregate_front_trajectories(front_rows, cond_code="SCALE_1F_L1600_ref4")
        if fronts_l1600:
            write_csv_rows(
                out_dir / "spatial_scaling_front_trajectories_l1600.csv",
                list(fronts_l1600[0].keys()),
                fronts_l1600,
                snake_case_headers=True,
            )

    if gzmb_rows:
        gz_summary = summarize_nk_gzmb_plasticity(gzmb_rows)
        write_csv_rows(
            out_dir / "spatial_scaling_nk_gzmb_plasticity.csv",
            list(gz_summary[0].keys()),
            gz_summary,
            snake_case_headers=True,
        )

    d_9sites = [sfloat(r.get("n_deaths")) for r in seed_rows if r.get("cond_code") == "T001_M2160_k09"]
    d_1site = [sfloat(r.get("n_deaths")) for r in seed_rows if r.get("cond_code") == "T001_M2160_k01"]
    _, r_rb, p_mwu = mann_whitney_u(d_9sites, d_1site)

    print(
        f"[05_spatial_scaling_and_variants] Aggregated {len(cond_summaries)} conditions across "
        f"{len(seed_rows)} replicate runs -> {out_dir} "
        f"(2160 FFU 9 vs 1 site Mann-Whitney p={p_mwu:.4g}, r_rb={r_rb:+.3f})"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
