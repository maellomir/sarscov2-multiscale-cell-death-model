#!/usr/bin/env python3
"""
Statistical postprocessing for Section 2.4 (Pathway perturbations, double-knockout
epistasis, combination surfaces, and therapeutic timing; Supplementary Section S4.4).

Reads simulation seed outputs (`perturbation_seeds.csv` or `perturbations_replicates_6755runs.csv`)
and infected-cell lifetime cohorts (`perturbation_infected_lifetimes.csv`) from `--input-dir`
(supporting flat directories, SLURM array task subdirectories, or ordered lists of directories)
and writes lowercase `snake_case` statistical tables to `--out-dir` aligned with
`release_code/results/DATA_DICTIONARY.md`:
  1. `perturbations_conditions_summary.csv` (`1,354 x 282`)
  2. `perturbations_replicates_6755runs.csv` (`6,755 x 60`)
  3. `perturbations_epistasis_300pairs_d55.csv` (`300 x 17`)
  4. `perturbations_epistasis_26pairs_d1000.csv` (`26 x 17`)
  5. `perturbations_infected_cell_survival_km.csv` (`8` columns, right-continuous KM steps)
  6. `perturbations_combination_surfaces.csv` (`216` nodes across 6 `6 x 6` grids)
  7. `perturbations_timed_regimens.csv` (`112` timed clinical intervention arms)
"""

from __future__ import annotations

import argparse
import math
import sys
from collections import defaultdict
from pathlib import Path
from typing import Mapping, Sequence

THIS_DIR = Path(__file__).resolve().parent
COMMON_DIR = THIS_DIR.parent / "common"
if str(COMMON_DIR) not in sys.path:
    sys.path.insert(0, str(COMMON_DIR))

from analysis_stats import (  # noqa: E402
    get_val,
    load_task_table,
    sfloat,
    sint,
    summary_stats,
    write_csv_rows,
)

DEFAULT_RESULTS_DIR = (THIS_DIR.parent.parent / "results" / "04_perturbations_and_therapy").resolve()

BRANCH_CODES: tuple[str, ...] = (
    "MDA5", "cGAS", "GapJunc",
    "IFNAR", "IFNLR", "IFNGR", "ISGF3", "IRF1", "ADAR1",
    "TNFR1", "ZBP1", "CASP8", "BAXBAK", "MLKL", "GSDME", "ROS_DAMP",
    "dNeu", "NETosis", "dMac", "Effero", "Mac_TNF", "Mac_IL12", "dNK", "NK_GzmB", "NK_IFNg",
)

SURFACE_ETAS: tuple[float, ...] = (1.0, 0.8, 0.6, 0.4, 0.2, 0.0)

COMBINATION_SURFACES: tuple[tuple[str, str, float], ...] = (
    ("IFNLR", "GapJunc", 55.0),
    ("CASP8", "MLKL", 55.0),
    ("CASP8", "GSDME", 55.0),
    ("ISGF3", "IRF1", 55.0),
    ("Effero", "Mac_TNF", 1000.0),
    ("NK_GzmB", "NK_IFNg", 1000.0),
)

TIMED_REGIMENS: tuple[str, ...] = (
    "Rx_IFNL_bolus",
    "Rx_JAKi_80",
    "Rx_JAKi_98",
    "Rx_antiTNF_90",
    "Rx_PAD4i_90",
    "Rx_DNase_HMGB1",
    "Rx_RIPK3i_90",
    "Rx_PanCasp_90",
)

TIMED_START_HOURS: tuple[int, ...] = (0, 12, 24, 36, 48, 60, 72)

REPLICATE_COLS_60: tuple[str, ...] = (
    "cond_id",
    "substage",
    "cond_code",
    "dose_ffu",
    "branch_a",
    "eta_a",
    "branch_b",
    "eta_b",
    "rx_code",
    "t_start_h",
    "sterile",
    "seed",
    "n_founders",
    "n_inoculated",
    "n_ever_infected",
    "n_inf_surviving_120h",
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
    "r90_dead_120h_um",
    "inf_lt_all_median_h",
    "inf_lt_died_median_h",
    "v_tot_virions_peak",
    "v_tot_virions_auc",
    "ifn_iii_fmol_auc",
    "ifn_i_fmol_auc",
    "tnf_fmol_auc",
    "damp_fmol_auc",
    "cxcl10_fmol_auc",
    "peak_max_v",
    "peak_max_ifn_iii",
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
    "n_phago_cleared",
)

NUMERIC_COLS_45: tuple[str, ...] = (
    "n_founders",
    "survival_frac_120h",
    "n_ever_infected",
    "n_inf_surviving_120h",
    "n_deaths",
    "n_necroptosis",
    "n_apoptosis",
    "n_pyroptosis",
    "n_secondary_necrosis",
    "n_cleared_corpses",
    "n_phago_cleared",
    "n_necro_inf",
    "n_necro_byst",
    "n_apo_inf",
    "n_apo_byst",
    "n_pyro_inf",
    "n_pyro_byst",
    "r90_invaded_peak_um",
    "r90_dead_120h_um",
    "inf_lt_all_median_h",
    "inf_lt_died_median_h",
    "v_tot_virions_peak",
    "v_tot_virions_auc",
    "ifn_iii_fmol_auc",
    "ifn_i_fmol_auc",
    "tnf_fmol_auc",
    "damp_fmol_auc",
    "cxcl10_fmol_auc",
    "peak_max_v",
    "peak_max_ifn_iii",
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


def _load_one_dir_tables(
    in_dir: Path,
) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    """Load replicate seed rows and per-cell lifetime rows from a flat or array directory."""
    seed_rows: list[dict[str, str]] = []
    for fname, wsuf in (
        ("perturbation_seeds.csv", "pert_seeds"),
        ("perturbations_replicates_6755runs.csv", "pert_seeds"),
        ("stage5_full800_seeds.csv", "s5f_seeds"),
    ):
        seed_rows, _, _ = load_task_table(
            in_dir,
            merged_filename=fname,
            worker_suffix=wsuf,
            allow_partial=True,
            normalize_keys=True,
        )
        if seed_rows:
            break

    life_rows: list[dict[str, str]] = []
    for fname, wsuf in (
        ("perturbation_infected_lifetimes.csv", "pert_lifetimes"),
        ("stage5_full800_t002.csv", "s5f_t002"),
    ):
        life_rows, _, _ = load_task_table(
            in_dir,
            merged_filename=fname,
            worker_suffix=wsuf,
            allow_partial=True,
            normalize_keys=True,
        )
        if life_rows:
            break

    return seed_rows, life_rows


def load_perturbation_inputs(
    input_dirs: Sequence[Path],
) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    """
    Load and deduplicate seed rows and per-cell survival cohorts across `input_dirs`.
    Later directories override earlier entries per `(cond_code, seed)` with wholesale
    replacement of cell-level lifetime cohorts per `(cond_code, seed)`.
    """
    seen_seeds: dict[tuple[str, int], dict[str, str]] = {}
    seen_lifetimes: dict[tuple[str, int], dict[int, dict[str, str]]] = {}

    for idir in input_dirs:
        if not idir.exists():
            continue
        dir_seeds, dir_lifetimes = _load_one_dir_tables(idir)
        updated_keys: set[tuple[str, int]] = set()
        dir_life_by_run: dict[tuple[str, int], dict[int, dict[str, str]]] = defaultdict(dict)

        for r in dir_seeds:
            cc = str(get_val(r, "cond_code", "")).strip()
            sd = sint(get_val(r, "seed"), -1)
            if cc and sd >= 1:
                seen_seeds[(cc, sd)] = r
                updated_keys.add((cc, sd))

        for r in dir_lifetimes:
            cc = str(get_val(r, "cond_code", "")).strip()
            sd = sint(get_val(r, "seed"), -1)
            sl = sint(get_val(r, "slot"), -1)
            if cc and sd >= 1 and sl >= 1:
                dir_life_by_run[(cc, sd)][sl] = r

        for key in updated_keys:
            if key in seen_lifetimes and key not in dir_life_by_run:
                seen_lifetimes.pop(key, None)
        for key, slot_map in dir_life_by_run.items():
            seen_lifetimes[key] = slot_map

    seeds_out = [seen_seeds[k] for k in sorted(seen_seeds.keys())]
    lifetimes_out: list[dict[str, str]] = []
    for k in sorted(seen_lifetimes.keys()):
        smap = seen_lifetimes[k]
        for sl in sorted(smap.keys()):
            lifetimes_out.append(smap[sl])
    return seeds_out, lifetimes_out


def build_seed_lookup(seed_rows: Sequence[Mapping[str, str]]) -> dict[str, dict[int, Mapping[str, str]]]:
    """Index seed rows by `cond_code -> seed -> row`."""
    by_cc_seed: dict[str, dict[int, Mapping[str, str]]] = defaultdict(dict)
    for sr in seed_rows:
        cc = str(get_val(sr, "cond_code", "")).strip()
        sd = sint(get_val(sr, "seed"), -1)
        if cc and sd >= 1:
            by_cc_seed[cc][sd] = sr
    return by_cc_seed


def is_founder_synced(
    by_cc_seed: Mapping[str, Mapping[int, Mapping[str, str]]],
    cond_code: str,
    wt_code: str,
) -> bool:
    """Check identical initial viral founder counts across shared CRN seeds relative to `wt_code`."""
    sub = by_cc_seed.get(cond_code, {})
    wt = by_cc_seed.get(wt_code, {})
    shared = sorted(set(sub.keys()) & set(wt.keys()))
    if not shared:
        return False
    return all(
        sint(get_val(sub[s], "n_founders"), -1) == sint(get_val(wt[s], "n_founders"), -2)
        for s in shared
    )


def paired_ratio_stats(
    by_cc_seed: Mapping[str, Mapping[int, Mapping[str, str]]],
    cond_code: str,
    wt_code: str,
    col: str,
) -> dict[str, float]:
    """Summary statistics of CRN seed-paired ratios `Y_cond(seed) / Y_wt(seed)` where `Y_wt > 0`."""
    sub = by_cc_seed.get(cond_code, {})
    wt = by_cc_seed.get(wt_code, {})
    shared = sorted(set(sub.keys()) & set(wt.keys()))
    ratios: list[float] = []
    for s in shared:
        vc = sfloat(get_val(sub[s], col))
        vw = sfloat(get_val(wt[s], col))
        if math.isfinite(vc) and math.isfinite(vw) and vw > 0.0:
            ratios.append(vc / vw)
    return summary_stats(ratios)


def paired_scaled_quantiles(
    by_cc_seed: Mapping[str, Mapping[int, Mapping[str, str]]],
    agg: Mapping[str, Mapping[str, object]],
    cond_code: str,
    wt_code: str,
    col: str,
) -> tuple[float, float, float]:
    """
    Return `(median, q25, q75)` scaled from CRN seed-paired ratios times `WT` median
    when `WT > 0`, falling back to raw condition quantiles when `WT == 0`.
    """
    if cond_code not in agg:
        return (math.nan, math.nan, math.nan)
    wt_med = sfloat(agg.get(wt_code, {}).get(f"{col}_median"))
    st_r = paired_ratio_stats(by_cc_seed, cond_code, wt_code, col)
    if st_r["n"] >= 1.0 and math.isfinite(wt_med) and wt_med > 0.0 and math.isfinite(st_r["median"]):
        return (wt_med * st_r["median"], wt_med * st_r["q25"], wt_med * st_r["q75"])
    rec = agg[cond_code]
    return (
        sfloat(rec.get(f"{col}_median")),
        sfloat(rec.get(f"{col}_q25")),
        sfloat(rec.get(f"{col}_q75")),
    )


def aggregate_conditions(
    seed_rows: Sequence[Mapping[str, str]],
) -> dict[str, dict[str, object]]:
    """Aggregate per-seed observables into the 282-column per-condition summary schema."""
    grouped: dict[str, list[Mapping[str, str]]] = defaultdict(list)
    for r in seed_rows:
        cc = str(get_val(r, "cond_code", "")).strip()
        if cc:
            grouped[cc].append(r)

    agg: dict[str, dict[str, object]] = {}
    for code, rows in grouped.items():
        r0 = rows[0]
        rec: dict[str, object] = {
            "cond_id": sint(get_val(r0, "cond_id")),
            "substage": str(get_val(r0, "substage", "")),
            "cond_code": code,
            "dose_ffu": sfloat(get_val(r0, "dose_ffu"), 0.0),
            "branch_a": str(get_val(r0, "branch_a", "NONE")),
            "eta_a": sfloat(get_val(r0, "eta_a"), 1.0),
            "branch_b": str(get_val(r0, "branch_b", "NONE")),
            "eta_b": sfloat(get_val(r0, "eta_b"), 1.0),
            "rx_code": str(get_val(r0, "rx_code", "NONE")),
            "t_start_h": sfloat(get_val(r0, "t_start_h"), 0.0),
            "sterile": sint(get_val(r0, "sterile"), 0),
            "n_seeds": len(rows),
        }
        for col in NUMERIC_COLS_45:
            vals = [sfloat(get_val(r, col)) for r in rows]
            finite = [v for v in vals if math.isfinite(v)]
            st = summary_stats(finite)
            rec[f"{col}_mean"] = st["mean"]
            rec[f"{col}_sd"] = st["sd"]
            rec[f"{col}_sem"] = st["sem"]
            rec[f"{col}_median"] = st["median"]
            rec[f"{col}_q25"] = st["q25"]
            rec[f"{col}_q75"] = st["q75"]
        agg[code] = rec

    return agg


def compute_epistasis_table(
    agg: Mapping[str, Mapping[str, object]],
    dtag: str,
    by_cc_seed: Mapping[str, Mapping[int, Mapping[str, str]]],
) -> list[dict[str, object]]:
    """
    Compute additive double-knockout epistasis scores (`eps_log10_v`, `eps_deaths`,
    `eps_log10_deaths1`) across canonical `BRANCH_CODES` pairs at `dtag`.
    """
    wt_key = f"WT_{dtag}"
    if wt_key not in agg:
        return []
    wt = agg[wt_key]
    wt_v = max(1.0, sfloat(wt.get("v_tot_virions_auc_median"), 1.0))
    wt_lv = math.log10(wt_v)
    wt_d = max(0.0, sfloat(wt.get("n_deaths_median"), 0.0))

    out: list[dict[str, object]] = []
    for i in range(len(BRANCH_CODES)):
        for j in range(i + 1, len(BRANCH_CODES)):
            ba, bb = BRANCH_CODES[i], BRANCH_CODES[j]
            ka = f"KO_{ba}_{dtag}"
            kb = f"KO_{bb}_{dtag}"
            kab = f"DKO_{ba}__{bb}_{dtag}"
            if ka not in agg or kb not in agg or kab not in agg:
                continue

            va_m = sfloat(agg[ka].get("v_tot_virions_auc_median"))
            vb_m = sfloat(agg[kb].get("v_tot_virions_auc_median"))
            vab_m = sfloat(agg[kab].get("v_tot_virions_auc_median"))
            da = sfloat(agg[ka].get("n_deaths_median"))
            db = sfloat(agg[kb].get("n_deaths_median"))
            dab = sfloat(agg[kab].get("n_deaths_median"))

            synced = (
                int(
                    is_founder_synced(by_cc_seed, ka, wt_key)
                    and is_founder_synced(by_cc_seed, kb, wt_key)
                    and is_founder_synced(by_cc_seed, kab, wt_key)
                )
                if by_cc_seed
                else 1
            )

            lva = math.log10(max(1.0, va_m))
            lvb = math.log10(max(1.0, vb_m))
            lvab = math.log10(max(1.0, vab_m))

            exp_deaths = max(0.0, da + db - wt_d)
            eps_d = dab - exp_deaths
            eps_log_d1 = math.log10((max(0.0, dab) + 1.0) / (wt_d + 1.0)) - (
                math.log10((max(0.0, da) + 1.0) / (wt_d + 1.0))
                + math.log10((max(0.0, db) + 1.0) / (wt_d + 1.0))
            )

            out.append(
                {
                    "dose_tag": dtag,
                    "branch_a": ba,
                    "branch_b": bb,
                    "cond_code": kab,
                    "rng_synced": synced,
                    "log10_v_wt": wt_lv,
                    "log10_v_a": lva,
                    "log10_v_b": lvb,
                    "log10_v_ab": lvab,
                    "eps_log10_v": lvab - (lva + lvb - wt_lv),
                    "deaths_wt": wt_d,
                    "deaths_a": da,
                    "deaths_b": db,
                    "deaths_ab": dab,
                    "expected_deaths": exp_deaths,
                    "eps_deaths": eps_d,
                    "eps_log10_deaths1": eps_log_d1,
                }
            )

    out.sort(key=lambda r: -abs(float(r["eps_log10_v"])))
    return out


def lookup_pair_condition(
    agg: Mapping[str, Mapping[str, object]],
    ba: str,
    ea: float,
    bb: str,
    eb: float,
    dtag: str,
) -> Mapping[str, object] | None:
    """Resolve the canonical condition record for pair `(ba, ea, bb, eb)` at `dtag`."""
    if abs(ea - 1.0) < 1e-6 and abs(eb - 1.0) < 1e-6:
        return agg.get(f"WT_{dtag}")
    if abs(eb - 1.0) < 1e-6:
        code = f"KO_{ba}_{dtag}" if ea <= 1e-6 else f"EFF_{ba}_{int(round(100 * ea)):02d}_{dtag}"
        return agg.get(code)
    if abs(ea - 1.0) < 1e-6:
        code = f"KO_{bb}_{dtag}" if eb <= 1e-6 else f"EFF_{bb}_{int(round(100 * eb)):02d}_{dtag}"
        return agg.get(code)
    if ea <= 1e-6 and eb <= 1e-6:
        return agg.get(f"DKO_{ba}__{bb}_{dtag}") or agg.get(f"DKO_{bb}__{ba}_{dtag}")
    pa = int(round(100 * ea))
    pb = int(round(100 * eb))
    for cand in (
        f"SURF_{ba}_{pa}__{bb}_{pb}_{dtag}",
        f"SURF_{ba}_{pa:02d}__{bb}_{pb:02d}_{dtag}",
        f"SURF_{bb}_{pb}__{ba}_{pa}_{dtag}",
        f"SURF_{bb}_{pb:02d}__{ba}_{pa:02d}_{dtag}",
    ):
        if cand in agg:
            return agg[cand]
    return None


def compute_combination_surfaces_table(
    agg: Mapping[str, Mapping[str, object]],
) -> list[dict[str, object]]:
    """Build the 6 x 6 combination surface table (216 grid nodes across 6 pathway pairs)."""
    rows: list[dict[str, object]] = []
    for ba, bb, dose in COMBINATION_SURFACES:
        dtag = f"D{int(round(dose))}"
        surface_id = f"{ba}__{bb}_{dtag}"
        wt_rec = lookup_pair_condition(agg, ba, 1.0, bb, 1.0, dtag)
        wt_lv = (
            math.log10(max(1.0, sfloat(wt_rec.get("v_tot_virions_auc_median"), 1.0)))
            if wt_rec is not None
            else math.nan
        )
        wt_d = (
            max(0.0, sfloat(wt_rec.get("n_deaths_median"), 0.0))
            if wt_rec is not None
            else math.nan
        )

        for ea in SURFACE_ETAS:
            rec_a = lookup_pair_condition(agg, ba, ea, bb, 1.0, dtag)
            lva = (
                math.log10(max(1.0, sfloat(rec_a.get("v_tot_virions_auc_median"), 1.0)))
                if rec_a is not None
                else math.nan
            )
            da = sfloat(rec_a.get("n_deaths_median")) if rec_a is not None else math.nan

            for eb in SURFACE_ETAS:
                rec_b = lookup_pair_condition(agg, ba, 1.0, bb, eb, dtag)
                lvb = (
                    math.log10(max(1.0, sfloat(rec_b.get("v_tot_virions_auc_median"), 1.0)))
                    if rec_b is not None
                    else math.nan
                )
                db = sfloat(rec_b.get("n_deaths_median")) if rec_b is not None else math.nan

                rec = lookup_pair_condition(agg, ba, ea, bb, eb, dtag)
                if rec is None:
                    continue

                v_med = sfloat(rec.get("v_tot_virions_auc_median"))
                lv_ab = math.log10(max(1.0, v_med)) if math.isfinite(v_med) else math.nan
                d_ab = sfloat(rec.get("n_deaths_median"))

                if math.isfinite(lv_ab) and math.isfinite(lva) and math.isfinite(lvb) and math.isfinite(wt_lv):
                    eps_lv = lv_ab - (lva + lvb - wt_lv)
                else:
                    eps_lv = math.nan

                if math.isfinite(d_ab) and math.isfinite(da) and math.isfinite(db) and math.isfinite(wt_d):
                    exp_d = max(0.0, da + db - wt_d)
                    eps_d = d_ab - exp_d
                else:
                    exp_d = math.nan
                    eps_d = math.nan

                rows.append(
                    {
                        "surface_id": surface_id,
                        "dose_tag": dtag,
                        "dose_ffu": dose,
                        "branch_a": ba,
                        "eta_a": ea,
                        "inhibition_a_pct": int(round(100.0 * (1.0 - ea))),
                        "branch_b": bb,
                        "eta_b": eb,
                        "inhibition_b_pct": int(round(100.0 * (1.0 - eb))),
                        "cond_code": str(rec.get("cond_code", "")),
                        "n_seeds": sint(rec.get("n_seeds")),
                        "v_tot_virions_auc_median": v_med,
                        "v_tot_virions_auc_q25": sfloat(rec.get("v_tot_virions_auc_q25")),
                        "v_tot_virions_auc_q75": sfloat(rec.get("v_tot_virions_auc_q75")),
                        "log10_v_auc_median": lv_ab,
                        "n_deaths_median": d_ab,
                        "n_deaths_q25": sfloat(rec.get("n_deaths_q25")),
                        "n_deaths_q75": sfloat(rec.get("n_deaths_q75")),
                        "n_necroptosis_median": sfloat(rec.get("n_necroptosis_median")),
                        "n_apoptosis_median": sfloat(rec.get("n_apoptosis_median")),
                        "n_pyroptosis_median": sfloat(rec.get("n_pyroptosis_median")),
                        "n_phago_cleared_median": sfloat(rec.get("n_phago_cleared_median")),
                        "peak_max_tnf_median": sfloat(rec.get("peak_max_tnf_median")),
                        "expected_deaths": exp_d,
                        "eps_log10_v": eps_lv,
                        "eps_deaths": eps_d,
                    }
                )
    return rows


def compute_timed_regimens_table(
    agg: Mapping[str, Mapping[str, object]],
    by_cc_seed: Mapping[str, Mapping[int, Mapping[str, str]]],
) -> list[dict[str, object]]:
    """Build the timed clinical intervention table across 8 regimens, 7 start times, and 2 doses."""
    rows: list[dict[str, object]] = []
    for dose in (55.0, 1000.0):
        dtag = f"D{int(round(dose))}"
        wt_code = f"WT_{dtag}"
        wt_v = sfloat(agg.get(wt_code, {}).get("v_tot_virions_auc_median"))
        wt_d = sfloat(agg.get(wt_code, {}).get("n_deaths_median"))

        for rx in TIMED_REGIMENS:
            for ts in TIMED_START_HOURS:
                ck = f"{rx}_t{ts:02d}h_{dtag}"
                if ck not in agg:
                    continue
                rec = agg[ck]
                vm, vq25, vq75 = paired_scaled_quantiles(by_cc_seed, agg, ck, wt_code, "v_tot_virions_auc")
                dm, dq25, dq75 = paired_scaled_quantiles(by_cc_seed, agg, ck, wt_code, "n_deaths")
                st_vr = paired_ratio_stats(by_cc_seed, ck, wt_code, "v_tot_virions_auc")
                st_dr = paired_ratio_stats(by_cc_seed, ck, wt_code, "n_deaths")
                pct_d_change = (
                    100.0 * (st_dr["median"] - 1.0)
                    if math.isfinite(st_dr["median"])
                    else math.nan
                )

                rows.append(
                    {
                        "dose_tag": dtag,
                        "dose_ffu": dose,
                        "rx_code": rx,
                        "t_start_h": float(ts),
                        "cond_code": ck,
                        "n_seeds": sint(rec.get("n_seeds")),
                        "wt_v_auc_median": wt_v,
                        "wt_deaths_median": wt_d,
                        "v_tot_virions_auc_median": sfloat(rec.get("v_tot_virions_auc_median")),
                        "v_tot_virions_auc_q25": sfloat(rec.get("v_tot_virions_auc_q25")),
                        "v_tot_virions_auc_q75": sfloat(rec.get("v_tot_virions_auc_q75")),
                        "paired_v_auc_median": vm,
                        "paired_v_auc_q25": vq25,
                        "paired_v_auc_q75": vq75,
                        "paired_v_auc_fold_median": st_vr["median"],
                        "n_deaths_median": sfloat(rec.get("n_deaths_median")),
                        "n_deaths_q25": sfloat(rec.get("n_deaths_q25")),
                        "n_deaths_q75": sfloat(rec.get("n_deaths_q75")),
                        "paired_deaths_median": dm,
                        "paired_deaths_q25": dq25,
                        "paired_deaths_q75": dq75,
                        "paired_deaths_pct_change_median": pct_d_change,
                        "n_necroptosis_median": sfloat(rec.get("n_necroptosis_median")),
                        "n_apoptosis_median": sfloat(rec.get("n_apoptosis_median")),
                        "n_pyroptosis_median": sfloat(rec.get("n_pyroptosis_median")),
                        "stroma_damp_p95_peak_median": sfloat(rec.get("stroma_damp_p95_peak_median")),
                        "peak_max_tnf_median": sfloat(rec.get("peak_max_tnf_median")),
                    }
                )
    return rows


def compute_infected_survival_km_rows(
    lifetime_rows: Sequence[Mapping[str, str]],
    min_at_risk: int = 5,
    max_time_h: float = 120.0,
) -> list[dict[str, object]]:
    """
    Compute exact right-continuous Kaplan-Meier infected-cell survival step trajectories,
    truncating each cohort once `at_risk < min_at_risk` (`DATA_DICTIONARY.md` 8-column schema).
    """
    by_cond: dict[str, list[tuple[float, bool]]] = defaultdict(list)
    for r in lifetime_rows:
        cc = str(get_val(r, "cond_code", "")).strip()
        lt = sfloat(get_val(r, "lifetime_h"))
        cens = sint(get_val(r, "censored_120h")) == 1
        if cc and math.isfinite(lt):
            by_cond[cc].append((max(0.0, min(max_time_h, lt)), cens))

    out_rows: list[dict[str, object]] = []
    for code in sorted(by_cond.keys()):
        items = by_cond[code]
        n_tot = len(items)
        if n_tot < min_at_risk:
            continue

        events_at: dict[float, int] = defaultdict(int)
        cens_at: dict[float, int] = defaultdict(int)
        for lt, cens in items:
            tb = round(lt, 4)
            if cens:
                cens_at[tb] += 1
            else:
                events_at[tb] += 1

        sorted_t = sorted(set(events_at.keys()) | set(cens_at.keys()))
        at_risk = n_tot
        s_cur = 1.0
        steps: list[tuple[float, float]] = [(0.0, 100.0)]
        truncated = False
        t_cut = max_time_h
        s_cut = 100.0

        for tt in sorted_t:
            if at_risk < min_at_risk:
                truncated = True
                t_cut = steps[-1][0]
                s_cut = steps[-1][1]
                break
            d_ev = events_at[tt]
            c_ev = cens_at[tt]
            if d_ev > 0:
                if tt > steps[-1][0]:
                    steps.append((tt, 100.0 * s_cur))
                s_cur *= max(0.0, 1.0 - d_ev / at_risk)
                steps.append((tt, 100.0 * s_cur))
            at_risk -= d_ev + c_ev
            if at_risk < min_at_risk:
                truncated = tt < max_time_h - 1e-6
                t_cut = tt
                s_cut = 100.0 * s_cur
                if tt > steps[-1][0]:
                    steps.append((tt, s_cut))
                break

        if not truncated and steps[-1][0] < max_time_h:
            steps.append((max_time_h, 100.0 * s_cur))
            t_cut = max_time_h
            s_cut = 100.0 * s_cur

        for step_idx, (t_val, s_pct) in enumerate(steps):
            out_rows.append(
                {
                    "cond_code": code,
                    "step_index": step_idx,
                    "duration_infected_h": t_val,
                    "survival_pct": s_pct,
                    "truncated": int(truncated),
                    "t_cut_h": t_cut,
                    "s_cut_pct": s_cut,
                    "n_cells_total": n_tot,
                }
            )
    return out_rows


def format_replicate_rows(seed_rows: Sequence[Mapping[str, str]]) -> list[dict[str, object]]:
    """Format deduplicated replicate rows onto the canonical 61-column `DATA_DICTIONARY.md` schema."""
    int_cols = {
        "cond_id", "sterile", "seed", "n_founders", "n_inoculated", "n_ever_infected",
        "n_inf_surviving_120h", "n_epithelial", "alive_96h", "alive_120h", "n_deaths",
        "n_necroptosis", "n_apoptosis", "n_pyroptosis", "n_secondary_necrosis",
        "n_cleared_corpses", "n_phago_cleared", "n_necro_inf", "n_necro_byst",
        "n_apo_inf", "n_apo_byst", "n_pyro_inf", "n_pyro_byst", "neu_peak_n",
        "neu_net_peak_n", "mac_peak_n", "mac_act_peak_n", "nk_peak_n", "nk_lic_peak_n",
    }
    str_cols = {"substage", "cond_code", "branch_a", "branch_b", "rx_code"}

    out: list[dict[str, object]] = []
    for r in seed_rows:
        rec: dict[str, object] = {}
        for col in REPLICATE_COLS_60:
            raw_v = get_val(r, col, "")
            if col in str_cols:
                rec[col] = str(raw_v)
            elif str(raw_v).strip() == "":
                rec[col] = ""
            elif col in int_cols:
                rec[col] = sint(raw_v)
            else:
                rec[col] = sfloat(raw_v)
        out.append(rec)
    return out


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Aggregate Section 2.4 pathway perturbation, epistasis, surface, and timing CSV outputs."
    )
    parser.add_argument(
        "--input-dir",
        nargs="+",
        type=Path,
        default=[DEFAULT_RESULTS_DIR],
        help="One or more simulation output directories (flat or SLURM array subdirectories).",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=DEFAULT_RESULTS_DIR,
        help="Destination directory for aggregated lowercase snake_case CSV tables.",
    )
    parser.add_argument(
        "--min-at-risk",
        type=int,
        default=5,
        help="Minimum infected cells at risk before truncating Kaplan-Meier survival curves.",
    )
    args = parser.parse_args()

    seed_rows, lifetime_rows = load_perturbation_inputs(args.input_dir)
    if not seed_rows:
        dirs_str = ", ".join(str(p) for p in args.input_dir)
        raise SystemExit(f"No Section 2.4 seed rows found in: {dirs_str}")

    by_cc_seed = build_seed_lookup(seed_rows)
    agg = aggregate_conditions(seed_rows)
    cond_list = sorted(agg.values(), key=lambda r: (int(r["cond_id"]), str(r["cond_code"])))

    out_dir: Path = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    rep_rows = format_replicate_rows(seed_rows)
    write_csv_rows(
        out_dir / "perturbations_replicates_6755runs.csv",
        REPLICATE_COLS_60,
        rep_rows,
        snake_case_headers=True,
    )

    write_csv_rows(
        out_dir / "perturbations_conditions_summary.csv",
        list(cond_list[0].keys()),
        cond_list,
        snake_case_headers=True,
    )

    epis_55 = compute_epistasis_table(agg, "D55", by_cc_seed)
    if epis_55:
        write_csv_rows(
            out_dir / "perturbations_epistasis_300pairs_d55.csv",
            list(epis_55[0].keys()),
            epis_55,
            snake_case_headers=True,
        )

    epis_1000 = compute_epistasis_table(agg, "D1000", by_cc_seed)
    if epis_1000:
        write_csv_rows(
            out_dir / "perturbations_epistasis_26pairs_d1000.csv",
            list(epis_1000[0].keys()),
            epis_1000,
            snake_case_headers=True,
        )

    km_rows = compute_infected_survival_km_rows(lifetime_rows, min_at_risk=args.min_at_risk)
    if km_rows:
        write_csv_rows(
            out_dir / "perturbations_infected_cell_survival_km.csv",
            list(km_rows[0].keys()),
            km_rows,
            snake_case_headers=True,
        )

    surf_rows = compute_combination_surfaces_table(agg)
    if surf_rows:
        write_csv_rows(
            out_dir / "perturbations_combination_surfaces.csv",
            list(surf_rows[0].keys()),
            surf_rows,
            snake_case_headers=True,
        )

    timed_rows = compute_timed_regimens_table(agg, by_cc_seed)
    if timed_rows:
        write_csv_rows(
            out_dir / "perturbations_timed_regimens.csv",
            list(timed_rows[0].keys()),
            timed_rows,
            snake_case_headers=True,
        )

    print(
        f"[04_perturbations_and_therapy] Aggregated {len(seed_rows)} seed runs across "
        f"{len(cond_list)} conditions (epistasis D55={len(epis_55)}, D1000={len(epis_1000)}, "
        f"surfaces={len(surf_rows)}, timed={len(timed_rows)}, km_steps={len(km_rows)}) -> {out_dir}"
    )


if __name__ == "__main__":
    main()
