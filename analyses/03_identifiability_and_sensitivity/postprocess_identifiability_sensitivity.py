#!/usr/bin/env python3
"""
Statistical postprocessing for Section 2.3 and Supplementary Sections S4.2-S4.3:
practical and predictive parameter identifiability, global parameter sensitivity (PRCC),
unsupervised 4D outcome regime clustering (K = 4), pairwise/3D parameter phase maps,
full-domain regime verification, and isogenic GSDME pyroptosis gate summaries.
"""

from __future__ import annotations

import argparse
import glob
import math
import random
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Mapping, Sequence

SCRIPT_DIR = Path(__file__).resolve().parent
COMMON_DIR = SCRIPT_DIR.parent / "common"
if str(COMMON_DIR) not in sys.path:
    sys.path.insert(0, str(COMMON_DIR))

from analysis_stats import (  # noqa: E402
    PrccEngine,
    eval_ensemble_t3d_gates,
    get_val,
    load_task_table,
    rank_biserial,
    read_csv_rows,
    sfloat,
    sint,
    summary_stats,
    to_snake_case,
    write_csv_rows,
)

SLICE_TIMES: tuple[float, ...] = (12.0, 24.0, 36.0, 48.0, 60.0, 72.0, 84.0, 96.0, 108.0, 120.0)

REGIME_ORDER: tuple[str, ...] = (
    "rapid_containment",
    "focal_clearance",
    "viral_persistence",
    "hyperinflammatory",
)

REGIME_LABELS: dict[str, str] = {
    "rapid_containment": "I. Rapid IFN control",
    "focal_clearance": "II. Controlled local clearance",
    "viral_persistence": "III. Viral persistence / escape",
    "hyperinflammatory": "IV. Severe inflammatory damage",
}

BRIDGE_REGIME_LABELS: dict[str, str] = {
    "rapid_containment": "Rapid containment",
    "focal_clearance": "Focal clearance",
    "viral_persistence": "Viral persistence",
    "hyperinflammatory": "Hyperinflammatory",
}

MODULE_LABELS: dict[str, str] = {
    "virus": "Viral lifecycle",
    "signaling": "IFN / ISGF3 / STING",
    "tnf_nfkb": "TNFR1 / NF-κB / RIPK1",
    "caspase_switch": "Caspase-8 / cFLIP",
    "necroptosis": "ZBP1 / RIPK3 / MLKL",
    "apoptosis": "MOMP / Caspase-9/3",
    "pyroptosis": "GSDME pore assembly",
    "stress": "DAMP / ROS / GzmB",
    "epithelium": "Epithelial gap / cytokine",
    "macrophage": "Macrophage activation",
    "nk": "NK licensing / killing",
    "neutrophil": "Neutrophil / NETosis",
    "mechanics": "3D chemotaxis / mechanics",
    "extracellular": "3D PDE / endothelial gate",
}

INTRACELLULAR_MODULES: tuple[str, ...] = (
    "apoptosis",
    "pyroptosis",
    "necroptosis",
    "caspase_switch",
    "tnf_nfkb",
    "signaling",
    "stress",
    "virus",
)

STAGE2_IMMUNE_INDICES: frozenset[int] = frozenset({86, 87, 88, 89, 90, 91, 92, 93, 94, 97, 98, 99})


# --- Manifest metadata helpers ------------------------------------------------


def load_99params_lookup(manifest_csv: Path) -> tuple[list[dict[str, str]], dict[int, dict[str, str]], dict[str, dict[str, str]]]:
    """Load `identifiability_99params_manifest.csv` as ordered rows plus `param_idx` and key lookups."""
    rows = read_csv_rows(manifest_csv, normalize_keys=True)
    by_idx: dict[int, dict[str, str]] = {}
    by_key: dict[str, dict[str, str]] = {}
    for r in rows:
        pidx = sint(r.get("param_idx"), -1)
        if pidx < 1:
            continue
        mod = r.get("module", "")
        par = r.get("param", "")
        by_idx[pidx] = r
        by_key[f"{mod}.{par}"] = r
        by_key[to_snake_case(f"{mod}_{par}")] = r
    return rows, by_idx, by_key


def canonical_param_id(col_key: str, by_key_99: Mapping[str, Mapping[str, str]]) -> str:
    """Resolve a snake_case or dotted parameter column header to canonical `module.param` notation."""
    rec = by_key_99.get(col_key) or by_key_99.get(to_snake_case(col_key))
    if rec:
        return f"{rec['module']}.{rec['param']}"
    return col_key


def _candidate_dirs(base_dir: Path, override_dir: Path | None, subnames: Sequence[str]) -> list[Path]:
    """Return existing candidate input directories in priority order."""
    if override_dir is not None:
        return [override_dir] if override_dir.exists() else []
    cands: list[Path] = []
    for nm in subnames:
        sub = base_dir / nm
        if sub.exists() and sub not in cands:
            cands.append(sub)
    if base_dir.exists() and base_dir not in cands:
        cands.append(base_dir)
    return cands


# --- Re-optimized identifiability profiles & ensemble selection ---------------


def _val_key(val: float) -> str:
    return "0.0" if val == 0.0 else f"{val:.7g}"


def _is_better_profile_row(cand: Mapping[str, str], cur: Mapping[str, str]) -> bool:
    vc = sint(get_val(cand, "viable_reopt"), 0) == 1
    vb = sint(get_val(cur, "viable_reopt"), 0) == 1
    if vc and not vb:
        return True
    if not vc and vb:
        return False
    fc = sint(get_val(cand, "n_fail_reopt"), 76)
    fb = sint(get_val(cur, "n_fail_reopt"), 76)
    if fc == 0 and fb > 0:
        return True
    if fc > 0 and fb == 0:
        return False
    jc = sfloat(get_val(cand, "j_reopt"), math.inf)
    jb = sfloat(get_val(cur, "j_reopt"), math.inf)
    if abs(jc - jb) > 1.0e-9:
        return jc < jb
    return fc < fb


def load_merged_profiles_and_vectors(
    res_dirs: Sequence[Path],
) -> tuple[dict[int, list[dict[str, str]]], dict[int, tuple[list[str], list[dict[str, str]]]]]:
    """Load and merge per-axis or per-branch re-optimization profiles across task directories."""
    prof_by_aid_val: dict[int, dict[str, dict[str, str]]] = {}
    vec_by_aid_val: dict[int, dict[str, dict[str, str]]] = {}
    vec_hdr: list[str] = []

    patterns = (
        "*/axis_*_profile.csv",
        "axis_*_profile.csv",
        "identifiability_profiles/axis_*_profile.csv",
        "*/branch_*_profile.csv",
        "branch_*_profile.csv",
        "*/axis_*_polish_profile.csv",
        "axis_*_polish_profile.csv",
    )

    for rd in res_dirs:
        p_files: list[str] = []
        for pat in patterns:
            p_files.extend(glob.glob(str(rd / pat)))
        for pf in sorted(set(p_files)):
            pf_path = Path(pf)
            vf_path = Path(pf.replace("_profile.csv", "_vectors.csv"))
            prows = read_csv_rows(pf_path, normalize_keys=True)
            vrows = read_csv_rows(vf_path, normalize_keys=True) if vf_path.is_file() else []
            if vrows and not vec_hdr:
                vec_hdr = list(vrows[0].keys())

            v_lookup = {r.get("pt_idx", ""): r for r in vrows}
            for pr in prows:
                aid = sint(pr.get("axis_id"), -1)
                if aid < 1:
                    continue
                vk = _val_key(sfloat(pr.get("val"), math.nan))
                amap = prof_by_aid_val.setdefault(aid, {})
                vmap = vec_by_aid_val.setdefault(aid, {})
                if vk not in amap or _is_better_profile_row(pr, amap[vk]):
                    amap[vk] = pr
                    pt_key = pr.get("pt_idx", "")
                    if pt_key in v_lookup:
                        vmap[vk] = v_lookup[pt_key]

    profiles: dict[int, list[dict[str, str]]] = {}
    vectors: dict[int, tuple[list[str], list[dict[str, str]]]] = {}
    for aid, amap in prof_by_aid_val.items():
        s_keys = sorted(amap.keys(), key=lambda k: sfloat(amap[k].get("val"), math.nan))
        profiles[aid] = [amap[k] for k in s_keys]
        vmap = vec_by_aid_val.get(aid, {})
        vectors[aid] = (vec_hdr, [vmap[k] for k in s_keys if k in vmap])

    return profiles, vectors


def summarize_single_axis(
    rows: Sequence[Mapping[str, str]],
    by_idx_99: Mapping[int, Mapping[str, str]],
    contiguous: bool = False,
) -> dict[str, object]:
    """Classify practical identifiability of one profiled Stage 1/2 parameter."""
    r0 = rows[0]
    aid = sint(r0.get("axis_id"))
    midx = sint(r0.get("manifest_idx"))
    meta = by_idx_99.get(midx, {})
    mod = str(meta.get("module") or r0.get("module", ""))
    param = str(meta.get("param") or r0.get("param", ""))
    status = str(meta.get("status_code") or r0.get("status_code", ""))
    v0 = sfloat(r0.get("v0"))
    box_lo = sfloat(r0.get("box_lo"))
    box_hi = sfloat(r0.get("box_hi"))
    eff_lo = sfloat(r0.get("eff_lo"))
    eff_hi = sfloat(r0.get("eff_hi"))

    def _is_froz_ok(r: Mapping[str, str]) -> bool:
        return (
            sint(r.get("viable_frozen")) == 1
            and sint(r.get("n_fail_frozen"), 1) == 0
            and sfloat(r.get("j_frozen"), 1.0) == 0.0
        )

    def _is_data_ok(r: Mapping[str, str]) -> bool:
        return (
            sint(r.get("viable_reopt")) == 1
            and sint(r.get("n_fail_reopt"), 1) == 0
            and sfloat(r.get("j_reopt"), 1.0) == 0.0
        )

    def _is_tot_ok(r: Mapping[str, str]) -> bool:
        return (
            sint(r.get("viable_reopt")) == 1
            and sint(r.get("n_fail_reopt"), 1) == 0
            and sfloat(r.get("j_total_with_prior"), 1.0) == 0.0
        )

    def _contig_bounds(pred) -> tuple[float, float]:
        left_r = sorted(
            [r for r in rows if sfloat(r.get("val")) <= v0 + 1.0e-12],
            key=lambda r: -sfloat(r.get("val")),
        )
        right_r = sorted(
            [r for r in rows if sfloat(r.get("val")) >= v0 - 1.0e-12],
            key=lambda r: sfloat(r.get("val")),
        )
        lo_v = v0
        for r in left_r:
            if pred(r):
                lo_v = sfloat(r.get("val"))
            else:
                break
        hi_v = v0
        for r in right_r:
            if pred(r):
                hi_v = sfloat(r.get("val"))
            else:
                break
        return lo_v, hi_v

    if contiguous:
        froz_lo, froz_hi = _contig_bounds(_is_froz_ok)
        data_lo, data_hi = _contig_bounds(_is_data_ok)
        tot_lo, tot_hi = _contig_bounds(_is_tot_ok)
    else:
        froz_ok = [sfloat(r.get("val")) for r in rows if _is_froz_ok(r)]
        reopt_data_ok = [sfloat(r.get("val")) for r in rows if _is_data_ok(r)]
        reopt_tot_ok = [sfloat(r.get("val")) for r in rows if _is_tot_ok(r)]
        froz_lo = min(froz_ok) if froz_ok else v0
        froz_hi = max(froz_ok) if froz_ok else v0
        data_lo = min(reopt_data_ok) if reopt_data_ok else v0
        data_hi = max(reopt_data_ok) if reopt_data_ok else v0
        tot_lo = min(reopt_tot_ok) if reopt_tot_ok else v0
        tot_hi = max(reopt_tot_ok) if reopt_tot_ok else v0

    n_interior_gaps = sum(
        1
        for r in rows
        if tot_lo - 1.0e-12 <= sfloat(r.get("val")) <= tot_hi + 1.0e-12 and not _is_tot_ok(r)
    )

    tol_lo = max(1.0e-12, abs(box_lo) * 1.0e-4)
    tol_hi = max(1.0e-12, abs(box_hi) * 1.0e-4)

    v0_at_blo = abs(v0 - box_lo) <= tol_lo
    v0_at_bhi = abs(v0 - box_hi) <= tol_hi

    data_cut_left = (not v0_at_blo) and (data_lo > box_lo + tol_lo)
    data_cut_right = (not v0_at_bhi) and (data_hi < box_hi - tol_hi)

    tot_cut_left = (not v0_at_blo) and (tot_lo > box_lo + tol_lo)
    tot_cut_right = (not v0_at_bhi) and (tot_hi < box_hi - tol_hi)

    if data_cut_left and data_cut_right:
        reopt_class = "two_sided_data_bounded"
    elif (data_cut_left and v0_at_bhi) or (data_cut_right and v0_at_blo):
        reopt_class = "data_plus_domain_bounded"
    elif data_cut_left or data_cut_right:
        reopt_class = "data_plus_prior_bounded" if (tot_cut_left and tot_cut_right) else "one_sided_data_bounded"
    elif tot_cut_left or tot_cut_right:
        reopt_class = "prior_bounded"
    else:
        reopt_class = "compensatory_plateau"

    tol_v0 = max(1.0e-12, abs(v0) * 1.0e-4)
    has_left_pts = any(sfloat(r.get("val")) < v0 - tol_v0 for r in rows) or v0_at_blo
    has_right_pts = any(sfloat(r.get("val")) > v0 + tol_v0 for r in rows) or v0_at_bhi

    max_j_froz = max(sfloat(r.get("j_frozen"), 0.0) for r in rows)
    max_j_reopt = max(sfloat(r.get("j_reopt"), 0.0) for r in rows)

    edge_comps: list[str] = []
    for r in rows:
        v = sfloat(r.get("val"))
        if _is_data_ok(r):
            if abs(v - data_lo) <= max(1.0e-12, abs(data_lo) * 1.0e-5) or abs(v - data_hi) <= max(1.0e-12, abs(data_hi) * 1.0e-5):
                tc = str(r.get("top_compensators", "NONE"))
                if tc and tc != "NONE" and tc not in edge_comps:
                    edge_comps.append(tc)

    limiting_obs: list[str] = []
    for r in rows:
        w = str(r.get("worst_reopt", "NONE"))
        if sfloat(r.get("j_reopt"), 0.0) > 0.0 and w not in ("NONE", "") and w not in limiting_obs:
            limiting_obs.append(w)

    return {
        "axis_id": aid,
        "manifest_idx": midx,
        "module": mod,
        "param": param,
        "status_code": status,
        "v0": v0,
        "box_lo": box_lo,
        "box_hi": box_hi,
        "eff_lo": eff_lo,
        "eff_hi": eff_hi,
        "froz_lo": froz_lo,
        "froz_hi": froz_hi,
        "reopt_data_lo": data_lo,
        "reopt_data_hi": data_hi,
        "reopt_tot_lo": tot_lo,
        "reopt_tot_hi": tot_hi,
        "data_cut_left": int(data_cut_left),
        "data_cut_right": int(data_cut_right),
        "both_sides_sampled": int(has_left_pts and has_right_pts),
        "reopt_class": reopt_class,
        "max_j_frozen": max_j_froz,
        "max_j_reopt": max_j_reopt,
        "limiting_benchmarks": "; ".join(limiting_obs[:4]) if limiting_obs else "NONE",
        "edge_compensators": " | ".join(edge_comps[:2]) if edge_comps else "NONE",
        "n_pts": len(rows),
        "n_interior_gaps": n_interior_gaps,
    }


def select_diverse_feasible_ensemble(
    profiles: dict[int, list[dict[str, str]]],
    vectors: dict[int, tuple[list[str], list[dict[str, str]]]],
    by_key_99: Mapping[str, Mapping[str, str]],
    n_target: int = 24,
) -> tuple[list[str], list[dict[str, object]]]:
    """Select `n_target` maximally separated log-space parameter sets satisfying `J_prof = 0`."""
    meta_cols = {"axis_id", "manifest_idx", "param", "pt_idx", "val", "n_fail_reopt", "j_reopt", "d_prior_self"}
    any_hdr = next((hdr for hdr, _ in vectors.values() if hdr), [])
    param_cols = [c for c in any_hdr if c not in meta_cols]
    if not param_cols:
        return [], []

    v0_map: dict[str, float] = {}
    for k, rec in by_key_99.items():
        v0_map[to_snake_case(k)] = sfloat(rec.get("v0"))
    for rows in profiles.values():
        r0 = rows[0]
        v0_map[to_snake_case(f"{r0['module']}_{r0['param']}")] = sfloat(r0.get("v0"))

    base_vec = [v0_map[to_snake_case(c)] for c in param_cols]

    def log_coords(vec: Sequence[float]) -> list[float]:
        out = []
        for val, ref in zip(vec, base_vec):
            fl = max(ref * 1.0e-3, 1.0e-12) if ref > 0.0 else 1.0e-12
            out.append(math.log10(max(val, fl)) - math.log10(max(ref, fl)))
        return out

    candidates: list[dict[str, object]] = []
    for aid in sorted(vectors.keys()):
        _, vrows = vectors[aid]
        mod = profiles[aid][0]["module"]
        par = profiles[aid][0]["param"]
        v0_self = v0_map[to_snake_case(f"{mod}_{par}")]
        for vr in vrows:
            if sint(vr.get("n_fail_reopt"), 1) != 0:
                continue
            if sfloat(vr.get("j_reopt"), 1.0) > 0.0 or sfloat(vr.get("d_prior_self"), 1.0) > 0.0:
                continue
            vec = [sfloat(vr[c]) for c in param_cols]
            lc = log_coords(vec)
            max_fold = 10.0 ** max(abs(x) for x in lc)
            if max_fold < 1.50:
                continue
            val_self = sfloat(vr.get("val"))
            fold_self = (val_self / v0_self) if v0_self > 0.0 else math.nan
            candidates.append(
                {
                    "source_axis": aid,
                    "module": mod,
                    "source_param": f"{mod}.{par}",
                    "param_short": par,
                    "source_fold": fold_self,
                    "max_param_fold": max_fold,
                    "vec": vec,
                    "lc": lc,
                }
            )

    selected: list[dict[str, object]] = [
        {
            "vec_id": 1,
            "label": "baseline",
            "source_axis": 0,
            "source_param": "baseline",
            "source_fold": 1.0,
            "max_param_fold": 1.0,
            "vec": base_vec,
            "lc": [0.0] * len(param_cols),
        }
    ]

    def dist_l2(a: Sequence[float], b: Sequence[float]) -> float:
        return math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))

    all_mods = sorted({str(c["module"]) for c in candidates})
    for mod_req in all_mods:
        if len(selected) >= n_target:
            break
        best_idx = -1
        best_norm = -1.0
        for idx, c in enumerate(candidates):
            if c["module"] != mod_req:
                continue
            lc_c: list[float] = c["lc"]  # type: ignore[assignment]
            min_d = min(dist_l2(lc_c, s["lc"]) for s in selected)  # type: ignore[arg-type]
            if min_d < 0.12:
                continue
            norm_c = dist_l2(lc_c, [0.0] * len(param_cols))
            if norm_c > best_norm:
                best_norm = norm_c
                best_idx = idx
        if best_idx >= 0:
            pick = candidates.pop(best_idx)
            vid = len(selected) + 1
            lbl = f"feas_{vid:02d}_{pick['param_short']}_x{float(pick['source_fold']):.2g}"  # type: ignore[arg-type]
            selected.append(
                {
                    "vec_id": vid,
                    "label": lbl,
                    "source_axis": pick["source_axis"],
                    "source_param": pick["source_param"],
                    "source_fold": pick["source_fold"],
                    "max_param_fold": pick["max_param_fold"],
                    "vec": pick["vec"],
                    "lc": pick["lc"],
                }
            )

    while len(selected) < n_target and candidates:
        best_idx = -1
        best_score = -1.0
        for idx, c in enumerate(candidates):
            lc_c = c["lc"]  # type: ignore[assignment]
            min_d = min(dist_l2(lc_c, s["lc"]) for s in selected)  # type: ignore[arg-type]
            if min_d < 0.18:
                continue
            if min_d > best_score:
                best_score = min_d
                best_idx = idx
        if best_idx < 0:
            break
        pick = candidates.pop(best_idx)
        vid = len(selected) + 1
        lbl = f"feas_{vid:02d}_{pick['param_short']}_x{float(pick['source_fold']):.2g}"  # type: ignore[arg-type]
        selected.append(
            {
                "vec_id": vid,
                "label": lbl,
                "source_axis": pick["source_axis"],
                "source_param": pick["source_param"],
                "source_fold": pick["source_fold"],
                "max_param_fold": pick["max_param_fold"],
                "vec": pick["vec"],
                "lc": pick["lc"],
            }
        )

    return param_cols, selected


def summarize_halton_calib_audit(res_dirs: Sequence[Path], out_dir: Path) -> int:
    """Summarize and merge the 450-vector joint Halton calibration loss audit."""
    summary_out: list[dict[str, object]] = []
    merged_450: list[dict[str, object]] = []

    for pat in ("pm10pct", "pm30pct", "wide_x4"):
        matches: list[str] = []
        for rd in res_dirs:
            matches.extend(glob.glob(str(rd / "*" / f"halton_75calib_{pat}.csv")))
            matches.extend(glob.glob(str(rd / f"halton_75calib_{pat}.csv")))
        rows: list[dict[str, str]] = []
        if matches:
            rows = read_csv_rows(Path(sorted(matches)[0]), normalize_keys=True)
        else:
            for rd in res_dirs:
                p450 = rd / "identifiability_halton_450vectors.csv"
                if p450.is_file():
                    all_r = read_csv_rows(p450, normalize_keys=True)
                    rows = [r for r in all_r if r.get("cloud_mode") == pat]
                    if rows:
                        break
        if not rows:
            continue

        for r in rows:
            merged_450.append(
                {
                    "perturbation_band": pat,
                    "sample_idx": sint(r.get("sample_idx")),
                    "cloud_mode": pat,
                    "fold_span": sfloat(r.get("fold_span")),
                    "viable": sint(r.get("viable")),
                    "n_fail_75": sint(r.get("n_fail_75")),
                    "j_sum_miss_75": sfloat(r.get("j_sum_miss_75")),
                    "max_miss_75": sfloat(r.get("max_miss_75")),
                    "worst_id": r.get("worst_id", ""),
                }
            )

        n_tot = len(rows)
        n_viable = sum(1 for r in rows if sint(r.get("viable")) == 1)
        n_pass = sum(
            1
            for r in rows
            if sint(r.get("viable")) == 1
            and sint(r.get("n_fail_75"), 1) == 0
            and sfloat(r.get("j_sum_miss_75"), 1.0) == 0.0
        )
        fails = sorted(sint(r.get("n_fail_75")) for r in rows)
        jvals = sorted(sfloat(r.get("j_sum_miss_75")) for r in rows)
        summary_out.append(
            {
                "cloud_mode": pat,
                "n_samples": n_tot,
                "n_viable_homeostasis": n_viable,
                "n_pass_all_75": n_pass,
                "pass_rate_pct": 100.0 * n_pass / n_tot,
                "min_n_fail": fails[0],
                "median_n_fail": fails[n_tot // 2],
                "p90_n_fail": fails[min(n_tot - 1, int(0.9 * n_tot))],
                "min_j": jvals[0],
                "median_j": jvals[n_tot // 2],
            }
        )

    if merged_450:
        write_csv_rows(out_dir / "identifiability_halton_450vectors.csv", list(merged_450[0].keys()), merged_450, float_fmt=".8g")
    if summary_out:
        write_csv_rows(out_dir / "identifiability_halton_audit_summary.csv", list(summary_out[0].keys()), summary_out)
    return len(summary_out)


# --- 3D predictive ensemble, Stage 2 immune scans & Master 99 table ---------


def summarize_3d_predictive_ensemble(
    ens_dirs: Sequence[Path],
    ensemble_manifest_csv: Path,
    out_dir: Path,
) -> tuple[int, int]:
    """Summarize the 24-vector J_prof = 0 predictive ensemble on 150 um and 800 um mucosal domains."""
    if not ensemble_manifest_csv.is_file():
        return 0, 0
    manifest_rows = read_csv_rows(ensemble_manifest_csv, normalize_keys=True)
    manifest = {sint(r.get("vec_id")): r for r in manifest_rows if sint(r.get("vec_id")) >= 1}

    sm_all: list[dict[str, str]] = []
    fl_all: list[dict[str, str]] = []
    for ed in ens_dirs:
        if not ed.exists():
            continue
        r_sm, _, _ = load_task_table(ed, "ensemble_small3d_seeds.csv", "small3d", normalize_keys=True)
        r_fl, _, _ = load_task_table(ed, "ensemble_full800_seeds.csv", "full800", normalize_keys=True)
        sm_all.extend(r_sm)
        fl_all.extend(r_fl)
        for vid in sorted(manifest):
            for sub_nm in (f"vec_{vid:02d}", str(vid)):
                sub = ed / sub_nm
                if sub.is_dir():
                    p1 = sub / "ensemble_small3d_seeds.csv"
                    p2 = sub / "ensemble_full800_seeds.csv"
                    if p1.is_file():
                        sm_all.extend(read_csv_rows(p1, normalize_keys=True))
                    if p2.is_file():
                        fl_all.extend(read_csv_rows(p2, normalize_keys=True))

    sm_by_vid: dict[int, dict[int, dict[str, str]]] = defaultdict(dict)
    for r in sm_all:
        vid = sint(r.get("vec_id"), -1)
        sd = sint(r.get("seed"), -1)
        if vid >= 1 and sd >= 1:
            sm_by_vid[vid][sd] = r

    fl_by_vid: dict[int, dict[int, dict[str, str]]] = defaultdict(dict)
    for r in fl_all:
        vid = sint(r.get("vec_id"), -1)
        sd = sint(r.get("seed_idx", r.get("seed")), -1)
        if vid >= 1 and sd >= 1:
            fl_by_vid[vid][sd] = r

    sm_summary: list[dict[str, object]] = []
    fl_summary: list[dict[str, object]] = []

    for vid in sorted(manifest):
        m = manifest[vid]
        if vid in sm_by_vid and sm_by_vid[vid]:
            srows = [sm_by_vid[vid][k] for k in sorted(sm_by_vid[vid])]
            nd = summary_stats(sfloat(r.get("n_dead", r.get("n_deaths"))) for r in srows)
            sv = summary_stats(sfloat(r.get("surv_pct")) for r in srows)
            ni = summary_stats(sfloat(r.get("n_necr_inf", r.get("n_necro_inf"))) for r in srows)
            nb_vals = [sfloat(r.get("n_necr_bys", r.get("n_necro_byst")), 0.0) for r in srows]
            ai = summary_stats(sfloat(r.get("n_apop_inf", r.get("n_apo_inf"))) for r in srows)
            ab = summary_stats(sfloat(r.get("n_apop_bys", r.get("n_apo_byst"))) for r in srows)
            py = summary_stats(sfloat(r.get("n_pyro_tot", r.get("n_pyroptosis"))) for r in srows)
            gp = summary_stats(sfloat(r.get("t3d_gates_pass")) for r in srows)
            gm = summary_stats(sfloat(r.get("t3d_sum_miss")) for r in srows)
            ds = summary_stats(sfloat(r.get("peak_damp_str_p95", r.get("stroma_damp_p95_peak"))) for r in srows)
            vt = summary_stats(sfloat(r.get("peak_v_time", r.get("v_mean_peak_t"))) for r in srows)

            inf_ratio = ni["mean"] / max(ai["mean"], 1.0e-9)
            sm_summary.append(
                {
                    "vec_id": vid,
                    "label": m.get("label", ""),
                    "source_axis": sint(m.get("source_axis")),
                    "source_param": m.get("source_param", ""),
                    "source_fold": sfloat(m.get("source_fold")),
                    "max_param_fold": sfloat(m.get("max_param_fold")),
                    "n_seeds": len(srows),
                    "n_dead_mean": round(nd["mean"], 2),
                    "n_dead_sd": round(nd["sd"], 2),
                    "surv_pct_mean": round(sv["mean"], 2),
                    "surv_pct_sd": round(sv["sd"], 2),
                    "n_necr_inf_mean": round(ni["mean"], 2),
                    "n_apop_inf_mean": round(ai["mean"], 2),
                    "inf_necr_to_apop_ratio": round(inf_ratio, 3),
                    "n_necr_bys_max": int(round(max(nb_vals) if nb_vals else 0.0)),
                    "n_apop_bys_mean": round(ab["mean"], 2),
                    "n_pyro_mean": round(py["mean"], 2),
                    "peak_damp_stroma_p95_mean": round(ds["mean"], 3),
                    "peak_v_time_h_mean": round(vt["mean"], 2),
                    "t3d_gates_pass_median": round(gp["median"], 1),
                    "t3d_gates_pass_iqr": f"{gp['q25']:.1f}-{gp['q75']:.1f}",
                    "t3d_sum_miss_median": round(gm["median"], 4),
                }
            )

        if vid in fl_by_vid and fl_by_vid[vid]:
            frows = [fl_by_vid[vid][k] for k in sorted(fl_by_vid[vid])]
            nd = summary_stats(sfloat(r.get("n_dead", r.get("n_deaths"))) for r in frows)
            ni = summary_stats(sfloat(r.get("n_necr_inf")) for r in frows)
            nb_vals = [sfloat(r.get("n_necr_bys"), 0.0) for r in frows]
            ai = summary_stats(sfloat(r.get("n_apop_inf")) for r in frows)
            ab = summary_stats(sfloat(r.get("n_apop_bys")) for r in frows)
            py = summary_stats(sfloat(r.get("n_pyro_tot")) for r in frows)
            r90 = summary_stats(sfloat(r.get("r90_inf_um")) for r in frows)
            ds_vals = [sfloat(r.get("peak_stroma_damp_p95"), 0.0) for r in frows]
            ds = summary_stats(ds_vals)
            tnf = summary_stats(sfloat(r.get("peak_stroma_tnf_pm")) for r in frows)

            fl_summary.append(
                {
                    "vec_id": vid,
                    "label": m.get("label", ""),
                    "source_axis": sint(m.get("source_axis")),
                    "source_param": m.get("source_param", ""),
                    "source_fold": sfloat(m.get("source_fold")),
                    "max_param_fold": sfloat(m.get("max_param_fold")),
                    "n_seeds": len(frows),
                    "n_dead_median": round(nd["median"], 1),
                    "n_dead_q1": round(nd["q25"], 1),
                    "n_dead_q3": round(nd["q75"], 1),
                    "n_necr_inf_median": round(ni["median"], 1),
                    "n_apop_inf_median": round(ai["median"], 1),
                    "n_necr_bys_max": int(round(max(nb_vals) if nb_vals else 0.0)),
                    "n_apop_bys_median": round(ab["median"], 1),
                    "n_pyro_median": round(py["median"], 1),
                    "r90_inf_um_median": round(r90["median"], 1),
                    "r90_inf_um_q1": round(r90["q25"], 1),
                    "r90_inf_um_q3": round(r90["q75"], 1),
                    "peak_stroma_damp_p95_median": round(ds["median"], 3),
                    "peak_stroma_damp_p95_max": round(max(ds_vals) if ds_vals else 0.0, 3),
                    "peak_stroma_tnf_pm_median": round(tnf["median"], 3),
                }
            )

    if sm_summary:
        write_csv_rows(out_dir / "identifiability_predictive_ensemble_small3d.csv", list(sm_summary[0].keys()), sm_summary)
    if fl_summary:
        write_csv_rows(out_dir / "identifiability_predictive_ensemble_full800.csv", list(fl_summary[0].keys()), fl_summary)
    return len(sm_summary), len(fl_summary)


def summarize_stage2_immune_scans(
    immune_dirs: Sequence[Path],
    by_idx_99: Mapping[int, Mapping[str, str]],
    out_dir: Path,
) -> list[dict[str, object]]:
    """Summarize the 12 Stage 2 leukocyte/endothelial 3D scans (1,056 runs) against Scenario V1 gates."""
    seed_rows: list[dict[str, str]] = []
    prof_rows: list[dict[str, object]] = []

    for imd in immune_dirs:
        if not imd.exists():
            continue
        for fn, sfx in (("immune_3d_seeds.csv", "immune_3d_seeds"), ("stage3_t3d_seeds.csv", "t3d_seeds")):
            rs, _, _ = load_task_table(imd, fn, sfx, normalize_keys=True)
            seed_rows.extend(rs)
        for pre_fn in ("identifiability_immune_12params_scans.csv", "stage3_t3d_crn_profiles.csv"):
            pre_p = imd / pre_fn
            if pre_p.is_file():
                prof_rows.extend(read_csv_rows(pre_p, normalize_keys=True))

    if seed_rows:
        dedup_seeds: dict[tuple[int, str, int], dict[str, str]] = {}
        for r in seed_rows:
            pi = sint(r.get("param_idx"), -1)
            vk = _val_key(sfloat(r.get("val"), math.nan))
            sd = sint(r.get("seed"), -1)
            if pi >= 0 and sd >= 1:
                dedup_seeds[(pi, vk, sd)] = r

        base_deaths = {
            sd: sfloat(r.get("n_deaths"))
            for (pi, _vk, sd), r in dedup_seeds.items()
            if pi == 0 and math.isfinite(sfloat(r.get("n_deaths")))
        }

        grouped: dict[tuple[int, str], list[dict[str, str]]] = defaultdict(list)
        for (pi, vk, _sd), r in dedup_seeds.items():
            if pi in STAGE2_IMMUNE_INDICES:
                grouped[(pi, vk)].append(r)

        prof_rows = []
        for (pi, _vk), srows in sorted(grouped.items(), key=lambda kv: (kv[0][0], sfloat(kv[1][0].get("val")))):
            ens = eval_ensemble_t3d_gates(srows)
            d_st = summary_stats(sfloat(r.get("n_deaths")) for r in srows)
            deltas = [
                sfloat(r.get("n_deaths")) - base_deaths[sint(r.get("seed"))]
                for r in srows
                if sint(r.get("seed")) in base_deaths and math.isfinite(sfloat(r.get("n_deaths")))
            ]
            crn_dd = sum(deltas) / len(deltas) if deltas else 0.0
            meta = by_idx_99.get(pi, {})
            prof_rows.append(
                {
                    "param_idx": pi,
                    "module": meta.get("module") or srows[0].get("module", ""),
                    "param": meta.get("param") or srows[0].get("param", ""),
                    "v0": sfloat(srows[0].get("v0")),
                    "val": sfloat(srows[0].get("val")),
                    "n_seeds": len(srows),
                    "ens_gates_pass": ens["ens_gates_pass"],
                    "ens_max_miss": ens["ens_max_miss"],
                    "ens_sum_miss": ens["ens_sum_miss"],
                    "ens_bowl_val": ens["ens_gates_fail"],
                    "ens_worst_gate": ens["ens_worst_gate"],
                    "deaths_mean": d_st["mean"],
                    "deaths_sd": d_st["sd"],
                    "deaths_sem": d_st["sem"],
                    "crn_delta_deaths_mean": crn_dd,
                    "max_effect_sd": abs(crn_dd),
                }
            )
        if prof_rows:
            write_csv_rows(out_dir / "identifiability_immune_12params_scans.csv", list(prof_rows[0].keys()), prof_rows)

    if not prof_rows:
        return []

    by_p: dict[int, list[Mapping[str, object]]] = defaultdict(list)
    for r in prof_rows:
        pi = sint(get_val(r, "param_idx"), -1)
        if pi in STAGE2_IMMUNE_INDICES:
            by_p[pi].append(r)

    bounds_rows: list[dict[str, object]] = []
    for pi in sorted(by_p):
        rs = sorted(by_p[pi], key=lambda x: sfloat(get_val(x, "val")))
        meta = by_idx_99.get(pi, {})
        v0 = sfloat(get_val(rs[0], "v0"))
        all_v = [sfloat(get_val(r, "val")) for r in rs]
        ok_v = [sfloat(get_val(r, "val")) for r in rs if sint(get_val(r, "ens_gates_pass")) == 12]
        lo_fail = str(get_val(rs[0], "ens_worst_gate", "NONE")) if sint(get_val(rs[0], "ens_gates_pass")) < 12 else "NONE"
        hi_fail = str(get_val(rs[-1], "ens_worst_gate", "NONE")) if sint(get_val(rs[-1], "ens_gates_pass")) < 12 else "NONE"
        max_abs_dd = max(abs(sfloat(get_val(r, "crn_delta_deaths_mean"), 0.0)) for r in rs)

        if lo_fail != "NONE" and hi_fail != "NONE":
            cls_3d = "two_sided_3d_gate_bounded"
        elif lo_fail != "NONE" or hi_fail != "NONE":
            cls_3d = "one_sided_3d_gate_bounded"
        else:
            cls_3d = "nuisance_3d_invariant"

        eff_lo_v = sfloat(meta.get("eff_lo"))
        eff_hi_v = sfloat(meta.get("eff_hi"))
        bounds_rows.append(
            {
                "manifest_idx": pi,
                "module": meta.get("module") or get_val(rs[0], "module", ""),
                "param": meta.get("param") or get_val(rs[0], "param", ""),
                "status_code": meta.get("status_code", ""),
                "v0": v0,
                "prior_eff_lo": eff_lo_v if math.isfinite(eff_lo_v) else "",
                "prior_eff_hi": eff_hi_v if math.isfinite(eff_hi_v) else "",
                "scanned_3d_lo": min(all_v),
                "scanned_3d_hi": max(all_v),
                "pass_12of12_3d_lo": min(ok_v) if ok_v else math.nan,
                "pass_12of12_3d_hi": max(ok_v) if ok_v else math.nan,
                "lo_limiting_3d_gate": lo_fail,
                "hi_limiting_3d_gate": hi_fail,
                "max_abs_crn_delta_deaths": round(max_abs_dd, 2),
                "class_3d": cls_3d,
            }
        )

    if bounds_rows:
        write_csv_rows(out_dir / "identifiability_immune_12params_bounds.csv", list(bounds_rows[0].keys()), bounds_rows)
    return bounds_rows


def build_master_99_and_module_breakdown(
    manifest_99_rows: Sequence[Mapping[str, str]],
    reopt_87_rows: Sequence[Mapping[str, object]],
    immune_12_rows: Sequence[Mapping[str, object]],
    out_dir: Path,
) -> int:
    """Combine 87 re-optimized profiles and 12 3D immune scans into master 99-parameter tables."""
    r87 = {sint(get_val(r, "manifest_idx")): r for r in reopt_87_rows}
    r12 = {sint(get_val(r, "manifest_idx")): r for r in immune_12_rows}
    if len(r87) < 87 or len(r12) < 12 or not manifest_99_rows:
        return 0

    master_rows: list[dict[str, object]] = []
    for m in manifest_99_rows:
        idx = sint(m.get("param_idx"))
        mod = str(m.get("module", ""))
        par = str(m.get("param", ""))
        stc = str(m.get("status_code", ""))
        v0 = sfloat(m.get("v0"))
        blo = sfloat(m.get("box_lo"))
        bhi = sfloat(m.get("box_hi"))

        if idx in r87:
            s = r87[idx]
            aid = sint(get_val(s, "axis_id"))
            rc = str(get_val(s, "reopt_class"))
            f_lo = min(v0, sfloat(get_val(s, "froz_lo")))
            f_hi = max(v0, sfloat(get_val(s, "froz_hi")))
            p_lo = min(v0, sfloat(get_val(s, "reopt_tot_lo")))
            p_hi = max(v0, sfloat(get_val(s, "reopt_tot_hi")))
            cl = sint(get_val(s, "data_cut_left"))
            if rc in ("two_sided_data_bounded", "data_plus_domain_bounded", "data_plus_prior_bounded"):
                uclass = "two_sided"
            elif rc == "one_sided_data_bounded":
                uclass = "lower_bounded" if cl == 1 else "upper_bounded"
            elif rc == "prior_bounded":
                uclass = "prior_bounded"
            else:
                uclass = "plateau"
            eval_mode = "reopt_87d"
            lim_str = str(get_val(s, "limiting_benchmarks"))
            comp_str = str(get_val(s, "edge_compensators"))
        else:
            s = r12[idx]
            aid = 0
            c3 = str(get_val(s, "class_3d"))
            lo_gate = str(get_val(s, "lo_limiting_3d_gate"))
            hi_gate = str(get_val(s, "hi_limiting_3d_gate"))
            lo_raw = min(v0, sfloat(get_val(s, "pass_12of12_3d_lo")))
            hi_raw = max(v0, sfloat(get_val(s, "pass_12of12_3d_hi")))
            p_lo = blo if lo_gate == "NONE" else lo_raw
            p_hi = bhi if hi_gate == "NONE" else hi_raw
            f_lo, f_hi = p_lo, p_hi
            if c3 == "two_sided_3d_gate_bounded":
                uclass = "two_sided"
            elif c3 == "one_sided_3d_gate_bounded":
                uclass = "lower_bounded" if lo_gate != "NONE" else "upper_bounded"
            else:
                uclass = "plateau"
            eval_mode = "t3d_crn_12"
            lim_str = f"{lo_gate};{hi_gate}"
            comp_str = f"max_dDeaths={get_val(s, 'max_abs_crn_delta_deaths')}"

        span = (p_hi / p_lo) if p_lo > 0.0 else math.inf
        master_rows.append(
            {
                "param_idx": idx,
                "axis_id": aid,
                "stage": 1 if idx <= 83 else 2,
                "module": mod,
                "module_label": MODULE_LABELS.get(mod, mod),
                "param": par,
                "status_code": stc,
                "eval_mode": eval_mode,
                "v0": v0,
                "box_lo": blo,
                "box_hi": bhi,
                "froz_lo": f_lo,
                "froz_hi": f_hi,
                "prof_lo": p_lo,
                "prof_hi": p_hi,
                "span_ratio": span,
                "ident_class": uclass,
                "limiting_gates": lim_str,
                "compensators_or_3d": comp_str,
            }
        )

    mod_rows: list[dict[str, object]] = []
    for mod_k, mod_lbl in MODULE_LABELS.items():
        sub = [r for r in master_rows if r["module"] == mod_k]
        if not sub:
            continue
        c = Counter(str(r["ident_class"]) for r in sub)
        mod_rows.append(
            {
                "module": mod_k,
                "module_label": mod_lbl,
                "stage": sub[0]["stage"],
                "n_params": len(sub),
                "n_two_sided": c["two_sided"],
                "n_lower_bounded": c["lower_bounded"],
                "n_upper_bounded": c["upper_bounded"],
                "n_prior_bounded": c["prior_bounded"],
                "n_plateau": c["plateau"],
                "n_bounded_total": len(sub) - c["plateau"],
            }
        )

    write_csv_rows(out_dir / "identifiability_master_99params.csv", list(master_rows[0].keys()), master_rows)
    write_csv_rows(out_dir / "identifiability_module_breakdown.csv", list(mod_rows[0].keys()), mod_rows)
    return len(master_rows)


# --- Global sensitivity: 4D K-means clustering, PRCC, phase maps & pyroptosis -


def assign_death_architecture(
    d_tot: float,
    nec: float,
    apo_inf: float,
    apo_byst: float,
    pyr: float,
) -> str:
    """Classify dominant epithelial cell-death modality across a 10-seed block ensemble."""
    if d_tot < 5.0:
        return "abortive_low"
    apo = apo_inf + apo_byst
    if pyr > nec and pyr > apo:
        return "pyroptosis_niche"
    if apo > nec:
        return "inf_apo_redirect" if apo_inf >= apo_byst else "byst_apo_secnec"
    return "inf_necroptosis"


def _assign_fallback_regime(surv_frac: float, auc_v: float) -> str:
    surv_pct = 100.0 * surv_frac
    if surv_pct < 35.0:
        return "hyperinflammatory"
    if auc_v >= 18.0 or (surv_pct >= 85.0 and auc_v >= 2.0):
        return "viral_persistence"
    if surv_pct >= 85.0:
        return "rapid_containment"
    return "focal_clearance"


def _median_simple(xs: Sequence[float]) -> float:
    if not xs:
        return 0.0
    s = sorted(xs)
    n = len(s)
    return 0.5 * (s[n // 2 - 1] + s[n // 2]) if n % 2 == 0 else s[n // 2]


def kmeans_4d_regimes(
    wide_rows: Sequence[Mapping[str, object]],
    v_ret_by_sid: Mapping[int, float],
    n_init: int = 80,
    seed: int = 42,
) -> dict[int, str]:
    """Unsupervised 4D K-means (K = 4) on wide Halton sample: survival%, log10(AUC_V), V_120/V_peak, bystander_apo%."""
    if len(wide_rows) < 4:
        return {
            sint(get_val(r, "sample_id")): _assign_fallback_regime(
                sfloat(get_val(r, "survival_frac_mean")), sfloat(get_val(r, "auc_v_mean"))
            )
            for r in wide_rows
        }

    raw_feats: list[tuple[float, float, float, float]] = []
    sids: list[int] = []
    for r in wide_rows:
        sid = sint(get_val(r, "sample_id"))
        sids.append(sid)
        surv_pct = 100.0 * sfloat(get_val(r, "survival_frac_mean"), 1.0)
        log_auc = math.log10(max(1.0e-4, sfloat(get_val(r, "auc_v_mean"), 1.0e-4)))
        v_ret = v_ret_by_sid.get(sid, 0.0)
        byst_pct = 100.0 * sfloat(get_val(r, "n_apo_byst_mean"), 0.0) / 800.0
        raw_feats.append((surv_pct, log_auc, v_ret, byst_pct))

    n = len(raw_feats)
    means = [sum(f[d] for f in raw_feats) / n for d in range(4)]
    stds = [max(1.0e-9, math.sqrt(sum((f[d] - means[d]) ** 2 for f in raw_feats) / n)) for d in range(4)]
    x_std = [tuple((f[d] - means[d]) / stds[d] for d in range(4)) for f in raw_feats]

    rng = random.Random(seed)
    best_inertia = math.inf
    best_labels = [0] * n

    for _ in range(n_init):
        centers = [x_std[rng.randrange(n)]]
        for _k in range(1, 4):
            dists = [min(sum((pt[d] - c[d]) ** 2 for d in range(4)) for c in centers) for pt in x_std]
            tot = sum(dists)
            if tot <= 0.0:
                centers.append(x_std[rng.randrange(n)])
                continue
            r_pick = rng.random() * tot
            acc = 0.0
            chosen = x_std[-1]
            for pt, w in zip(x_std, dists):
                acc += w
                if acc >= r_pick:
                    chosen = pt
                    break
            centers.append(chosen)

        labels = [0] * n
        for _it in range(60):
            changed = False
            for i, pt in enumerate(x_std):
                best_c = 0
                best_d = math.inf
                for c_idx, c in enumerate(centers):
                    d2 = (pt[0] - c[0]) ** 2 + (pt[1] - c[1]) ** 2 + (pt[2] - c[2]) ** 2 + (pt[3] - c[3]) ** 2
                    if d2 < best_d:
                        best_d = d2
                        best_c = c_idx
                if labels[i] != best_c:
                    labels[i] = best_c
                    changed = True
            if not changed:
                break
            new_centers = []
            for c_idx in range(4):
                pts_c = [x_std[i] for i in range(n) if labels[i] == c_idx]
                if pts_c:
                    m = len(pts_c)
                    new_centers.append(tuple(sum(p[d] for p in pts_c) / m for d in range(4)))
                else:
                    new_centers.append(centers[c_idx])
            centers = new_centers

        inertia = sum(sum((x_std[i][d] - centers[labels[i]][d]) ** 2 for d in range(4)) for i in range(n))
        if inertia < best_inertia:
            best_inertia = inertia
            best_labels = labels[:]

    c_byst = [_median_simple([raw_feats[i][3] for i in range(n) if best_labels[i] == c]) for c in range(4)]
    c_vret = [_median_simple([raw_feats[i][2] for i in range(n) if best_labels[i] == c]) for c in range(4)]
    c_surv = [_median_simple([raw_feats[i][0] for i in range(n) if best_labels[i] == c]) for c in range(4)]

    idx_iv = max(range(4), key=lambda c: c_byst[c])
    idx_iii = max([c for c in range(4) if c != idx_iv], key=lambda c: c_vret[c])
    rem = [c for c in range(4) if c not in (idx_iv, idx_iii)]
    idx_ii = rem[0] if c_surv[rem[0]] < c_surv[rem[1]] else rem[1]
    idx_i = rem[1] if idx_ii == rem[0] else rem[0]

    cmap = {
        idx_i: "rapid_containment",
        idx_ii: "focal_clearance",
        idx_iii: "viral_persistence",
        idx_iv: "hyperinflammatory",
    }
    return {sids[i]: cmap[best_labels[i]] for i in range(n)}


def fit_kmeans_4d_classifier(
    wide_rows: Sequence[Mapping[str, object]],
    v_ret_by_sid: Mapping[int, float],
    n_init: int = 80,
    seed: int = 42,
):
    """Fit 4D K-means on wide Halton sample and return `(wide_reg_map, feat4_fn, classify_feat_fn)`."""
    reg_map = kmeans_4d_regimes(wide_rows, v_ret_by_sid, n_init=n_init, seed=seed)

    def feat4(surv_frac: float, auc_v: float, v_ret: float, n_apo_byst: float) -> tuple[float, float, float, float]:
        return (
            100.0 * surv_frac,
            math.log10(max(1.0e-4, auc_v)),
            v_ret,
            100.0 * n_apo_byst / 800.0,
        )

    if len(wide_rows) < 4:
        return reg_map, feat4, (lambda f: _assign_fallback_regime(f[0] / 100.0, 10.0 ** f[1]))

    raw_f = [
        feat4(
            sfloat(get_val(r, "survival_frac_mean"), 1.0),
            sfloat(get_val(r, "auc_v_mean"), 1.0e-4),
            v_ret_by_sid.get(sint(get_val(r, "sample_id")), 0.0),
            sfloat(get_val(r, "n_apo_byst_mean"), 0.0),
        )
        for r in wide_rows
    ]
    n = len(raw_f)
    means = [sum(f[d] for f in raw_f) / n for d in range(4)]
    stds = [max(1.0e-9, math.sqrt(sum((f[d] - means[d]) ** 2 for f in raw_f) / n)) for d in range(4)]
    centroids: dict[str, tuple[float, float, float, float]] = {}
    for rk in REGIME_ORDER:
        pts = [
            tuple((raw_f[i][d] - means[d]) / stds[d] for d in range(4))
            for i, r in enumerate(wide_rows)
            if reg_map[sint(get_val(r, "sample_id"))] == rk
        ]
        if pts:
            centroids[rk] = tuple(sum(p[d] for p in pts) / len(pts) for d in range(4))

    def classify_feats(f: tuple[float, float, float, float]) -> str:
        z = tuple((f[d] - means[d]) / stds[d] for d in range(4))
        return min(centroids, key=lambda rk: sum((z[d] - centroids[rk][d]) ** 2 for d in range(4)))

    return reg_map, feat4, classify_feats


def _mann_whitney_rb_and_uncorrected_p(pos: Sequence[float], neg: Sequence[float]) -> tuple[float, float]:
    """Two-sided Mann-Whitney rank-biserial correlation and asymptotic normal p-value."""
    n1, n2 = len(pos), len(neg)
    if n1 == 0 or n2 == 0:
        return math.nan, 1.0
    rb = rank_biserial(pos, neg)
    u = 0.5 * (rb + 1.0) * n1 * n2
    mu = 0.5 * n1 * n2
    sig = math.sqrt(n1 * n2 * (n1 + n2 + 1.0) / 12.0)
    z = (u - mu) / max(sig, 1.0e-12)
    p = math.erfc(abs(z) / math.sqrt(2.0))
    return rb, p


def process_halton_cloud(
    sens_dirs: Sequence[Path],
    halton_manifest_csv: Path,
    by_key_99: Mapping[str, Mapping[str, str]],
    out_dir: Path,
    allow_partial: bool = False,
):
    """Postprocess the 1,000-vector Halton global sensitivity cloud (10,000 runs) and return frozen 4D classifier."""
    if not halton_manifest_csv.is_file():
        return None, None, {}

    manifest_rows = read_csv_rows(halton_manifest_csv, normalize_keys=True)
    if not manifest_rows:
        return None, None, {}

    param_cols = [c for c in manifest_rows[0].keys() if c not in ("sample_id", "cloud_type")]
    param_canon = [canonical_param_id(c, by_key_99) for c in param_cols]
    manifest_by_id = {sint(r["sample_id"]): r for r in manifest_rows}

    ode_rows: list[dict[str, str]] = []
    seed_rows: list[dict[str, str]] = []
    slice_rows: list[dict[str, str]] = []

    for sd_dir in sens_dirs:
        if not sd_dir.exists():
            continue
        for fn, sfx in (("sensitivity_sample_ode_summary.csv", "ode_summary"), ("stage4_sample_ode_summary.csv", "ode_summary")):
            ro, _, _ = load_task_table(sd_dir, fn, sfx, allow_partial=allow_partial, normalize_keys=True)
            ode_rows.extend(ro)
        for fn, sfx in (
            ("sensitivity_t3d_seeds.csv", "t3d_seeds"),
            ("stage4_t3d_seeds.csv", "t3d_seeds"),
            ("cloud_missing_t3d_seeds.csv", "cloud_missing_seeds"),
        ):
            rs, _, _ = load_task_table(sd_dir, fn, sfx, allow_partial=allow_partial, normalize_keys=True)
            seed_rows.extend(rs)
        for fn, sfx in (
            ("sensitivity_t3d_slices.csv", "t3d_slices"),
            ("stage4_t3d_slices.csv", "t3d_slices"),
            ("cloud_missing_t3d_slices.csv", "cloud_missing_slices"),
        ):
            rl, _, _ = load_task_table(sd_dir, fn, sfx, allow_partial=allow_partial, normalize_keys=True)
            slice_rows.extend(rl)

    if not seed_rows and not ode_rows:
        return None, None, {}

    ode_by_id = {sint(r.get("sample_id")): r for r in ode_rows if sint(r.get("sample_id"), -1) >= 1}
    seeds_by_id: dict[int, dict[int, dict[str, str]]] = defaultdict(dict)
    for r in seed_rows:
        sid = sint(r.get("sample_id"), -1)
        sd = sint(r.get("seed"), -1)
        if sid >= 1 and sd >= 1:
            seeds_by_id[sid][sd] = r

    t_to_idx = {int(round(th)): ti for ti, th in enumerate(SLICE_TIMES)}
    slices_by_id_t: dict[tuple[int, int], dict[int, dict[str, str]]] = defaultdict(dict)
    for r in slice_rows:
        sid = sint(r.get("sample_id"), -1)
        sd = sint(r.get("seed"), -1)
        th_i = int(round(sfloat(r.get("time_h"), -1.0)))
        ti = t_to_idx.get(th_i, -1)
        if sid >= 1 and sd >= 1 and ti >= 0:
            slices_by_id_t[(sid, ti)][sd] = r

    min_seeds_req = 3 if allow_partial else 6
    evaluated_ids = sorted(set(ode_by_id.keys()) | set(seeds_by_id.keys()))
    tissue_out: list[dict[str, object]] = []
    tissue_slice_means: dict[int, dict[str, list[float]]] = {}
    sample_traj_rows: list[dict[str, object]] = []

    dyn_obs_cols = (
        "pde_v_mean",
        "pde_ifn_iii_mean",
        "pde_damp_mean",
        "stroma_damp_p95",
        "cum_necroptosis",
        "cum_apoptosis",
        "cum_pyroptosis",
        "n_mac_activated",
        "ode_inf_mpmlkl_mean",
        "ode_byst_zbp1_mean",
        "ode_byst_avp_mean",
    )

    for sid in evaluated_ids:
        mrow = manifest_by_id.get(sid)
        if mrow is None:
            continue
        ctype = mrow["cloud_type"]
        orow = ode_by_id.get(sid)
        sdict = seeds_by_id.get(sid, {})
        slist = [sdict[k] for k in sorted(sdict)]
        if len(slist) < min_seeds_req:
            continue

        ens = eval_ensemble_t3d_gates(slist)
        gvals: dict[str, float] = ens["gate_values"]  # type: ignore[assignment]

        surv_s = summary_stats(sfloat(r.get("survival_frac_120h")) for r in slist)
        dth_s = summary_stats(sfloat(r.get("n_deaths")) for r in slist)
        nec_s = summary_stats(sfloat(r.get("n_necroptosis")) for r in slist)
        apo_s = summary_stats(sfloat(r.get("n_apoptosis")) for r in slist)
        pyr_s = summary_stats(sfloat(r.get("n_pyroptosis")) for r in slist)
        neci_s = summary_stats(sfloat(r.get("n_necro_inf"), 0.0) for r in slist)
        necb_s = summary_stats(sfloat(r.get("n_necro_byst"), 0.0) for r in slist)
        apoi_s = summary_stats(sfloat(r.get("n_apo_inf"), 0.0) for r in slist)
        apob_s = summary_stats(sfloat(r.get("n_apo_byst"), 0.0) for r in slist)
        pyri_s = summary_stats(sfloat(r.get("n_pyro_inf"), 0.0) for r in slist)
        pyrb_s = summary_stats(sfloat(r.get("n_pyro_byst"), 0.0) for r in slist)
        secn_s = summary_stats(sfloat(r.get("n_secondary_necrosis"), 0.0) for r in slist)
        aucv_s = summary_stats(sfloat(r.get("auc_v")) for r in slist)
        pkv_s = summary_stats(sfloat(r.get("peak_v")) for r in slist)
        sd95_s = summary_stats(sfloat(r.get("stroma_damp_p95_peak")) for r in slist)
        mact_s = summary_stats(sfloat(r.get("mac_act_peak_n")) for r in slist)
        nklic_s = summary_stats(sfloat(r.get("nk_lic_peak_n")) for r in slist)

        d_mean = dth_s["mean"]
        death_arch = assign_death_architecture(d_mean, nec_s["mean"], apoi_s["mean"], apob_s["mean"], pyr_s["mean"])

        ts_dict: dict[str, list[float]] = {col: [math.nan] * len(SLICE_TIMES) for col in (*dyn_obs_cols, "cum_deaths")}
        for ti, th in enumerate(SLICE_TIMES):
            sl_seeds = list(slices_by_id_t.get((sid, ti), {}).values())
            if not sl_seeds:
                continue
            for col in dyn_obs_cols:
                vs = [sfloat(sr.get(col)) for sr in sl_seeds if math.isfinite(sfloat(sr.get(col)))]
                if vs:
                    ts_dict[col][ti] = sum(vs) / len(vs)
            d_vs = [
                sfloat(sr.get("cum_necroptosis"), 0.0)
                + sfloat(sr.get("cum_apoptosis"), 0.0)
                + sfloat(sr.get("cum_pyroptosis"), 0.0)
                for sr in sl_seeds
            ]
            if d_vs:
                ts_dict["cum_deaths"][ti] = sum(d_vs) / len(d_vs)
            sample_traj_rows.append(
                {
                    "sample_id": sid,
                    "cloud_type": ctype,
                    "time_h": th,
                    "pde_v_mean": ts_dict["pde_v_mean"][ti],
                    "stroma_damp_p95_nm": ts_dict["stroma_damp_p95"][ti],
                    "cum_deaths_mean": ts_dict["cum_deaths"][ti],
                }
            )
        tissue_slice_means[sid] = ts_dict

        vt = [v if math.isfinite(v) else 0.0 for v in ts_dict["pde_v_mean"]]
        v_pk = max(vt) if vt else 0.0
        auc_v_m = max(1.0e-4, aucv_s["mean"] if math.isfinite(aucv_s["mean"]) else 1.0e-4)
        v_ret = (vt[-1] / v_pk) if (v_pk > 1.0e-4 and auc_v_m > 0.05) else 0.0

        tissue_out.append(
            {
                "sample_id": sid,
                "cloud_type": ctype,
                "n_seeds": len(slist),
                "regime": "",
                "death_arch": death_arch,
                "ode_calib_pass": sint(orow.get("ode_calib_pass"), -1) if orow else -1,
                "ode_valid_pass": sint(orow.get("ode_valid_pass"), -1) if orow else -1,
                "ens_gates_pass": ens["ens_gates_pass"],
                "ens_max_miss": ens["ens_max_miss"],
                "ens_sum_miss": ens["ens_sum_miss"],
                "ens_worst_gate": ens["ens_worst_gate"],
                "survival_frac_mean": surv_s["mean"],
                "survival_frac_sd": surv_s["sd"],
                "n_deaths_mean": d_mean,
                "n_deaths_sd": dth_s["sd"],
                "n_necroptosis_mean": nec_s["mean"],
                "n_apoptosis_mean": apo_s["mean"],
                "n_pyroptosis_mean": pyr_s["mean"],
                "n_necro_inf_mean": neci_s["mean"],
                "n_necro_byst_mean": necb_s["mean"],
                "n_apo_inf_mean": apoi_s["mean"],
                "n_apo_byst_mean": apob_s["mean"],
                "n_pyro_inf_mean": pyri_s["mean"],
                "n_pyro_byst_mean": pyrb_s["mean"],
                "n_sec_nec_mean": secn_s["mean"],
                "f_necro": nec_s["mean"] / d_mean if d_mean >= 1.0 else 0.0,
                "f_apo": apo_s["mean"] / d_mean if d_mean >= 1.0 else 0.0,
                "f_pyro": pyr_s["mean"] / d_mean if d_mean >= 1.0 else 0.0,
                "auc_v_mean": aucv_s["mean"],
                "peak_v_mean": pkv_s["mean"],
                "stroma_damp_p95_mean": sd95_s["mean"],
                "mac_act_peak_mean": mact_s["mean"],
                "nk_lic_peak_mean": nklic_s["mean"],
                "gate_order_ok": gvals.get("immune_arrival_order", math.nan),
                "gate_p_inf_necro": gvals.get("p_infected_given_necroptosis", math.nan),
                "gate_p_inf_apo": gvals.get("p_infected_given_apoptosis", math.nan),
                "gate_perm_low": gvals.get("permissiveness_classes", math.nan),
                "gate_peak_damp": gvals.get("damp_inflamed_tissue", math.nan),
                "gate_ifng_onset_d": gvals.get("ifn_ii_onset_mucosa", math.nan),
                "v_retention_ratio": v_ret,
            }
        )

    if not tissue_out:
        return None, None, {}

    v_ret_by_sid = {int(r["sample_id"]): sfloat(r["v_retention_ratio"], 0.0) for r in tissue_out}
    wide_tissues = [r for r in tissue_out if r["cloud_type"] == "wide_viable"]
    reg_map_wide, feat4_fn, classify_feat_fn = fit_kmeans_4d_classifier(wide_tissues, v_ret_by_sid)

    for r in tissue_out:
        sid = int(r["sample_id"])
        if sid in reg_map_wide:
            r["regime"] = reg_map_wide[sid]
        else:
            r["regime"] = classify_feat_fn(
                feat4_fn(
                    sfloat(r["survival_frac_mean"], 1.0),
                    sfloat(r["auc_v_mean"], 1.0e-4),
                    v_ret_by_sid.get(sid, 0.0),
                    sfloat(r["n_apo_byst_mean"], 0.0),
                )
            )

    # 1. Viability & narrow ±30% robustness summary
    viab_summary: list[dict[str, object]] = []
    for ctype in ("narrow_30pct", "wide_viable"):
        ode_sub = [ode_by_id[sid] for sid in ode_by_id if manifest_by_id[sid]["cloud_type"] == ctype]
        t_sub = [r for r in tissue_out if r["cloud_type"] == ctype]
        n_ode = len(ode_sub) if ode_sub else len(t_sub)
        n_rest_ok = sum(1 for r in ode_sub if sint(r.get("homeostasis_viable")) == 1) if ode_sub else len(t_sub)
        n_3d = len(t_sub)
        viab_summary.append(
            {
                "cloud_type": ctype,
                "n_ode_evaluated": n_ode,
                "n_resting_viable": n_rest_ok,
                "resting_viable_pct": 100.0 * n_rest_ok / max(1, n_ode),
                "n_t3d_viable": n_3d,
                "t3d_viable_pct": 100.0 * n_3d / max(1, n_ode) if n_ode >= n_3d and n_ode > 0 else math.nan,
                "median_ens_gates_pass": summary_stats(sfloat(r["ens_gates_pass"]) for r in t_sub)["median"],
                "pct_order_ok": 100.0 * sum(1 for r in t_sub if sfloat(r["gate_order_ok"]) == 1.0) / max(1, n_3d),
                "pct_selective_necro": 100.0
                * sum(1 for r in t_sub if math.isfinite(sfloat(r["gate_p_inf_necro"])) and sfloat(r["gate_p_inf_necro"]) >= 0.80)
                / max(1, n_3d),
                "pct_byst_apo_seg": 100.0
                * sum(1 for r in t_sub if math.isfinite(sfloat(r["gate_p_inf_apo"])) and sfloat(r["gate_p_inf_apo"]) <= 0.60)
                / max(1, n_3d),
                "pct_ge10_gates": 100.0 * sum(1 for r in t_sub if sint(r["ens_gates_pass"]) >= 10) / max(1, n_3d),
            }
        )

    ode_wide_ids = sorted(sid for sid in ode_by_id if manifest_by_id.get(sid, {}).get("cloud_type") == "wide_viable")
    rest_ok_wide_ids = [sid for sid in ode_wide_ids if sint(ode_by_id[sid].get("homeostasis_viable")) == 1]
    rest_fail_wide_ids = [sid for sid in ode_wide_ids if sint(ode_by_id[sid].get("homeostasis_viable")) == 0]
    viab_drivers: list[dict[str, object]] = []
    for pcol, pcanon in zip(param_cols, param_canon):
        pos_v = [sfloat(manifest_by_id[sid][pcol]) for sid in rest_fail_wide_ids]
        neg_v = [sfloat(manifest_by_id[sid][pcol]) for sid in rest_ok_wide_ids]
        rb = rank_biserial(pos_v, neg_v)
        viab_drivers.append(
            {
                "param_col": pcanon,
                "rb_nonviable_vs_viable": rb if math.isfinite(rb) else "",
                "abs_rb": abs(rb) if math.isfinite(rb) else 0.0,
            }
        )
    viab_drivers.sort(key=lambda d: -sfloat(d["abs_rb"], 0.0))

    # 2. Endpoint & dynamic PRCC with BH-FDR
    prcc_pool = wide_tissues if len(wide_tissues) >= len(param_cols) + 12 else tissue_out
    prcc_sids = [int(r["sample_id"]) for r in prcc_pool]
    x_mat = [[sfloat(manifest_by_id[sid][c]) for c in param_cols] for sid in prcc_sids]
    eng = PrccEngine(x_mat) if len(prcc_sids) >= 5 else None

    endpoint_specs = (
        ("auc_v_mean", "auc_V"),
        ("n_deaths_mean", "n_deaths"),
        ("survival_frac_mean", "survival_frac_120h"),
        ("stroma_damp_p95_mean", "stroma_damp_p95"),
        ("n_apoptosis_mean", "n_apoptosis"),
        ("n_pyroptosis_mean", "n_pyroptosis"),
        ("mac_act_peak_mean", "mac_act_peak"),
        ("nk_lic_peak_mean", "nk_lic_peak"),
    )
    prcc_end_rows: list[dict[str, object]] = []
    for col_key, short_nm in endpoint_specs:
        y_vec = [sfloat(r[col_key], 0.0) for r in prcc_pool]
        if eng is not None:
            r_v, t_v, p_v, q_v = eng.compute(y_vec)
        else:
            r_v = [0.0] * len(param_cols)
            t_v = [0.0] * len(param_cols)
            p_v = [1.0] * len(param_cols)
            q_v = [1.0] * len(param_cols)
        for j, pcanon in enumerate(param_canon):
            prcc_end_rows.append(
                {
                    "observable": short_nm,
                    "param_col": pcanon,
                    "prcc": r_v[j],
                    "t_stat": t_v[j],
                    "p_val": p_v[j],
                    "fdr_q": q_v[j],
                }
            )

    dyn_prcc_rows: list[dict[str, object]] = []
    dyn_targets = (
        ("pde_v_mean", "pde_V_mean"),
        ("stroma_damp_p95", "stroma_DAMP_p95"),
        ("pde_ifn_iii_mean", "pde_IFN_III_mean"),
        ("cum_deaths", "cum_deaths"),
        ("ode_inf_mpmlkl_mean", "ode_inf_mpMLKL_mean"),
        ("ode_byst_avp_mean", "ode_byst_AVP_mean"),
    )
    for ti, th in enumerate(SLICE_TIMES):
        for obs_key, obs_label in dyn_targets:
            valid_pairs = [
                (idx_p, tissue_slice_means[sid][obs_key][ti])
                for idx_p, sid in enumerate(prcc_sids)
                if sid in tissue_slice_means and math.isfinite(tissue_slice_means[sid][obs_key][ti])
            ]
            if len(valid_pairs) == len(prcc_sids) and eng is not None:
                yv = [vp[1] for vp in valid_pairs]
                rv, tv, _pv, qv = eng.compute(yv)
            else:
                rv = [0.0] * len(param_cols)
                tv = [0.0] * len(param_cols)
                qv = [1.0] * len(param_cols)
            for j, pcanon in enumerate(param_canon):
                dyn_prcc_rows.append(
                    {
                        "time_h": th,
                        "observable": obs_label,
                        "param_col": pcanon,
                        "prcc": rv[j],
                        "t_stat": tv[j],
                        "fdr_q": qv[j],
                    }
                )

    # 3. Phenotype clusters & Mann-Whitney rank-biserial regime drivers
    pheno_summary: list[dict[str, object]] = []
    for rk in REGIME_ORDER:
        sub_all = [r for r in tissue_out if r["regime"] == rk]
        sub_wide = [r for r in wide_tissues if r["regime"] == rk]
        med_src = sub_wide if sub_wide else sub_all
        pheno_summary.append(
            {
                "regime": rk,
                "regime_label": REGIME_LABELS[rk],
                "n_tissues_all": len(sub_all),
                "n_narrow": sum(1 for r in sub_all if r["cloud_type"] == "narrow_30pct"),
                "n_wide": len(sub_wide),
                "survival_pct_median": 100.0 * summary_stats(sfloat(r["survival_frac_mean"]) for r in med_src)["median"],
                "auc_v_median": summary_stats(sfloat(r["auc_v_mean"]) for r in med_src)["median"],
                "stroma_damp_p95_median": summary_stats(sfloat(r["stroma_damp_p95_mean"]) for r in med_src)["median"],
                "mac_act_peak_median": summary_stats(sfloat(r["mac_act_peak_mean"]) for r in med_src)["median"],
            }
        )

    sw_pool = wide_tissues if len(wide_tissues) >= 50 else tissue_out
    hi_damp_sids = [int(r["sample_id"]) for r in sw_pool if sfloat(r["stroma_damp_p95_mean"]) >= 20.0]
    lo_damp_sids = [int(r["sample_id"]) for r in sw_pool if sfloat(r["stroma_damp_p95_mean"]) < 20.0]
    hyp_sids = [int(r["sample_id"]) for r in sw_pool if r["regime"] == "hyperinflammatory"]
    con_sids = [int(r["sample_id"]) for r in sw_pool if r["regime"] in ("rapid_containment", "focal_clearance")]
    s1_pos_sids = [int(r["sample_id"]) for r in sw_pool if r["regime"] in ("focal_clearance", "hyperinflammatory")]
    s1_neg_sids = [int(r["sample_id"]) for r in sw_pool if r["regime"] == "rapid_containment"]
    s2_pos_sids = hyp_sids
    s2_neg_sids = [int(r["sample_id"]) for r in sw_pool if r["regime"] == "focal_clearance"]

    switch_drivers: list[dict[str, object]] = []
    for pcol, pcanon in zip(param_cols, param_canon):
        rb_str = rank_biserial(
            [sfloat(manifest_by_id[s][pcol]) for s in hi_damp_sids],
            [sfloat(manifest_by_id[s][pcol]) for s in lo_damp_sids],
        )
        rb_hyp = rank_biserial(
            [sfloat(manifest_by_id[s][pcol]) for s in hyp_sids],
            [sfloat(manifest_by_id[s][pcol]) for s in con_sids],
        )
        rb_s1 = rank_biserial(
            [sfloat(manifest_by_id[s][pcol]) for s in s1_pos_sids],
            [sfloat(manifest_by_id[s][pcol]) for s in s1_neg_sids],
        )
        rb_s2 = rank_biserial(
            [sfloat(manifest_by_id[s][pcol]) for s in s2_pos_sids],
            [sfloat(manifest_by_id[s][pcol]) for s in s2_neg_sids],
        )
        switch_drivers.append(
            {
                "param_col": pcanon,
                "rb_step1_lytic_vs_rapid": rb_s1,
                "rb_step2_collapse_vs_focal": rb_s2,
                "rb_stroma_switch": rb_str,
                "rb_hyperinflammatory_vs_contained": rb_hyp,
                "abs_rb_stroma": abs(rb_str) if math.isfinite(rb_str) else 0.0,
            }
        )
    switch_drivers.sort(key=lambda d: -sfloat(d["abs_rb_stroma"], 0.0))

    # 4. Cell-death modalities by regime & death-switch PRCC (>= 5 mean deaths)
    death_by_regime: list[dict[str, object]] = []
    for rk in REGIME_ORDER:
        sub = [r for r in wide_tissues if r["regime"] == rk]
        n_s = max(1, len(sub))
        death_by_regime.append(
            {
                "regime": rk,
                "regime_label": REGIME_LABELS[rk],
                "n_tissues": len(sub),
                "deaths_mean": summary_stats(sfloat(r["n_deaths_mean"]) for r in sub)["mean"],
                "nec_inf_mean": summary_stats(sfloat(r["n_necro_inf_mean"]) for r in sub)["mean"],
                "nec_byst_mean": summary_stats(sfloat(r["n_necro_byst_mean"]) for r in sub)["mean"],
                "apo_inf_mean": summary_stats(sfloat(r["n_apo_inf_mean"]) for r in sub)["mean"],
                "apo_byst_mean": summary_stats(sfloat(r["n_apo_byst_mean"]) for r in sub)["mean"],
                "pyro_tot_mean": summary_stats(sfloat(r["n_pyroptosis_mean"]) for r in sub)["mean"],
                "sec_nec_mean": summary_stats(sfloat(r["n_sec_nec_mean"]) for r in sub)["mean"],
                "pct_dom_necro": 100.0 * sum(1 for r in sub if r["death_arch"] == "inf_necroptosis") / n_s,
                "pct_dom_inf_apo": 100.0 * sum(1 for r in sub if r["death_arch"] == "inf_apo_redirect") / n_s,
                "pct_dom_byst_apo": 100.0 * sum(1 for r in sub if r["death_arch"] == "byst_apo_secnec") / n_s,
                "pct_pyro_niche": 100.0 * sum(1 for r in sub if r["death_arch"] == "pyroptosis_niche") / n_s,
                "pct_abortive": 100.0 * sum(1 for r in sub if r["death_arch"] == "abortive_low") / n_s,
            }
        )

    dsw_pool = [r for r in wide_tissues if sfloat(r["n_deaths_mean"], 0.0) >= 5.0]
    dsw_sids = [int(r["sample_id"]) for r in dsw_pool]
    eng_dsw = PrccEngine([[sfloat(manifest_by_id[s][c]) for c in param_cols] for s in dsw_sids]) if len(dsw_sids) >= 5 else None

    y_inf_apo_share = [
        sfloat(r["n_apo_inf_mean"], 0.0)
        / max(1.0e-6, sfloat(r["n_necro_inf_mean"], 0.0) + sfloat(r["n_apo_inf_mean"], 0.0) + sfloat(r["n_pyro_inf_mean"], 0.0))
        for r in dsw_pool
    ]
    y_byst_apo = [sfloat(r["n_apo_byst_mean"], 0.0) for r in dsw_pool]
    y_sec_nec = [sfloat(r["n_sec_nec_mean"], 0.0) for r in dsw_pool]

    death_switch_rows: list[dict[str, object]] = []
    for d_nm, d_yv in (
        ("infected_apoptosis_share", y_inf_apo_share),
        ("bystander_apoptosis_count", y_byst_apo),
        ("secondary_necrosis_count", y_sec_nec),
    ):
        if eng_dsw is not None:
            rv_d, tv_d, pv_d, qv_d = eng_dsw.compute(d_yv)
        else:
            rv_d = [0.0] * len(param_cols)
            tv_d = [0.0] * len(param_cols)
            pv_d = [1.0] * len(param_cols)
            qv_d = [1.0] * len(param_cols)
        for j, pcanon in enumerate(param_canon):
            death_switch_rows.append(
                {
                    "switch_metric": d_nm,
                    "n_tissues": len(dsw_pool),
                    "param_col": pcanon,
                    "prcc": rv_d[j],
                    "t_stat": tv_d[j],
                    "p_val": pv_d[j],
                    "fdr_q": qv_d[j],
                }
            )

    # 5. Primary GSDME pyroptosis Mann-Whitney rank-biserial drivers across intracellular parameters
    pyr_pos_rows = [r for r in wide_tissues if sfloat(r["n_pyroptosis_mean"], 0.0) > 0.0]
    pyr_pos_ids = {int(r["sample_id"]) for r in pyr_pos_rows}
    pyr_zero_rows = [r for r in wide_tissues if int(r["sample_id"]) not in pyr_pos_ids]
    pyro_drivers_all: list[dict[str, object]] = []
    for pcol, pcanon in zip(param_cols, param_canon):
        if not any(pcanon.startswith(m + ".") or pcol.startswith(m + "_") for m in INTRACELLULAR_MODULES):
            continue
        vp = [sfloat(manifest_by_id[int(r["sample_id"])][pcol]) for r in pyr_pos_rows]
        vn = [sfloat(manifest_by_id[int(r["sample_id"])][pcol]) for r in pyr_zero_rows]
        rb, pval = _mann_whitney_rb_and_uncorrected_p(vp, vn)
        pyro_drivers_all.append(
            {
                "param_col": pcanon,
                "rank_biserial": rb,
                "abs_rb": abs(rb) if math.isfinite(rb) else 0.0,
                "mann_whitney_p": pval,
            }
        )
    pyro_drivers_all.sort(key=lambda d: -sfloat(d["abs_rb"], 0.0))
    pyro_top6 = sorted(pyro_drivers_all[:6], key=lambda d: -sfloat(d["rank_biserial"], 0.0))

    write_csv_rows(out_dir / "sensitivity_viability_and_robustness_summary.csv", list(viab_summary[0].keys()), viab_summary)
    if viab_drivers:
        write_csv_rows(out_dir / "sensitivity_viability_drivers.csv", list(viab_drivers[0].keys()), viab_drivers)
    write_csv_rows(out_dir / "sensitivity_ensemble_means.csv", list(tissue_out[0].keys()), tissue_out)
    if sample_traj_rows:
        write_csv_rows(out_dir / "sensitivity_sample_trajectories.csv", list(sample_traj_rows[0].keys()), sample_traj_rows)
    if prcc_end_rows:
        write_csv_rows(out_dir / "sensitivity_prcc_endpoints.csv", list(prcc_end_rows[0].keys()), prcc_end_rows)
    if dyn_prcc_rows:
        write_csv_rows(out_dir / "sensitivity_prcc_dynamic_trajectories.csv", list(dyn_prcc_rows[0].keys()), dyn_prcc_rows)
    if pheno_summary:
        write_csv_rows(out_dir / "sensitivity_outcome_regimes_summary.csv", list(pheno_summary[0].keys()), pheno_summary)
    if switch_drivers:
        write_csv_rows(out_dir / "sensitivity_regime_switch_drivers.csv", list(switch_drivers[0].keys()), switch_drivers)
    if death_by_regime:
        write_csv_rows(out_dir / "sensitivity_death_modalities_by_regime.csv", list(death_by_regime[0].keys()), death_by_regime)
    if death_switch_rows:
        write_csv_rows(out_dir / "sensitivity_death_switch_prcc.csv", list(death_switch_rows[0].keys()), death_switch_rows)
    if pyro_top6:
        write_csv_rows(
            out_dir / "pyroptosis_kinetic_gate_summary.csv",
            ["param_col", "rank_biserial", "mann_whitney_p"],
            pyro_top6,
        )

    return feat4_fn, classify_feat_fn, reg_map_wide


def summarize_phase_maps_and_gates(
    phase2d_dirs: Sequence[Path],
    phase3d_dirs: Sequence[Path],
    pyro_dirs: Sequence[Path],
    bridge800_dirs: Sequence[Path],
    feat4_fn,
    classify_feat_fn,
    reg_map_wide: Mapping[int, str],
    out_dir: Path,
    allow_partial: bool = False,
) -> dict[str, int]:
    """Summarize 2D phase grids, 3D phase cube, 2x2 isogenic pyroptosis gate, and 800 um regime bridge."""
    counts = {"phase_2d": 0, "phase_3d": 0, "pyro_isogenic": 0, "bridge_800": 0}

    def _default_feat4(sv: float, au: float, vr: float, by: float) -> tuple[float, float, float, float]:
        return (100.0 * sv, math.log10(max(1.0e-4, au)), vr, 100.0 * by / 800.0)

    f4 = feat4_fn if feat4_fn is not None else _default_feat4
    clf = classify_feat_fn if classify_feat_fn is not None else (lambda f: _assign_fallback_regime(f[0] / 100.0, 10.0 ** f[1]))

    # 1. 2D pairwise parameter phase grids (450 nodes x 15 cols)
    p2d_rows: list[dict[str, str]] = []
    for d in phase2d_dirs:
        if not d.exists():
            continue
        for fn, sfx in (
            ("phase_2d_seeds.csv", "phase2d_seeds"),
            ("stage4_phase2d_seeds.csv", "phase2d_seeds"),
            ("phase2d_missing_seeds.csv", "phase2d_missing_seeds"),
        ):
            rs, _, _ = load_task_table(d, fn, sfx, allow_partial=allow_partial, normalize_keys=True)
            p2d_rows.extend(rs)

    if p2d_rows:
        dedup2d: dict[tuple[str, int, int, int], dict[str, str]] = {}
        for r in p2d_rows:
            pl = r.get("plane", "")
            ix, iy, sd = sint(r.get("ix"), -1), sint(r.get("iy"), -1), sint(r.get("seed"), -1)
            if pl and ix >= 1 and iy >= 1 and sd >= 1:
                dedup2d[(pl, ix, iy, sd)] = r
        grouped2d: dict[tuple[str, int, int], list[dict[str, str]]] = defaultdict(list)
        for (pl, ix, iy, _sd), r in dedup2d.items():
            if sint(r.get("homeostasis_viable"), 1) == 1:
                grouped2d[(pl, ix, iy)].append(r)
        out2d: list[dict[str, object]] = []
        for (pl, ix, iy), sub in sorted(grouped2d.items()):
            ns = len(sub)
            sv = sum(sfloat(x.get("survival_frac_120h"), 0.0) for x in sub) / ns
            au = sum(sfloat(x.get("auc_v"), 0.0) for x in sub) / ns
            vr = sum(sfloat(x.get("v_ret"), 0.0) for x in sub) / ns
            by = sum(sfloat(x.get("n_apo_byst"), 0.0) for x in sub) / ns
            nd = sum(sfloat(x.get("n_deaths"), 0.0) for x in sub) / ns
            nn = sum(sfloat(x.get("n_necroptosis"), 0.0) for x in sub) / ns
            f = f4(sv, au, vr, by)
            out2d.append(
                {
                    "plane": pl,
                    "ix": ix,
                    "iy": iy,
                    "log2_x": sfloat(sub[0].get("log2_x")),
                    "log2_y": sfloat(sub[0].get("log2_y")),
                    "scale_x": sfloat(sub[0].get("scale_x")),
                    "scale_y": sfloat(sub[0].get("scale_y")),
                    "n_seeds": ns,
                    "survival_pct": f[0],
                    "auc_v": au,
                    "log10_auc_v": f[1],
                    "v_ret": vr,
                    "byst_apo_pct": f[3],
                    "necroptosis_pct": (100.0 * nn / nd) if nd > 0.5 else 0.0,
                    "regime": clf(f),
                }
            )
        if out2d:
            write_csv_rows(out_dir / "regime_2d_phase_diagrams_summary.csv", list(out2d[0].keys()), out2d)
            counts["phase_2d"] = len(out2d)

    # 2. 3D 9x9x9 parameter phase cube (729 nodes x 17 cols)
    p3d_rows: list[dict[str, str]] = []
    for d in phase3d_dirs:
        if not d.exists():
            continue
        for fn, sfx in (
            ("phase_3d_cube_seeds.csv", "phase3d_seeds"),
            ("stage4_phase3d_seeds.csv", "phase3d_seeds"),
            ("phase3d_missing_seeds.csv", "phase3d_missing_seeds"),
        ):
            rs, _, _ = load_task_table(d, fn, sfx, allow_partial=allow_partial, normalize_keys=True)
            p3d_rows.extend(rs)

    if p3d_rows:
        dedup3d: dict[tuple[int, int, int, int], dict[str, str]] = {}
        for r in p3d_rows:
            ix, iy, iz, sd = sint(r.get("ix"), -1), sint(r.get("iy"), -1), sint(r.get("iz"), -1), sint(r.get("seed"), -1)
            if ix >= 1 and iy >= 1 and iz >= 1 and sd >= 1:
                dedup3d[(ix, iy, iz, sd)] = r
        grouped3d: dict[tuple[int, int, int], list[dict[str, str]]] = defaultdict(list)
        for (ix, iy, iz, _sd), r in dedup3d.items():
            if sint(r.get("homeostasis_viable"), 1) == 1:
                grouped3d[(ix, iy, iz)].append(r)
        out3d: list[dict[str, object]] = []
        for (ix, iy, iz), sub in sorted(grouped3d.items()):
            ns = len(sub)
            sv = sum(sfloat(x.get("survival_frac_120h"), 0.0) for x in sub) / ns
            au = sum(sfloat(x.get("auc_v"), 0.0) for x in sub) / ns
            vr = sum(sfloat(x.get("v_ret"), 0.0) for x in sub) / ns
            by = sum(sfloat(x.get("n_apo_byst"), 0.0) for x in sub) / ns
            nd = sum(sfloat(x.get("n_deaths"), 0.0) for x in sub) / ns
            nn = sum(sfloat(x.get("n_necroptosis"), 0.0) for x in sub) / ns
            f = f4(sv, au, vr, by)
            out3d.append(
                {
                    "ix": ix,
                    "iy": iy,
                    "iz": iz,
                    "log2_x": sfloat(sub[0].get("log2_x")),
                    "log2_y": sfloat(sub[0].get("log2_y")),
                    "log2_z": sfloat(sub[0].get("log2_z")),
                    "scale_x": sfloat(sub[0].get("scale_x")),
                    "scale_y": sfloat(sub[0].get("scale_y")),
                    "scale_z": sfloat(sub[0].get("scale_z")),
                    "n_seeds": ns,
                    "survival_pct": f[0],
                    "auc_v": au,
                    "log10_auc_v": f[1],
                    "v_ret": vr,
                    "byst_apo_pct": f[3],
                    "necroptosis_pct": (100.0 * nn / nd) if nd > 0.5 else 0.0,
                    "regime": clf(f),
                }
            )
        if out3d:
            write_csv_rows(out_dir / "regime_3d_phase_cube_summary.csv", list(out3d[0].keys()), out3d)
            counts["phase_3d"] = len(out3d)

    # 3. 2x2 isogenic 3D pyroptosis kinetic gate (48 runs)
    pyro_rows: list[dict[str, str]] = []
    for d in pyro_dirs:
        if not d.exists():
            continue
        rs, _, _ = load_task_table(d, "pyro_isogenic_seeds.csv", "seeds", allow_partial=allow_partial, normalize_keys=True)
        pyro_rows.extend(rs)
        for reg_nm in ("baseline", "gate2_only", "gate1_mlkl_ko", "both_gates_pyro"):
            sub_p = d / reg_nm / "pyro_isogenic_seeds.csv"
            if sub_p.is_file():
                pyro_rows.extend(read_csv_rows(sub_p, normalize_keys=True))

    if pyro_rows:
        dedup_p: dict[tuple[str, int], dict[str, str]] = {}
        for r in pyro_rows:
            rg = r.get("regime", "")
            sd = sint(r.get("seed"), -1)
            if rg and sd >= 1:
                dedup_p[(rg, sd)] = r
        out_pyro: list[dict[str, object]] = []
        for rg in ("baseline", "gate2_only", "gate1_mlkl_ko", "both_gates_pyro"):
            sub = [r for (rk, _sd), r in sorted(dedup_p.items()) if rk == rg]
            if not sub:
                continue
            d_s = summary_stats(sfloat(x.get("n_deaths")) for x in sub)
            n_s = summary_stats(sfloat(x.get("n_necroptosis")) for x in sub)
            a_s = summary_stats(sfloat(x.get("n_apoptosis")) for x in sub)
            p_s = summary_stats(sfloat(x.get("n_pyroptosis")) for x in sub)
            sn_s = summary_stats(sfloat(x.get("n_secondary_necrosis")) for x in sub)
            dm_s = summary_stats(sfloat(x.get("stroma_damp_p95_peak")) for x in sub)
            av_s = summary_stats(sfloat(x.get("auc_v")) for x in sub)
            out_pyro.append(
                {
                    "regime": rg,
                    "n_seeds": len(sub),
                    "deaths_mean": d_s["mean"],
                    "deaths_sd": d_s["sd"],
                    "necroptosis_mean": n_s["mean"],
                    "necroptosis_sd": n_s["sd"],
                    "apoptosis_mean": a_s["mean"],
                    "apoptosis_sd": a_s["sd"],
                    "pyroptosis_mean": p_s["mean"],
                    "pyroptosis_sd": p_s["sd"],
                    "pyroptosis_share_pct": (100.0 * p_s["mean"] / d_s["mean"]) if d_s["mean"] > 0.0 else 0.0,
                    "secondary_necrosis_mean": sn_s["mean"],
                    "stroma_damp_p95_mean": dm_s["mean"],
                    "stroma_damp_p95_sd": dm_s["sd"],
                    "auc_v_mean": av_s["mean"],
                }
            )
        if out_pyro:
            write_csv_rows(out_dir / "pyroptosis_isogenic_3d_summary.csv", list(out_pyro[0].keys()), out_pyro)
            counts["pyro_isogenic"] = len(out_pyro)

    # 4. Full-sheet 800x800x400 um regime verification (640 runs across 80 sets at 55 & 500 FFU)
    b800_rows: list[dict[str, str]] = []
    for d in bridge800_dirs:
        if not d.exists():
            continue
        for fn, sfx in (
            ("full800_bridge_seeds.csv", "bridge_seeds"),
            ("sensitivity_full800_regime_bridge_replicates.csv", ""),
            ("stage2c4_full800_seeds.csv", "2c4_seeds"),
            ("stage2c4_full800_seeds.csv", "ext20_seeds"),
        ):
            rs, _, _ = load_task_table(d, fn, sfx, allow_partial=allow_partial, normalize_keys=True)
            b800_rows.extend(rs)

    s4_rows = [r for r in b800_rows if r.get("unit_kind", "s4bridge") == "s4bridge"]
    if s4_rows:
        seen_s4: dict[tuple[int, int, int], dict[str, str]] = {}
        for r in s4_rows:
            sid = sint(r.get("sample_id"), -1)
            dose = round(sfloat(r.get("dose_ffu"), 0.0))
            sd = sint(r.get("seed"), -1)
            if sid >= 1 and dose > 0 and sd >= 1:
                rc = dict(r)
                if sid in reg_map_wide:
                    rc["regime_s4"] = reg_map_wide[sid]
                seen_s4[(sid, dose, sd)] = rc

        rep_cols = [c for c in next(iter(seen_s4.values())).keys() if c not in ("arm_id", "arm_code")]
        rep_sorted = [seen_s4[k] for k in sorted(seen_s4.keys())]
        if rep_sorted and out_dir.resolve() not in {d.resolve() for d in bridge800_dirs if d.exists()}:
            write_csv_rows(out_dir / "sensitivity_full800_regime_bridge_replicates.csv", rep_cols, rep_sorted)

        by_reg_dose: dict[tuple[str, int], list[dict[str, str]]] = defaultdict(list)
        for r in seen_s4.values():
            by_reg_dose[(r.get("regime_s4", ""), round(sfloat(r.get("dose_ffu"), 0.0)))].append(r)

        def _is_established(row: Mapping[str, str]) -> bool:
            return sfloat(row.get("r90_invaded_peak_um"), 0.0) > 25.0 or sfloat(row.get("v_tot_virions_auc"), 0.0) > 1.0e5

        out_b800: list[dict[str, object]] = []
        for reg in REGIME_ORDER:
            for dose in (55, 500):
                sub = by_reg_dose.get((reg, dose), [])
                if not sub:
                    continue
                by_pat: dict[int, list[dict[str, str]]] = defaultdict(list)
                for x in sub:
                    by_pat[sint(x.get("sample_id"))].append(x)
                pat_med_deaths = [
                    summary_stats(sfloat(y.get("n_deaths")) for y in plist)["median"]
                    for _, plist in sorted(by_pat.items())
                ]
                pst = summary_stats(pat_med_deaths)
                est_sub = [x for x in sub if _is_established(x)]
                est_pat_meds = []
                for _, plist in sorted(by_pat.items()):
                    ep = [y for y in plist if _is_established(y)]
                    if ep:
                        est_pat_meds.append(summary_stats(sfloat(y.get("n_deaths")) for y in ep)["median"])
                epst = summary_stats(est_pat_meds)
                rec4: dict[str, object] = {
                    "regime_s4": reg,
                    "regime_label": BRIDGE_REGIME_LABELS[reg],
                    "dose_ffu": dose,
                    "n_runs": len(sub),
                    "n_est_runs": len(est_sub),
                    "n_patients": len(by_pat),
                    "n_est_patients": len(est_pat_meds),
                    "patient_deaths_median": pst["median"],
                    "patient_deaths_q25": pst["q25"],
                    "patient_deaths_q75": pst["q75"],
                    "patient_meds_str": ";".join(f"{v:.1f}" for v in pat_med_deaths),
                    "est_patient_deaths_median": epst["median"],
                    "est_patient_deaths_q25": epst["q25"],
                    "est_patient_deaths_q75": epst["q75"],
                    "est_patient_meds_str": ";".join(f"{v:.1f}" for v in est_pat_meds),
                }
                for m in (
                    "n_deaths",
                    "survival_frac_120h",
                    "r90_invaded_peak_um",
                    "v_tot_virions_auc",
                    "stroma_damp_p95_peak",
                    "neu_net_peak_n",
                ):
                    st = summary_stats(sfloat(x.get(m)) for x in sub)
                    rec4[f"{m}_median"] = st["median"]
                    rec4[f"{m}_q25"] = st["q25"]
                    rec4[f"{m}_q75"] = st["q75"]
                    rec4[f"{m}_mean"] = st["mean"]
                out_b800.append(rec4)

        if out_b800:
            write_csv_rows(out_dir / "sensitivity_full800_regime_bridge_summary.csv", list(out_b800[0].keys()), out_b800)
            counts["bridge_800"] = sum(int(r["n_runs"]) for r in out_b800)

    return counts


# --- CLI entry point ----------------------------------------------------------


def main() -> None:
    default_results = SCRIPT_DIR.parent.parent / "results" / "03_identifiability_and_sensitivity"
    default_manifests = SCRIPT_DIR / "manifests"

    ap = argparse.ArgumentParser(
        description="Statistical postprocessing for Section 2.3 identifiability, sensitivity, and outcome regimes."
    )
    ap.add_argument("--input-dir", type=Path, default=default_results, help="Root input directory containing simulation CSVs.")
    ap.add_argument("--out-dir", type=Path, default=default_results, help="Output directory for aggregated summary CSVs.")
    ap.add_argument("--manifests-dir", type=Path, default=default_manifests, help="Directory containing clean parameter manifests.")
    ap.add_argument("--identifiability-dir", type=Path, default=None, help="Optional directory override for identifiability profiles and Halton audit.")
    ap.add_argument("--ensemble-dir", type=Path, default=None, help="Optional directory override for 24-vector 3D predictive ensemble.")
    ap.add_argument("--immune3d-dir", type=Path, default=None, help="Optional directory override for 12 Stage 2 immune/endothelial 3D scans.")
    ap.add_argument("--sensitivity-dir", type=Path, default=None, help="Optional directory override for 1,000-vector Halton cloud.")
    ap.add_argument("--phase2d-dir", type=Path, default=None, help="Optional directory override for 2D phase grids.")
    ap.add_argument("--phase3d-dir", type=Path, default=None, help="Optional directory override for 3D 9x9x9 phase cube.")
    ap.add_argument("--pyroptosis-dir", type=Path, default=None, help="Optional directory override for 2x2 isogenic pyroptosis gate.")
    ap.add_argument("--bridge800-dir", type=Path, default=None, help="Optional directory override for 800 um full-domain regime checks.")
    ap.add_argument("--n-ensemble", type=int, default=24, help="Target size of maximally separated J_prof = 0 ensemble.")
    ap.add_argument("--contiguous", action="store_true", help="Compute contiguous outward J = 0 intervals from v0.")
    ap.add_argument("--write-ensemble-manifest", action="store_true", help="Overwrite identifiability_24ensemble_manifest.csv when 87 profiles are present.")
    ap.add_argument("--allow-partial", action="store_true", help="Include partial worker CSVs when summarizing in-flight runs.")
    args = ap.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)

    manifest_99 = args.manifests_dir / "identifiability_99params_manifest.csv"
    manifest_24 = args.manifests_dir / "identifiability_24ensemble_manifest.csv"
    manifest_1000 = args.manifests_dir / "sensitivity_1000halton_manifest.csv"

    m99_rows, by_idx_99, by_key_99 = load_99params_lookup(manifest_99) if manifest_99.is_file() else ([], {}, {})

    # 1. Re-optimized identifiability profiles + 450-vector Halton audit + 24-vector selection
    id_dirs = _candidate_dirs(args.input_dir, args.identifiability_dir, ("reopt_profiles", "halton_audit", "identifiability"))
    profiles, vectors = load_merged_profiles_and_vectors(id_dirs)
    reopt_summaries: list[dict[str, object]] = []
    if profiles:
        prof_dir = args.out_dir / "identifiability_profiles"
        prof_dir.mkdir(parents=True, exist_ok=True)
        if not any(d.resolve() == args.out_dir.resolve() and (d / "identifiability_profiles").is_dir() for d in id_dirs):
            for aid, rows in sorted(profiles.items()):
                write_csv_rows(prof_dir / f"axis_{aid:02d}_profile.csv", list(rows[0].keys()), rows, float_fmt=".8g")

        reopt_summaries = [summarize_single_axis(profiles[k], by_idx_99, contiguous=args.contiguous) for k in sorted(profiles.keys())]
        write_csv_rows(args.out_dir / "identifiability_reopt_87params.csv", list(reopt_summaries[0].keys()), reopt_summaries, float_fmt=".8g")

        both_ok = sum(int(s["both_sides_sampled"]) for s in reopt_summaries)
        if len(profiles) == 87 and both_ok == 87 and vectors:
            pcols, selected = select_diverse_feasible_ensemble(profiles, vectors, by_key_99, n_target=args.n_ensemble)
            if pcols and selected:
                ens_hdr = ["vec_id", "label", "source_axis", "source_param", "source_fold", "max_param_fold", *pcols]
                ens_rows = []
                for s in selected:
                    er: dict[str, object] = {
                        "vec_id": s["vec_id"],
                        "label": s["label"],
                        "source_axis": s["source_axis"],
                        "source_param": s["source_param"],
                        "source_fold": s["source_fold"],
                        "max_param_fold": s["max_param_fold"],
                    }
                    for c, v in zip(pcols, s["vec"]):  # type: ignore[arg-type]
                        er[c] = v
                    ens_rows.append(er)
                write_csv_rows(args.out_dir / "identifiability_24ensemble_selected.csv", ens_hdr, ens_rows, float_fmt=".8g")
                if args.write_ensemble_manifest:
                    write_csv_rows(manifest_24, ens_hdr, ens_rows, float_fmt=".8g")

    n_halt_audit = summarize_halton_calib_audit(id_dirs, args.out_dir)

    # 2. 24-vector 3D predictive ensemble, 12 Stage 2 immune scans & Master 99 table
    ens_dirs = _candidate_dirs(args.input_dir, args.ensemble_dir, ("predictive_ensemble", "ensemble_3d"))
    n_ens_sm, n_ens_fl = summarize_3d_predictive_ensemble(ens_dirs, manifest_24, args.out_dir)

    imm_dirs = _candidate_dirs(args.input_dir, args.immune3d_dir, ("immune_3d_scans", "immune_3d"))
    imm_bounds = summarize_stage2_immune_scans(imm_dirs, by_idx_99, args.out_dir)

    n_master = build_master_99_and_module_breakdown(m99_rows, reopt_summaries, imm_bounds, args.out_dir)

    # 3. 1,000-vector Halton global sensitivity, PRCC, and 4D K-means clustering
    sens_dirs = _candidate_dirs(args.input_dir, args.sensitivity_dir, ("halton_cloud", "sensitivity"))
    feat4_fn, classify_feat_fn, reg_map_wide = process_halton_cloud(
        sens_dirs, manifest_1000, by_key_99, args.out_dir, allow_partial=args.allow_partial
    )

    # 4. Phase maps (2D + 3D cube), 2x2 isogenic pyroptosis gate, and 800 um full-domain regime checks
    p2d_dirs = _candidate_dirs(args.input_dir, args.phase2d_dir, ("phase_2d", "phase_maps"))
    p3d_dirs = _candidate_dirs(args.input_dir, args.phase3d_dir, ("phase_3d_cube", "phase_maps"))
    pyr_dirs = _candidate_dirs(args.input_dir, args.pyroptosis_dir, ("pyroptosis_gate", "phase_maps"))
    b800_dirs = _candidate_dirs(args.input_dir, args.bridge800_dir, ("full800_bridge", "sensitivity"))

    extra_counts = summarize_phase_maps_and_gates(
        p2d_dirs,
        p3d_dirs,
        pyr_dirs,
        b800_dirs,
        feat4_fn,
        classify_feat_fn,
        reg_map_wide,
        args.out_dir,
        allow_partial=args.allow_partial,
    )

    print(
        f"[03_identifiability_and_sensitivity] profiles={len(profiles)}, master99={n_master}, halton_audit={n_halt_audit}, "
        f"ens_small3d={n_ens_sm}, ens_full800={n_ens_fl}, immune_3d={len(imm_bounds)}, "
        f"halton_wide_regimes={len(reg_map_wide)}, phase2d={extra_counts['phase_2d']}, "
        f"phase3d={extra_counts['phase_3d']}, pyro_isogenic={extra_counts['pyro_isogenic']}, "
        f"bridge800_runs={extra_counts['bridge_800']}"
    )


if __name__ == "__main__":
    main()
