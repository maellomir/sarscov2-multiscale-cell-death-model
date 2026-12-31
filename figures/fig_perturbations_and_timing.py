#!/usr/bin/env python3
"""
Standalone figure generator for Results Section 2.5 (Perturbations, Epistasis, and Timing):
  - Main Figure 12 (fig_r7_perturbation_and_epistasis):
      Single-pathway knockouts, double-knockout epistasis, graded pathway inhibition,
      and therapeutic timing with infected-cell survival curves.
  - Supplementary Figure S12 (fig_s4_graded_efficiency_25branches):
      Graded inhibition response profiles across all 25 signaling and leukocyte branches.
  - Supplementary Figure S13 (fig_s5_synergy_surfaces_and_timing):
      Pairwise inhibition surfaces, caspase-8/MLKL death-mode switch, leukocyte subfunction
      knockouts, and high-dose treatment timing.
"""

from __future__ import annotations

import argparse
import math
import sys
from collections import defaultdict
from pathlib import Path
from typing import Mapping, Sequence

HERE = Path(__file__).resolve().parent
RELEASE_ROOT = HERE.parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from plot_style import (  # noqa: E402
    C_BG,
    C_GRID,
    C_INK,
    C_TEXT_PRI,
    CMAP_DIV_PRCC,
    DOUBLE_W_PT,
    FONT_STACK,
    FS_LABEL,
    FS_LETTER,
    FS_TICK,
    SW_AXIS,
    SW_EMPH,
    SW_GRID,
    SW_LINE,
    SW_TICK,
    TOL,
    SnakeRow,
    SvgCanvas,
    interp_palette,
    read_csv_rows,
    sfloat,
    sint,
    summary_stats,
)

SEC24_DIR = RELEASE_ROOT / "results" / "04_perturbations_and_therapy"

CMAP_SEQ_INDIGO_CLEAN = [
    (0.00, "#F7F6FB"),
    (0.35, "#D4CEE8"),
    (0.70, "#8E84BF"),
    (1.00, "#332288"),
]

CMAP_SEQ_WINE_CLEAN = [
    (0.00, "#FDF7F8"),
    (0.35, "#E8BAC4"),
    (0.70, "#B8556F"),
    (1.00, "#882255"),
]

BRANCHES_25: list[tuple[str, str, str]] = [
    ("MDA5", "Sensors & GJ", "MDA5"),
    ("cGAS", "Sensors & GJ", "cGAS"),
    ("GapJunc", "Sensors & GJ", "GapJunc"),
    ("IFNAR", "IFN / ISG", "IFNAR"),
    ("IFNLR", "IFN / ISG", "IFNLR"),
    ("IFNGR", "IFN / ISG", "IFNGR"),
    ("ISGF3", "IFN / ISG", "ISGF3"),
    ("IRF1", "IFN / ISG", "IRF1"),
    ("ADAR1", "IFN / ISG", "ADAR1"),
    ("TNFR1", "Death switch", "TNFR1"),
    ("ZBP1", "Death switch", "ZBP1"),
    ("CASP8", "Death switch", "CASP8"),
    ("BAXBAK", "Death switch", "BAX/BAK"),
    ("MLKL", "Death switch", "MLKL"),
    ("GSDME", "Death switch", "GSDME"),
    ("ROS_DAMP", "Death switch", "DAMP→ROS"),
    ("dNeu", "Innate immune", "ΔNeu"),
    ("NETosis", "Innate immune", "NETosis"),
    ("dMac", "Innate immune", "ΔMac"),
    ("Effero", "Innate immune", "Effero"),
    ("Mac_TNF", "Innate immune", "Mac-TNF"),
    ("Mac_IL12", "Innate immune", "Mac-IL12/18"),
    ("dNK", "Innate immune", "ΔNK"),
    ("NK_GzmB", "Innate immune", "NK-GzmB"),
    ("NK_IFNg", "Innate immune", "NK-IFNγ"),
]
BRANCH_CODES = [b[0] for b in BRANCHES_25]

S4_BRANCH_DISPLAY: dict[str, str] = {
    "MDA5": "MDA5",
    "cGAS": "cGAMP syn.",
    "GapJunc": "Gap junctions",
    "IFNAR": "IFNAR",
    "IFNLR": "IFNLR",
    "IFNGR": "IFNGR",
    "ISGF3": "ISGF3",
    "IRF1": "IRF1",
    "ADAR1": "ADAR1",
    "TNFR1": "TNFR1",
    "ZBP1": "ZBP1",
    "CASP8": "CASP8",
    "BAXBAK": "BAX/BAK",
    "MLKL": "MLKL",
    "GSDME": "GSDME",
    "ROS_DAMP": "DAMP–ROS",
    "dNeu": "Neutrophils",
    "NETosis": "NETosis",
    "dMac": "Macrophages",
    "Effero": "Efferocytosis",
    "Mac_TNF": "Mac TNF",
    "Mac_IL12": "Mac IL-12/18",
    "dNK": "NK cells",
    "NK_GzmB": "NK granzyme B",
    "NK_IFNg": "NK IFN-γ",
}

ALL_ETAS_PCT = tuple(range(0, 105, 5))


# ── Data Loading & Paired CRN Helpers ─────────────────────────────────────────
def build_seed_lookup(seed_rows: Sequence[SnakeRow]) -> dict[str, dict[int, SnakeRow]]:
    by_cc_seed: dict[str, dict[int, SnakeRow]] = defaultdict(dict)
    for sr in seed_rows:
        cc = str(sr.get("cond_code", "")).strip()
        sd = sint(sr.get("seed"), -1)
        if cc and sd >= 1:
            by_cc_seed[cc][sd] = sr
    return by_cc_seed


def load_km_steps(path: Path) -> dict[str, dict[str, object]]:
    grouped: dict[str, list[SnakeRow]] = defaultdict(list)
    for r in read_csv_rows(path):
        cc = str(r.get("cond_code", "")).strip()
        if cc:
            grouped[cc].append(r)

    km_steps: dict[str, dict[str, object]] = {}
    for cc, rows in grouped.items():
        ordered = sorted(rows, key=lambda r: sint(r.get("step_index"), 0))
        r0 = ordered[0]
        km_steps[cc] = {
            "steps": [
                (sfloat(r.get("duration_infected_h"), 0.0), sfloat(r.get("survival_pct"), 100.0))
                for r in ordered
            ],
            "truncated": sint(r0.get("truncated"), 0) == 1,
            "t_cut": sfloat(r0.get("t_cut_h"), 120.0),
            "s_cut": sfloat(r0.get("s_cut_pct"), 100.0),
            "n_total": sint(r0.get("n_cells_total"), 0),
        }
    return km_steps


def load_sec24_data() -> tuple[
    dict[str, SnakeRow],
    list[SnakeRow],
    list[SnakeRow],
    dict[str, dict[str, object]],
]:
    cond_rows = read_csv_rows(SEC24_DIR / "perturbations_conditions_summary.csv")
    agg = {str(r["cond_code"]).strip(): r for r in cond_rows if r.get("cond_code")}
    seed_rows = read_csv_rows(SEC24_DIR / "perturbations_replicates_6755runs.csv")
    epis_55 = read_csv_rows(SEC24_DIR / "perturbations_epistasis_300pairs_d55.csv")
    km_steps = load_km_steps(SEC24_DIR / "perturbations_infected_cell_survival_km.csv")
    return agg, seed_rows, epis_55, km_steps


def paired_ratio_stats(
    by_cc_seed: Mapping[str, Mapping[int, SnakeRow]],
    cond_code: str,
    wt_code: str,
    col: str,
) -> dict[str, float]:
    sub = by_cc_seed.get(cond_code, {})
    wt = by_cc_seed.get(wt_code, {})
    shared = sorted(set(sub.keys()) & set(wt.keys()))
    rats: list[float] = []
    for s in shared:
        vc = sfloat(sub[s].get(col))
        vw = sfloat(wt[s].get(col))
        if math.isfinite(vc) and math.isfinite(vw) and vw > 0.0:
            rats.append(vc / vw)
    return summary_stats(rats)


def paired_scaled_stats(
    by_cc_seed: Mapping[str, Mapping[int, SnakeRow]],
    agg: Mapping[str, Mapping[str, object]],
    cond_code: str,
    wt_code: str,
    col: str,
) -> tuple[float, float, float]:
    """Return (median, q25, q75) from CRN seed-paired ratios scaled by WT median."""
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


def lookup_pair_cond_800(
    agg: Mapping[str, Mapping[str, object]],
    ba: str,
    ea: float,
    bb: str,
    eb: float,
    dtag: str,
    allow_edge_interp: bool = True,
) -> Mapping[str, object] | None:
    if abs(ea - 1.0) < 1e-6 and abs(eb - 1.0) < 1e-6:
        return agg.get(f"WT_{dtag}")
    if abs(eb - 1.0) < 1e-6:
        code = f"KO_{ba}_{dtag}" if ea <= 1e-6 else f"EFF_{ba}_{int(round(100 * ea)):02d}_{dtag}"
        return agg.get(code)
    if abs(ea - 1.0) < 1e-6:
        code = f"KO_{bb}_{dtag}" if eb <= 1e-6 else f"EFF_{bb}_{int(round(100 * eb)):02d}_{dtag}"
        return agg.get(code)
    if ea <= 1e-6 and eb <= 1e-6:
        ia = BRANCH_CODES.index(ba) if ba in BRANCH_CODES else 0
        ib = BRANCH_CODES.index(bb) if bb in BRANCH_CODES else 1
        c1, c2 = (ba, bb) if ia < ib else (bb, ba)
        return (
            agg.get(f"DKO_{c1}__{c2}_{dtag}")
            or agg.get(f"DKO_{ba}__{bb}_{dtag}")
            or agg.get(f"DKO_{bb}__{ba}_{dtag}")
        )
    p1 = int(round(100 * ea))
    p2 = int(round(100 * eb))
    for k_try in (
        f"SURF_{ba}_{p1}__{bb}_{p2}_{dtag}",
        f"SURF_{ba}_{p1:02d}__{bb}_{p2:02d}_{dtag}",
        f"SURF_{bb}_{p2}__{ba}_{p1}_{dtag}",
        f"SURF_{bb}_{p2:02d}__{ba}_{p1}_{dtag}",
    ):
        if k_try in agg:
            return agg[k_try]
    if not allow_edge_interp:
        return None
    metrics = ("v_tot_virions_auc_median", "n_deaths_median", "n_apoptosis_median", "peak_max_tnf_median")
    if ea <= 1e-6:
        dko = lookup_pair_cond_800(agg, ba, 0.0, bb, 0.0, dtag)
        ko_a = lookup_pair_cond_800(agg, ba, 0.0, bb, 1.0, dtag)
        in_20 = lookup_pair_cond_800(agg, ba, 0.2, bb, eb, dtag)
        in_20_100 = lookup_pair_cond_800(agg, ba, 0.2, bb, 1.0, dtag)
        if not (dko and ko_a and in_20 and in_20_100):
            return None
        out: dict[str, object] = {}
        for m in metrics:
            span_20 = sfloat(dko.get(m)) - sfloat(in_20_100.get(m))
            frac = (sfloat(in_20.get(m)) - sfloat(in_20_100.get(m))) / span_20 if abs(span_20) > 1e-6 else (1.0 - eb)
            frac = min(max(frac, 0.0), 1.0)
            out[m] = sfloat(ko_a.get(m)) + frac * (sfloat(dko.get(m)) - sfloat(ko_a.get(m)))
        return out
    if eb <= 1e-6:
        dko = lookup_pair_cond_800(agg, ba, 0.0, bb, 0.0, dtag)
        ko_b = lookup_pair_cond_800(agg, ba, 1.0, bb, 0.0, dtag)
        in_20 = lookup_pair_cond_800(agg, ba, ea, bb, 0.2, dtag)
        in_100_20 = lookup_pair_cond_800(agg, ba, 1.0, bb, 0.2, dtag)
        if not (dko and ko_b and in_20 and in_100_20):
            return None
        out = {}
        for m in metrics:
            span_20 = sfloat(dko.get(m)) - sfloat(in_100_20.get(m))
            frac = (sfloat(in_20.get(m)) - sfloat(in_100_20.get(m))) / span_20 if abs(span_20) > 1e-6 else (1.0 - ea)
            frac = min(max(frac, 0.0), 1.0)
            out[m] = sfloat(ko_b.get(m)) + frac * (sfloat(dko.get(m)) - sfloat(ko_b.get(m)))
        return out
    return None


def _draw_svg_step_path(
    c: SvgCanvas,
    pts: Sequence[tuple[float, float]],
    stroke: str,
    sw: float = SW_LINE,
    dash: str = "",
) -> None:
    if len(pts) < 2:
        return
    cmds = [f"M {pts[0][0]:.2f} {pts[0][1]:.2f}"]
    px, py = pts[0]
    for nx, ny in pts[1:]:
        if abs(nx - px) > 1e-3:
            cmds.append(f"H {nx:.2f}")
        if abs(ny - py) > 1e-3:
            cmds.append(f"V {ny:.2f}")
        px, py = nx, ny
    attrs = [
        f'd="{" ".join(cmds)}"',
        'fill="none"',
        f'stroke="{stroke}"',
        f'stroke-width="{sw:.2f}"',
        'stroke-linejoin="miter"',
        'stroke-linecap="butt"',
    ]
    if dash:
        attrs.append(f'stroke-dasharray="{dash}"')
    c.els.append(f"<path {' '.join(attrs)}/>")


def _draw_decade_yticks(
    c: SvgCanvas,
    x0: float,
    sy,
    decades: Sequence[int],
    size: float = FS_TICK,
    fill: str = C_INK,
) -> None:
    sub_sz = 0.72 * size
    dy_up = -0.32 * size
    for exp_i in decades:
        py = sy(float(exp_i))
        c.els.append(
            f'<text x="{x0 - 5.6:.2f}" y="{py + 2.8:.2f}" font-family=\'{FONT_STACK}\' '
            f'font-size="{size:.2f}" fill="{fill}" text-anchor="end" '
            f'style="font-variant-numeric: tabular-nums;">10'
            f'<tspan font-size="{sub_sz:.2f}" dy="{dy_up:.2f}">{exp_i}</tspan></text>'
        )


# ── Main Figure 12: Perturbation Effects, Epistasis & Timing (fig_r7) ─────────
def render_fig_r7_perturbation_and_epistasis(
    agg: Mapping[str, SnakeRow],
    epis: Sequence[SnakeRow],
    km_steps: Mapping[str, Mapping[str, object]],
    out_stem: Path,
    seed_rows: Sequence[SnakeRow] | None = None,
) -> tuple[Path, Path, Path]:
    c = SvgCanvas(DOUBLE_W_PT, 594.0)
    by_cc_seed = build_seed_lookup(seed_rows) if seed_rows else {}

    # Panel A: Single-pathway knockouts (plaque deaths and relative virion AUC)
    ax_x, ax_y = 72.0, 28.0
    spot_kos = [
        ("WT_D55", "Wild type (WT)"),
        ("KO_ADAR1_D55", "ADAR1 KO"),
        ("KO_ISGF3_D55", "ISGF3 KO"),
        ("KO_IFNLR_D55", "IFNLR KO"),
        ("KO_GapJunc_D55", "Gap junctions KO"),
        ("KO_MDA5_D55", "MDA5 KO"),
        ("KO_CASP8_D55", "CASP8 KO"),
        ("KO_GSDME_D55", "GSDME KO"),
        ("KO_NETosis_D55", "NETosis KO"),
        ("KO_Effero_D55", "Efferocytosis KO"),
        ("KO_Mac_TNF_D55", "Mac TNF KO"),
        ("KO_NK_GzmB_D55", "NK GzmB KO"),
        ("dAll_Immune_D55", "No leukocytes"),
        ("KO_MLKL_D55", "MLKL KO"),
        ("KO_cGAS_D55", "cGAMP syn. KO"),
        ("KO_ZBP1_D55", "ZBP1 KO"),
        ("KO_IFNAR_D55", "IFNAR KO"),
        ("KO_IRF1_D55", "IRF1 KO"),
    ]
    n_rows = len(spot_kos)
    row_h = 10.8
    pan_h = n_rows * row_h + 6.0
    w_death = 64.0
    w_vir = 66.0
    gap_sub = 26.0
    vx0 = ax_x + w_death + gap_sub

    c.text(10.0, 18.0, "A", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    c.text(0.5 * (ax_x + vx0 + w_vir), 17.5, "Single-pathway knockouts", size=9.4, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    present_d = [sfloat(agg[ck].get("n_deaths_median")) for ck, _ in spot_kos if ck in agg]
    d_cap = max(400.0, math.ceil(max([v for v in present_d if math.isfinite(v)] + [300.0]) / 200.0) * 200.0)
    d_cap = min(4000.0, d_cap)

    c.rect(ax_x, ax_y, w_death, pan_h, fill=C_BG)
    for xv in (0.0, 0.5 * d_cap, d_cap):
        px = ax_x + (xv / d_cap) * w_death
        c.line(px, ax_y, px, ax_y + pan_h, stroke=C_GRID, sw=SW_GRID)
        c.line(px, ax_y + pan_h, px, ax_y + pan_h + 3.0, stroke=C_INK, sw=SW_TICK)
        lbl_x = f"{xv / 1000:.1f}k" if xv >= 1000.0 else f"{int(round(xv))}"
        c.text(px, ax_y + pan_h + 11.4, lbl_x, size=FS_TICK, fill=C_INK, anchor="middle")
    c.line(ax_x, ax_y + pan_h, ax_x + w_death, ax_y + pan_h, stroke=C_INK, sw=SW_AXIS)
    c.line(ax_x, ax_y, ax_x, ax_y + pan_h, stroke=C_INK, sw=SW_AXIS)
    c.text(ax_x + 0.5 * w_death, ax_y + pan_h + 23.0, "Plaque deaths", size=FS_LABEL, fill=C_TEXT_PRI, anchor="middle", weight="bold")

    c.rect(vx0, ax_y, w_vir, pan_h, fill=C_BG)
    lf_lo, lf_hi = -1.0, 2.0
    for lfv, lfl in ((-1.0, "0.1"), (0.0, "1"), (1.0, "10"), (2.0, "100")):
        px = vx0 + ((lfv - lf_lo) / (lf_hi - lf_lo)) * w_vir
        if lfv > lf_lo:
            c.line(px, ax_y, px, ax_y + pan_h, stroke=C_GRID, sw=SW_GRID, dash="2.5,2" if lfv == 0.0 else "")
        c.line(px, ax_y + pan_h, px, ax_y + pan_h + 3.0, stroke=C_INK, sw=SW_TICK)
        c.text(px, ax_y + pan_h + 11.4, lfl, size=FS_TICK, fill=C_INK, anchor="middle")
    c.line(vx0, ax_y + pan_h, vx0 + w_vir, ax_y + pan_h, stroke=C_INK, sw=SW_AXIS)
    c.line(vx0, ax_y, vx0, ax_y + pan_h, stroke=C_INK, sw=SW_AXIS)
    c.text(vx0 + 0.5 * w_vir, ax_y + pan_h + 23.0, "Relative virion AUC", size=FS_LABEL, fill=C_TEXT_PRI, anchor="middle", weight="bold")

    wt_v = max(1.0, sfloat(agg.get("WT_D55", {}).get("v_tot_virions_auc_median"), 3.84e7))
    px_wt = vx0 + ((0.0 - lf_lo) / (lf_hi - lf_lo)) * w_vir

    for idx, (ck, lbl) in enumerate(spot_kos):
        cy = ax_y + 3.0 + (idx + 0.5) * row_h
        c.text(ax_x - 4.5, cy + 2.4, lbl, size=7.0, fill=C_TEXT_PRI,
               anchor="end", weight="bold" if ck == "WT_D55" else "normal")
        if ck not in agg:
            continue
        d_tot = min(d_cap, max(0.0, sfloat(agg[ck].get("n_deaths_median"), 0.0)))
        bh = row_h * 0.66
        by = cy - 0.5 * bh
        if d_tot > 0.2:
            ws = (d_tot / d_cap) * w_death
            c.rect(ax_x, by, ws, bh, fill=TOL["indigo"], stroke=C_INK, sw=0.45)

        st_rv = paired_ratio_stats(by_cc_seed, ck, "WT_D55", "v_tot_virions_auc")
        fold_raw = (
            st_rv["median"]
            if st_rv["n"] >= 1.0 and math.isfinite(st_rv["median"])
            else sfloat(agg[ck].get("v_tot_virions_auc_median"), wt_v) / wt_v
        )
        fold_v = max(0.26, fold_raw)
        lf_v = min(lf_hi, max(lf_lo, math.log10(fold_v)))
        px_v = vx0 + ((lf_v - lf_lo) / (lf_hi - lf_lo)) * w_vir
        c.line(px_wt, cy, px_v, cy, stroke=TOL["indigo"], sw=1.1)
        c.marker(px_v, cy, 2.2, shape="circle", fill=TOL["indigo"], stroke=C_BG, sw=0.4)

    # Panel B: Two dedicated symmetric epistasis matrices (virion AUC and plaque deaths)
    epi_lookup: dict[tuple[str, str], SnakeRow] = {}
    max_sync_ev: dict[str, float] = defaultdict(float)
    max_sync_ed: dict[str, float] = defaultdict(float)
    for e in epis:
        ba, bb = str(e["branch_a"]), str(e["branch_b"])
        epi_lookup[(ba, bb)] = e
        epi_lookup[(bb, ba)] = e
        if sint(e.get("rng_synced"), 1) == 1:
            ev = abs(sfloat(e.get("eps_log10_v"), 0.0))
            ed = abs(sfloat(e.get("eps_deaths"), 0.0))
            max_sync_ev[ba] = max(max_sync_ev[ba], ev)
            max_sync_ev[bb] = max(max_sync_ev[bb], ev)
            max_sync_ed[ba] = max(max_sync_ed[ba], ed)
            max_sync_ed[bb] = max(max_sync_ed[bb], ed)

    candidate_branches = [
        ("MDA5", "MDA5"),
        ("cGAS", "cGAMP syn."),
        ("GapJunc", "Gap junctions"),
        ("IFNAR", "IFNAR"),
        ("IFNLR", "IFNLR"),
        ("ISGF3", "ISGF3"),
        ("IRF1", "IRF1"),
        ("ADAR1", "ADAR1"),
        ("ZBP1", "ZBP1"),
        ("MLKL", "MLKL"),
        ("dMac", "Macrophages"),
        ("dNK", "NK cells"),
    ]
    active_branches = [
        (bc, bl) for bc, bl in candidate_branches
        if max_sync_ev[bc] >= 0.02 or max_sync_ed[bc] >= 25.0
    ]
    if len(active_branches) < 6:
        active_branches = candidate_branches[:10]

    n_act = len(active_branches)
    mat_w = 94.8
    cell_s = mat_w / n_act
    bx1 = 292.0
    bx2 = 399.0
    by0 = 42.0

    c.text(244.0, 18.0, "B", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    c.text(0.5 * (bx1 + bx2 + mat_w), 17.5, "Double-knockout epistasis", size=9.4, fill=C_TEXT_PRI, weight="bold", anchor="middle")
    c.els.append(
        f'<text x="{bx1 + 0.5 * mat_w:.2f}" y="{by0 - 6.0:.2f}" font-family=\'{FONT_STACK}\' '
        f'font-size="7.80" fill="{C_TEXT_PRI}" text-anchor="middle" font-weight="bold">'
        f'Virion AUC (Δlog<tspan font-size="5.6" dy="1.8">10</tspan>'
        f'<tspan dy="-1.8" dx="2.0">V)</tspan></text>'
    )
    c.text(bx2 + 0.5 * mat_w, by0 - 6.0, "Cell deaths (Δdeaths)", size=7.8, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    lbl_fs = 6.6 if n_act <= 10 else 6.2
    for m_idx, (bx_m, metric_key, vmax_m, ticks_m, cb_title) in enumerate([
        (bx1, "eps_log10_v", 1.0, [(0.0, "−1.0"), (0.5, "0"), (1.0, "+1.0")], "Viral epistasis"),
        (bx2, "eps_deaths", 250.0, [(0.0, "−250"), (0.5, "0"), (1.0, "+250")], "Death epistasis"),
    ]):
        for i, (bi, lbl_i) in enumerate(active_branches):
            if m_idx == 0:
                c.text(bx1 - 3.5, by0 + (i + 0.70) * cell_s, lbl_i, size=lbl_fs, fill=C_TEXT_PRI, anchor="end")
            for j, (bj, _) in enumerate(active_branches):
                rx = bx_m + j * cell_s
                ry = by0 + i * cell_s
                if i == j:
                    c.rect(rx, ry, cell_s, cell_s, fill="#EAECEF", stroke=C_GRID, sw=0.25)
                elif (bi, bj) not in epi_lookup:
                    c.rect(rx, ry, cell_s, cell_s, fill="#F7F8FA", stroke=C_GRID, sw=0.20)
                else:
                    val_e = sfloat(epi_lookup[(bi, bj)].get(metric_key), 0.0)
                    u = 0.5 + 0.5 * max(-1.0, min(1.0, val_e / vmax_m))
                    c.rect(rx, ry, cell_s, cell_s, fill=interp_palette(CMAP_DIV_PRCC, u), stroke=C_GRID, sw=0.22)
        c.rect(bx_m, by0, mat_w, mat_w, fill="none", stroke=C_INK, sw=SW_AXIS)
        for j, (_, lbl_j) in enumerate(active_branches):
            c.text(bx_m + (j + 0.55) * cell_s, by0 + mat_w + 4.0, lbl_j, size=6.2, fill=C_TEXT_PRI, anchor="end", rotate=-60.0)

        cb_w = 80.0
        cb_x = bx_m + 0.5 * (mat_w - cb_w)
        cb_y = by0 + mat_w + 58.0
        c.colorbar_h(cb_x, cb_y, cb_w, 5.8, CMAP_DIV_PRCC, ticks_m, cb_title)
        c.text(cb_x, cb_y + 23.0, "Antagonism", size=6.2, fill=C_TEXT_PRI, anchor="start")
        c.text(cb_x + cb_w, cb_y + 23.0, "Synergy", size=6.2, fill=C_TEXT_PRI, anchor="end")

    # Panel C: Graded pathway inhibition (CRN seed-paired median + IQR)
    cx0, cy0, cw, ch = 48.0, 304.0, 186.0, 214.0
    c.text(10.0, 286.0, "C", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    c.text(cx0 + 0.5 * cw, 285.5, "Graded pathway inhibition", size=9.4, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    sx_c, sy_c = c.axes_2d(
        cx0, cy0, cw, ch,
        xlim=(0.0, 100.0), ylim=(6.8, 9.45),
        xticks=[(0, "0"), (20, "20"), (40, "40"), (60, "60"), (80, "80"), (100, "100")],
        yticks=[(7.0, ""), (8.0, ""), (9.0, "")],
        xlabel="Pathway inhibition (%)",
        ylabel="Extracellular virion AUC (virion·h)",
        ylabel_offset=29.0, xlabel_offset=23.0,
    )
    _draw_decade_yticks(c, cx0, sy_c, (7, 8, 9))

    graded_specs = [
        ("IRF1", TOL["wine"], "solid", "square", "IRF1"),
        ("IFNAR", TOL["rose"], "4,2", "triangle", "IFNAR"),
        ("cGAS", TOL["indigo"], "solid", "circle", "cGAMP syn."),
        ("ZBP1", TOL["purple"], "2,2", "diamond", "ZBP1"),
        ("MLKL", TOL["teal"], "solid", "triangle", "MLKL"),
        ("ADAR1", TOL["green"], "4,2", "circle", "ADAR1"),
    ]
    for bcode, col, dsh, shp, _ in graded_specs:
        pts: list[tuple[float, float]] = []
        up_pts: list[tuple[float, float]] = []
        lo_pts: list[tuple[float, float]] = []
        for ep in reversed(ALL_ETAS_PCT):
            inh = 100 - ep
            ck = "WT_D55" if ep == 100 else (f"KO_{bcode}_D55" if ep == 0 else f"EFF_{bcode}_{ep:02d}_D55")
            if ck not in agg:
                continue
            vm, vq1, vq3 = paired_scaled_stats(by_cc_seed, agg, ck, "WT_D55", "v_tot_virions_auc")
            ym = min(9.40, max(6.85, math.log10(max(1e6, vm))))
            yq1 = min(9.40, max(6.85, math.log10(max(1e6, vq1))))
            yq3 = min(9.40, max(6.85, math.log10(max(1e6, vq3))))
            pts.append((sx_c(inh), sy_c(ym)))
            up_pts.append((sx_c(inh), sy_c(yq3)))
            lo_pts.append((sx_c(inh), sy_c(yq1)))
        if len(pts) >= 2:
            c.polygon(up_pts + list(reversed(lo_pts)), fill=col, opacity=0.16)
            c.polyline(pts, stroke=col, sw=SW_LINE, dash="" if dsh == "solid" else dsh)
        mk_sz = 1.75 if len(pts) > 8 else 2.2
        for px, py in pts:
            c.marker(px, py, mk_sz, shape=shp, fill=col, stroke=C_BG, sw=0.38)

    ly_c1 = cy0 + ch + 40.0
    ly_c2 = ly_c1 + 13.0
    c_row1_xs = [24.0, 68.0, 120.0, 190.0]
    for k in range(4):
        _, col, dsh, shp, lbl = graded_specs[k]
        lx = c_row1_xs[k]
        c.line(lx, ly_c1 - 2.4, lx + 12.0, ly_c1 - 2.4, stroke=col, sw=SW_LINE, dash="" if dsh == "solid" else dsh)
        c.marker(lx + 6.0, ly_c1 - 2.4, 2.0, shape=shp, fill=col, stroke=C_BG, sw=0.38)
        c.text(lx + 15.0, ly_c1, lbl, size=6.8, fill=C_TEXT_PRI)
    c_row2_xs = [36.0, 92.0]
    for idx2, k in enumerate((4, 5)):
        _, col, dsh, shp, lbl = graded_specs[k]
        lx = c_row2_xs[idx2]
        c.line(lx, ly_c2 - 2.4, lx + 12.0, ly_c2 - 2.4, stroke=col, sw=SW_LINE, dash="" if dsh == "solid" else dsh)
        c.marker(lx + 6.0, ly_c2 - 2.4, 2.0, shape=shp, fill=col, stroke=C_BG, sw=0.38)
        c.text(lx + 15.0, ly_c2, lbl, size=6.8, fill=C_TEXT_PRI)
    lx_iqr = 152.0
    c.rect(lx_iqr, ly_c2 - 5.8, 13.0, 6.8, fill=C_INK, opacity=0.22)
    c.line(lx_iqr, ly_c2 - 2.4, lx_iqr + 13.0, ly_c2 - 2.4, stroke=C_TEXT_PRI, sw=1.2)
    c.text(lx_iqr + 16.5, ly_c2, "Median (IQR)", size=6.8, fill=C_TEXT_PRI)

    # Panel D: Treatment start window (top) and infected-cell Kaplan-Meier survival (bottom)
    dx0, dy0, dw, dh_top = 298.0, 308.0, 196.0, 64.0
    c.text(254.0, 286.0, "D", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    c.text(dx0 + 0.5 * dw, 285.5, "Treatment timing and infected survival", size=9.4, fill=C_TEXT_PRI, weight="bold", anchor="middle")
    c.text(dx0 + 0.5 * dw, dy0 - 5.0, "Treatment start window", size=7.8, fill=C_TEXT_PRI, anchor="middle", weight="bold")

    sx_d1, sy_d1 = c.axes_2d(
        dx0, dy0, dw, dh_top,
        xlim=(0.0, 72.0), ylim=(6.8, 9.35),
        xticks=[(0, "0"), (12, "12"), (24, "24"), (36, "36"), (48, "48"), (60, "60"), (72, "72")],
        yticks=[(7.0, ""), (8.0, ""), (9.0, "")],
        xlabel="Treatment start time (h)", ylabel="",
        ylabel_offset=29.0, xlabel_offset=21.5,
    )
    _draw_decade_yticks(c, dx0, sy_d1, (7, 8, 9))
    c.text(dx0 - 34.5, dy0 + 0.5 * dh_top, "Extracellular virion", size=FS_LABEL, fill=C_TEXT_PRI, weight="bold", anchor="middle", rotate=-90.0)
    c.text(dx0 - 25.0, dy0 + 0.5 * dh_top, "AUC (virion·h)", size=FS_LABEL, fill=C_TEXT_PRI, weight="bold", anchor="middle", rotate=-90.0)
    if "WT_D55" in agg:
        wt_lv = math.log10(max(1e6, wt_v))
        c.line(sx_d1(0), sy_d1(wt_lv), sx_d1(72), sy_d1(wt_lv), stroke=C_INK, sw=0.85, dash="3.2,2.2")

    rx_specs = [
        ("Rx_JAKi_98", TOL["wine"], "solid", "square", "JAK inhibitor (98%)"),
        ("Rx_JAKi_80", TOL["rose"], "4,2", "circle", "JAK inhibitor (80%)"),
        ("Rx_RIPK3i_90", TOL["teal"], "solid", "triangle", "RIPK3 inhibitor (90%)"),
    ]
    for rcode, col, dsh, shp, _ in rx_specs:
        pts_d1: list[tuple[float, float]] = []
        up_d1: list[tuple[float, float]] = []
        lo_d1: list[tuple[float, float]] = []
        for ts in (0, 12, 24, 36, 48, 60, 72):
            ck = f"{rcode}_t{ts:02d}h_D55"
            if ck in agg:
                vm, vq1, vq3 = paired_scaled_stats(by_cc_seed, agg, ck, "WT_D55", "v_tot_virions_auc")
                pts_d1.append((sx_d1(ts), sy_d1(min(9.30, max(6.85, math.log10(max(1e6, vm)))))))
                up_d1.append((sx_d1(ts), sy_d1(min(9.30, max(6.85, math.log10(max(1e6, vq3)))))))
                lo_d1.append((sx_d1(ts), sy_d1(min(9.30, max(6.85, math.log10(max(1e6, vq1)))))))
        if len(pts_d1) >= 2:
            c.polygon(up_d1 + list(reversed(lo_d1)), fill=col, opacity=0.14)
            c.polyline(pts_d1, stroke=col, sw=SW_LINE, dash="" if dsh == "solid" else dsh)
        for px, py in pts_d1:
            c.marker(px, py, 2.1, shape=shp, fill=col, stroke=C_BG, sw=0.38)

    ly_d1a = dy0 + dh_top + 33.0
    ly_d1b = ly_d1a + 12.0
    d1_grid = [
        (302.0, ly_d1a, rx_specs[0]),
        (404.0, ly_d1a, rx_specs[1]),
        (302.0, ly_d1b, rx_specs[2]),
    ]
    for lx, ly, (_, col, dsh, shp, lbl) in d1_grid:
        c.line(lx, ly - 2.4, lx + 11.5, ly - 2.4, stroke=col, sw=SW_LINE, dash="" if dsh == "solid" else dsh)
        c.marker(lx + 5.75, ly - 2.4, 1.9, shape=shp, fill=col, stroke=C_BG, sw=0.35)
        c.text(lx + 14.5, ly, lbl, size=6.6, fill=C_TEXT_PRI)
    c.line(404.0, ly_d1b - 2.4, 415.5, ly_d1b - 2.4, stroke=C_INK, sw=0.85, dash="3.2,2.2")
    c.text(418.5, ly_d1b, "Wild type", size=6.6, fill=C_TEXT_PRI)

    dy2 = 444.0
    dh_bot = 74.0
    c.text(dx0 + 0.5 * dw, dy2 - 5.0, "Infected cell survival", size=7.8, fill=C_TEXT_PRI, anchor="middle", weight="bold")
    sx_d2, sy_d2 = c.axes_2d(
        dx0, dy2, dw, dh_bot,
        xlim=(0.0, 120.0), ylim=(0.0, 105.0),
        xticks=[(0, "0"), (24, "24"), (48, "48"), (72, "72"), (96, "96"), (120, "120")],
        yticks=[(0, "0"), (50, "50"), (100, "100")],
        xlabel="Time after infection (h)",
        ylabel="Infected survival (%)",
        ylabel_offset=29.0, xlabel_offset=23.0,
    )
    km_specs = [
        ("KO_ISGF3_D55", TOL["rose"], "2,2", "ISGF3 KO"),
        ("KO_ADAR1_D55", TOL["wine"], "4,2", "ADAR1 KO"),
        ("WT_D55", TOL["indigo"], "solid", "Wild type"),
        ("KO_MLKL_D55", TOL["teal"], "solid", "MLKL KO"),
        ("KO_ZBP1_D55", TOL["purple"], "4,1.5", "ZBP1 KO"),
    ]
    for kcode, col, dsh, _ in km_specs:
        if kcode not in km_steps:
            continue
        kinfo = km_steps[kcode]
        raw_steps: Sequence[tuple[float, float]] = kinfo["steps"]  # type: ignore[assignment]
        px_steps = [(sx_d2(t), sy_d2(s)) for t, s in raw_steps]
        _draw_svg_step_path(
            c,
            px_steps,
            stroke=col,
            sw=SW_EMPH if kcode in ("WT_D55", "KO_MLKL_D55") else SW_LINE,
            dash="" if dsh == "solid" else dsh,
        )
        if bool(kinfo["truncated"]) and sfloat(kinfo.get("s_cut"), 0.0) > 2.0:
            tx = sx_d2(sfloat(kinfo.get("t_cut"), 120.0))
            ty = sy_d2(sfloat(kinfo.get("s_cut"), 0.0))
            c.line(tx, ty - 3.3, tx, ty + 3.3, stroke=C_BG, sw=2.0)
            c.line(tx, ty - 3.0, tx, ty + 3.0, stroke=C_INK, sw=1.1)

    d2_r1_xs = [292.0, 358.0, 428.0]
    for k in range(3):
        _, col, dsh, lbl = km_specs[k]
        lx = d2_r1_xs[k]
        c.line(lx, ly_c1 - 2.4, lx + 12.0, ly_c1 - 2.4, stroke=col, sw=SW_LINE, dash="" if dsh == "solid" else dsh)
        c.text(lx + 15.0, ly_c1, lbl, size=6.8, fill=C_TEXT_PRI)
    d2_r2_xs = [292.0, 358.0]
    for idx2, k in enumerate((3, 4)):
        _, col, dsh, lbl = km_specs[k]
        lx = d2_r2_xs[idx2]
        c.line(lx, ly_c2 - 2.4, lx + 12.0, ly_c2 - 2.4, stroke=col, sw=SW_LINE, dash="" if dsh == "solid" else dsh)
        c.text(lx + 15.0, ly_c2, lbl, size=6.8, fill=C_TEXT_PRI)

    return c.export(out_stem)


# ── Supplementary Figure S12: Graded Inhibition Across All 25 Branches (fig_s4) ─
def render_fig_s4_graded_efficiency_25branches(
    agg: Mapping[str, SnakeRow],
    out_stem: Path,
    seed_rows: Sequence[SnakeRow] | None = None,
) -> tuple[Path, Path, Path]:
    c = SvgCanvas(DOUBLE_W_PT, 502.0)

    x_pad, y_top = 40.0, 20.0
    col_w, row_h = 87.5, 90.0
    pw, ph = 72.0, 64.0

    wt_d = max(1.0, sfloat(agg.get("WT_D55", {}).get("n_deaths_median"), 170.0))
    wt_v = max(1.0, sfloat(agg.get("WT_D55", {}).get("v_tot_virions_auc_median"), 3.84e7))

    by_cc_seed = build_seed_lookup(seed_rows) if seed_rows else {}
    wt_seeds = by_cc_seed.get("WT_D55", {})

    d_yticks = [
        (0.0, "0"),
        (math.log10(11.0), "10"),
        (math.log10(101.0), '10<tspan font-size="5.0" dy="-2.0">2</tspan>'),
        (math.log10(1001.0), '10<tspan font-size="5.0" dy="-2.0">3</tspan>'),
    ]
    v_yticks = [(-1.0, "0.1"), (0.0, "1"), (1.0, "10"), (2.0, "100")]

    for idx, (bcode, _, blbl) in enumerate(BRANCHES_25):
        r_i, c_i = divmod(idx, 5)
        x0 = x_pad + c_i * col_w
        y0 = y_top + r_i * row_h

        disp = S4_BRANCH_DISPLAY.get(bcode, blbl)
        c.text(x0 + 0.5 * pw, y0 - 5.2, disp, size=7.6, fill=C_TEXT_PRI, weight="bold", anchor="middle")

        sx, sy_d = c.axes_2d(
            x0, y0, pw, ph,
            xlim=(0.0, 100.0), ylim=(0.0, 3.45),
            xticks=[(0, "0"), (50, "50"), (100, "100")] if r_i == 4 else [(0, ""), (50, ""), (100, "")],
            yticks=[(yv, "") for yv, _ in d_yticks],
            xlabel="", ylabel="",
            xgrid=True, ygrid=True,
        )
        if c_i == 0:
            c.line(x0, y0, x0, y0 + ph, stroke=TOL["indigo"], sw=SW_AXIS)
            for yv, ylbl_svg in d_yticks:
                py_l = sy_d(yv)
                c.line(x0 - 2.6, py_l, x0, py_l, stroke=TOL["indigo"], sw=SW_TICK)
                c.els.append(
                    f'<text x="{x0 - 4.5:.2f}" y="{py_l + 2.4:.2f}" font-family=\'{FONT_STACK}\' '
                    f'font-size="6.8" fill="{TOL["indigo"]}" text-anchor="end">{ylbl_svg}</text>'
                )

        def sy_v(lv: float, _y0: float = y0, _ph: float = ph) -> float:
            clamped = max(-1.0, min(2.0, lv))
            return _y0 + _ph - ((clamped + 1.0) / 3.0) * _ph

        if c_i == 4:
            xr = x0 + pw
            c.line(xr, y0, xr, y0 + ph, stroke=TOL["wine"], sw=SW_AXIS)
            for lv, lbl_r in v_yticks:
                yr = sy_v(lv)
                c.line(xr, yr, xr + 2.6, yr, stroke=TOL["wine"], sw=SW_TICK)
                c.text(xr + 4.4, yr + 2.4, lbl_r, size=6.8, fill=TOL["wine"], anchor="start")

        raw_pts: list[tuple[int, float, float]] = []
        for ep in reversed(ALL_ETAS_PCT):
            inh = 100 - ep
            ck = "WT_D55" if ep == 100 else (f"KO_{bcode}_D55" if ep == 0 else f"EFF_{bcode}_{ep:02d}_D55")
            if ck not in agg:
                continue
            sub_s = by_cc_seed.get(ck, {})
            shared = sorted(set(sub_s.keys()) & set(wt_seeds.keys())) if wt_seeds else []
            if shared:
                d_rats = [sfloat(sub_s[s].get("n_deaths")) / max(1.0, sfloat(wt_seeds[s].get("n_deaths"))) for s in shared]
                v_rats = [sfloat(sub_s[s].get("v_tot_virions_auc")) / max(1.0, sfloat(wt_seeds[s].get("v_tot_virions_auc"))) for s in shared]
                d_eff = max(0.0, wt_d * summary_stats(d_rats)["median"])
                v_rel = max(1e-3, summary_stats(v_rats)["median"])
            else:
                rec = agg[ck]
                d_eff = max(0.0, sfloat(rec.get("n_deaths_median"), 0.0))
                v_rel = max(1e-3, sfloat(rec.get("v_tot_virions_auc_median"), wt_v) / wt_v)
            raw_pts.append((inh, d_eff, v_rel))

        pts_d = [(sx(inh), sy_d(min(3.40, math.log10(1.0 + dv)))) for inh, dv, _ in raw_pts]
        pts_v = [(sx(inh), sy_v(math.log10(vr))) for inh, _, vr in raw_pts]

        if len(pts_d) >= 2:
            c.polyline(pts_d, stroke=TOL["indigo"], sw=1.20)
            c.polyline(pts_v, stroke=TOL["wine"], sw=1.15, dash="3.0,1.8")
        for px, py in pts_d:
            c.marker(px, py, 1.35, shape="circle", fill=TOL["indigo"], stroke=C_BG, sw=0.30)
        for px, py in pts_v:
            c.marker(px, py, 1.35, shape="triangle", fill=TOL["wine"], stroke=C_BG, sw=0.30)

    grid_cy = y_top + 0.5 * (4 * row_h + ph)
    grid_cx = x_pad + 0.5 * (4 * col_w + pw)
    c.text(12.5, grid_cy, "Plaque deaths", size=FS_LABEL, fill=TOL["indigo"], weight="bold", anchor="middle", rotate=-90.0)
    c.text(493.5, grid_cy, "Relative virion AUC", size=FS_LABEL, fill=TOL["wine"], weight="bold", anchor="middle", rotate=-90.0)
    c.text(grid_cx, y_top + 4 * row_h + ph + 24.5, "Pathway inhibition (%)", size=FS_LABEL, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    ly = 490.0
    c.line(156.0, ly - 2.6, 172.0, ly - 2.6, stroke=TOL["indigo"], sw=1.35)
    c.marker(164.0, ly - 2.6, 2.0, shape="circle", fill=TOL["indigo"], stroke=C_BG, sw=0.4)
    c.text(176.5, ly, "Plaque deaths", size=7.6, fill=C_TEXT_PRI)

    c.line(256.0, ly - 2.6, 272.0, ly - 2.6, stroke=TOL["wine"], sw=1.30, dash="3.0,1.8")
    c.marker(264.0, ly - 2.6, 2.0, shape="triangle", fill=TOL["wine"], stroke=C_BG, sw=0.4)
    c.text(276.5, ly, "Relative virion AUC", size=7.6, fill=C_TEXT_PRI)

    return c.export(out_stem)


# ── Supplementary Figure S13: Synergy Surfaces & Chronotherapy (fig_s5) ──────
def render_fig_s5_synergy_surfaces_and_timing(
    agg: Mapping[str, SnakeRow],
    out_stem: Path,
    seed_rows: Sequence[SnakeRow] | None = None,
) -> tuple[Path, Path, Path]:
    c = SvgCanvas(DOUBLE_W_PT, 568.0)
    by_cc_seed = build_seed_lookup(seed_rows) if seed_rows else {}

    etas_inh = [1.0, 0.8, 0.6, 0.4, 0.2, 0.0]

    # Top row: Panels A & B (6x6 synergy surfaces) and Panel C (CASP8 x MLKL death switch)
    y_top = 30.0
    cs = 16.0
    mw = 6 * cs

    heatmap_specs = [
        (
            "A", 10.0, 38.0, "ISGF3", "IRF1", "D55", "v_tot_virions_auc_median", True,
            CMAP_SEQ_WINE_CLEAN, "ISGF3 × IRF1", "ISGF3 inhibition (%)", "IRF1 inhibition (%)",
            7.5, 9.6, [(0.0, "7.5"), ((8.5 - 7.5) / 2.1, "8.5"), ((9.5 - 7.5) / 2.1, "9.5")],
            'log<tspan font-size="4.4" dy="1.3">10</tspan><tspan dy="-1.3" dx="1.5">AUC</tspan>',
        ),
        (
            "B", 174.0, 202.0, "IFNLR", "GapJunc", "D55", "n_deaths_median", False,
            CMAP_SEQ_INDIGO_CLEAN, "IFNLR × Gap junctions", "IFNLR inhibition (%)", "Gap junctions inhibition (%)",
            0.0, 460.0, [(0.0, "0"), (0.5, "230"), (1.0, "460")],
            "Deaths",
        ),
    ]

    for (
        let, lx_let, x0, ba, bb, dtag, mkey_med, is_log10,
        cmap, title, y_lbl, x_lbl, vmin, vmax, cb_ticks, cb_hdr_svg,
    ) in heatmap_specs:
        c.text(lx_let, 18.0, let, size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
        c.text(x0 + 0.5 * mw, 17.5, title, size=8.8, fill=C_TEXT_PRI, weight="bold", anchor="middle")

        for ia, ea in enumerate(etas_inh):
            ry = y_top + (5 - ia) * cs
            inh_a = int(round(100.0 * (1.0 - ea)))
            c.text(x0 - 3.2, ry + 10.2, f"{inh_a}", size=6.5, fill=C_INK, anchor="end")
            for ib, eb in enumerate(etas_inh):
                rx = x0 + ib * cs
                rec = lookup_pair_cond_800(agg, ba, ea, bb, eb, dtag, allow_edge_interp=False)
                v: float | None = None
                if rec is not None and math.isfinite(sfloat(rec.get(mkey_med))):
                    med_v = sfloat(rec.get(mkey_med))
                    v = math.log10(max(1.0, med_v)) if is_log10 else max(0.0, med_v)

                if v is None:
                    c.rect(rx, ry, cs, cs, fill="#F2F3F5", stroke="#D6D9DF", sw=0.35)
                    c.text(rx + 0.5 * cs, ry + 10.2, "·", size=7.0, fill="#9AA0AA", anchor="middle")
                else:
                    u = (v - vmin) / max(1e-9, vmax - vmin)
                    u = max(0.0, min(1.0, u))
                    c.rect(rx, ry, cs, cs, fill=interp_palette(cmap, u), stroke=C_GRID, sw=0.35)
                    txt_col = "#FFFFFF" if u > 0.56 else C_TEXT_PRI
                    lbl_cell = f"{v:.2f}" if is_log10 else f"{int(round(v))}"
                    c.text(rx + 0.5 * cs, ry + 10.0, lbl_cell, size=5.5, fill=txt_col, anchor="middle")

                if ia == 0:
                    inh_b = int(round(100.0 * (1.0 - eb)))
                    c.text(rx + 0.5 * cs, y_top + mw + 9.5, f"{inh_b}", size=6.5, fill=C_INK, anchor="middle")

        c.rect(x0, y_top, mw, mw, fill="none", stroke=C_INK, sw=SW_AXIS)
        c.text(x0 + 0.5 * mw, y_top + mw + 21.0, x_lbl, size=7.6, fill=C_TEXT_PRI, weight="bold", anchor="middle")
        c.text(x0 - 21.5, y_top + 0.5 * mw, y_lbl, size=7.6, fill=C_TEXT_PRI, weight="bold", anchor="middle", rotate=-90.0)

        cb_x = x0 + mw + 4.5
        cb_w = 5.0
        n_cb = 36
        for k_cb in range(n_cb):
            uc = (k_cb + 0.5) / n_cb
            cy_cb = y_top + mw - (k_cb + 1) * (mw / n_cb)
            c.rect(cb_x, cy_cb, cb_w, mw / n_cb + 0.25, fill=interp_palette(cmap, uc))
        c.rect(cb_x, y_top, cb_w, mw, fill="none", stroke=C_INK, sw=0.55)
        for uf, lbl_t in cb_ticks:
            py_cb = y_top + mw - uf * mw
            c.line(cb_x + cb_w, py_cb, cb_x + cb_w + 2.0, py_cb, stroke=C_INK, sw=0.55)
            c.text(cb_x + cb_w + 3.2, py_cb + 2.1, lbl_t, size=6.0, fill=C_INK)
        c.els.append(
            f'<text x="{cb_x + 0.5 * cb_w + 5.5:.2f}" y="{y_top - 4.5:.2f}" font-family=\'{FONT_STACK}\' '
            f'font-size="5.90" fill="{C_TEXT_PRI}" text-anchor="middle" font-weight="bold">{cb_hdr_svg}</text>'
        )

    cx0, cy0, cw, ch = 374.0, y_top, 122.0, mw
    c.text(340.0, 18.0, "C", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    c.text(cx0 + 0.5 * cw, 17.5, "CASP8 × MLKL death switch", size=8.8, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    c_yticks = [
        (0.0, "0"),
        (math.log10(11.0), "10"),
        (math.log10(101.0), "100"),
        (math.log10(301.0), "300"),
    ]
    sx_c, sy_c = c.axes_2d(
        cx0, cy0, cw, ch,
        xlim=(0.0, 100.0), ylim=(0.0, 2.52),
        xticks=[(0, "0"), (20, "20"), (40, "40"), (60, "60"), (80, "80"), (100, "100")],
        yticks=c_yticks,
        xlabel="", ylabel="",
        ylabel_offset=24.0, xlabel_offset=21.0,
    )
    c.text(cx0 + 0.5 * cw, cy0 + ch + 21.0, "MLKL efficiency (%)", size=7.6, fill=C_TEXT_PRI, weight="bold", anchor="middle")
    c.text(cx0 - 24.5, cy0 + 0.5 * ch, "Plaque deaths", size=7.6, fill=C_TEXT_PRI, weight="bold", anchor="middle", rotate=-90.0)

    def _raw_quantiles(cc_key: str, col_nm: str) -> tuple[float, float, float]:
        if cc_key not in agg:
            return (math.nan, math.nan, math.nan)
        rc = agg[cc_key]
        return (
            max(0.0, sfloat(rc.get(f"{col_nm}_median"), 0.0)),
            max(0.0, sfloat(rc.get(f"{col_nm}_q25"), 0.0)),
            max(0.0, sfloat(rc.get(f"{col_nm}_q75"), 0.0)),
        )

    for col_nm, col_hex, shp in (("n_necroptosis", TOL["indigo"], "circle"), ("n_apoptosis", TOL["teal"], "square")):
        pts_100: list[tuple[float, float]] = []
        up_100: list[tuple[float, float]] = []
        lo_100: list[tuple[float, float]] = []
        for ep in ALL_ETAS_PCT:
            ck = "WT_D55" if ep == 100 else (f"KO_MLKL_D55" if ep == 0 else f"EFF_MLKL_{ep:02d}_D55")
            if ck not in agg:
                continue
            if col_nm == "n_necroptosis":
                m_v, q1_v, q3_v = paired_scaled_stats(by_cc_seed, agg, ck, "WT_D55", col_nm)
                m_v, q1_v, q3_v = max(0.0, m_v), max(0.0, q1_v), max(0.0, q3_v)
            else:
                if ck == "EFF_MLKL_15_D55" and "KO_MLKL_D55" in agg:
                    m_v, q1_v, q3_v = paired_scaled_stats(by_cc_seed, agg, ck, "KO_MLKL_D55", col_nm)
                else:
                    m_v, q1_v, q3_v = _raw_quantiles(ck, col_nm)
            pts_100.append((sx_c(ep), sy_c(min(2.50, math.log10(1.0 + m_v)))))
            up_100.append((sx_c(ep), sy_c(min(2.50, math.log10(1.0 + q3_v)))))
            lo_100.append((sx_c(ep), sy_c(min(2.50, math.log10(1.0 + q1_v)))))
        if len(pts_100) >= 2:
            c.polygon(up_100 + list(reversed(lo_100)), fill=col_hex, opacity=0.18)
            c.polyline(pts_100, stroke=col_hex, sw=SW_LINE)
        for px, py in pts_100:
            c.marker(px, py, 1.45, shape=shp, fill=col_hex, stroke=C_BG, sw=0.32)

    for col_nm, col_hex, shp in (("n_necroptosis", TOL["indigo"], "circle"), ("n_apoptosis", TOL["teal"], "square")):
        pts_0_lo: list[tuple[float, float]] = []
        pts_0_hi: list[tuple[float, float]] = []
        for ep in (0, 20, 40, 60, 80, 100):
            rec = lookup_pair_cond_800(agg, "CASP8", 0.0, "MLKL", ep / 100.0, "D55", allow_edge_interp=False)
            if rec is None:
                continue
            cc_k = str(rec.get("cond_code", ""))
            m_v, q1_v, q3_v = _raw_quantiles(cc_k, col_nm)
            px = sx_c(ep)
            py = sy_c(min(2.50, math.log10(1.0 + m_v)))
            py1 = sy_c(min(2.50, math.log10(1.0 + q1_v)))
            py3 = sy_c(min(2.50, math.log10(1.0 + q3_v)))
            if abs(py3 - py1) > 1.0:
                c.line(px, py3, px, py1, stroke=col_hex, sw=0.75)
            if col_nm == "n_necroptosis" and ep >= 80:
                pts_0_hi.append((px, py))
            else:
                pts_0_lo.append((px, py))
        for seg in (pts_0_lo, pts_0_hi):
            if len(seg) >= 2:
                c.polyline(seg, stroke=col_hex, sw=1.10, dash="3.0,2.0")
        for px, py in pts_0_lo + pts_0_hi:
            c.marker(px, py, 1.85, shape=shp, fill=C_BG, stroke=col_hex, sw=0.80)

    ly_c1, ly_c2 = 163.0, 174.5
    c_leg = [
        (324.0, ly_c1, TOL["indigo"], "", TOL["indigo"], "circle", "Necroptosis (CASP8 100%)"),
        (324.0, ly_c2, TOL["indigo"], "3.0,2.0", C_BG, "circle", "Necroptosis (CASP8 0%)"),
        (417.0, ly_c1, TOL["teal"], "", TOL["teal"], "square", "Apoptosis (CASP8 100%)"),
        (417.0, ly_c2, TOL["teal"], "3.0,2.0", C_BG, "square", "Apoptosis (CASP8 0%)"),
    ]
    for lx, ly, scol, dsh, mfill, shp, txt in c_leg:
        c.line(lx, ly - 2.2, lx + 9.0, ly - 2.2, stroke=scol, sw=1.1, dash=dsh)
        c.marker(lx + 4.5, ly - 2.2, 1.60, shape=shp, fill=mfill, stroke=C_BG if mfill != C_BG else scol, sw=0.45 if mfill != C_BG else 0.75)
        c.text(lx + 11.2, ly, txt, size=5.65, fill=C_TEXT_PRI)

    # Middle row: Panel D (1,000 FFU leukocyte subfunction knockouts)
    dx0, dy0, dw, dh = 48.0, 206.0, 448.0, 96.0
    c.text(10.0, 193.0, "D", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    c.text(dx0 + 0.5 * dw, 192.5, "Leukocyte subfunction knockouts", size=9.2, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    imm_kos = [
        ("KO_dNeu_D1000", "Neutrophils", "KO"),
        ("KO_NETosis_D1000", "NETosis", "KO"),
        ("KO_dMac_D1000", "Macrophages", "KO"),
        ("KO_Effero_D1000", "Efferocytosis", "KO"),
        ("KO_Mac_TNF_D1000", "Mac TNF", "KO"),
        ("KO_dNK_D1000", "NK cells", "KO"),
        ("KO_NK_GzmB_D1000", "NK GzmB", "KO"),
        ("KO_NK_IFNg_D1000", "NK IFN-γ", "KO"),
        ("dAll_Immune_D1000", "No", "leukocytes"),
    ]

    wt1k_seeds = by_cc_seed.get("WT_D1000", {})
    has_phago = (
        any(math.isfinite(sfloat(r.get("n_phago_cleared"))) for r in wt1k_seeds.values())
        or math.isfinite(sfloat(agg.get("WT_D1000", {}).get("n_phago_cleared_median")))
    )
    phago_col = "n_phago_cleared" if has_phago else "n_cleared_corpses"

    sx_d, sy_d = c.axes_2d(
        dx0, dy0, dw, dh,
        xlim=(-0.5, len(imm_kos) - 0.5), ylim=(0.0, 162.0),
        xticks=[(i, "") for i in range(len(imm_kos))],
        yticks=[(0, "0"), (50, "50"), (100, "100"), (150, "150")],
        xlabel="", ylabel="Relative to wild type (%)",
        ylabel_offset=29.0, xgrid=False, ygrid=True,
    )
    c.line(dx0, sy_d(100.0), dx0 + dw, sy_d(100.0), stroke=C_INK, sw=0.85, dash="3.2,2.2")

    d_outcomes = [
        ("n_deaths", TOL["indigo"], "Plaque deaths"),
        (phago_col, TOL["teal"], "Active phagocytosis"),
        ("peak_max_tnf", TOL["purple"], "Peak TNF"),
        ("v_tot_virions_auc", TOL["wine"], "Extracellular virion AUC"),
    ]
    bw = 7.6
    offsets = (-1.5 * bw, -0.5 * bw, 0.5 * bw, 1.5 * bw)

    for i, (ck, l1, l2) in enumerate(imm_kos):
        cx_i = sx_d(i)
        c.text(cx_i, dy0 + dh + 10.5, l1, size=6.7, fill=C_TEXT_PRI, anchor="middle")
        c.text(cx_i, dy0 + dh + 18.8, l2, size=6.7, fill=C_TEXT_PRI, anchor="middle")
        if ck not in agg:
            continue
        for dx_b, (mcol, bhex, _) in zip(offsets, d_outcomes):
            use_col = mcol
            if mcol == "n_phago_cleared":
                st_try = paired_ratio_stats(by_cc_seed, ck, "WT_D1000", "n_phago_cleared")
                if st_try["n"] < 1.0 and not (
                    math.isfinite(sfloat(agg[ck].get("n_phago_cleared_median")))
                    and math.isfinite(sfloat(agg.get("WT_D1000", {}).get("n_phago_cleared_median")))
                ):
                    use_col = "n_cleared_corpses"
            st_r = paired_ratio_stats(by_cc_seed, ck, "WT_D1000", use_col)
            if st_r["n"] >= 1.0 and math.isfinite(st_r["median"]):
                med_p = 100.0 * st_r["median"]
                q25_p = 100.0 * st_r["q25"]
                q75_p = 100.0 * st_r["q75"]
            else:
                wt_m = max(1e-9, sfloat(agg.get("WT_D1000", {}).get(f"{use_col}_median"), 1.0))
                med_p = 100.0 * max(0.0, sfloat(agg[ck].get(f"{use_col}_median"), 0.0)) / wt_m
                q25_p = 100.0 * max(0.0, sfloat(agg[ck].get(f"{use_col}_q25"), 0.0)) / wt_m
                q75_p = 100.0 * max(0.0, sfloat(agg[ck].get(f"{use_col}_q75"), 0.0)) / wt_m

            vh = max(0.0, min(160.0, med_p))
            by_top = sy_d(vh)
            bx_left = cx_i + dx_b - 0.5 * bw
            if vh > 0.3:
                c.rect(bx_left, by_top, bw, dy0 + dh - by_top, fill=bhex, stroke=C_INK, sw=0.40)
            ylo = sy_d(max(0.0, min(160.0, q25_p)))
            yhi = sy_d(max(0.0, min(160.0, q75_p)))
            if abs(ylo - yhi) > 0.6:
                c.line(cx_i + dx_b, yhi, cx_i + dx_b, ylo, stroke=C_TEXT_PRI, sw=0.65)
                c.line(cx_i + dx_b - 1.8, yhi, cx_i + dx_b + 1.8, yhi, stroke=C_TEXT_PRI, sw=0.65)
                c.line(cx_i + dx_b - 1.8, ylo, cx_i + dx_b + 1.8, ylo, stroke=C_TEXT_PRI, sw=0.65)

    ly_d = 342.0
    d_leg_xs = [44.0, 122.0, 224.0, 290.0]
    for lx, (_, bhex, lbl_o) in zip(d_leg_xs, d_outcomes):
        c.rect(lx, ly_d - 5.4, 6.8, 5.4, fill=bhex, stroke=C_INK, sw=0.40)
        c.text(lx + 9.2, ly_d - 0.4, lbl_o, size=6.8, fill=C_TEXT_PRI)
    c.line(398.0, ly_d - 2.7, 410.0, ly_d - 2.7, stroke=C_INK, sw=0.85, dash="3.2,2.2")
    c.text(413.0, ly_d - 0.4, "Wild type", size=6.8, fill=C_TEXT_PRI)
    c.line(456.0, ly_d - 6.0, 456.0, ly_d - 0.2, stroke=C_TEXT_PRI, sw=0.75)
    c.line(454.0, ly_d - 6.0, 458.0, ly_d - 6.0, stroke=C_TEXT_PRI, sw=0.75)
    c.line(454.0, ly_d - 0.2, 458.0, ly_d - 0.2, stroke=C_TEXT_PRI, sw=0.75)
    c.text(461.0, ly_d - 0.4, "Median (IQR)", size=6.8, fill=C_TEXT_PRI)

    # Bottom row: Panels E & F (high-dose 1,000 FFU treatment timing)
    ey0 = 378.0
    eh = 114.0
    ex0, ew = 48.0, 194.0
    fx0, fw = 302.0, 194.0

    c.text(10.0, 364.0, "E", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    c.text(ex0 + 0.5 * ew, 363.5, "Treatment timing: plaque deaths", size=9.0, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    c.text(254.0, 364.0, "F", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    c.text(fx0 + 0.5 * fw, 363.5, "Treatment timing: virion AUC", size=9.0, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    chrono_specs = [
        ("Rx_JAKi_98", TOL["wine"], "solid", "square", TOL["wine"], "JAK inhibitor (98%)", 0.0),
        ("Rx_JAKi_80", TOL["rose"], "4,2", "circle", TOL["rose"], "JAK inhibitor (80%)", 0.0),
        ("Rx_RIPK3i_90", TOL["teal"], "solid", "triangle", TOL["teal"], "RIPK3 inhibitor (90%)", 0.0),
        ("Rx_IFNL_bolus", TOL["indigo"], "solid", "diamond", TOL["indigo"], "Pegylated IFN-III", -0.8),
        ("Rx_antiTNF_90", TOL["green"], "3.5,2.0", "circle", C_BG, "TNF-α blockade (90%)", 0.0),
        ("Rx_PAD4i_90", TOL["purple"], "1.5,1.7", "hexagon", C_BG, "PAD4 inhibitor (90%)", 0.8),
    ]

    e_q75s = [
        sfloat(agg[f"{rc}_t{ts:02d}h_D1000"].get("n_deaths_q75"))
        for rc, *_ in chrono_specs
        for ts in (0, 12, 24, 36, 48, 60, 72)
        if f"{rc}_t{ts:02d}h_D1000" in agg
    ]
    ymax_e = max(1640.0, math.ceil(max([v for v in e_q75s if math.isfinite(v)] + [1500.0]) / 200.0) * 200.0 + 40.0)

    sx_e, sy_e = c.axes_2d(
        ex0, ey0, ew, eh,
        xlim=(0.0, 72.0), ylim=(0.0, ymax_e),
        xticks=[(0, "0"), (12, "12"), (24, "24"), (36, "36"), (48, "48"), (60, "60"), (72, "72")],
        yticks=[(0, "0"), (400, "400"), (800, "800"), (1200, "1200"), (1600, "1600")],
        xlabel="Treatment start time (h)",
        ylabel="Plaque deaths",
        ylabel_offset=31.0, xlabel_offset=23.0,
    )

    sx_f, sy_f = c.axes_2d(
        fx0, ey0, fw, eh,
        xlim=(0.0, 72.0), ylim=(7.0, 9.40),
        xticks=[(0, "0"), (12, "12"), (24, "24"), (36, "36"), (48, "48"), (60, "60"), (72, "72")],
        yticks=[(7.0, ""), (8.0, ""), (9.0, "")],
        xlabel="Treatment start time (h)",
        ylabel="",
        ylabel_offset=29.0, xlabel_offset=23.0,
    )
    _draw_decade_yticks(c, fx0, sy_f, (7, 8, 9))
    c.text(fx0 - 34.5, ey0 + 0.5 * eh, "Extracellular virion", size=FS_LABEL, fill=C_TEXT_PRI, weight="bold", anchor="middle", rotate=-90.0)
    c.text(fx0 - 25.0, ey0 + 0.5 * eh, "AUC (virion·h)", size=FS_LABEL, fill=C_TEXT_PRI, weight="bold", anchor="middle", rotate=-90.0)

    if "WT_D1000" in agg:
        wtd1k = min(ymax_e, max(0.0, sfloat(agg["WT_D1000"].get("n_deaths_median"), 0.0)))
        wtv1k = min(9.38, max(7.02, math.log10(max(1e6, sfloat(agg["WT_D1000"].get("v_tot_virions_auc_median"), 1e8)))))
        c.line(sx_e(0), sy_e(wtd1k), sx_e(72), sy_e(wtd1k), stroke=C_INK, sw=0.90, dash="3.2,2.2")
        c.line(sx_f(0), sy_f(wtv1k), sx_f(72), sy_f(wtv1k), stroke=C_INK, sw=0.90, dash="3.2,2.2")

    series_geom_e: list[tuple[str, str, str, str, list[tuple[float, float]]]] = []
    series_geom_f: list[tuple[str, str, str, str, list[tuple[float, float]]]] = []

    for rcode, col, dsh, shp, mfill, _, xjit in chrono_specs:
        pts_e: list[tuple[float, float]] = []
        up_e: list[tuple[float, float]] = []
        lo_e: list[tuple[float, float]] = []

        pts_f: list[tuple[float, float]] = []
        up_f: list[tuple[float, float]] = []
        lo_f: list[tuple[float, float]] = []

        for ts in (0, 12, 24, 36, 48, 60, 72):
            ck = f"{rcode}_t{ts:02d}h_D1000"
            if ck not in agg:
                continue
            rc_e = agg[ck]
            dm = sfloat(rc_e.get("n_deaths_median"), 0.0)
            dq1 = sfloat(rc_e.get("n_deaths_q25"), 0.0)
            dq3 = sfloat(rc_e.get("n_deaths_q75"), 0.0)
            vm, vq1, vq3 = paired_scaled_stats(by_cc_seed, agg, ck, "WT_D1000", "v_tot_virions_auc")

            px_e = max(ex0, min(ex0 + ew, sx_e(ts) + xjit))
            pts_e.append((px_e, sy_e(min(ymax_e, max(0.0, dm)))))
            up_e.append((px_e, sy_e(min(ymax_e, max(0.0, dq3)))))
            lo_e.append((px_e, sy_e(min(ymax_e, max(0.0, dq1)))))

            px_f = max(fx0, min(fx0 + fw, sx_f(ts) + xjit))
            pts_f.append((px_f, sy_f(min(9.36, max(7.04, math.log10(max(1e6, vm)))))))
            up_f.append((px_f, sy_f(min(9.36, max(7.04, math.log10(max(1e6, vq3)))))))
            lo_f.append((px_f, sy_f(min(9.36, max(7.04, math.log10(max(1e6, vq1)))))))

        if len(pts_e) >= 2 and mfill != C_BG:
            c.polygon(up_e + list(reversed(lo_e)), fill=col, opacity=0.14)
        if len(pts_f) >= 2 and mfill != C_BG:
            c.polygon(up_f + list(reversed(lo_f)), fill=col, opacity=0.14)

        series_geom_e.append((col, dsh, shp, mfill, pts_e))
        series_geom_f.append((col, dsh, shp, mfill, pts_f))

    for geom_list in (series_geom_e, series_geom_f):
        for col, dsh, shp, mfill, pts in geom_list:
            if len(pts) >= 2:
                c.polyline(pts, stroke=col, sw=SW_LINE, dash="" if dsh == "solid" else dsh)
            for px, py in pts:
                st_c = C_BG if mfill != C_BG else col
                sw_m = 0.42 if mfill != C_BG else 0.85
                c.marker(px, py, 2.0, shape=shp, fill=mfill, stroke=st_c, sw=sw_m)

    leg_xs = [32.0, 152.0, 274.0, 394.0]
    ly_ef1, ly_ef2 = 538.0, 552.5
    for k in range(4):
        _, col, dsh, shp, mfill, lbl, _ = chrono_specs[k]
        lx = leg_xs[k]
        c.line(lx, ly_ef1 - 2.5, lx + 12.5, ly_ef1 - 2.5, stroke=col, sw=SW_LINE, dash="" if dsh == "solid" else dsh)
        c.marker(lx + 6.25, ly_ef1 - 2.5, 1.95, shape=shp, fill=mfill, stroke=C_BG if mfill != C_BG else col, sw=0.42 if mfill != C_BG else 0.85)
        c.text(lx + 15.8, ly_ef1, lbl, size=6.8, fill=C_TEXT_PRI)

    for idx_r2, k in enumerate((4, 5)):
        _, col, dsh, shp, mfill, lbl, _ = chrono_specs[k]
        lx = leg_xs[idx_r2]
        c.line(lx, ly_ef2 - 2.5, lx + 12.5, ly_ef2 - 2.5, stroke=col, sw=SW_LINE, dash="" if dsh == "solid" else dsh)
        c.marker(lx + 6.25, ly_ef2 - 2.5, 1.95, shape=shp, fill=mfill, stroke=C_BG if mfill != C_BG else col, sw=0.42 if mfill != C_BG else 0.85)
        c.text(lx + 15.8, ly_ef2, lbl, size=6.8, fill=C_TEXT_PRI)

    lx_wt = leg_xs[2]
    c.line(lx_wt, ly_ef2 - 2.5, lx_wt + 12.5, ly_ef2 - 2.5, stroke=C_INK, sw=0.90, dash="3.2,2.2")
    c.text(lx_wt + 15.8, ly_ef2, "Wild type", size=6.8, fill=C_TEXT_PRI)

    lx_iq = leg_xs[3]
    c.rect(lx_iq, ly_ef2 - 5.9, 12.5, 6.8, fill=C_INK, opacity=0.22)
    c.line(lx_iq, ly_ef2 - 2.5, lx_iq + 12.5, ly_ef2 - 2.5, stroke=C_TEXT_PRI, sw=1.2)
    c.text(lx_iq + 15.8, ly_ef2, "Median (IQR)", size=6.8, fill=C_TEXT_PRI)

    return c.export(out_stem)


# ── Public Entry Point & CLI ──────────────────────────────────────────────────
def generate_all(out_dir: Path) -> list[Path]:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    agg, seed_rows, epis_55, km_steps = load_sec24_data()

    written: list[Path] = []
    written.extend(
        render_fig_r7_perturbation_and_epistasis(
            agg, epis_55, km_steps, out_dir / "fig_r7_perturbation_and_epistasis", seed_rows=seed_rows
        )
    )
    written.extend(
        render_fig_s4_graded_efficiency_25branches(
            agg, out_dir / "fig_s4_graded_efficiency_25branches", seed_rows=seed_rows
        )
    )
    written.extend(
        render_fig_s5_synergy_surfaces_and_timing(
            agg, out_dir / "fig_s5_synergy_surfaces_and_timing", seed_rows=seed_rows
        )
    )
    return written


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Render Section 2.5 perturbation, epistasis, and timing figures (Figures 12, S12, S13)."
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=HERE / "output",
        help="Output directory for rendered .svg, .pdf, and .png files.",
    )
    args = parser.parse_args()
    outputs = generate_all(args.out_dir)
    for p in outputs:
        if p.suffix == ".svg":
            print(f"Rendered {p.stem}.{{svg,pdf,png}} -> {p.parent}")


if __name__ == "__main__":
    main()
