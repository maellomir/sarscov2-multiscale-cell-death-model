#!/usr/bin/env python3
"""
Standalone figure generator for Results Sections 2.6.1 and 2.6.2
(Spatial Domain Scaling, Inoculum Dispersion, Viral Strain Kinetics, and Host Heterogeneity):
  - Main Figure 13 (fig_r8_spatial_scaling_and_coalescence):
      Radial wavefront dynamics, inoculum dispersion, 5x5 viral replication vs. ISGF3
      antagonism phase grid, and inflammatory barrier breakdown.
  - Main Figure 14 (fig_r9_mosaicism_and_sentinels):
      Intercellular protein synthesis variability, stromal DAMP containment, preactivated
      epithelial subsets, and basal epithelial interferon scaling.
  - Supplementary Figure S14 (fig_s6_strain_phase_and_foci):
      Lateral domain scaling, constant site density, four-site spacing, multi-site dose
      splitting, and 5x5 wavefront speed ratio.
  - Supplementary Figure S15 (fig_s7_mosaicism_and_lytic_controls):
      Variable protein subsets (all 20 vs. IFN vs. death proteins) and intracellular
      lytic gate thresholds (MLKL/GSDME pore clearance and STING-driven ADAR1 degradation).
"""

from __future__ import annotations

import argparse
import math
import sys
from collections import defaultdict
from html import escape
from pathlib import Path
from typing import Mapping, Sequence

HERE = Path(__file__).resolve().parent
RELEASE_ROOT = HERE.parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from plot_style import (  # noqa: E402
    C_BG,
    C_CLONE,
    C_GRID,
    C_INK,
    C_TEXT_PRI,
    DOUBLE_W_PT,
    FONT_STACK,
    FS_LABEL,
    FS_LETTER,
    FS_TICK,
    FS_TITLE,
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

SEC21_DIR = RELEASE_ROOT / "results" / "01_baseline_and_stability"
SEC25_DIR = RELEASE_ROOT / "results" / "05_spatial_scaling_and_variants"
SEC26_DIR = RELEASE_ROOT / "results" / "06_heterogeneity_and_priming"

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


# ── Standardized Data Loaders & Helpers ───────────────────────────────────────
def load_scaling_and_heterogeneity_data() -> tuple[
    dict[str, SnakeRow],
    list[SnakeRow],
    list[SnakeRow],
    dict[str, SnakeRow],
    list[SnakeRow],
    dict[str, dict[str, float]],
]:
    s6_summary = read_csv_rows(SEC25_DIR / "spatial_scaling_conditions_summary.csv")
    agg6 = {str(r["cond_code"]).strip(): r for r in s6_summary if r.get("cond_code")}
    s6_rows = read_csv_rows(SEC25_DIR / "spatial_scaling_replicates_299runs.csv")
    fronts_l1600 = sorted(
        read_csv_rows(SEC25_DIR / "spatial_scaling_front_trajectories_l1600.csv"),
        key=lambda r: sfloat(r.get("time_h"), 0.0),
    )

    s7_summary = read_csv_rows(SEC26_DIR / "heterogeneity_conditions_summary.csv")
    agg7 = {str(r["cond_code"]).strip(): r for r in s7_summary if r.get("cond_code")}
    s7_rows = read_csv_rows(SEC26_DIR / "heterogeneity_replicates_754runs.csv")

    base_rows = read_csv_rows(SEC21_DIR / "baseline_100seeds_replicates.csv")
    baseline_stats = {
        "n_deaths": summary_stats(sfloat(r.get("n_deaths")) for r in base_rows),
        "stroma_damp_p95_peak": summary_stats(sfloat(r.get("peak_stroma_damp_p95_nm")) for r in base_rows),
    }
    return agg6, s6_rows, fronts_l1600, agg7, s7_rows, baseline_stats


def _paired_fold_stats(
    by_cond_seed: Mapping[tuple[str, int], SnakeRow],
    ref_cc: str,
    cur_cc: str,
    col: str,
) -> tuple[float, float, float]:
    """Paired per-seed CRN fold change (median, q25, q75) relative to ref_cc."""
    ref_vals = {sd: sfloat(r.get(col)) for (cc, sd), r in by_cond_seed.items() if cc == ref_cc}
    ratios: list[float] = []
    for (cc, sd), r in by_cond_seed.items():
        if cc != cur_cc or sd not in ref_vals:
            continue
        rv = ref_vals[sd]
        cv = sfloat(r.get(col))
        if math.isfinite(rv) and rv > 0.0 and math.isfinite(cv):
            ratios.append(cv / rv)
    if not ratios:
        return (1.0, 1.0, 1.0)
    st = summary_stats(ratios)
    return (st["median"], st["q25"], st["q75"])


def _svg_r90_text(
    cv: SvgCanvas,
    x: float,
    y: float,
    prefix: str,
    suffix: str = "",
    size: float = 6.8,
    fill: str = C_TEXT_PRI,
    weight: str = "normal",
    anchor: str = "start",
    rotate: float | None = None,
) -> None:
    """Render text containing an italic 'r' with a true <tspan> subscript '90'."""
    sub_sz = size * 0.72
    dy_sub = size * 0.24
    tr = f' transform="rotate({rotate:.1f} {x:.2f} {y:.2f})"' if rotate is not None else ""
    wt = f' font-weight="{weight}"' if weight != "normal" else ""
    parts = [escape(prefix)] if prefix else []
    parts.append('<tspan font-style="italic">r</tspan>')
    parts.append(f'<tspan font-size="{sub_sz:.2f}" dy="{dy_sub:.2f}">90</tspan>')
    if suffix:
        has_sp = suffix[0] in (" ", "\u00A0")
        dx_attr = f' dx="{size * 0.28:.2f}"' if has_sp else ""
        clean_suf = escape(suffix.lstrip(" \u00A0"))
        parts.append(f'<tspan{dx_attr} dy="{-dy_sub:.2f}">{clean_suf}</tspan>')
    cv.els.append(
        f'<text x="{x:.2f}" y="{y:.2f}" font-family=\'{FONT_STACK}\' font-size="{size:.2f}" '
        f'fill="{fill}" text-anchor="{anchor}"{wt}{tr}>{"".join(parts)}</text>'
    )


def _draw_colored_left_axis(
    cv: SvgCanvas,
    x: float,
    y: float,
    h: float,
    sy,
    yticks: Sequence[tuple[float, str]],
    ylabel: str,
    color: str,
    ylabel_offset: float = 28.0,
) -> None:
    cv.line(x, y, x, y + h, stroke=color, sw=SW_AXIS)
    for yv, lbl in yticks:
        py = sy(yv)
        cv.line(x - 3.0, py, x, py, stroke=color, sw=SW_TICK)
        if "<tspan" in lbl:
            cv.els.append(
                f'<text x="{x - 5.2:.2f}" y="{py + 2.5:.2f}" font-family=\'{FONT_STACK}\' '
                f'font-size="{FS_TICK:.2f}" fill="{color}" text-anchor="end">{lbl}</text>'
            )
        else:
            cv.text(x - 5.2, py + 2.4, lbl, size=FS_TICK, fill=color, anchor="end")
    if ylabel:
        cv.text(x - ylabel_offset, y + 0.5 * h, ylabel, size=FS_LABEL, fill=color, weight="bold", anchor="middle", rotate=-90.0)


def _draw_colored_right_axis(
    cv: SvgCanvas,
    x_right: float,
    y: float,
    h: float,
    ylim: tuple[float, float],
    yticks: Sequence[tuple[float, str]],
    ylabel: str,
    color: str,
    ylabel_offset: float = 28.0,
):
    ya, yb = ylim

    def sy_r(v: float) -> float:
        return y + h - (v - ya) / max(yb - ya, 1e-30) * h

    cv.line(x_right, y, x_right, y + h, stroke=color, sw=SW_AXIS)
    for yv, lbl in yticks:
        py = sy_r(yv)
        cv.line(x_right, py, x_right + 3.0, py, stroke=color, sw=SW_TICK)
        if "<tspan" in lbl:
            cv.els.append(
                f'<text x="{x_right + 5.0:.2f}" y="{py + 2.6:.2f}" font-family=\'{FONT_STACK}\' '
                f'font-size="{FS_TICK:.2f}" fill="{color}" text-anchor="start">{lbl}</text>'
            )
        else:
            cv.text(x_right + 5.0, py + 2.5, lbl, size=FS_TICK, fill=color, anchor="start")
    if ylabel:
        cv.text(x_right + ylabel_offset, y + 0.5 * h, ylabel, size=FS_LABEL, fill=color, weight="bold", anchor="middle", rotate=-90.0)
    return sy_r


# ── Main Figure 13: Spatial Scaling, Dispersion & Strain Kinetics (fig_r8) ───
def render_fig_r8_spatial_scaling_and_coalescence(
    agg6: Mapping[str, SnakeRow],
    fronts_l1600: Sequence[SnakeRow],
    out_stem: Path,
) -> tuple[Path, Path, Path]:
    cv = SvgCanvas(DOUBLE_W_PT, 540.0)

    # Panel A: Radial wavefront dynamics on the 1,600 um sheet
    ax_x, ax_y, ax_w, ax_h = 48.0, 32.0, 186.0, 158.0
    cv.text(10.0, 18.0, "A", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(ax_x + 0.5 * ax_w, 17.5, "Radial wavefront dynamics", size=9.4, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    sx_a, sy_a = cv.axes_2d(
        ax_x, ax_y, ax_w, ax_h,
        xlim=(0.0, 120.0), ylim=(0.0, 1200.0),
        xticks=[(0, "0"), (24, "24"), (48, "48"), (72, "72"), (96, "96"), (120, "120")],
        yticks=[(0, "0"), (300, "300"), (600, "600"), (900, "900"), (1200, "1,200")],
        xlabel="Time post-inoculation (h)",
        ylabel="Radial front position (µm)",
        xgrid=True, ygrid=True, ylabel_offset=31.0, xlabel_offset=22.5,
    )

    front_specs = [
        ("r_ifn3_um", TOL["teal"], "", "IFN-III front (≥1 nM)", False),
        ("r_avp_p90_um", TOL["green"], "4,2", "Antiviral AVP (", True),
        ("r_invaded_p90_um", TOL["indigo"], "", "Infected cells (", True),
        ("r_dead_p90_um", TOL["wine"], "2,2", "Necroptotic cells (", True),
    ]
    for col_k, col, dsh, _, _ in front_specs:
        pts, up, lo = [], [], []
        for fr in fronts_l1600:
            th = sfloat(fr.get("time_h"), 0.0)
            ym = min(1185.0, sfloat(fr.get(f"{col_k}_median"), 0.0))
            yq1 = max(0.0, sfloat(fr.get(f"{col_k}_q25"), 0.0))
            yq3 = min(1185.0, sfloat(fr.get(f"{col_k}_q75"), 0.0))
            pts.append((sx_a(th), sy_a(ym)))
            up.append((sx_a(th), sy_a(yq3)))
            lo.append((sx_a(th), sy_a(yq1)))
        if len(pts) >= 2:
            cv.polygon(up + list(reversed(lo)), fill=col, opacity=0.14)
            cv.polyline(pts, stroke=col, sw=SW_EMPH if not dsh else SW_LINE, dash=dsh)

    ly_top1 = ax_y + ax_h + 39.0
    ly_top2 = ly_top1 + 12.5
    ly_top3 = ly_top2 + 12.0
    a_leg_pos = [
        (32.0, ly_top1, front_specs[0]),
        (138.0, ly_top1, front_specs[1]),
        (32.0, ly_top2, front_specs[2]),
        (138.0, ly_top2, front_specs[3]),
    ]
    for lx, ly, (_, col, dsh, lbl, has_r90) in a_leg_pos:
        cv.line(lx, ly - 2.4, lx + 12.0, ly - 2.4, stroke=col, sw=SW_EMPH if not dsh else SW_LINE, dash=dsh)
        if has_r90:
            _svg_r90_text(cv, lx + 15.0, ly, lbl, ")", size=6.7, fill=C_TEXT_PRI)
        else:
            cv.text(lx + 15.0, ly, lbl, size=6.7, fill=C_TEXT_PRI)
    cv.rect(104.0, ly_top3 - 5.8, 12.5, 6.8, fill=C_INK, opacity=0.22)
    cv.line(104.0, ly_top3 - 2.4, 116.5, ly_top3 - 2.4, stroke=C_TEXT_PRI, sw=1.2)
    cv.text(120.0, ly_top3, "Median (IQR)", size=6.7, fill=C_TEXT_PRI)

    # Panel B: Inoculum dose and spatial dispersion (1 vs. 9 inoculation sites)
    bx_x, bx_y, bx_w, bx_h = 304.0, 32.0, 190.0, 158.0
    cv.text(262.0, 18.0, "B", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(bx_x + 0.5 * bx_w, 17.5, "Inoculum dose and spatial dispersion", size=9.4, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    doses_ffu = [30, 90, 240, 720, 2160]
    sx_b, sy_b = cv.axes_2d(
        bx_x, bx_y, bx_w, bx_h,
        xlim=(math.log10(23.0), math.log10(2800.0)), ylim=(0.0, 2100.0),
        xticks=[(math.log10(float(m)), f"{m:,}") for m in doses_ffu],
        yticks=[(0, "0"), (500, "500"), (1000, "1,000"), (1500, "1,500"), (2000, "2,000")],
        xlabel="Total inoculum dose (FFU)",
        ylabel="Epithelial deaths",
        xgrid=True, ygrid=True, ylabel_offset=32.0, xlabel_offset=22.5,
    )

    disp_specs = [
        ("k01", TOL["indigo"], "", "circle", "1 inoculation site"),
        ("k09", TOL["wine"], "4,2", "diamond", "9 dispersed sites"),
    ]
    for ktag, col, dsh, shp, _ in disp_specs:
        pts_m, up_m, lo_m = [], [], []
        for m in doses_ffu:
            cc = f"T001_M{m}_{ktag}"
            if cc not in agg6:
                continue
            r = agg6[cc]
            px = sx_b(math.log10(float(m)))
            dm = min(2080.0, sfloat(r.get("n_deaths_median"), 0.0))
            dq1 = max(0.0, sfloat(r.get("n_deaths_q25"), 0.0))
            dq3 = min(2080.0, sfloat(r.get("n_deaths_q75"), 0.0))
            pts_m.append((px, sy_b(dm)))
            up_m.append((px, sy_b(dq3)))
            lo_m.append((px, sy_b(dq1)))
        if len(pts_m) >= 2:
            cv.polygon(up_m + list(reversed(lo_m)), fill=col, opacity=0.16)
            cv.polyline(pts_m, stroke=col, sw=SW_EMPH if not dsh else SW_LINE, dash=dsh)
        for px, py in pts_m:
            cv.marker(px, py, 2.4, shape=shp, fill=col, stroke=C_BG, sw=0.45)

    cv.line(302.0, ly_top1 - 2.4, 314.0, ly_top1 - 2.4, stroke=TOL["indigo"], sw=SW_EMPH)
    cv.marker(308.0, ly_top1 - 2.4, 2.1, shape="circle", fill=TOL["indigo"], stroke=C_BG, sw=0.4)
    cv.text(317.5, ly_top1, "1 inoculation site", size=6.7, fill=C_TEXT_PRI)

    cv.line(402.0, ly_top1 - 2.4, 414.0, ly_top1 - 2.4, stroke=TOL["wine"], sw=SW_LINE, dash="4,2")
    cv.marker(408.0, ly_top1 - 2.4, 2.1, shape="diamond", fill=TOL["wine"], stroke=C_BG, sw=0.4)
    cv.text(417.5, ly_top1, "9 dispersed sites", size=6.7, fill=C_TEXT_PRI)

    cv.rect(364.0, ly_top2 - 5.8, 12.5, 6.8, fill=C_INK, opacity=0.22)
    cv.line(364.0, ly_top2 - 2.4, 376.5, ly_top2 - 2.4, stroke=C_TEXT_PRI, sw=1.2)
    cv.text(380.0, ly_top2, "Median (IQR)", size=6.7, fill=C_TEXT_PRI)

    # Panel C: 5x5 viral replication rate vs. ISGF3 antagonism phase grid
    cx_x, cx_y = 48.0, 306.0
    cs = 32.0
    mw = 5 * cs
    cv.text(10.0, 292.0, "C", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(cx_x + 0.5 * mw, 291.5, "Viral replication and ISGF3 antagonism", size=9.4, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    rep_mults = [0.55, 0.75, 1.00, 1.35, 1.80]
    eva_mults = [0.20, 0.50, 1.00, 2.50, 6.00]
    for ir_idx in range(5):
        ry = cx_y + (4 - ir_idx) * cs
        cv.text(cx_x - 4.5, ry + 0.5 * cs + 2.6, f"{rep_mults[ir_idx]:.2f}", size=FS_TICK, fill=C_INK, anchor="end")
        for ie_idx in range(5):
            rx = cx_x + ie_idx * cs
            rec = agg6[f"STRAIN_r{ir_idx + 1}_e{ie_idx + 1}"]
            d_val = sfloat(rec.get("n_deaths_median"), 0.0)
            u = min(1.0, max(0.0, math.log10(1.0 + d_val) / math.log10(3500.0)))
            cv.rect(rx, ry, cs, cs, fill=interp_palette(CMAP_SEQ_WINE_CLEAN, u), stroke=C_GRID, sw=0.4)
            txt_c = "#FFFFFF" if u > 0.56 else C_TEXT_PRI
            lbl_d = f"{int(round(d_val)):,}"
            cv.text(
                rx + 0.5 * cs, ry + 0.5 * cs + 2.4, lbl_d,
                size=6.9, fill=txt_c, anchor="middle",
                weight="bold" if (ir_idx == 2 and ie_idx == 2) else "normal",
            )
            if ir_idx == 2 and ie_idx == 2:
                cv.rect(rx + 1.0, ry + 1.0, cs - 2.0, cs - 2.0, fill="none", stroke=C_TEXT_PRI, sw=1.5)
                cv.rect(rx + 2.1, ry + 2.1, cs - 4.2, cs - 4.2, fill="none", stroke="#FFFFFF", sw=0.7, opacity=0.85)
            if ir_idx == 0:
                cv.text(rx + 0.5 * cs, cx_y + mw + 11.2, f"{eva_mults[ie_idx]:.1f}", size=FS_TICK, fill=C_INK, anchor="middle")

    y_damp20 = cx_y + 2 * cs
    cv.line(cx_x, y_damp20, cx_x + mw, y_damp20, stroke="#FFFFFF", sw=2.3, opacity=0.72)
    cv.line(cx_x, y_damp20, cx_x + mw, y_damp20, stroke=C_TEXT_PRI, sw=1.35, dash="4,2")
    cv.rect(cx_x, cx_y, mw, mw, fill="none", stroke=C_INK, sw=SW_AXIS)

    cv.text(cx_x + 0.5 * mw, cx_y + mw + 22.5, "Relative viral ISGF3 antagonism", size=FS_LABEL, fill=C_TEXT_PRI, anchor="middle", weight="bold")
    cv.text(cx_x - 31.0, cx_y + 0.5 * mw, "Relative viral replication rate", size=FS_LABEL, fill=C_TEXT_PRI, anchor="middle", weight="bold", rotate=-90.0)

    cb_ticks_c = [
        (math.log10(1.0 + v) / math.log10(3500.0), lbl)
        for v, lbl in ((0.0, "0"), (10.0, "10"), (100.0, "100"), (1000.0, "1,000"), (3000.0, "3,000"))
    ]
    cv.colorbar_v(cx_x + mw + 5.5, cx_y, 7.5, mw, CMAP_SEQ_WINE_CLEAN, cb_ticks_c, "", title_offset=28.0)
    cv.text(cx_x + mw + 39.5, cx_y + 0.5 * mw, "Epithelial deaths", size=FS_LABEL, fill=C_TEXT_PRI, anchor="middle", weight="bold", rotate=-90.0)

    ly_bot1 = cx_y + mw + 39.0
    ly_bot2 = ly_bot1 + 12.5
    cv.rect(48.0, ly_bot1 - 6.5, 7.8, 7.8, fill="none", stroke=C_TEXT_PRI, sw=1.35)
    cv.text(59.5, ly_bot1, "Baseline", size=6.7, fill=C_TEXT_PRI)

    cv.line(110.0, ly_bot1 - 2.4, 124.0, ly_bot1 - 2.4, stroke=C_TEXT_PRI, sw=1.35, dash="4,2")
    cv.text(127.5, ly_bot1, "Stromal DAMP > 20 nM", size=6.7, fill=C_TEXT_PRI)

    # Panel D: Inflammatory barrier breakdown (stromal DAMP and activated macrophages)
    dx_x, dx_y, dx_w, dx_h = 304.0, 306.0, 158.0, 160.0
    cv.text(262.0, 292.0, "D", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(dx_x + 0.5 * dx_w, 291.5, "Inflammatory barrier breakdown", size=9.4, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    yticks_r8d = [(0, "0"), (10, "10"), (20, "20"), (30, "30"), (40, "40")]
    sx_d, sy_d = cv.axes_2d(
        dx_x, dx_y, dx_w, dx_h,
        xlim=(0.45, 1.90), ylim=(0.0, 40.0),
        xticks=[(rm, f"{rm:.2f}") for rm in rep_mults],
        yticks=[],
        xlabel="Relative viral replication rate",
        ylabel="",
        xgrid=True, ygrid=False, ylabel_offset=27.0, xlabel_offset=22.5,
    )
    for yv, _ in yticks_r8d:
        if yv > 0:
            cv.line(dx_x, sy_d(yv), dx_x + dx_w, sy_d(yv), stroke=C_GRID, sw=0.45)
    _draw_colored_left_axis(cv, dx_x, dx_y, dx_h, sy_d, yticks_r8d, "Stromal DAMP p95 (nM)", TOL["indigo"], ylabel_offset=27.0)
    sy_d_r = _draw_colored_right_axis(
        cv, dx_x + dx_w, dx_y, dx_h,
        ylim=(0.0, 800.0),
        yticks=[(0.0, "0"), (200.0, "200"), (400.0, "400"), (600.0, "600"), (800.0, "800")],
        ylabel="Activated macrophages", color=TOL["wine"], ylabel_offset=31.0,
    )

    cv.line(dx_x, sy_d(20.0), dx_x + dx_w, sy_d(20.0), stroke=C_TEXT_PRI, sw=0.95, dash="3.5,2.2")

    pts_dm, up_dm, lo_dm = [], [], []
    pts_mc, up_mc, lo_mc = [], [], []
    for ir_idx, rm in enumerate(rep_mults):
        cc = f"STRAIN_r{ir_idx + 1}_e3"
        if cc not in agg6:
            continue
        r = agg6[cc]
        px = sx_d(rm)
        dm = min(39.5, sfloat(r.get("stroma_damp_p95_peak_median"), 0.0))
        dq1 = max(0.0, sfloat(r.get("stroma_damp_p95_peak_q25"), 0.0))
        dq3 = min(39.5, sfloat(r.get("stroma_damp_p95_peak_q75"), 0.0))
        mc = min(790.0, sfloat(r.get("mac_act_peak_n_median"), 0.0))
        mq1 = max(0.0, sfloat(r.get("mac_act_peak_n_q25"), 0.0))
        mq3 = min(790.0, sfloat(r.get("mac_act_peak_n_q75"), 0.0))
        pts_dm.append((px, sy_d(dm)))
        up_dm.append((px, sy_d(dq3)))
        lo_dm.append((px, sy_d(dq1)))
        pts_mc.append((px, sy_d_r(mc)))
        up_mc.append((px, sy_d_r(mq3)))
        lo_mc.append((px, sy_d_r(mq1)))

    cv.polygon(up_dm + list(reversed(lo_dm)), fill=TOL["indigo"], opacity=0.15)
    cv.polyline(pts_dm, stroke=TOL["indigo"], sw=SW_EMPH)
    for px, py in pts_dm:
        cv.marker(px, py, 2.3, shape="circle", fill=TOL["indigo"], stroke=C_BG, sw=0.45)

    cv.polygon(up_mc + list(reversed(lo_mc)), fill=TOL["wine"], opacity=0.16)
    cv.polyline(pts_mc, stroke=TOL["wine"], sw=SW_LINE, dash="4,2")
    for px, py in pts_mc:
        cv.marker(px, py, 2.3, shape="square", fill=TOL["wine"], stroke=C_BG, sw=0.45)

    cv.line(284.0, ly_bot1 - 2.4, 296.0, ly_bot1 - 2.4, stroke=TOL["indigo"], sw=SW_EMPH)
    cv.marker(290.0, ly_bot1 - 2.4, 2.0, shape="circle", fill=TOL["indigo"], stroke=C_BG, sw=0.4)
    cv.text(299.5, ly_bot1, "Stromal DAMP", size=6.7, fill=C_TEXT_PRI)

    cv.line(376.0, ly_bot1 - 2.4, 388.0, ly_bot1 - 2.4, stroke=TOL["wine"], sw=SW_LINE, dash="4,2")
    cv.marker(382.0, ly_bot1 - 2.4, 2.0, shape="square", fill=TOL["wine"], stroke=C_BG, sw=0.4)
    cv.text(391.5, ly_bot1, "Activated macrophages", size=6.7, fill=C_TEXT_PRI)

    cv.line(284.0, ly_bot2 - 2.4, 296.0, ly_bot2 - 2.4, stroke=C_TEXT_PRI, sw=0.95, dash="3.5,2.2")
    cv.text(299.5, ly_bot2, "Macrophage threshold (20 nM)", size=6.7, fill=C_TEXT_PRI)

    cv.rect(418.0, ly_bot2 - 5.8, 12.5, 6.8, fill=C_INK, opacity=0.22)
    cv.line(418.0, ly_bot2 - 2.4, 430.5, ly_bot2 - 2.4, stroke=C_TEXT_PRI, sw=1.2)
    cv.text(434.0, ly_bot2, "Median (IQR)", size=6.7, fill=C_TEXT_PRI)

    return cv.export(out_stem)


# ── Main Figure 14: Protein Variability, Sentinels & Basal IFN (fig_r9) ──────
def render_fig_r9_mosaicism_and_sentinels(
    agg7: Mapping[str, SnakeRow],
    out_stem: Path,
    s7_rows: Sequence[SnakeRow] | None = None,
) -> tuple[Path, Path, Path]:
    cv = SvgCanvas(DOUBLE_W_PT, 548.0)

    by_cond_seed: dict[tuple[str, int], SnakeRow] = {}
    if s7_rows is not None:
        for r in s7_rows:
            by_cond_seed[(str(r["cond_code"]).strip(), sint(r.get("seed"), -1))] = r

    has_d500_cv00 = "MOS_ALL_D500_CV00" in agg7
    ref_d500_code = "MOS_ALL_D500_CV00" if has_d500_cv00 else "MOS_ALL_D500_CV10"
    cv_500_list = (0, 10, 20, 30, 40) if has_d500_cv00 else (10, 20, 30, 40)

    def _fold_pt(ref_cc: str, cur_cc: str, col: str) -> tuple[float, float, float]:
        if by_cond_seed:
            return _paired_fold_stats(by_cond_seed, ref_cc, cur_cc, col)
        rv = max(1e-9, sfloat(agg7[ref_cc].get(f"{col}_median"), 1.0))
        mv = sfloat(agg7[cur_cc].get(f"{col}_median"), rv) / rv
        return (mv, mv, mv)

    # Panel A: Intercellular protein variability (0-40% CV)
    ax_x, ax_y, ax_w, ax_h = 48.0, 32.0, 186.0, 156.0
    cv.text(10.0, 18.0, "A", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(ax_x + 0.5 * ax_w, 17.5, "Intercellular protein variability", size=9.4, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    sx_a, sy_a = cv.axes_2d(
        ax_x, ax_y, ax_w, ax_h,
        xlim=(0.0, 40.0), ylim=(0.90, 3.00),
        xticks=[(0, "0"), (10, "10"), (20, "20"), (30, "30"), (40, "40")],
        yticks=[(1.0, "1.0"), (1.5, "1.5"), (2.0, "2.0"), (2.5, "2.5"), (3.0, "3.0")],
        xlabel="Protein synthesis CV (%)",
        ylabel="Relative change",
        xgrid=True, ygrid=True, ylabel_offset=28.5, xlabel_offset=22.5,
    )

    a_series = [
        ("MOS_ALL_D55_CV00", [(p, f"MOS_ALL_D55_CV{p:02d}") for p in (0, 10, 20, 30, 40)], "v_tot_virions_auc", TOL["wine"], "", "circle"),
        (ref_d500_code, [(p, f"MOS_ALL_D500_CV{p:02d}") for p in cv_500_list], "v_tot_virions_auc", TOL["purple"], "2,2", "diamond"),
        ("MOS_ALL_D55_CV00", [(p, f"MOS_ALL_D55_CV{p:02d}") for p in (0, 10, 20, 30, 40)], "commit_time_iqr_h", TOL["green"], "4,2", "triangle"),
    ]
    for ref_cc, p_codes, col_k, col, dsh, shp in a_series:
        pts, up, lo = [], [], []
        for cv_p, cc in p_codes:
            if cc not in agg7:
                continue
            ym, yq1, yq3 = _fold_pt(ref_cc, cc, col_k)
            px = sx_a(cv_p)
            pts.append((px, sy_a(ym)))
            up.append((px, sy_a(yq3)))
            lo.append((px, sy_a(yq1)))
        if len(pts) >= 2:
            cv.polygon(up + list(reversed(lo)), fill=col, opacity=0.14)
            cv.polyline(pts, stroke=col, sw=SW_EMPH if not dsh else SW_LINE, dash=dsh)
        for px, py in pts:
            cv.marker(px, py, 2.3, shape=shp, fill=col, stroke=C_BG, sw=0.45)

    ly_top1 = ax_y + ax_h + 39.0
    ly_top2 = ly_top1 + 12.5
    ly_top3 = ly_top2 + 12.5
    cv.line(26.0, ly_top1 - 2.4, 38.0, ly_top1 - 2.4, stroke=TOL["wine"], sw=SW_EMPH)
    cv.marker(32.0, ly_top1 - 2.4, 2.0, shape="circle", fill=TOL["wine"], stroke=C_BG, sw=0.4)
    cv.text(41.5, ly_top1, "Extracellular virion AUC (55 FFU)", size=6.7, fill=C_TEXT_PRI)

    cv.line(26.0, ly_top2 - 2.4, 38.0, ly_top2 - 2.4, stroke=TOL["purple"], sw=SW_LINE, dash="2,2")
    cv.marker(32.0, ly_top2 - 2.4, 2.0, shape="diamond", fill=TOL["purple"], stroke=C_BG, sw=0.4)
    cv.text(41.5, ly_top2, "Extracellular virion AUC (500 FFU)", size=6.7, fill=C_TEXT_PRI)

    cv.line(26.0, ly_top3 - 2.4, 38.0, ly_top3 - 2.4, stroke=TOL["green"], sw=SW_LINE, dash="4,2")
    cv.marker(32.0, ly_top3 - 2.4, 2.0, shape="triangle", fill=TOL["green"], stroke=C_BG, sw=0.4)
    cv.text(41.5, ly_top3, "Death timing IQR (55 FFU)", size=6.7, fill=C_TEXT_PRI)

    cv.rect(164.0, ly_top3 - 5.8, 12.5, 6.8, fill=C_INK, opacity=0.22)
    cv.line(164.0, ly_top3 - 2.4, 176.5, ly_top3 - 2.4, stroke=C_TEXT_PRI, sw=1.2)
    cv.text(180.0, ly_top3, "Median (IQR)", size=6.7, fill=C_TEXT_PRI)

    # Panel B: Stromal DAMP p95 across protein variability
    bx_x, bx_y, bx_w, bx_h = 304.0, 32.0, 190.0, 156.0
    cv.text(262.0, 18.0, "B", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(bx_x + 0.5 * bx_w, 17.5, "Stromal DAMP across variability", size=9.4, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    sx_b, sy_b = cv.axes_2d(
        bx_x, bx_y, bx_w, bx_h,
        xlim=(0.0, 40.0), ylim=(0.0, 10.8),
        xticks=[(0, "0"), (10, "10"), (20, "20"), (30, "30"), (40, "40")],
        yticks=[(0, "0"), (2.0, "2"), (4.0, "4"), (6.0, "6"), (8.0, "8"), (10.0, "10")],
        xlabel="Protein synthesis CV (%)",
        ylabel="Stromal DAMP p95 (nM)",
        xgrid=True, ygrid=True, ylabel_offset=27.0, xlabel_offset=22.5,
    )

    d500_codes = [(cv_p, f"MOS_ALL_D500_CV{cv_p:02d}") for cv_p in cv_500_list]
    b_series = [
        ("500 FFU (all 20 proteins)", d500_codes, TOL["purple"], "", "square"),
        ("55 FFU (all 20 proteins)", [(0, "MOS_ALL_D55_CV00"), (10, "MOS_ALL_D55_CV10"), (20, "MOS_ALL_D55_CV20"), (30, "MOS_ALL_D55_CV30"), (40, "MOS_ALL_D55_CV40")], TOL["teal"], "4,2", "circle"),
    ]
    for _, codes, col, dsh, shp in b_series:
        pts, up, lo = [], [], []
        for cv_p, cc in codes:
            if cc not in agg7:
                continue
            r = agg7[cc]
            ym = sfloat(r.get("stroma_damp_p95_peak_median"), 0.0)
            yq1 = sfloat(r.get("stroma_damp_p95_peak_q25"), 0.0)
            yq3 = sfloat(r.get("stroma_damp_p95_peak_q75"), 0.0)
            pts.append((sx_b(cv_p), sy_b(min(10.6, ym))))
            up.append((sx_b(cv_p), sy_b(min(10.6, yq3))))
            lo.append((sx_b(cv_p), sy_b(max(0.0, yq1))))
        if len(pts) >= 2:
            cv.polygon(up + list(reversed(lo)), fill=col, opacity=0.15)
            cv.polyline(pts, stroke=col, sw=SW_EMPH if not dsh else SW_LINE, dash=dsh)
        for px, py in pts:
            cv.marker(px, py, 2.3, shape=shp, fill=col, stroke=C_BG, sw=0.45)

    b_leg_pos = [
        (280.0, ly_top1, b_series[0]),
        (394.0, ly_top1, b_series[1]),
    ]
    for lx, ly, (lbl, _, col, dsh, shp) in b_leg_pos:
        cv.line(lx, ly - 2.4, lx + 12.0, ly - 2.4, stroke=col, sw=SW_EMPH if not dsh else SW_LINE, dash=dsh)
        cv.marker(lx + 6.0, ly - 2.4, 2.0, shape=shp, fill=col, stroke=C_BG, sw=0.4)
        cv.text(lx + 15.5, ly, lbl, size=6.7, fill=C_TEXT_PRI)
    cv.rect(362.0, ly_top2 - 5.8, 12.5, 6.8, fill=C_INK, opacity=0.22)
    cv.line(362.0, ly_top2 - 2.4, 374.5, ly_top2 - 2.4, stroke=C_TEXT_PRI, sw=1.2)
    cv.text(378.0, ly_top2, "Median (IQR)", size=6.7, fill=C_TEXT_PRI)

    # Panel C: Preactivated epithelial sentinel subset (2-10%)
    cx_x, cx_y, cx_w, cx_h = 48.0, 304.0, 186.0, 160.0
    cv.text(10.0, 290.0, "C", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(cx_x + 0.5 * cx_w, 289.5, "Preactivated epithelial subset", size=9.4, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    sx_c, sy_c = cv.axes_2d(
        cx_x, cx_y, cx_w, cx_h,
        xlim=(0.0, 10.2), ylim=(0.60, 1.54),
        xticks=[(0, "0"), (2, "2"), (5, "5"), (10, "10")],
        yticks=[(0.6, "0.6"), (0.8, "0.8"), (1.0, "1.0"), (1.2, "1.2"), (1.4, "1.4")],
        xlabel="Preactivated epithelial cells (%)",
        ylabel="Relative change",
        xgrid=True, ygrid=True, ylabel_offset=28.5, xlabel_offset=22.5,
    )

    s55_specs = [(0, "MOS_ALL_D55_CV00"), (2, "SENTINEL_D55_F02"), (5, "SENTINEL_D55_F05"), (10, "SENTINEL_D55_F10")]
    s500_specs = [(0, ref_d500_code)]
    if "SENTINEL_D500_F02" in agg7:
        s500_specs.append((2, "SENTINEL_D500_F02"))
    s500_specs.extend([(5, "SENTINEL_D500_F05"), (10, "SENTINEL_D500_F10")])

    c_series = [
        ("MOS_ALL_D55_CV00", s55_specs, "nk_lic_peak_n", TOL["teal"], "", "triangle"),
        ("MOS_ALL_D55_CV00", s55_specs, "v_tot_virions_auc", TOL["wine"], "", "circle"),
        ("MOS_ALL_D55_CV00", s55_specs, "n_deaths", TOL["indigo"], "4,2", "square"),
        (ref_d500_code, s500_specs, "v_tot_virions_auc", TOL["purple"], "2,2", "diamond"),
    ]
    for ref_cc, specs, col_k, col, dsh, shp in c_series:
        pts, up, lo = [], [], []
        for sf, cc in specs:
            if cc not in agg7:
                continue
            ym, yq1, yq3 = _fold_pt(ref_cc, cc, col_k)
            px = sx_c(sf)
            pts.append((px, sy_c(min(1.52, max(0.62, ym)))))
            up.append((px, sy_c(min(1.52, max(0.62, yq3)))))
            lo.append((px, sy_c(min(1.52, max(0.62, yq1)))))
        if len(pts) >= 2:
            cv.polygon(up + list(reversed(lo)), fill=col, opacity=0.14)
            cv.polyline(pts, stroke=col, sw=SW_EMPH if not dsh else SW_LINE, dash=dsh)
        for px, py in pts:
            cv.marker(px, py, 2.3, shape=shp, fill=col, stroke=C_BG, sw=0.45)

    ly_bot1 = cx_y + cx_h + 39.0
    ly_bot2 = ly_bot1 + 12.5
    ly_bot3 = ly_bot2 + 12.5

    cv.line(20.0, ly_bot1 - 2.4, 32.0, ly_bot1 - 2.4, stroke=TOL["teal"], sw=SW_EMPH)
    cv.marker(26.0, ly_bot1 - 2.4, 2.0, shape="triangle", fill=TOL["teal"], stroke=C_BG, sw=0.4)
    cv.text(35.5, ly_bot1, "Licensed NK peak (55 FFU)", size=6.7, fill=C_TEXT_PRI)

    cv.line(136.0, ly_bot1 - 2.4, 148.0, ly_bot1 - 2.4, stroke=TOL["indigo"], sw=SW_LINE, dash="4,2")
    cv.marker(142.0, ly_bot1 - 2.4, 2.0, shape="square", fill=TOL["indigo"], stroke=C_BG, sw=0.4)
    cv.text(151.5, ly_bot1, "Epithelial deaths (55 FFU)", size=6.7, fill=C_TEXT_PRI)

    cv.line(20.0, ly_bot2 - 2.4, 32.0, ly_bot2 - 2.4, stroke=TOL["wine"], sw=SW_EMPH)
    cv.marker(26.0, ly_bot2 - 2.4, 2.0, shape="circle", fill=TOL["wine"], stroke=C_BG, sw=0.4)
    cv.text(35.5, ly_bot2, "Extracellular virion AUC (55 FFU)", size=6.7, fill=C_TEXT_PRI)

    cv.rect(164.0, ly_bot2 - 5.8, 12.5, 6.8, fill=C_INK, opacity=0.22)
    cv.line(164.0, ly_bot2 - 2.4, 176.5, ly_bot2 - 2.4, stroke=C_TEXT_PRI, sw=1.2)
    cv.text(180.0, ly_bot2, "Median (IQR)", size=6.7, fill=C_TEXT_PRI)

    cv.line(20.0, ly_bot3 - 2.4, 32.0, ly_bot3 - 2.4, stroke=TOL["purple"], sw=SW_LINE, dash="2,2")
    cv.marker(26.0, ly_bot3 - 2.4, 2.0, shape="diamond", fill=TOL["purple"], stroke=C_BG, sw=0.4)
    cv.text(35.5, ly_bot3, "Extracellular virion AUC (500 FFU)", size=6.7, fill=C_TEXT_PRI)

    # Panel D: Basal epithelial interferon secretion (0.2x to 10x)
    dx_x, dx_y, dx_w, dx_h = 304.0, 304.0, 160.0, 160.0
    cv.text(262.0, 290.0, "D", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(dx_x + 0.5 * dx_w, 289.5, "Basal epithelial interferon", size=9.4, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    tonic_candidates = [
        (0.2, "0.2", "TONIC_IFN_x0p2"),
        (0.5, "0.5", "TONIC_IFN_x0p5"),
        (1.0, "1", "MOS_ALL_D55_CV00"),
        (2.0, "2", "TONIC_IFN_x2p0"),
        (5.0, "5", "TONIC_IFN_x5p0"),
        (10.0, "10", "TONIC_IFN_x10p0"),
    ]
    tonic_specs = [(tm, lbl, cc) for tm, lbl, cc in tonic_candidates if cc in agg7]
    xl_min = math.log10(tonic_specs[0][0]) - 0.10
    xl_max = math.log10(tonic_specs[-1][0]) + 0.10

    yticks_r9d = [
        (5.0, '10<tspan font-size="5.3" dy="-2.3">5</tspan>'),
        (6.0, '10<tspan font-size="5.3" dy="-2.3">6</tspan>'),
        (7.0, '10<tspan font-size="5.3" dy="-2.3">7</tspan>'),
        (8.0, '10<tspan font-size="5.3" dy="-2.3">8</tspan>'),
    ]
    sx_d, sy_d = cv.axes_2d(
        dx_x, dx_y, dx_w, dx_h,
        xlim=(xl_min, xl_max), ylim=(4.85, 8.20),
        xticks=[(math.log10(tm), lbl) for tm, lbl, _ in tonic_specs],
        yticks=[],
        xlabel="Relative basal epithelial IFN secretion",
        ylabel="",
        xgrid=True, ygrid=False, ylabel_offset=29.0, xlabel_offset=22.5,
    )
    for yv, _ in yticks_r9d:
        cv.line(dx_x, sy_d(yv), dx_x + dx_w, sy_d(yv), stroke=C_GRID, sw=0.45)
    _draw_colored_left_axis(cv, dx_x, dx_y, dx_h, sy_d, yticks_r9d, "Extracellular virion AUC (virion·h)", TOL["wine"], ylabel_offset=29.0)
    sy_d_r = _draw_colored_right_axis(
        cv, dx_x + dx_w, dx_y, dx_h,
        ylim=(-22.5, 480.0),
        yticks=[(0.0, "0"), (150.0, "150"), (300.0, "300"), (450.0, "450")],
        ylabel="Epithelial deaths", color=TOL["indigo"], ylabel_offset=31.0,
    )

    pts_tv, up_tv, lo_tv = [], [], []
    pts_td, up_td, lo_td = [], [], []
    for tm, _, cc in tonic_specs:
        r = agg7[cc]
        xl = sx_d(math.log10(tm))
        lvm = math.log10(max(1e5, sfloat(r.get("v_tot_virions_auc_median"), 1e5)))
        lv1 = math.log10(max(1e5, sfloat(r.get("v_tot_virions_auc_q25"), 1e5)))
        lv3 = math.log10(max(1e5, sfloat(r.get("v_tot_virions_auc_q75"), 1e5)))
        dm = sfloat(r.get("n_deaths_median"), 0.0)
        dq1 = sfloat(r.get("n_deaths_q25"), 0.0)
        dq3 = sfloat(r.get("n_deaths_q75"), 0.0)
        pts_tv.append((xl, sy_d(min(8.16, lvm))))
        up_tv.append((xl, sy_d(min(8.16, lv3))))
        lo_tv.append((xl, sy_d(max(4.90, lv1))))
        pts_td.append((xl, sy_d_r(min(465.0, dm))))
        up_td.append((xl, sy_d_r(min(465.0, dq3))))
        lo_td.append((xl, sy_d_r(max(0.0, dq1))))

    cv.polygon(up_tv + list(reversed(lo_tv)), fill=TOL["wine"], opacity=0.15)
    cv.polyline(pts_tv, stroke=TOL["wine"], sw=SW_EMPH)
    for px, py in pts_tv:
        cv.marker(px, py, 2.3, shape="circle", fill=TOL["wine"], stroke=C_BG, sw=0.45)

    cv.polygon(up_td + list(reversed(lo_td)), fill=TOL["indigo"], opacity=0.15)
    cv.polyline(pts_td, stroke=TOL["indigo"], sw=SW_LINE, dash="4,2")
    for px, py in pts_td:
        cv.marker(px, py, 2.3, shape="square", fill=TOL["indigo"], stroke=C_BG, sw=0.45)

    cv.line(282.0, ly_bot1 - 2.4, 294.0, ly_bot1 - 2.4, stroke=TOL["wine"], sw=SW_EMPH)
    cv.marker(288.0, ly_bot1 - 2.4, 2.0, shape="circle", fill=TOL["wine"], stroke=C_BG, sw=0.4)
    cv.text(297.5, ly_bot1, "Extracellular virion AUC", size=6.7, fill=C_TEXT_PRI)

    cv.line(402.0, ly_bot1 - 2.4, 414.0, ly_bot1 - 2.4, stroke=TOL["indigo"], sw=SW_LINE, dash="4,2")
    cv.marker(408.0, ly_bot1 - 2.4, 2.0, shape="square", fill=TOL["indigo"], stroke=C_BG, sw=0.4)
    cv.text(417.5, ly_bot1, "Epithelial deaths", size=6.7, fill=C_TEXT_PRI)

    cv.rect(352.0, ly_bot2 - 5.8, 12.5, 6.8, fill=C_INK, opacity=0.22)
    cv.line(352.0, ly_bot2 - 2.4, 364.5, ly_bot2 - 2.4, stroke=C_TEXT_PRI, sw=1.2)
    cv.text(368.0, ly_bot2, "Median (IQR)", size=6.7, fill=C_TEXT_PRI)

    return cv.export(out_stem)


# ── Supplementary Figure S14: Domain Scaling, Foci & Wavefront Ratio (fig_s6) ─
def render_fig_s6_strain_phase_and_foci(
    agg6: Mapping[str, SnakeRow],
    baseline_stats: Mapping[str, Mapping[str, float]],
    out_stem: Path,
    s6_rows: Sequence[SnakeRow] | None = None,
) -> tuple[Path, Path, Path]:
    cv = SvgCanvas(DOUBLE_W_PT, 658.0)

    lx0, rx0 = 48.0, 298.0
    pw, ph = 166.0, 124.0
    y_r1, y_r2, y_r3 = 30.0, 244.0, 458.0

    by_cs6: dict[tuple[str, int], SnakeRow] = {}
    if s6_rows:
        for r in s6_rows:
            cc = str(r.get("cond_code", "")).strip()
            sd = sint(r.get("seed"), -1)
            if cc and sd >= 1:
                by_cs6[(cc, sd)] = r

    # Panel A: Lateral domain scaling (0.2 to 3.2 mm)
    ax_w = 186.0
    cv.text(10.0, y_r1 - 14.0, "A", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(lx0 + 0.5 * ax_w, y_r1 - 14.5, "Lateral domain scaling", size=9.0, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    L_ticks = [(math.log2(L_mm), f"{L_mm:g}") for L_mm in (0.2, 0.4, 0.8, 1.6, 2.4, 3.2)]
    sx_a, sy_a = cv.axes_2d(
        lx0, y_r1, ax_w, ph,
        xlim=(math.log2(0.165), math.log2(3.85)), ylim=(0.72, 1.08),
        xticks=L_ticks,
        yticks=[(0.75, "0.75"), (0.85, "0.85"), (0.95, "0.95"), (1.00, "1.00"), (1.05, "1.05")],
        xlabel="Domain width L (mm)",
        ylabel="Relative to 0.8 mm domain",
        xgrid=True, ygrid=True, ylabel_offset=29.0, xlabel_offset=22.0,
    )
    cv.line(lx0, sy_a(1.0), lx0 + ax_w, sy_a(1.0), stroke=C_CLONE, sw=0.85, dash="3,2")

    all_L_specs = [
        (0.2, "SCALE_1F_L0200_ref4", "SCALE_1F_L0800_ref4"),
        (0.4, "SCALE_1F_L0400_ref4", "SCALE_1F_L0800_ref4"),
        (0.8, "SCALE_1F_L0800_ref4", "SCALE_1F_L0800_ref4"),
        (1.6, "SCALE_1F_L1600_ref4", "SCALE_1F_L0800_ref4"),
        (2.4, "SCALE_1F_L2400_ref4", "SCALE_1F_L0800_ref4"),
        (3.2, "SCALE_1F_L3200_ref3", "SCALE_1F_L0800_ref3"),
    ]
    pts_a_d, up_a_d, lo_a_d = [], [], []
    pts_a_r, up_a_r, lo_a_r = [], [], []
    for L_mm, cc, ref_cc in all_L_specs:
        lx_v = sx_a(math.log2(L_mm))
        dm, dq1, dq3 = _paired_fold_stats(by_cs6, ref_cc, cc, "n_deaths")
        rm, rq1, rq3 = _paired_fold_stats(by_cs6, ref_cc, cc, "r90_invaded_peak_um")
        pts_a_d.append((lx_v, sy_a(dm)))
        up_a_d.append((lx_v, sy_a(dq3)))
        lo_a_d.append((lx_v, sy_a(dq1)))
        pts_a_r.append((lx_v, sy_a(rm)))
        up_a_r.append((lx_v, sy_a(rq3)))
        lo_a_r.append((lx_v, sy_a(rq1)))

    cv.polygon(up_a_d + list(reversed(lo_a_d)), fill=TOL["indigo"], opacity=0.18)
    cv.polygon(up_a_r + list(reversed(lo_a_r)), fill=TOL["teal"], opacity=0.16)
    cv.polyline(pts_a_d, stroke=TOL["indigo"], sw=SW_EMPH)
    cv.polyline(pts_a_r, stroke=TOL["teal"], sw=SW_LINE, dash="3.5,2.0")
    for px, py in pts_a_d:
        cv.marker(px, py, 2.3, shape="circle", fill=TOL["indigo"], stroke=C_BG, sw=0.45)
    for px, py in pts_a_r:
        cv.marker(px, py, 2.3, shape="triangle", fill=TOL["teal"], stroke=C_BG, sw=0.45)

    ly_a1, ly_a2 = y_r1 + ph + 38.5, y_r1 + ph + 50.0
    cv.line(lx0 + 6.0, ly_a1 - 2.3, lx0 + 18.0, ly_a1 - 2.3, stroke=TOL["indigo"], sw=SW_EMPH)
    cv.marker(lx0 + 12.0, ly_a1 - 2.3, 2.0, shape="circle", fill=TOL["indigo"], stroke=C_BG, sw=0.4)
    cv.text(lx0 + 21.5, ly_a1, "Plaque deaths", size=6.4, fill=C_TEXT_PRI)

    cv.line(lx0 + 90.0, ly_a1 - 2.3, lx0 + 102.0, ly_a1 - 2.3, stroke=TOL["teal"], sw=SW_LINE, dash="3.5,2.0")
    cv.marker(lx0 + 96.0, ly_a1 - 2.3, 2.0, shape="triangle", fill=TOL["teal"], stroke=C_BG, sw=0.4)
    _svg_r90_text(cv, lx0 + 105.5, ly_a1, "Infected span ", "", size=6.4, fill=C_TEXT_PRI)

    cv.rect(lx0 + 48.0, ly_a2 - 5.4, 11.0, 6.2, fill=C_INK, opacity=0.20)
    cv.line(lx0 + 48.0, ly_a2 - 2.3, lx0 + 59.0, ly_a2 - 2.3, stroke=C_TEXT_PRI, sw=1.1)
    cv.text(lx0 + 62.5, ly_a2, "Paired median (IQR)", size=6.4, fill=C_TEXT_PRI)

    # Panel B: Constant site density (1 site on 0.8 mm, 4 sites on 1.6 mm, 9 sites on 2.4 mm)
    cv.text(258.0, y_r1 - 14.0, "B", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(rx0 + 0.5 * pw, y_r1 - 14.5, "Constant site density", size=9.0, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    yticks_b = [(0, "0"), (50, "50"), (100, "100"), (150, "150"), (200, "200")]
    sx_b, sy_b = cv.axes_2d(
        rx0, y_r1, pw, ph,
        xlim=(-0.55, 2.55), ylim=(0.0, 200.0),
        xticks=[(0, "0.8 mm"), (1, "1.6 mm"), (2, "2.4 mm")],
        yticks=[],
        xlabel="", ylabel="",
        xgrid=False, ygrid=False, ylabel_offset=28.0, xlabel_offset=22.0,
    )
    for yv, _ in yticks_b:
        if yv > 0:
            cv.line(rx0, sy_b(yv), rx0 + pw, sy_b(yv), stroke=C_GRID, sw=0.45)
    _draw_colored_left_axis(cv, rx0, y_r1, ph, sy_b, yticks_b, "Deaths per site", TOL["indigo"], ylabel_offset=28.0)
    sy_b_r = _draw_colored_right_axis(
        cv, rx0 + pw, y_r1, ph,
        ylim=(0.0, 4.0),
        yticks=[(0.0, "0"), (1.0, "1"), (2.0, "2"), (3.0, "3"), (4.0, "4")],
        ylabel="Stromal DAMP p95 (nM)", color=TOL["wine"], ylabel_offset=25.0,
    )
    for xi, s_lbl in [(0, "1 site"), (1, "4 sites"), (2, "9 sites")]:
        cv.text(sx_b(xi), y_r1 + ph + 18.8, s_lbl, size=6.3, fill=C_INK, anchor="middle")
    cv.text(rx0 + 0.5 * pw, y_r1 + ph + 29.0, "Domain width (55 FFU per site)", size=FS_LABEL, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    dens_data = [
        (
            0,
            baseline_stats["n_deaths"]["median"],
            baseline_stats["n_deaths"]["q25"],
            baseline_stats["n_deaths"]["q75"],
            baseline_stats["stroma_damp_p95_peak"]["median"],
            baseline_stats["stroma_damp_p95_peak"]["q25"],
            baseline_stats["stroma_damp_p95_peak"]["q75"],
        ),
        (
            1,
            sfloat(agg6["SCALE_DENS_L1600_4F"].get("n_deaths_median"), 0.0) / 4.0,
            sfloat(agg6["SCALE_DENS_L1600_4F"].get("n_deaths_q25"), 0.0) / 4.0,
            sfloat(agg6["SCALE_DENS_L1600_4F"].get("n_deaths_q75"), 0.0) / 4.0,
            sfloat(agg6["SCALE_DENS_L1600_4F"].get("stroma_damp_p95_peak_median"), 0.0),
            sfloat(agg6["SCALE_DENS_L1600_4F"].get("stroma_damp_p95_peak_q25"), 0.0),
            sfloat(agg6["SCALE_DENS_L1600_4F"].get("stroma_damp_p95_peak_q75"), 0.0),
        ),
        (
            2,
            sfloat(agg6["SCALE_DENS_L2400_9F"].get("n_deaths_median"), 0.0) / 9.0,
            sfloat(agg6["SCALE_DENS_L2400_9F"].get("n_deaths_q25"), 0.0) / 9.0,
            sfloat(agg6["SCALE_DENS_L2400_9F"].get("n_deaths_q75"), 0.0) / 9.0,
            sfloat(agg6["SCALE_DENS_L2400_9F"].get("stroma_damp_p95_peak_median"), 0.0),
            sfloat(agg6["SCALE_DENS_L2400_9F"].get("stroma_damp_p95_peak_q25"), 0.0),
            sfloat(agg6["SCALE_DENS_L2400_9F"].get("stroma_damp_p95_peak_q75"), 0.0),
        ),
    ]
    pts_b_d, pts_b_m = [], []
    for xi, d_med, d_q1, d_q3, m_med, m_q1, m_q3 in dens_data:
        px = sx_b(xi)
        xd, xm = px - 7.5, px + 7.5
        cv.line(xd, sy_b(d_q1), xd, sy_b(d_q3), stroke=TOL["indigo"], sw=1.35)
        cv.line(xd - 2.8, sy_b(d_q1), xd + 2.8, sy_b(d_q1), stroke=TOL["indigo"], sw=1.0)
        cv.line(xd - 2.8, sy_b(d_q3), xd + 2.8, sy_b(d_q3), stroke=TOL["indigo"], sw=1.0)
        pts_b_d.append((xd, sy_b(d_med)))

        cv.line(xm, sy_b_r(m_q1), xm, sy_b_r(m_q3), stroke=TOL["wine"], sw=1.25)
        cv.line(xm - 2.6, sy_b_r(m_q1), xm + 2.6, sy_b_r(m_q1), stroke=TOL["wine"], sw=0.95)
        cv.line(xm - 2.6, sy_b_r(m_q3), xm + 2.6, sy_b_r(m_q3), stroke=TOL["wine"], sw=0.95)
        pts_b_m.append((xm, sy_b_r(m_med)))

    cv.polyline(pts_b_d, stroke=TOL["indigo"], sw=1.30)
    cv.polyline(pts_b_m, stroke=TOL["wine"], sw=1.20, dash="3.2,2.0")
    for px, py in pts_b_d:
        cv.marker(px, py, 2.7, shape="circle", fill=TOL["indigo"], stroke=C_BG, sw=0.55)
    for px, py in pts_b_m:
        cv.marker(px, py, 2.6, shape="diamond", fill=TOL["wine"], stroke=C_BG, sw=0.55)

    cv.line(rx0 - 6.0, ly_a1 - 2.3, rx0 + 6.0, ly_a1 - 2.3, stroke=TOL["indigo"], sw=1.3)
    cv.marker(rx0 + 0.0, ly_a1 - 2.3, 2.2, shape="circle", fill=TOL["indigo"], stroke=C_BG, sw=0.45)
    cv.text(rx0 + 9.5, ly_a1, "Deaths per site", size=6.4, fill=C_TEXT_PRI)

    cv.line(rx0 + 76.0, ly_a1 - 2.3, rx0 + 88.0, ly_a1 - 2.3, stroke=TOL["wine"], sw=1.2, dash="3.2,2.0")
    cv.marker(rx0 + 82.0, ly_a1 - 2.3, 2.2, shape="diamond", fill=TOL["wine"], stroke=C_BG, sw=0.45)
    cv.text(rx0 + 91.5, ly_a1, "Stromal DAMP p95", size=6.4, fill=C_TEXT_PRI)

    cv.line(rx0 + 48.0, ly_a2 - 5.2, rx0 + 48.0, ly_a2 + 0.4, stroke=C_TEXT_PRI, sw=1.1)
    cv.line(rx0 + 45.5, ly_a2 - 5.2, rx0 + 50.5, ly_a2 - 5.2, stroke=C_TEXT_PRI, sw=0.95)
    cv.line(rx0 + 45.5, ly_a2 + 0.4, rx0 + 50.5, ly_a2 + 0.4, stroke=C_TEXT_PRI, sw=0.95)
    cv.marker(rx0 + 48.0, ly_a2 - 2.4, 2.0, shape="circle", fill=C_TEXT_PRI, stroke=C_BG, sw=0.35)
    cv.text(rx0 + 54.5, ly_a2, "Median and IQR", size=6.4, fill=C_TEXT_PRI)

    # Panel C: Four-site inter-lesion spacing (60 to 880 um)
    cv.text(10.0, y_r2 - 14.0, "C", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(lx0 + 0.5 * pw, y_r2 - 14.5, "Four-site spacing", size=9.0, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    d_vals = [60, 90, 130, 180, 250, 340, 460, 640, 880]
    yticks_c = [(0, "0"), (120, "120"), (240, "240"), (360, "360"), (480, "480")]
    sx_c, sy_c = cv.axes_2d(
        lx0, y_r2, pw, ph,
        xlim=(math.log10(50.0), math.log10(1020.0)), ylim=(0.0, 480.0),
        xticks=[(math.log10(d), str(d)) for d in (60, 130, 250, 460, 880)],
        yticks=[],
        xlabel="Inter-site spacing d (µm)",
        ylabel="",
        xgrid=True, ygrid=False, ylabel_offset=28.0, xlabel_offset=22.0,
    )
    for yv, _ in yticks_c:
        if yv > 0:
            cv.line(lx0, sy_c(yv), lx0 + pw, sy_c(yv), stroke=C_GRID, sw=0.45)
    _draw_colored_left_axis(cv, lx0, y_r2, ph, sy_c, yticks_c, "Total epithelial deaths", TOL["indigo"], ylabel_offset=28.0)
    sy_c_r = _draw_colored_right_axis(
        cv, lx0 + pw, y_r2, ph,
        ylim=(0.0, 4.0),
        yticks=[(0.0, "0"), (1.0, "1"), (2.0, "2"), (3.0, "3"), (4.0, "4")],
        ylabel="Stromal DAMP p95 (nM)", color=TOL["wine"], ylabel_offset=24.5,
    )

    add4 = 4.0 * sfloat(agg6["COAL_REF_1F_45FFU"].get("n_deaths_median"), 0.0)
    cv.line(lx0, sy_c(add4), lx0 + pw, sy_c(add4), stroke=C_CLONE, sw=0.85, dash="3,2")

    pts_c_d, up_c_d, lo_c_d = [], [], []
    pts_c_m = []
    for dv in d_vals:
        r = agg6[f"COAL_4F_d{dv:03d}"]
        px = sx_c(math.log10(float(dv)))
        dm = sfloat(r.get("n_deaths_median"), 0.0)
        dq1 = sfloat(r.get("n_deaths_q25"), 0.0)
        dq3 = sfloat(r.get("n_deaths_q75"), 0.0)
        mm = sfloat(r.get("stroma_damp_p95_peak_median"), 0.0)
        mq1 = sfloat(r.get("stroma_damp_p95_peak_q25"), 0.0)
        mq3 = sfloat(r.get("stroma_damp_p95_peak_q75"), 0.0)
        pts_c_d.append((px, sy_c(dm)))
        up_c_d.append((px, sy_c(min(476.0, dq3))))
        lo_c_d.append((px, sy_c(max(0.0, dq1))))
        pts_c_m.append((px, sy_c_r(mm)))
        yq1_m, yq3_m = sy_c_r(max(0.0, mq1)), sy_c_r(min(3.95, mq3))
        cv.line(px, yq1_m, px, yq3_m, stroke=TOL["wine"], sw=0.95, opacity=0.85)
        cv.line(px - 2.0, yq1_m, px + 2.0, yq1_m, stroke=TOL["wine"], sw=0.85, opacity=0.85)
        cv.line(px - 2.0, yq3_m, px + 2.0, yq3_m, stroke=TOL["wine"], sw=0.85, opacity=0.85)

    cv.polygon(up_c_d + list(reversed(lo_c_d)), fill=TOL["indigo"], opacity=0.16)
    cv.polyline(pts_c_d, stroke=TOL["indigo"], sw=SW_EMPH)
    cv.polyline(pts_c_m, stroke=TOL["wine"], sw=SW_LINE, dash="3.2,2.0")
    for px, py in pts_c_d:
        cv.marker(px, py, 2.2, shape="circle", fill=TOL["indigo"], stroke=C_BG, sw=0.45)
    for px, py in pts_c_m:
        cv.marker(px, py, 2.2, shape="diamond", fill=TOL["wine"], stroke=C_BG, sw=0.45)

    ly_c1, ly_c2 = y_r2 + ph + 35.5, y_r2 + ph + 47.0
    cv.line(lx0 - 12.0, ly_c1 - 2.3, lx0 + 0.0, ly_c1 - 2.3, stroke=TOL["indigo"], sw=SW_EMPH)
    cv.marker(lx0 - 6.0, ly_c1 - 2.3, 2.0, shape="circle", fill=TOL["indigo"], stroke=C_BG, sw=0.4)
    cv.text(lx0 + 3.0, ly_c1, "Total deaths", size=6.4, fill=C_TEXT_PRI)

    cv.line(lx0 + 58.0, ly_c1 - 2.3, lx0 + 70.0, ly_c1 - 2.3, stroke=TOL["wine"], sw=SW_LINE, dash="3.2,2.0")
    cv.marker(lx0 + 64.0, ly_c1 - 2.3, 2.1, shape="diamond", fill=TOL["wine"], stroke=C_BG, sw=0.4)
    cv.text(lx0 + 73.5, ly_c1, "Stromal DAMP p95", size=6.4, fill=C_TEXT_PRI)

    cv.line(lx0 - 12.0, ly_c2 - 2.3, lx0 + 0.0, ly_c2 - 2.3, stroke=C_CLONE, sw=0.9, dash="3,2")
    cv.text(lx0 + 3.0, ly_c2, "4 × single site", size=6.4, fill=C_TEXT_PRI)

    cv.rect(lx0 + 68.0, ly_c2 - 5.4, 11.0, 6.2, fill=C_INK, opacity=0.20)
    cv.line(lx0 + 68.0, ly_c2 - 2.3, lx0 + 79.0, ly_c2 - 2.3, stroke=C_TEXT_PRI, sw=1.1)
    cv.text(lx0 + 82.5, ly_c2, "Median (IQR)", size=6.4, fill=C_TEXT_PRI)

    # Panel D: Multi-site dose splitting at fixed 240 FFU total
    cv.text(258.0, y_r2 - 14.0, "D", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(rx0 + 0.5 * pw, y_r2 - 14.5, "Multi-site dose splitting", size=9.0, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    k_list = (1, 2, 4, 9, 16, 25)
    yticks_d = [(0, "0"), (150, "150"), (300, "300"), (450, "450"), (600, "600")]
    sx_d, sy_d = cv.axes_2d(
        rx0, y_r2, pw, ph,
        xlim=(math.log10(0.82), math.log10(31.0)), ylim=(0.0, 600.0),
        xticks=[(math.log10(kf), str(kf)) for kf in k_list],
        yticks=[],
        xlabel="Inoculation sites (240 FFU total)",
        ylabel="",
        xgrid=True, ygrid=False, ylabel_offset=28.0, xlabel_offset=22.0,
    )
    for yv, _ in yticks_d:
        if yv > 0:
            cv.line(rx0, sy_d(yv), rx0 + pw, sy_d(yv), stroke=C_GRID, sw=0.45)
    _draw_colored_left_axis(cv, rx0, y_r2, ph, sy_d, yticks_d, "Total epithelial deaths", TOL["indigo"], ylabel_offset=28.0)
    sy_d_r = cv.right_axis(
        rx0 + pw, y_r2, ph,
        ylim=(0.0, 800.0),
        yticks=[(0.0, "0"), (200.0, "200"), (400.0, "400"), (600.0, "600"), (800.0, "800")],
        ylabel="", color=TOL["teal"], ylabel_offset=29.0,
    )
    _svg_r90_text(cv, rx0 + pw + 29.5, y_r2 + 0.5 * ph, "Infected span ", " (µm)", size=FS_LABEL, fill=TOL["teal"], weight="bold", anchor="middle", rotate=-90.0)

    pts_k, up_k, lo_k = [], [], []
    pts_r, up_r, lo_r = [], [], []
    for kf in k_list:
        r = agg6[f"T001_M240_k{kf:02d}"]
        px = sx_d(math.log10(float(kf)))
        pts_k.append((px, sy_d(sfloat(r.get("n_deaths_median"), 0.0))))
        up_k.append((px, sy_d(min(595.0, sfloat(r.get("n_deaths_q75"), 0.0)))))
        lo_k.append((px, sy_d(max(0.0, sfloat(r.get("n_deaths_q25"), 0.0)))))
        pts_r.append((px, sy_d_r(sfloat(r.get("r90_invaded_peak_um_median"), 0.0))))
        up_r.append((px, sy_d_r(min(795.0, sfloat(r.get("r90_invaded_peak_um_q75"), 0.0)))))
        lo_r.append((px, sy_d_r(max(0.0, sfloat(r.get("r90_invaded_peak_um_q25"), 0.0)))))

    cv.polygon(up_k + list(reversed(lo_k)), fill=TOL["indigo"], opacity=0.16)
    cv.polygon(up_r + list(reversed(lo_r)), fill=TOL["teal"], opacity=0.14)
    cv.polyline(pts_k, stroke=TOL["indigo"], sw=SW_EMPH)
    cv.polyline(pts_r, stroke=TOL["teal"], sw=SW_LINE, dash="3.5,2.0")
    for px, py in pts_k:
        cv.marker(px, py, 2.3, shape="circle", fill=TOL["indigo"], stroke=C_BG, sw=0.45)
    for px, py in pts_r:
        cv.marker(px, py, 2.3, shape="triangle", fill=TOL["teal"], stroke=C_BG, sw=0.45)

    cv.line(rx0 - 8.0, ly_c1 - 2.3, rx0 + 4.0, ly_c1 - 2.3, stroke=TOL["indigo"], sw=SW_EMPH)
    cv.marker(rx0 - 2.0, ly_c1 - 2.3, 2.0, shape="circle", fill=TOL["indigo"], stroke=C_BG, sw=0.4)
    cv.text(rx0 + 7.5, ly_c1, "Total deaths", size=6.4, fill=C_TEXT_PRI)

    cv.line(rx0 + 62.0, ly_c1 - 2.3, rx0 + 74.0, ly_c1 - 2.3, stroke=TOL["teal"], sw=SW_LINE, dash="3.5,2.0")
    cv.marker(rx0 + 68.0, ly_c1 - 2.3, 2.0, shape="triangle", fill=TOL["teal"], stroke=C_BG, sw=0.4)
    _svg_r90_text(cv, rx0 + 77.5, ly_c1, "Infected span ", "", size=6.4, fill=C_TEXT_PRI)

    cv.rect(rx0 + 36.0, ly_c2 - 5.4, 11.0, 6.2, fill=C_INK, opacity=0.20)
    cv.line(rx0 + 36.0, ly_c2 - 2.3, rx0 + 47.0, ly_c2 - 2.3, stroke=C_TEXT_PRI, sw=1.1)
    cv.text(rx0 + 50.5, ly_c2, "Median (IQR)", size=6.4, fill=C_TEXT_PRI)

    # Panel E: Centered 5x5 viral-to-antiviral wavefront speed ratio
    cs = 27.0
    mw = 5 * cs
    ex_x = 178.0
    cv.text(122.0, y_r3 - 14.0, "E", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    et_x = ex_x + 0.5 * (mw + 38.0)
    cv.text(et_x, y_r3 - 14.5, "Wavefront speed ratio", size=9.0, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    rep_mults = ["0.55", "0.75", "1.00", "1.35", "1.80"]
    eva_mults = ["0.2", "0.5", "1.0", "2.5", "6.0"]
    for ir_idx in range(5):
        ry = y_r3 + (4 - ir_idx) * cs
        ym = ry + 0.5 * cs
        cv.line(ex_x - 3.0, ym, ex_x, ym, stroke=C_INK, sw=0.65)
        cv.text(ex_x - 5.2, ym + 2.4, rep_mults[ir_idx], size=6.8, fill=C_INK, anchor="end")
        for ie_idx in range(5):
            rx = ex_x + ie_idx * cs
            rec = agg6[f"STRAIN_r{ir_idx + 1}_e{ie_idx + 1}"]
            xv = sfloat(rec.get("xi_wave_ratio_median"), 0.0)
            u = min(1.0, max(0.0, xv / 0.60))
            cv.rect(rx, ry, cs, cs, fill=interp_palette(CMAP_SEQ_INDIGO_CLEAN, u), stroke=C_GRID, sw=0.4)
            txt_c = "#FFFFFF" if u > 0.58 else C_TEXT_PRI
            wt_c = "bold" if (ir_idx == 2 and ie_idx == 2) else "normal"
            cv.text(rx + 0.5 * cs, ym + 2.3, f"{xv:.2f}", size=6.8, fill=txt_c, weight=wt_c, anchor="middle")
            if ir_idx == 0:
                xm = rx + 0.5 * cs
                cv.line(xm, y_r3 + mw, xm, y_r3 + mw + 3.0, stroke=C_INK, sw=0.65)
                cv.text(xm, y_r3 + mw + 11.4, eva_mults[ie_idx], size=6.8, fill=C_INK, anchor="middle")

    cv.rect(ex_x, y_r3, mw, mw, fill="none", stroke=C_INK, sw=SW_AXIS)
    cv.rect(ex_x + 2 * cs + 0.9, y_r3 + 2 * cs + 0.9, cs - 1.8, cs - 1.8, fill="none", stroke=C_TEXT_PRI, sw=1.45)

    cv.text(ex_x + 0.5 * mw, y_r3 + mw + 23.5, "Relative viral ISGF3 antagonism", size=FS_LABEL, fill=C_TEXT_PRI, anchor="middle", weight="bold")
    cv.text(ex_x - 32.0, y_r3 + 0.5 * mw, "Relative viral replication rate", size=FS_LABEL, fill=C_TEXT_PRI, weight="bold", anchor="middle", rotate=-90.0)

    cb_x = ex_x + mw + 7.0
    cb_ticks_e = [(v / 0.60, f"{v:.2f}") for v in (0.00, 0.15, 0.30, 0.45, 0.60)]
    cv.colorbar_v(cb_x, y_r3, 7.5, mw, CMAP_SEQ_INDIGO_CLEAN, cb_ticks_e, "", title_offset=24.0)
    cbt_x, cbt_y = cb_x + 35.5, y_r3 + 0.5 * mw
    cv.els.append(
        f'<text x="{cbt_x:.2f}" y="{cbt_y:.2f}" font-family=\'{FONT_STACK}\' font-size="{FS_LABEL:.2f}" '
        f'fill="{C_TEXT_PRI}" font-weight="bold" text-anchor="middle" transform="rotate(-90.0 {cbt_x:.2f} {cbt_y:.2f})">'
        f'Speed ratio (<tspan font-style="italic">v</tspan><tspan font-size="5.3" dy="1.7">V</tspan>'
        f'<tspan dx="1.4" dy="-1.7">/</tspan><tspan dx="1.4" font-style="italic">v</tspan><tspan font-size="5.3" dy="1.7">AVP</tspan>'
        f'<tspan dy="-1.7">)</tspan></text>'
    )

    ly_e1 = y_r3 + mw + 37.5
    cv.rect(ex_x + 42.0, ly_e1 - 6.0, 7.2, 7.2, fill="none", stroke=C_TEXT_PRI, sw=1.35)
    cv.text(ex_x + 53.0, ly_e1 - 0.2, "Baseline", size=6.6, fill=C_TEXT_PRI)

    return cv.export(out_stem)


# ── Supplementary Figure S15: Variable Subsets & Lytic Gates (fig_s7) ────────
def _draw_dual_dose_panel(
    cv: SvgCanvas,
    *,
    letter: str,
    letter_x: float,
    title: str,
    px: float,
    py: float,
    pw: float,
    ph: float,
    specs: Sequence[tuple[float, str, str]],
    ref_x: float,
    xlabel: str,
    by_c: Mapping[str, Mapping[int, SnakeRow]],
) -> None:
    cv.text(letter_x, py - 14.0, letter, size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(px + 0.5 * pw, py - 14.0, title, size=FS_TITLE, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    yticks_l = [(0.0, "0"), (80.0, "80"), (160.0, "160"), (240.0, "240")]
    dlog2 = math.log10(2.0)
    lv_min, lv_max = 7.0 - 0.16 * dlog2, 7.0 + 3.40 * dlog2
    yticks_r = [
        (7.0, '10<tspan font-size="5.2" dy="-2.2">7</tspan>'),
        (7.0 + dlog2, '2×10<tspan font-size="5.2" dy="-2.2">7</tspan>'),
        (7.0 + 2.0 * dlog2, '4×10<tspan font-size="5.2" dy="-2.2">7</tspan>'),
        (7.0 + 3.0 * dlog2, '8×10<tspan font-size="5.2" dy="-2.2">7</tspan>'),
    ]

    sx, sy_l = cv.axes_2d(
        px, py, pw, ph,
        xlim=(-0.4, float(len(specs) - 1) + 0.4), ylim=(-12.8, 272.0),
        xticks=[(xv, xlbl) for xv, xlbl, _ in specs],
        yticks=[],
        xlabel=xlabel,
        ylabel="",
        xgrid=True, ygrid=False, xlabel_offset=22.5,
    )
    for yv, _ in yticks_l:
        cv.line(px, sy_l(yv), px + pw, sy_l(yv), stroke=C_GRID, sw=SW_GRID)

    _draw_colored_left_axis(cv, px, py, ph, sy_l, yticks_l, "Epithelial deaths", TOL["indigo"], ylabel_offset=31.0)
    sy_r = _draw_colored_right_axis(
        cv, px + pw, py, ph,
        ylim=(lv_min, lv_max),
        yticks=yticks_r,
        ylabel="Extracellular virion AUC (virion·h)",
        color=TOL["wine"],
        ylabel_offset=35.0,
    )

    cv.line(sx(ref_x), py, sx(ref_x), py + ph, stroke=C_INK, sw=0.85, dash="3.2,2.4", opacity=0.60)

    d_m, d_lo, d_hi = [], [], []
    v_m, v_lo, v_hi = [], [], []
    for xv, _xlbl, code in specs:
        rs = by_c[code]
        s_list = sorted(s for s in rs if s <= 6)
        ds = summary_stats(sfloat(rs[s].get("n_deaths")) for s in s_list)
        vs = summary_stats(sfloat(rs[s].get("v_tot_virions_auc")) for s in s_list)
        d_m.append((sx(xv), sy_l(ds["median"])))
        d_lo.append((sx(xv), sy_l(ds["q25"])))
        d_hi.append((sx(xv), sy_l(ds["q75"])))
        v_m.append((sx(xv), sy_r(math.log10(max(1.0, vs["median"])))))
        v_lo.append((sx(xv), sy_r(math.log10(max(1.0, vs["q25"])))))
        v_hi.append((sx(xv), sy_r(math.log10(max(1.0, vs["q75"])))))

    cv.polygon(d_hi + list(reversed(d_lo)), fill=TOL["indigo"], opacity=0.14)
    cv.polygon(v_hi + list(reversed(v_lo)), fill=TOL["wine"], opacity=0.14)
    cv.polyline(d_m, stroke=TOL["indigo"], sw=SW_LINE, dash="4,2")
    cv.polyline(v_m, stroke=TOL["wine"], sw=1.45)
    for xpt, ypt in d_m:
        cv.marker(xpt, ypt, 2.35, shape="square", fill=TOL["indigo"], stroke=C_BG, sw=0.50)
    for xpt, ypt in v_m:
        cv.marker(xpt, ypt, 2.35, shape="circle", fill=TOL["wine"], stroke=C_BG, sw=0.50)


def render_fig_s7_mosaicism_and_lytic_controls(
    s7_rows: Sequence[SnakeRow],
    out_stem: Path,
) -> tuple[Path, Path, Path]:
    by_c: dict[str, dict[int, SnakeRow]] = defaultdict(dict)
    for r in s7_rows:
        code = str(r.get("cond_code", "")).strip()
        sd = sint(r.get("seed"), -1)
        if code and sd >= 1:
            by_c[code][sd] = r
    base55 = by_c["MOS_ALL_D55_CV00"]

    cv = SvgCanvas(DOUBLE_W_PT, 508.0)

    y_top, h_top = 34.0, 148.0
    y_bot, h_bot = 286.0, 150.0
    x_l, w_l = 52.0, 186.0
    x_r, w_r = 300.0, 186.0

    cv_vals = [0.0, 10.0, 20.0, 30.0, 40.0]
    mod_series = [
        ("All 20 proteins", "MOS_ALL_D55", TOL["wine"], "circle", ""),
        ("IFN proteins (8)", "MOS_IFN_D55", TOL["indigo"], "square", "4,2.2"),
        ("Death proteins (12)", "MOS_DEATH_D55", TOL["teal"], "triangle", "2,1.8"),
    ]

    # Panel A: Extracellular virions by variable protein subset
    cv.text(14.0, 20.0, "A", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(x_l + 0.5 * w_l, 20.0, "Extracellular virions by variable proteins", size=FS_TITLE, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    sx_a, sy_a = cv.axes_2d(
        x_l, y_top, w_l, h_top,
        xlim=(-2.0, 42.0), ylim=(0.90, 3.00),
        xticks=[(0.0, "0"), (10.0, "10"), (20.0, "20"), (30.0, "30"), (40.0, "40")],
        yticks=[(1.0, "1.0"), (1.5, "1.5"), (2.0, "2.0"), (2.5, "2.5"), (3.0, "3.0")],
        xlabel="Protein synthesis CV (%)",
        ylabel="Relative virion AUC",
        xgrid=True, ygrid=True, ylabel_offset=31.0, xlabel_offset=22.5,
    )
    cv.line(x_l, sy_a(1.0), x_l + w_l, sy_a(1.0), stroke=C_INK, sw=0.85, dash="3.2,2.4", opacity=0.70)

    for _lbl, pref, col, shp, dash in mod_series:
        pts_m, pts_lo, pts_hi = [], [], []
        for cvp in cv_vals:
            code = "MOS_ALL_D55_CV00" if cvp == 0 else f"{pref}_CV{int(cvp):02d}"
            rs = by_c[code]
            vals = [
                sfloat(rs[s].get("v_tot_virions_auc")) / sfloat(base55[s].get("v_tot_virions_auc"))
                for s in sorted(rs) if s in base55
            ]
            st = summary_stats(vals)
            pts_m.append((sx_a(cvp), sy_a(st["median"])))
            pts_lo.append((sx_a(cvp), sy_a(st["q25"])))
            pts_hi.append((sx_a(cvp), sy_a(st["q75"])))
        cv.polygon(pts_hi + list(reversed(pts_lo)), fill=col, opacity=0.14)
        cv.polyline(pts_m, stroke=col, sw=SW_LINE, dash=dash)
        for px, py in pts_m:
            cv.marker(px, py, 2.35, shape=shp, fill=col, stroke=C_BG, sw=0.50)

    # Panel B: Epithelial deaths by variable protein subset
    cv.text(262.0, 20.0, "B", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(x_r + 0.5 * w_r, 20.0, "Epithelial deaths by variable proteins", size=FS_TITLE, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    sx_b, sy_b = cv.axes_2d(
        x_r, y_top, w_r, h_top,
        xlim=(-2.0, 42.0), ylim=(0.75, 2.40),
        xticks=[(0.0, "0"), (10.0, "10"), (20.0, "20"), (30.0, "30"), (40.0, "40")],
        yticks=[(0.8, "0.8"), (1.2, "1.2"), (1.6, "1.6"), (2.0, "2.0"), (2.4, "2.4")],
        xlabel="Protein synthesis CV (%)",
        ylabel="Relative epithelial deaths",
        xgrid=True, ygrid=True, ylabel_offset=31.0, xlabel_offset=22.5,
    )
    cv.line(x_r, sy_b(1.0), x_r + w_r, sy_b(1.0), stroke=C_INK, sw=0.85, dash="3.2,2.4", opacity=0.70)

    for _lbl, pref, col, shp, dash in mod_series:
        pts_m, pts_lo, pts_hi = [], [], []
        for cvp in cv_vals:
            code = "MOS_ALL_D55_CV00" if cvp == 0 else f"{pref}_CV{int(cvp):02d}"
            rs = by_c[code]
            vals = [
                sfloat(rs[s].get("n_deaths")) / max(1.0, sfloat(base55[s].get("n_deaths")))
                for s in sorted(rs) if s in base55
            ]
            st = summary_stats(vals)
            pts_m.append((sx_b(cvp), sy_b(st["median"])))
            pts_lo.append((sx_b(cvp), sy_b(st["q25"])))
            pts_hi.append((sx_b(cvp), sy_b(st["q75"])))
        cv.polygon(pts_hi + list(reversed(pts_lo)), fill=col, opacity=0.14)
        cv.polyline(pts_m, stroke=col, sw=SW_LINE, dash=dash)
        for px, py in pts_m:
            cv.marker(px, py, 2.35, shape=shp, fill=col, stroke=C_BG, sw=0.50)

    leg_ab_y1 = y_top + h_top + 40.5
    leg_ab_y2 = y_top + h_top + 53.5
    row1_ab = [
        (114.0, TOL["wine"], "circle", "", "All 20 proteins"),
        (214.0, TOL["indigo"], "square", "4,2.2", "IFN proteins (8)"),
        (316.0, TOL["teal"], "triangle", "2,1.8", "Death proteins (12)"),
    ]
    for lx, col, shp, dash, lbl in row1_ab:
        cv.line(lx, leg_ab_y1 - 2.3, lx + 13.0, leg_ab_y1 - 2.3, stroke=col, sw=SW_LINE, dash=dash)
        cv.marker(lx + 6.5, leg_ab_y1 - 2.3, 2.2, shape=shp, fill=col, stroke=C_BG, sw=0.45)
        cv.text(lx + 16.5, leg_ab_y1, lbl, size=6.8, fill=C_TEXT_PRI)

    cv.rect(164.0, leg_ab_y2 - 5.6, 12.0, 6.6, fill=C_INK, opacity=0.16)
    cv.line(164.0, leg_ab_y2 - 2.3, 176.0, leg_ab_y2 - 2.3, stroke=C_TEXT_PRI, sw=1.15)
    cv.text(179.5, leg_ab_y2, "Median (IQR)", size=6.8, fill=C_TEXT_PRI)

    cv.line(258.0, leg_ab_y2 - 2.3, 271.0, leg_ab_y2 - 2.3, stroke=C_INK, sw=0.85, dash="3.2,2.4")
    cv.text(274.5, leg_ab_y2, "Uniform tissue (CV = 0%)", size=6.8, fill=C_TEXT_PRI)

    # Panels C & D: Intracellular lytic gate controls (pore clearance and ADAR1 degradation)
    pore_specs = [
        (0.0, "0", "PORE_CLR_x0p0"),
        (1.0, "0.25", "PORE_CLR_x0p25"),
        (2.0, "0.5", "PORE_CLR_x0p5"),
        (3.0, "1", "MOS_ALL_D55_CV00"),
        (4.0, "2", "PORE_CLR_x2p0"),
        (5.0, "4", "PORE_CLR_x4p0"),
        (6.0, "8", "PORE_CLR_x8p0"),
    ]
    adar_specs = [
        (0.0, "0", "STING_ADAR1_x0p0"),
        (1.0, "0.5", "STING_ADAR1_x0p5"),
        (2.0, "1", "MOS_ALL_D55_CV00"),
        (3.0, "2", "STING_ADAR1_x2p0"),
        (4.0, "4", "STING_ADAR1_x4p0"),
    ]

    _draw_dual_dose_panel(
        cv,
        letter="C", letter_x=14.0,
        title="MLKL / GSDME pore clearance",
        px=50.0, py=y_bot, pw=154.0, ph=h_bot,
        specs=pore_specs, ref_x=3.0,
        xlabel="Relative pore clearance rate",
        by_c=by_c,
    )
    _draw_dual_dose_panel(
        cv,
        letter="D", letter_x=264.0,
        title="STING-driven ADAR1 degradation",
        px=310.0, py=y_bot, pw=154.0, ph=h_bot,
        specs=adar_specs, ref_x=2.0,
        xlabel="Relative ADAR1 degradation rate",
        by_c=by_c,
    )

    leg_cd_y1 = y_bot + h_bot + 40.5
    leg_cd_y2 = y_bot + h_bot + 53.5

    cv.line(134.0, leg_cd_y1 - 2.3, 147.0, leg_cd_y1 - 2.3, stroke=TOL["indigo"], sw=SW_LINE, dash="4,2")
    cv.marker(140.5, leg_cd_y1 - 2.3, 2.25, shape="square", fill=TOL["indigo"], stroke=C_BG, sw=0.45)
    cv.text(150.5, leg_cd_y1, "Epithelial deaths", size=6.8, fill=C_TEXT_PRI)

    cv.line(252.0, leg_cd_y1 - 2.3, 265.0, leg_cd_y1 - 2.3, stroke=TOL["wine"], sw=1.45)
    cv.marker(258.5, leg_cd_y1 - 2.3, 2.25, shape="circle", fill=TOL["wine"], stroke=C_BG, sw=0.45)
    cv.text(268.5, leg_cd_y1, "Extracellular virion AUC", size=6.8, fill=C_TEXT_PRI)

    cv.rect(164.0, leg_cd_y2 - 5.6, 12.0, 6.6, fill=C_INK, opacity=0.16)
    cv.line(164.0, leg_cd_y2 - 2.3, 176.0, leg_cd_y2 - 2.3, stroke=C_TEXT_PRI, sw=1.15)
    cv.text(179.5, leg_cd_y2, "Median (IQR)", size=6.8, fill=C_TEXT_PRI)

    cv.line(258.0, leg_cd_y2 - 2.3, 271.0, leg_cd_y2 - 2.3, stroke=C_INK, sw=0.85, dash="3.2,2.4")
    cv.text(274.5, leg_cd_y2, "Reference rate (1)", size=6.8, fill=C_TEXT_PRI)

    return cv.export(out_stem)


# ── Public Entry Point & CLI ──────────────────────────────────────────────────
def generate_all(out_dir: Path) -> list[Path]:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    agg6, s6_rows, fronts_l1600, agg7, s7_rows, baseline_stats = load_scaling_and_heterogeneity_data()

    written: list[Path] = []
    written.extend(
        render_fig_r8_spatial_scaling_and_coalescence(
            agg6, fronts_l1600, out_dir / "fig_r8_spatial_scaling_and_coalescence"
        )
    )
    written.extend(
        render_fig_r9_mosaicism_and_sentinels(
            agg7, out_dir / "fig_r9_mosaicism_and_sentinels", s7_rows=s7_rows
        )
    )
    written.extend(
        render_fig_s6_strain_phase_and_foci(
            agg6, baseline_stats, out_dir / "fig_s6_strain_phase_and_foci", s6_rows=s6_rows
        )
    )
    written.extend(
        render_fig_s7_mosaicism_and_lytic_controls(
            s7_rows, out_dir / "fig_s7_mosaicism_and_lytic_controls"
        )
    )
    return written


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Render Section 2.6 spatial scaling and host heterogeneity figures (Figures 13, 14, S14, S15)."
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
