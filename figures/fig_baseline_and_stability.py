#!/usr/bin/env python3
"""
Standalone generator for Section 2.1 baseline dynamics, radial kymographs,
homeostasis stability, and numerical convergence figures:
  - fig_r1_baseline_spatiotemporal.{svg,pdf,png}  (Main Figure 4)
  - fig_r2_radial_kymographs.{svg,pdf,png}        (Main Figure 5)
  - fig_s2_homeostasis_stability.{svg,pdf,png}    (Supplementary Figure S5)
  - fig_s2b_numerical_convergence.{svg,pdf,png}   (Supplementary Figure S6)
"""

from __future__ import annotations

import argparse
import json
import math
import subprocess
import sys
from html import escape
from pathlib import Path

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
    CMAP_SEQ_INDIGO,
    DOUBLE_W_PT,
    FONT_STACK,
    FS_ANNOT,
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
    SvgCanvas,
    interp_palette,
    read_csv_rows,
    sfloat,
    sint,
)

BASELINE_DIR = RELEASE_ROOT / "results" / "01_baseline_and_stability"
SENS_DIR = RELEASE_ROOT / "results" / "03_identifiability_and_sensitivity"
FS_STAGE2_TITLE = 9.90

REGIME_META = [
    ("rapid_containment", "Rapid containment", TOL["teal"], "circle"),
    ("focal_clearance", "Focal clearance", TOL["indigo"], "square"),
    ("viral_persistence", "Viral persistence", TOL["olive"], "diamond"),
    ("hyperinflammatory", "Hyperinflammatory", TOL["wine"], "triangle"),
]


# ── Grid Interpolation & Marching-Squares Contours (Main Fig. 5) ──────────────
def bilerp_grid(grid: list[list[float]], xs: list[float], ys: list[float], xq: float, yq: float) -> float:
    nx, ny = len(xs), len(ys)
    if xq <= xs[0]:
        ix0, ix1, tx = 0, 0, 0.0
    elif xq >= xs[-1]:
        ix0, ix1, tx = nx - 1, nx - 1, 0.0
    else:
        ix0 = 0
        while ix0 < nx - 2 and xs[ix0 + 1] < xq:
            ix0 += 1
        ix1 = ix0 + 1
        tx = (xq - xs[ix0]) / max(xs[ix1] - xs[ix0], 1e-12)

    if yq <= ys[0]:
        iy0, iy1, ty = 0, 0, 0.0
    elif yq >= ys[-1]:
        iy0, iy1, ty = ny - 1, ny - 1, 0.0
    else:
        iy0 = 0
        while iy0 < ny - 2 and ys[iy0 + 1] < yq:
            iy0 += 1
        iy1 = iy0 + 1
        ty = (yq - ys[iy0]) / max(ys[iy1] - ys[iy0], 1e-12)

    v00 = grid[ix0][iy0]
    v10 = grid[ix1][iy0]
    v01 = grid[ix0][iy1]
    v11 = grid[ix1][iy1]
    v0 = v00 * (1.0 - tx) + v10 * tx
    v1 = v01 * (1.0 - tx) + v11 * tx
    return v0 * (1.0 - ty) + v1 * ty


def marching_squares_polylines(
    grid: list[list[float]], xs: list[float], ys: list[float], level: float
) -> list[list[tuple[float, float]]]:
    segs: list[tuple[tuple[float, float], tuple[float, float]]] = []
    nx, ny = len(xs), len(ys)

    def interp_pt(p1: tuple[float, float], p2: tuple[float, float], v1: float, v2: float) -> tuple[float, float]:
        dv = v2 - v1
        t = 0.5 if abs(dv) < 1e-12 else min(max((level - v1) / dv, 0.0), 1.0)
        return (p1[0] + t * (p2[0] - p1[0]), p1[1] + t * (p2[1] - p1[1]))

    for ix in range(nx - 1):
        x0, x1 = xs[ix], xs[ix + 1]
        for iy in range(ny - 1):
            y0, y1 = ys[iy], ys[iy + 1]
            v00 = grid[ix][iy]
            v10 = grid[ix + 1][iy]
            v11 = grid[ix + 1][iy + 1]
            v01 = grid[ix][iy + 1]

            idx = 0
            if v00 >= level:
                idx |= 1
            if v10 >= level:
                idx |= 2
            if v11 >= level:
                idx |= 4
            if v01 >= level:
                idx |= 8
            if idx == 0 or idx == 15:
                continue

            p_bot = interp_pt((x0, y0), (x1, y0), v00, v10)
            p_rgt = interp_pt((x1, y0), (x1, y1), v10, v11)
            p_top = interp_pt((x0, y1), (x1, y1), v01, v11)
            p_lft = interp_pt((x0, y0), (x0, y1), v00, v01)

            table = {
                1: [(p_lft, p_bot)],
                2: [(p_bot, p_rgt)],
                3: [(p_lft, p_rgt)],
                4: [(p_rgt, p_top)],
                5: [(p_lft, p_top), (p_bot, p_rgt)],
                6: [(p_bot, p_top)],
                7: [(p_lft, p_top)],
                8: [(p_lft, p_top)],
                9: [(p_bot, p_top)],
                10: [(p_lft, p_bot), (p_rgt, p_top)],
                11: [(p_rgt, p_top)],
                12: [(p_lft, p_rgt)],
                13: [(p_bot, p_rgt)],
                14: [(p_lft, p_bot)],
            }
            for a, b in table[idx]:
                segs.append((a, b))

    used = [False] * len(segs)
    chains: list[list[tuple[float, float]]] = []
    tol2 = 1e-6
    for i in range(len(segs)):
        if used[i]:
            continue
        used[i] = True
        chain = [segs[i][0], segs[i][1]]
        changed = True
        while changed:
            changed = False
            for j in range(len(segs)):
                if used[j]:
                    continue
                a, b = segs[j]
                if (chain[-1][0] - a[0]) ** 2 + (chain[-1][1] - a[1]) ** 2 <= tol2:
                    chain.append(b)
                    used[j] = True
                    changed = True
                elif (chain[-1][0] - b[0]) ** 2 + (chain[-1][1] - b[1]) ** 2 <= tol2:
                    chain.append(a)
                    used[j] = True
                    changed = True
                elif (chain[0][0] - b[0]) ** 2 + (chain[0][1] - b[1]) ** 2 <= tol2:
                    chain.insert(0, a)
                    used[j] = True
                    changed = True
                elif (chain[0][0] - a[0]) ** 2 + (chain[0][1] - a[1]) ** 2 <= tol2:
                    chain.insert(0, b)
                    used[j] = True
                    changed = True
        chains.append(chain)
    return chains


# ── Spatiotemporal & Kymograph SVG Builder (Figs. 4, 5, S5) ───────────────────
class SpatiotemporalSvg:
    """SVG builder supporting halo contour labels, bands, and clipped contour overlays."""

    def __init__(self, width_pt: float, height_pt: float) -> None:
        self.w = width_pt
        self.h = height_pt
        self.defs: list[str] = []
        self.els: list[str] = [
            f'<rect x="0" y="0" width="{width_pt:.2f}" height="{height_pt:.2f}" fill="{C_BG}"/>'
        ]

    def add(self, s: str) -> None:
        self.els.append(s)

    def text(
        self,
        x: float,
        y: float,
        txt: str,
        size: float = FS_LABEL,
        fill: str = C_INK,
        weight: str = "400",
        anchor: str = "start",
        rotate: float | None = None,
        halo: bool = False,
    ) -> None:
        tr = f' transform="rotate({rotate:.1f} {x:.2f} {y:.2f})"' if rotate is not None else ""
        hl = f' stroke="{C_BG}" stroke-width="2.4" stroke-linejoin="round" paint-order="stroke fill"' if halo else ""
        self.els.append(
            f'<text x="{x:.2f}" y="{y:.2f}" fill="{fill}" font-family=\'{FONT_STACK}\' '
            f'font-size="{size:.2f}" font-weight="{weight}" text-anchor="{anchor}"{tr}{hl} '
            f'style="font-variant-numeric: tabular-nums;">{escape(txt)}</text>'
        )

    def line(
        self,
        x1: float,
        y1: float,
        x2: float,
        y2: float,
        stroke: str = C_INK,
        sw: float = SW_AXIS,
        dash: str | None = None,
        opacity: float = 1.0,
    ) -> None:
        da = f' stroke-dasharray="{dash}"' if dash else ""
        op = f' stroke-opacity="{opacity:.3f}"' if opacity < 0.999 else ""
        self.els.append(
            f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" '
            f'stroke="{stroke}" stroke-width="{sw:.3f}"{da}{op} stroke-linecap="butt"/>'
        )

    def rect(
        self,
        x: float,
        y: float,
        w: float,
        h: float,
        fill: str = "none",
        stroke: str = "none",
        sw: float = SW_AXIS,
        opacity: float = 1.0,
        rx: float = 0.0,
    ) -> None:
        op = f' fill-opacity="{opacity:.3f}"' if opacity < 0.999 and fill != "none" else ""
        rxs = f' rx="{rx:.2f}"' if rx > 0 else ""
        self.els.append(
            f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" '
            f'fill="{fill}" stroke="{stroke}" stroke-width="{sw:.3f}"{op}{rxs}/>'
        )

    def polyline(
        self,
        pts: list[tuple[float, float]],
        stroke: str,
        sw: float = SW_LINE,
        dash: str | None = None,
        opacity: float = 1.0,
    ) -> None:
        if len(pts) < 2:
            return
        d = "M " + " L ".join(f"{px:.2f} {py:.2f}" for px, py in pts)
        da = f' stroke-dasharray="{dash}"' if dash else ""
        op = f' stroke-opacity="{opacity:.3f}"' if opacity < 0.999 else ""
        self.els.append(
            f'<path d="{d}" fill="none" stroke="{stroke}" stroke-width="{sw:.3f}" '
            f'stroke-linejoin="round" stroke-linecap="round"{da}{op}/>'
        )

    def band(self, xs: list[float], y_lo: list[float], y_hi: list[float], fill: str, opacity: float = 0.20) -> None:
        if len(xs) < 2:
            return
        upper = [f"{x:.2f} {y:.2f}" for x, y in zip(xs, y_hi)]
        lower = [f"{x:.2f} {y:.2f}" for x, y in zip(reversed(xs), reversed(y_lo))]
        d = "M " + " L ".join(upper + lower) + " Z"
        self.els.append(f'<path d="{d}" fill="{fill}" fill-opacity="{opacity:.3f}" stroke="none"/>')

    def marker(
        self,
        x: float,
        y: float,
        shape: str,
        color: str,
        size: float = 2.4,
        filled: bool = True,
        edge: str | None = None,
    ) -> None:
        fill = color if filled else C_BG
        stroke = edge if edge else color
        sw = 0.85
        if shape == "circle":
            self.els.append(
                f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{size:.2f}" fill="{fill}" stroke="{stroke}" stroke-width="{sw:.2f}"/>'
            )
        elif shape == "square":
            s = size * 1.75
            self.els.append(
                f'<rect x="{x - s / 2:.2f}" y="{y - s / 2:.2f}" width="{s:.2f}" height="{s:.2f}" fill="{fill}" stroke="{stroke}" stroke-width="{sw:.2f}"/>'
            )
        elif shape == "triangle":
            r = size * 1.25
            p1 = f"{x:.2f},{y - r:.2f}"
            p2 = f"{x - r * 0.92:.2f},{y + r * 0.72:.2f}"
            p3 = f"{x + r * 0.92:.2f},{y + r * 0.72:.2f}"
            self.els.append(
                f'<polygon points="{p1} {p2} {p3}" fill="{fill}" stroke="{stroke}" stroke-width="{sw:.2f}"/>'
            )
        elif shape == "diamond":
            r = size * 1.25
            pts = f"{x:.2f},{y - r:.2f} {x + r:.2f},{y:.2f} {x:.2f},{y + r:.2f} {x - r:.2f},{y:.2f}"
            self.els.append(
                f'<polygon points="{pts}" fill="{fill}" stroke="{stroke}" stroke-width="{sw:.2f}"/>'
            )

    def save_all(self, stem_path: Path) -> tuple[Path, Path, Path]:
        stem_path.parent.mkdir(parents=True, exist_ok=True)
        svg_path = stem_path.with_suffix(".svg")
        pdf_path = stem_path.with_suffix(".pdf")
        png_path = stem_path.with_suffix(".png")
        defs_block = f"<defs>{''.join(self.defs)}</defs>\n" if self.defs else ""
        content = (
            f'<?xml version="1.0" encoding="UTF-8"?>\n'
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{self.w:.2f}pt" height="{self.h:.2f}pt" '
            f'viewBox="0 0 {self.w:.2f} {self.h:.2f}">\n'
            f"{defs_block}"
            + "\n".join(self.els)
            + "\n</svg>\n"
        )
        svg_path.write_text(content, encoding="utf-8")
        subprocess.run(["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)], check=True)
        subprocess.run(
            ["rsvg-convert", "-d", "300", "-p", "300", "-b", "white", "-f", "png", "-o", str(png_path), str(svg_path)],
            check=True,
        )
        return svg_path, pdf_path, png_path


def draw_cartesian_axes(
    cv: SpatiotemporalSvg,
    x0: float,
    y0: float,
    w: float,
    h: float,
    xlim: tuple[float, float],
    ylim: tuple[float, float],
    xticks: list[tuple[float, str]],
    yticks: list[tuple[float, str]],
    xlabel: str,
    ylabel: str,
    panel_letter: str = "",
    panel_title: str = "",
    ylog: bool = False,
    box: bool = False,
    ylabel_offset: float = 34.0,
    xlabel_offset: float = 24.0,
    letter_x: float | None = None,
    title_align: str = "left",
    label_color: str = C_INK,
) -> tuple:
    def mx(v: float) -> float:
        return x0 + (v - xlim[0]) / (xlim[1] - xlim[0]) * w

    def my(v: float) -> float:
        if ylog:
            lv = math.log10(max(v, 1e-30))
            l0, l1 = math.log10(ylim[0]), math.log10(ylim[1])
            return y0 + h - (lv - l0) / (l1 - l0) * h
        return y0 + h - (v - ylim[0]) / (ylim[1] - ylim[0]) * h

    cv.rect(x0, y0, w, h, fill=C_BG, stroke="none")
    for xv, _ in xticks:
        px = mx(xv)
        if x0 + 0.5 < px < x0 + w - 0.5:
            cv.line(px, y0, px, y0 + h, stroke=C_GRID, sw=SW_GRID)
    for yv, _ in yticks:
        py = my(yv)
        if y0 + 0.5 < py < y0 + h - 0.5:
            cv.line(x0, py, x0 + w, py, stroke=C_GRID, sw=SW_GRID)

    if panel_letter:
        lx = letter_x if letter_x is not None else (x0 - ylabel_offset - 5.0)
        cv.text(lx, y0 - 8.5, panel_letter, size=FS_LETTER, fill=C_TEXT_PRI, weight="700")
    if panel_title:
        tx = (x0 + w / 2.0) if title_align == "center" else x0
        ta = "middle" if title_align == "center" else "start"
        cv.text(tx, y0 - 8.5, panel_title, size=FS_STAGE2_TITLE, fill=C_TEXT_PRI, weight="600", anchor=ta)

    tlen = 3.2
    for xv, xlbl in xticks:
        px = mx(xv)
        cv.line(px, y0 + h, px, y0 + h + tlen, stroke=C_INK, sw=SW_TICK)
        if xlbl:
            cv.text(px, y0 + h + 11.5, xlbl, size=FS_TICK, fill=C_INK, anchor="middle")
    for yv, ylbl in yticks:
        py = my(yv)
        cv.line(x0 - tlen, py, x0, py, stroke=C_INK, sw=SW_TICK)
        if ylbl:
            cv.text(x0 - 5.2, py + 2.8, ylbl, size=FS_TICK, fill=C_INK, anchor="end")

    if xlabel:
        cv.text(x0 + w / 2.0, y0 + h + xlabel_offset, xlabel, size=FS_LABEL, fill=label_color, weight="600", anchor="middle")
    if ylabel:
        cv.text(
            x0 - ylabel_offset,
            y0 + h / 2.0,
            ylabel,
            size=FS_LABEL,
            fill=label_color,
            weight="600",
            anchor="middle",
            rotate=-90.0,
        )

    if box:
        cv.rect(x0, y0, w, h, fill="none", stroke=C_INK, sw=SW_AXIS)
    else:
        cv.line(x0, y0, x0, y0 + h, stroke=C_INK, sw=SW_AXIS)
        cv.line(x0, y0 + h, x0 + w, y0 + h, stroke=C_INK, sw=SW_AXIS)

    return mx, my


# ── Supplementary Figure S5: Pre-Infection Homeostasis & Stability ─────────────
def build_fig_s2_homeostasis_stability(out_dir: Path) -> tuple[Path, Path, Path]:
    jac_rows = read_csv_rows(BASELINE_DIR / "homeostasis_jacobian_spectrum.csv")
    mock_rows = read_csv_rows(BASELINE_DIR / "homeostasis_mock_3d_240h_timeseries.csv")
    ster_rows = read_csv_rows(BASELINE_DIR / "homeostasis_sterile_3d_pulse_240h_timeseries.csv")
    pert_ts_rows = read_csv_rows(BASELINE_DIR / "homeostasis_single_cell_pulses_timeseries.csv")

    ranks = [sint(r["mode_rank"]) for r in jac_rows]
    taus = [sfloat(r["relaxation_tau_h"]) for r in jac_rows]

    ster_3d_pts: list[tuple[float, float]] = [
        (sfloat(r["time_h"]), max(sfloat(r["max_rel_deviation"], 0.0), 1e-6))
        for r in ster_rows
    ]

    cv = SpatiotemporalSvg(DOUBLE_W_PT, 424.0)
    mxA, myA = draw_cartesian_axes(
        cv,
        x0=48.0,
        y0=24.0,
        w=450.0,
        h=116.0,
        xlim=(1.0, 80.0),
        ylim=(1e-6, 1200.0),
        xticks=[(1, "1"), (20, "20"), (40, "40"), (60, "60"), (80, "80")],
        yticks=[(1e-6, "10⁻⁶"), (1e-4, "10⁻⁴"), (1e-2, "10⁻²"), (1.0, "10⁰"), (100.0, "10²")],
        xlabel="Eigenmode rank k (1 = slowest, 80 = fastest)",
        ylabel="",
        panel_letter="A",
        panel_title="Resting-state Jacobian spectrum",
        ylog=True,
        box=False,
        ylabel_offset=30.0,
        xlabel_offset=20.0,
        letter_x=8.0,
        title_align="center",
        label_color=C_TEXT_PRI,
    )
    ym_a = 24.0 + 116.0 / 2.0
    cv.els.append(
        f'<text x="14.5" y="{ym_a:.2f}" font-family=\'{FONT_STACK}\' font-size="{FS_LABEL:.2f}" '
        f'font-weight="600" fill="{C_TEXT_PRI}" text-anchor="middle" transform="rotate(-90 14.5 {ym_a:.2f})">'
        'Recovery time <tspan font-style="italic">τ</tspan>'
        '<tspan font-size="6.0" dy="1.8">k</tspan>'
        '<tspan dx="2.5" dy="-1.8">(h)</tspan></text>'
    )
    cv.line(mxA(1), myA(240.0), mxA(80), myA(240.0), stroke=TOL["teal"], sw=1.1, dash="5,3")
    cv.line(mxA(1), myA(120.0), mxA(80), myA(120.0), stroke=TOL["rose"], sw=1.1, dash="2.5,2.5")
    cv.polyline([(mxA(k), myA(t)) for k, t in zip(ranks, taus)], stroke=TOL["indigo"], sw=SW_EMPH)
    cv.marker(mxA(1), myA(taus[0]), "circle", TOL["indigo"], size=2.6)
    cv.marker(mxA(80), myA(taus[-1]), "circle", TOL["indigo"], size=2.6)

    leg_a_y = 24.0 + 116.0 + 33.0
    leg_a_items = [
        (72.0, TOL["indigo"], None, "Active eigenmodes (80)"),
        (214.0, TOL["teal"], "5,3", "240 h uninfected test"),
        (352.0, TOL["rose"], "2.5,2.5", "120 h infection window"),
    ]
    for lx, col, dsh, lbl in leg_a_items:
        cv.line(lx, leg_a_y - 2.3, lx + 16.0, leg_a_y - 2.3, stroke=col, sw=1.3 if dsh is None else 1.15, dash=dsh)
        cv.text(lx + 20.0, leg_a_y, lbl, size=7.4, fill=C_TEXT_PRI)

    # Panel B: Cytokine pulse relaxation (0..240 h)
    pert_ts_by_sc: dict[str, list[tuple[float, float]]] = {}
    for r in pert_ts_rows:
        t_val = sfloat(r["time_h"])
        pert_ts_by_sc.setdefault(str(r["scenario"]), []).append((t_val, max(sfloat(r["rel_dev"]), 1e-6)))

    mxB, myB = draw_cartesian_axes(
        cv,
        x0=48.0,
        y0=206.0,
        w=198.0,
        h=134.0,
        xlim=(0.0, 240.0),
        ylim=(3e-7, 600.0),
        xticks=[(0.0, "0"), (48.0, "48"), (96.0, "96"), (144.0, "144"), (192.0, "192"), (240.0, "240")],
        yticks=[(1e-6, "10⁻⁶"), (1e-4, "10⁻⁴"), (1e-2, "10⁻²"), (1.0, "10⁰"), (100.0, "10²")],
        xlabel="Time after stimulus start (h)",
        ylabel="",
        panel_letter="B",
        panel_title="Cytokine pulse relaxation",
        ylog=True,
        ylabel_offset=30.0,
        xlabel_offset=20.0,
        letter_x=8.0,
        title_align="center",
        label_color=C_TEXT_PRI,
    )
    ym_b = 206.0 + 134.0 / 2.0
    cv.els.append(
        f'<text x="14.5" y="{ym_b:.2f}" font-family=\'{FONT_STACK}\' font-size="{FS_LABEL:.2f}" '
        f'font-weight="600" fill="{C_TEXT_PRI}" text-anchor="middle" transform="rotate(-90 14.5 {ym_b:.2f})">'
        'Relative state deviation <tspan font-style="italic">Δ</tspan>'
        '<tspan font-size="6.0" dy="1.8">rel</tspan></text>'
    )
    series_b = [
        ("pulse_TNF_0p05nM_1h", TOL["wine"], "3.5,2", "triangle"),
        ("pulse_IFNG_0p10nM_1h", TOL["purple"], None, "square"),
        ("pulse_IFNI_0p10nM_1h", TOL["indigo"], "5,2.5", "circle"),
        ("pulse_DAMP_10nM_1h", TOL["olive"], "1.5,2", "diamond"),
    ]
    for sc_id, col, dsh, mk in series_b:
        pts_raw = pert_ts_by_sc[sc_id]
        cv.polyline([(mxB(t), myB(v)) for t, v in pts_raw], stroke=col, sw=SW_LINE, dash=dsh)
        for t_mark in (48.0, 96.0, 144.0, 192.0, 240.0):
            v_mark = min(pts_raw, key=lambda p: abs(p[0] - t_mark))[1]
            cv.marker(mxB(t_mark), myB(v_mark), mk, col, size=2.0)

    cv.polyline([(mxB(t), myB(v)) for t, v in ster_3d_pts], stroke=TOL["green"], sw=SW_EMPH)
    for t_mark in (48.0, 96.0, 144.0, 192.0, 240.0):
        v_mark = min(ster_3d_pts, key=lambda p: abs(p[0] - t_mark))[1]
        cv.marker(mxB(t_mark), myB(v_mark), "circle", TOL["green"], size=2.15)

    leg_b_y0 = 206.0 + 134.0 + 34.5
    leg_b_specs = [
        (10.0, leg_b_y0, TOL["green"], None, "circle", "3D 90th-percentile tissue deviation (r ≤ 50 µm bolus)"),
        (10.0, leg_b_y0 + 13.0, TOL["wine"], "3.5,2", "triangle", "0D max (1 h pulse): TNF (0.05 nM)"),
        (152.0, leg_b_y0 + 13.0, TOL["purple"], None, "square", "0D max (1 h pulse): IFN-II (0.1 nM)"),
        (10.0, leg_b_y0 + 26.0, TOL["indigo"], "5,2.5", "circle", "0D max (1 h pulse): IFN-I (0.1 nM)"),
        (152.0, leg_b_y0 + 26.0, TOL["olive"], "1.5,2", "diamond", "0D max (1 h pulse): DAMP (10 nM)"),
    ]
    for lx, ly, col, dsh, mk, lbl in leg_b_specs:
        cv.line(lx, ly - 2.2, lx + 12.5, ly - 2.2, stroke=col, sw=SW_EMPH if col == TOL["green"] else SW_LINE, dash=dsh)
        cv.marker(lx + 6.25, ly - 2.2, mk, col, size=1.8)
        cv.text(lx + 15.5, ly, lbl, size=6.65, fill=C_TEXT_PRI)

    # Panel C: 240 h full-scale 3D uninfected tissue homeostasis
    mxC, myC = draw_cartesian_axes(
        cv,
        x0=296.0,
        y0=206.0,
        w=202.0,
        h=134.0,
        xlim=(0.0, 240.0),
        ylim=(1e-4, 120.0),
        xticks=[(0, "0"), (48, "48"), (96, "96"), (144, "144"), (192, "192"), (240, "240")],
        yticks=[(1e-4, "10⁻⁴"), (1e-2, "10⁻²"), (1.0, "10⁰"), (100.0, "10²")],
        xlabel="Uninfected simulation time (h)",
        ylabel="Mean extracellular field (nM)",
        panel_letter="C",
        panel_title="Uninfected 3D tissue homeostasis",
        ylog=True,
        ylabel_offset=28.0,
        xlabel_offset=20.0,
        letter_x=256.0,
        title_align="center",
        label_color=C_TEXT_PRI,
    )
    ts_m = [sfloat(r["time_h"]) for r in mock_rows]
    tonic_specs = [
        ("mean_cxcl8", TOL["indigo"], None, "circle", "CXCL8"),
        ("mean_ccl2", TOL["teal"], "5,2.5", "square", "CCL2"),
        ("mean_ifni", TOL["rose"], None, "triangle", "IFN-I"),
        ("mean_ifniii", TOL["purple"], "2,2", "diamond", "IFN-III"),
    ]
    for col_nm, col, dsh, mk, _lbl in tonic_specs:
        ys = [sfloat(r[col_nm]) for r in mock_rows]
        cv.polyline([(mxC(t), myC(v)) for t, v in zip(ts_m, ys)], stroke=col, sw=SW_LINE, dash=dsh)
        for t, v in zip(ts_m[::6], ys[::6]):
            cv.marker(mxC(t), myC(v), mk, col, size=2.0)

    leg_c_positions = [
        (334.0, leg_b_y0),
        (420.0, leg_b_y0),
        (334.0, leg_b_y0 + 13.0),
        (420.0, leg_b_y0 + 13.0),
    ]
    for (lx, ly), (_cn, col, dsh, mk, lbl) in zip(leg_c_positions, tonic_specs):
        cv.line(lx, ly - 2.2, lx + 15.0, ly - 2.2, stroke=col, sw=SW_LINE, dash=dsh)
        cv.marker(lx + 7.5, ly - 2.2, mk, col, size=1.8)
        cv.text(lx + 19.0, ly, lbl, size=7.1, fill=C_TEXT_PRI)

    return cv.save_all(out_dir / "fig_s2_homeostasis_stability")


# ── Main Figure 4: Baseline 3D Spatiotemporal Dynamics (100 Seeds, 0-120 h) ───
def build_fig_r1_baseline_spatiotemporal(out_dir: Path) -> tuple[Path, Path, Path]:
    ts_rows = read_csv_rows(BASELINE_DIR / "baseline_ensemble_timeseries.csv")
    times = [sfloat(r["time_h"]) for r in ts_rows]

    def col_arr(name: str) -> list[float]:
        return [sfloat(r[name]) for r in ts_rows]

    def mean_sd(prefix: str, scale: float = 1.0) -> tuple[list[float], list[float], list[float]]:
        m = [v * scale for v in col_arr(f"{prefix}_mean")]
        s = [v * scale for v in col_arr(f"{prefix}_sd")]
        lo = [max(0.0, mv - sv) for mv, sv in zip(m, s)]
        hi = [mv + sv for mv, sv in zip(m, s)]
        return m, lo, hi

    def plot_log_masked(
        cv_obj: SpatiotemporalSvg,
        xs_px: list[float],
        my_fn,
        center: list[float],
        lo: list[float],
        hi: list[float],
        color: str,
        sw: float,
        dash: str | None = None,
        floor: float = 1e-2,
        band_opacity: float = 0.16,
    ) -> None:
        n = len(xs_px)
        i = 0
        while i < n:
            if center[i] < floor:
                i += 1
                continue
            j = i
            while j < n and center[j] >= floor:
                j += 1
            if j - i >= 2:
                seg_x = xs_px[i:j]
                seg_lo = [my_fn(max(lo[k], floor)) for k in range(i, j)]
                seg_hi = [my_fn(max(hi[k], floor)) for k in range(i, j)]
                cv_obj.band(seg_x, seg_lo, seg_hi, fill=color, opacity=band_opacity)
            i = j

        pts: list[tuple[float, float]] = []
        for k in range(n):
            v = center[k]
            if v >= floor:
                if not pts and k > 0 and center[k - 1] < floor:
                    dv = v - center[k - 1]
                    frac = 0.0 if dv <= 0 else (floor - center[k - 1]) / dv
                    x_cross = xs_px[k - 1] + frac * (xs_px[k] - xs_px[k - 1])
                    pts.append((x_cross, my_fn(floor)))
                pts.append((xs_px[k], my_fn(v)))
            else:
                if pts:
                    dv = center[k - 1] - v
                    frac = 0.0 if dv <= 0 else (center[k - 1] - floor) / dv
                    x_cross = xs_px[k - 1] + frac * (xs_px[k] - xs_px[k - 1])
                    pts.append((x_cross, my_fn(floor)))
                    cv_obj.polyline(pts, stroke=color, sw=sw, dash=dash)
                    pts = []
        if len(pts) >= 2:
            cv_obj.polyline(pts, stroke=color, sw=sw, dash=dash)

    cv = SpatiotemporalSvg(DOUBLE_W_PT, 488.0)

    xL, wL = 46.0, 188.0
    xR, wR = 290.0, 180.0
    y_r1, h_r1 = 24.0, 136.0
    y_r2, h_r2 = 272.0, 136.0

    # Panel A: Stepwise infection waves
    mxA, myA = draw_cartesian_axes(
        cv,
        x0=xL,
        y0=y_r1,
        w=wL,
        h=h_r1,
        xlim=(0.0, 120.0),
        ylim=(-55.0, 1600.0),
        xticks=[(0, "0"), (24, "24"), (48, "48"), (72, "72"), (96, "96"), (120, "120")],
        yticks=[(0, "0"), (400, "400"), (800, "800"), (1200, "1200"), (1600, "1600")],
        xlabel="Time post-inoculation (h)",
        ylabel="Epithelial cell count",
        panel_letter="A",
        panel_title="Stepwise infection waves",
        ylabel_offset=31.0,
        xlabel_offset=22.0,
        letter_x=8.0,
        title_align="center",
        label_color=C_TEXT_PRI,
    )
    xsA = [mxA(t) for t in times]

    inf_m, inf_lo, inf_hi = mean_sd("n_epi_infected")
    cv.band(xsA, [myA(v) for v in inf_lo], [myA(v) for v in inf_hi], fill=TOL["indigo"], opacity=0.17)
    cv.polyline(list(zip(xsA, [myA(v) for v in inf_m])), stroke=TOL["indigo"], sw=SW_EMPH)

    nec_m, nec_lo, nec_hi = mean_sd("cum_necroptosis")
    cv.band(xsA, [myA(v) for v in nec_lo], [myA(v) for v in nec_hi], fill=TOL["wine"], opacity=0.19)
    cv.polyline(list(zip(xsA, [myA(v) for v in nec_m])), stroke=TOL["wine"], sw=SW_EMPH, dash="4.5,2.2")

    for idx_m in (48, 96, 144, 192, 240):
        cv.marker(xsA[idx_m], myA(inf_m[idx_m]), "circle", TOL["indigo"], size=2.1, filled=True)
        cv.marker(xsA[idx_m], myA(nec_m[idx_m]), "triangle", TOL["wine"], size=2.2, filled=True)

    legA_y0 = y_r1 + h_r1 + 35.0
    cv.line(xL, legA_y0 - 2.3, xL + 13.0, legA_y0 - 2.3, stroke=TOL["indigo"], sw=SW_EMPH)
    cv.marker(xL + 6.5, legA_y0 - 2.3, "circle", TOL["indigo"], size=2.0, filled=True)
    cv.text(xL + 16.5, legA_y0, "Live infected cells", size=6.9, fill=C_TEXT_PRI)

    cv.rect(xL + 106.0, legA_y0 - 5.6, 13.0, 6.6, fill=C_INK, opacity=0.22)
    cv.line(xL + 106.0, legA_y0 - 2.3, xL + 119.0, legA_y0 - 2.3, stroke=C_TEXT_PRI, sw=1.15)
    cv.text(xL + 122.5, legA_y0, "Mean (± SD)", size=6.9, fill=C_TEXT_PRI)

    legA_y1 = legA_y0 + 11.2
    cv.line(xL, legA_y1 - 2.3, xL + 13.0, legA_y1 - 2.3, stroke=TOL["wine"], sw=SW_EMPH, dash="4.5,2.2")
    cv.marker(xL + 6.5, legA_y1 - 2.3, "triangle", TOL["wine"], size=2.0, filled=True)
    cv.text(xL + 16.5, legA_y1, "Cumulative necroptosis", size=6.9, fill=C_TEXT_PRI)

    # Panel B: IFN dome and stromal DAMP barrier
    mxB, myB = draw_cartesian_axes(
        cv,
        x0=xR,
        y0=y_r1,
        w=wR,
        h=h_r1,
        xlim=(0.0, 120.0),
        ylim=(1e-2, 1200.0),
        xticks=[(0, "0"), (24, "24"), (48, "48"), (72, "72"), (96, "96"), (120, "120")],
        yticks=[(1e-2, "10⁻²"), (1e-1, "10⁻¹"), (1.0, "10⁰"), (10.0, "10¹"), (100.0, "10²")],
        xlabel="Time post-inoculation (h)",
        ylabel="Field concentration (nM)",
        panel_letter="B",
        panel_title="IFN dome and stromal DAMP barrier",
        ylog=True,
        ylabel_offset=27.0,
        xlabel_offset=22.0,
        letter_x=254.0,
        title_align="center",
        label_color=C_TEXT_PRI,
    )
    xsB = [mxB(t) for t in times]
    cv.line(mxB(0), myB(20.0), mxB(120), myB(20.0), stroke=C_INK, sw=0.95, dash="3.2,2.2")

    for pref, col, sw_c, dsh, op_b in [
        ("pde_ifn_iii_epi_max", TOL["purple"], SW_EMPH, None, 0.14),
        ("pde_cxcl10_epi_max", TOL["teal"], SW_LINE, "4.5,2.2", 0.14),
        ("pde_ifn_i_epi_max", TOL["indigo"], SW_LINE, "5,2,1.5,2", 0.14),
        ("pde_damp_epi_max", TOL["rose"], SW_LINE, None, 0.16),
        ("pde_damp_stroma_p95", TOL["green"], SW_EMPH, "2,2", 0.18),
    ]:
        med = col_arr(f"{pref}_median")
        q25 = col_arr(f"{pref}_q25")
        q75 = col_arr(f"{pref}_q75")
        plot_log_masked(cv, xsB, myB, med, q25, q75, col, sw_c, dsh, band_opacity=op_b)

    legB_y0 = y_r1 + h_r1 + 35.0
    legB_left = [
        ("Epi IFN-III", TOL["purple"], None),
        ("Epi CXCL10", TOL["teal"], "4.5,2.2"),
        ("Epi IFN-I", TOL["indigo"], "5,2,1.5,2"),
    ]
    legB_right = [
        ("Epi DAMP", TOL["rose"], None),
        ("Stroma p95 DAMP", TOL["green"], "2,2"),
    ]
    for i, (lbl, col, dsh) in enumerate(legB_left):
        ly = legB_y0 + i * 10.6
        cv.line(xR - 4.0, ly - 2.3, xR + 8.0, ly - 2.3, stroke=col, sw=SW_LINE, dash=dsh)
        cv.text(xR + 11.5, ly, lbl, size=6.8, fill=C_TEXT_PRI)
    for i, (lbl, col, dsh) in enumerate(legB_right):
        ly = legB_y0 + i * 10.6
        cv.line(xR + 80.0, ly - 2.3, xR + 92.0, ly - 2.3, stroke=col, sw=SW_LINE, dash=dsh)
        cv.text(xR + 95.5, ly, lbl, size=6.8, fill=C_TEXT_PRI)
    ly_iqrB = legB_y0 + 2 * 10.6
    cv.rect(xR + 80.0, ly_iqrB - 5.5, 12.0, 6.4, fill=C_INK, opacity=0.22)
    cv.line(xR + 80.0, ly_iqrB - 2.3, xR + 92.0, ly_iqrB - 2.3, stroke=C_TEXT_PRI, sw=1.15)
    cv.text(xR + 95.5, ly_iqrB, "Median (IQR)", size=6.8, fill=C_TEXT_PRI)

    ly_gate = legB_y0 + 3 * 10.6
    cv.line(xR - 4.0, ly_gate - 2.3, xR + 8.0, ly_gate - 2.3, stroke=C_INK, sw=0.95, dash="3.2,2.2")
    cv.els.append(
        f'<text x="{xR + 11.5:.2f}" y="{ly_gate:.2f}" fill="{C_TEXT_PRI}" font-family=\'{FONT_STACK}\' '
        f'font-size="6.80" font-weight="400" style="font-variant-numeric: tabular-nums;">'
        'Macrophage gate (<tspan font-style="italic">K</tspan>'
        '<tspan font-size="4.9" dy="1.6">0.5</tspan>'
        '<tspan dx="2.0" dy="-1.6">= 20 nM)</tspan></text>'
    )

    # Panel C: IFN priming and selective MLKL pores
    mxC, myC = draw_cartesian_axes(
        cv,
        x0=xL,
        y0=y_r2,
        w=wL,
        h=h_r2,
        xlim=(0.0, 120.0),
        ylim=(-2.8, 50.0),
        xticks=[(0, "0"), (24, "24"), (48, "48"), (72, "72"), (96, "96"), (120, "120")],
        yticks=[(0, "0"), (15, "15"), (30, "30"), (45, "45")],
        xlabel="Time post-inoculation (h)",
        ylabel="Scaled intracellular pool (nM)",
        panel_letter="C",
        panel_title="IFN priming and selective MLKL pores",
        ylabel_offset=23.5,
        xlabel_offset=22.0,
        letter_x=8.0,
        title_align="center",
        label_color=C_TEXT_PRI,
    )
    xsC = [mxC(t) for t in times]

    def byst_guard(arr_b: list[float], v0: float) -> list[float]:
        return [max(v, v0) if times[idx] < 12.0 else v for idx, v in enumerate(arr_b)]

    gsd_i, gsd_i_lo, gsd_i_hi = mean_sd("ode_inf_gsdme_mean", scale=0.1)
    gsd_b_raw, gsd_b_lo_r, gsd_b_hi_r = mean_sd("ode_byst_gsdme_mean", scale=0.1)
    gsd_b = byst_guard(gsd_b_raw, gsd_i[0])
    gsd_b_lo = byst_guard(gsd_b_lo_r, gsd_i[0])
    gsd_b_hi = byst_guard(gsd_b_hi_r, gsd_i[0])

    zbp_i, zbp_i_lo, zbp_i_hi = mean_sd("ode_inf_zbp1_mean")
    zbp_b_raw, zbp_b_lo_r, zbp_b_hi_r = mean_sd("ode_byst_zbp1_mean")
    zbp_b = byst_guard(zbp_b_raw, zbp_i[0])
    zbp_b_lo = byst_guard(zbp_b_lo_r, zbp_i[0])
    zbp_b_hi = byst_guard(zbp_b_hi_r, zbp_i[0])

    mlk_i, mlk_i_lo, mlk_i_hi = mean_sd("ode_inf_mpmlkl_mean", scale=10.0)
    mlk_b, _, _ = mean_sd("ode_byst_mpmlkl_mean", scale=10.0)

    cv.band(xsC, [myC(v) for v in gsd_i_lo], [myC(v) for v in gsd_i_hi], fill=TOL["teal"], opacity=0.14)
    cv.band(xsC, [myC(v) for v in gsd_b_lo], [myC(v) for v in gsd_b_hi], fill=TOL["teal"], opacity=0.10)
    cv.band(xsC, [myC(v) for v in zbp_i_lo], [myC(v) for v in zbp_i_hi], fill=TOL["indigo"], opacity=0.14)
    cv.band(xsC, [myC(v) for v in zbp_b_lo], [myC(v) for v in zbp_b_hi], fill=TOL["indigo"], opacity=0.10)
    cv.band(xsC, [myC(v) for v in mlk_i_lo], [myC(v) for v in mlk_i_hi], fill=TOL["wine"], opacity=0.18)

    cv.polyline(list(zip(xsC, [myC(v) for v in gsd_i])), stroke=TOL["teal"], sw=SW_LINE)
    cv.polyline(list(zip(xsC, [myC(v) for v in gsd_b])), stroke=TOL["teal"], sw=SW_LINE, dash="4,2.2")
    cv.polyline(list(zip(xsC, [myC(v) for v in zbp_i])), stroke=TOL["indigo"], sw=SW_EMPH)
    cv.polyline(list(zip(xsC, [myC(v) for v in zbp_b])), stroke=TOL["indigo"], sw=SW_EMPH, dash="4,2.2")
    cv.polyline(list(zip(xsC, [myC(v) for v in mlk_i])), stroke=TOL["wine"], sw=SW_EMPH)
    cv.polyline(list(zip(xsC, [myC(v) for v in mlk_b])), stroke=TOL["wine"], sw=SW_LINE, dash="2,2")

    for idx_m in range(36, len(times), 48):
        cv.marker(xsC[idx_m], myC(gsd_i[idx_m]), "circle", TOL["teal"], size=2.0, filled=True)
        cv.marker(xsC[idx_m], myC(gsd_b[idx_m]), "square", TOL["teal"], size=1.9, filled=False)
        cv.marker(xsC[idx_m], myC(zbp_i[idx_m]), "circle", TOL["indigo"], size=2.0, filled=True)
        cv.marker(xsC[idx_m], myC(zbp_b[idx_m]), "square", TOL["indigo"], size=1.9, filled=False)
        cv.marker(xsC[idx_m], myC(mlk_i[idx_m]), "circle", TOL["wine"], size=2.0, filled=True)
        cv.marker(xsC[idx_m], myC(mlk_b[idx_m]), "square", TOL["wine"], size=1.9, filled=False)

    legC_y0 = y_r2 + h_r2 + 35.0
    legC_left = [
        ("GSDME (×0.1)", TOL["teal"]),
        ("ZBP1", TOL["indigo"]),
        ("mpMLKL (×10)", TOL["wine"]),
    ]
    for i, (lbl, col) in enumerate(legC_left):
        ly = legC_y0 + i * 10.6
        cv.line(xL, ly - 2.3, xL + 12.0, ly - 2.3, stroke=col, sw=SW_EMPH)
        cv.text(xL + 15.5, ly, lbl, size=6.8, fill=C_TEXT_PRI)

    legC_right = [
        ("Infected", None, "circle", True),
        ("Alerted bystander", "4,2.2", "square", False),
    ]
    for i, (lbl, dsh, shp, fl) in enumerate(legC_right):
        ly = legC_y0 + i * 10.6
        cv.line(xL + 94.0, ly - 2.3, xL + 109.0, ly - 2.3, stroke=C_INK, sw=SW_LINE, dash=dsh)
        cv.marker(xL + 101.5, ly - 2.3, shp, C_INK, size=1.9, filled=fl)
        cv.text(xL + 112.5, ly, lbl, size=6.8, fill=C_TEXT_PRI)
    ly_sdC = legC_y0 + 2 * 10.6
    cv.rect(xL + 94.0, ly_sdC - 5.5, 15.0, 6.4, fill=C_INK, opacity=0.22)
    cv.line(xL + 94.0, ly_sdC - 2.3, xL + 109.0, ly_sdC - 2.3, stroke=C_TEXT_PRI, sw=1.15)
    cv.text(xL + 112.5, ly_sdC, "Mean (± SD)", size=6.8, fill=C_TEXT_PRI)

    # Panel D: Innate leukocyte surveillance
    yticks_r1d = [(0, "0"), (20, "20"), (40, "40"), (60, "60")]
    mxD, myD = draw_cartesian_axes(
        cv,
        x0=xR,
        y0=y_r2,
        w=wR,
        h=h_r2,
        xlim=(0.0, 120.0),
        ylim=(-3.0, 60.0),
        xticks=[(0, "0"), (24, "24"), (48, "48"), (72, "72"), (96, "96"), (120, "120")],
        yticks=[],
        xlabel="Time post-inoculation (h)",
        ylabel="",
        panel_letter="D",
        panel_title="Innate leukocyte surveillance",
        ylabel_offset=23.5,
        xlabel_offset=22.0,
        letter_x=254.0,
        title_align="center",
        label_color=C_TEXT_PRI,
    )
    for yv, _ in yticks_r1d:
        py = myD(yv)
        if y_r2 + 0.5 < py < y_r2 + h_r2 - 0.5:
            cv.line(xR, py, xR + wR, py, stroke=C_GRID, sw=SW_GRID)
    cv.line(xR, y_r2, xR, y_r2 + h_r2, stroke=TOL["green"], sw=SW_AXIS)
    for yv, lbl in yticks_r1d:
        py = myD(yv)
        cv.line(xR - 3.2, py, xR, py, stroke=TOL["green"], sw=SW_TICK)
        cv.text(xR - 5.2, py + 2.7, lbl, size=FS_TICK, fill=TOL["green"], anchor="end")
    cv.text(xR - 23.5, y_r2 + h_r2 / 2.0, "Licensed NK cells", size=8.6, fill=TOL["green"], weight="600", anchor="middle", rotate=-90.0)

    x_rD = xR + wR
    cv.line(x_rD, y_r2, x_rD, y_r2 + h_r2, stroke=TOL["indigo"], sw=SW_AXIS)

    def myD_r(nv: float) -> float:
        return y_r2 + h_r2 - ((nv - (-0.6)) / (12.0 - (-0.6))) * h_r2

    for nv in (0, 4, 8, 12):
        py = myD_r(nv)
        cv.line(x_rD, py, x_rD + 3.2, py, stroke=TOL["indigo"], sw=SW_TICK)
        cv.text(x_rD + 5.0, py + 2.7, str(nv), size=FS_TICK, fill=TOL["indigo"])
    cv.text(x_rD + 22.0, y_r2 + h_r2 / 2.0, "Neutrophils / active Mac", size=8.6, fill=TOL["indigo"], weight="600", anchor="middle", rotate=-90.0)

    xsD = [mxD(t) for t in times]
    nk_m, nk_lo, nk_hi = mean_sd("n_nk_activated")
    neu_m, neu_lo, neu_hi = mean_sd("n_neu_alive")
    mac_m = col_arr("n_mac_activated_mean")

    cv.band(xsD, [myD(v) for v in nk_lo], [myD(v) for v in nk_hi], fill=TOL["green"], opacity=0.17)
    cv.band(xsD, [myD_r(v) for v in neu_lo], [myD_r(v) for v in neu_hi], fill=TOL["indigo"], opacity=0.17)

    cv.polyline(list(zip(xsD, [myD(v) for v in nk_m])), stroke=TOL["green"], sw=SW_EMPH)
    cv.polyline(list(zip(xsD, [myD_r(v) for v in neu_m])), stroke=TOL["indigo"], sw=SW_EMPH, dash="4.5,2.2")
    cv.polyline(list(zip(xsD, [myD_r(v) for v in mac_m])), stroke=TOL["wine"], sw=SW_LINE, dash="2,2")

    for idx_m in (48, 96, 144, 192, 240):
        cv.marker(xsD[idx_m], myD(nk_m[idx_m]), "circle", TOL["green"], size=2.1, filled=True)
        cv.marker(xsD[idx_m], myD_r(neu_m[idx_m]), "triangle", TOL["indigo"], size=2.2, filled=True)
        cv.marker(xsD[idx_m], myD_r(mac_m[idx_m]), "square", TOL["wine"], size=1.9, filled=False)

    legD_y0 = y_r2 + h_r2 + 35.0
    legD_specs = [
        (xR - 6.0, legD_y0, "IL-15-licensed NK", TOL["green"], None, "circle", True),
        (xR + 96.0, legD_y0, "Pro-inflammatory Mac", TOL["wine"], "2,2", "square", False),
        (xR - 6.0, legD_y0 + 10.6, "Patrolling neutrophils", TOL["indigo"], "4.5,2.2", "triangle", True),
    ]
    for lx, ly, lbl, col, dsh, shp, fl in legD_specs:
        cv.line(lx, ly - 2.3, lx + 13.0, ly - 2.3, stroke=col, sw=SW_LINE, dash=dsh)
        cv.marker(lx + 6.5, ly - 2.3, shp, col, size=1.9, filled=fl)
        cv.text(lx + 16.5, ly, lbl, size=6.8, fill=C_TEXT_PRI)
    ly_sdD = legD_y0 + 10.6
    cv.rect(xR + 96.0, ly_sdD - 5.5, 13.0, 6.4, fill=C_INK, opacity=0.22)
    cv.line(xR + 96.0, ly_sdD - 2.3, xR + 109.0, ly_sdD - 2.3, stroke=C_TEXT_PRI, sw=1.15)
    cv.text(xR + 112.5, ly_sdD, "Mean (± SD)", size=6.8, fill=C_TEXT_PRI)

    return cv.save_all(out_dir / "fig_r1_baseline_spatiotemporal")


# ── Main Figure 5: Radial Kymographs C(r,t) & Vertical Cross-Sections C(r,z) ──
def draw_heatmap_panel(
    cv: SpatiotemporalSvg,
    x0: float,
    y0: float,
    w: float,
    h: float,
    xs: list[float],
    ys: list[float],
    grid: list[list[float]],
    xlim: tuple[float, float],
    ylim: tuple[float, float],
    vmin: float,
    vmax: float,
    cmap: list[tuple[float, str]],
    xticks: list[tuple[float, str]],
    yticks: list[tuple[float, str]],
    xlabel: str,
    ylabel: str,
    cbar_label: str,
    cbar_ticks: list[tuple[float, str]],
    panel_letter: str,
    panel_title: str,
    contours: list[tuple[list[list[float]], float, str, str | None]] = (),
    manual_labels: list[tuple[float, float, str, str, str]] = (),
    hline_y: tuple[float, str, str] | None = None,
    nx_sub: int = 96,
    ny_sub: int = 76,
    ylabel_offset: float = 30.0,
    letter_x: float | None = None,
) -> None:
    dx_p = w / nx_sub
    dy_p = h / ny_sub
    for ix in range(nx_sub):
        xq = xlim[0] + (ix + 0.5) / nx_sub * (xlim[1] - xlim[0])
        px = x0 + ix * dx_p
        for iy in range(ny_sub):
            yq = ylim[0] + (iy + 0.5) / ny_sub * (ylim[1] - ylim[0])
            py = y0 + h - (iy + 1) * dy_p
            val = bilerp_grid(grid, xs, ys, xq, yq)
            u = (val - vmin) / max(vmax - vmin, 1e-12)
            col = interp_palette(cmap, u)
            cv.rect(px, py, dx_p + 0.35, dy_p + 0.35, fill=col, stroke="none")

    def mx(v: float) -> float:
        return x0 + (v - xlim[0]) / (xlim[1] - xlim[0]) * w

    def my(v: float) -> float:
        return y0 + h - (v - ylim[0]) / (ylim[1] - ylim[0]) * h

    clip_id = f"clip_r2_{panel_letter}_{int(x0)}_{int(y0)}"
    cv.defs.append(f'<clipPath id="{clip_id}"><rect x="{x0:.2f}" y="{y0:.2f}" width="{w:.2f}" height="{h:.2f}"/></clipPath>')
    cv.add(f'<g clip-path="url(#{clip_id})">')

    if hline_y is not None:
        hy, hcol, hlbl = hline_y
        py = my(hy)
        cv.line(x0, py, x0 + w, py, stroke=hcol, sw=1.05, dash="4,2")
        if hlbl:
            cv.text(x0 + w - 3.5, py + 9.2, hlbl, size=6.5, fill=hcol, weight="600", anchor="end", halo=True)

    for c_grid, c_lvl, c_col, c_dash in contours:
        chains = marching_squares_polylines(c_grid, xs, ys, c_lvl)
        for ch in chains:
            pts_c = [(mx(px), my(py)) for px, py in ch]
            cv.polyline(pts_c, stroke="#FFFFFF", sw=2.15, dash=c_dash, opacity=0.72)
            cv.polyline(pts_c, stroke=c_col, sw=1.22, dash=c_dash)

    cv.add("</g>")

    for lx_data, ly_data, ltxt, lcol, lanch in manual_labels:
        cv.text(mx(lx_data), my(ly_data), ltxt, size=6.7, fill=lcol, weight="700", anchor=lanch, halo=True)

    cv.rect(x0, y0, w, h, fill="none", stroke=C_INK, sw=SW_AXIS)
    if panel_letter:
        lx = letter_x if letter_x is not None else (x0 - ylabel_offset - 3.0)
        cv.text(lx, y0 - 21.0, panel_letter, size=FS_LETTER, fill=C_TEXT_PRI, weight="700")
    if panel_title:
        cv.text(x0 + w / 2.0, y0 - 21.0, panel_title, size=8.6, fill=C_TEXT_PRI, weight="600", anchor="middle")

    tlen = 3.0
    for xv, xlbl in xticks:
        px = mx(xv)
        cv.line(px, y0 + h, px, y0 + h + tlen, stroke=C_INK, sw=SW_TICK)
        cv.text(px, y0 + h + 11.0, xlbl, size=FS_TICK, fill=C_INK, anchor="middle")
    for yv, ylbl in yticks:
        py = my(yv)
        cv.line(x0 - tlen, py, x0, py, stroke=C_INK, sw=SW_TICK)
        if ylbl:
            cv.text(x0 - 4.5, py + 2.7, ylbl, size=FS_TICK, fill=C_INK, anchor="end")

    cv.text(x0 + w / 2.0, y0 + h + 23.0, xlabel, size=8.6, fill=C_TEXT_PRI, weight="600", anchor="middle")
    if ylabel:
        cv.text(x0 - ylabel_offset, y0 + h / 2.0, ylabel, size=8.6, fill=C_TEXT_PRI, weight="600", anchor="middle", rotate=-90.0)

    cb_x = x0 + w + 5.5
    cb_w = 6.5
    n_cb = 48
    for k in range(n_cb):
        u = (k + 0.5) / n_cb
        col = interp_palette(cmap, u)
        cy = y0 + h - (k + 1) * (h / n_cb)
        cv.rect(cb_x, cy, cb_w, h / n_cb + 0.3, fill=col, stroke="none")
    cv.rect(cb_x, y0, cb_w, h, fill="none", stroke=C_INK, sw=0.75)
    for cv_val, cv_lbl in cbar_ticks:
        u = (cv_val - vmin) / max(vmax - vmin, 1e-12)
        py = y0 + h - u * h
        cv.line(cb_x + cb_w, py, cb_x + cb_w + 2.2, py, stroke=C_INK, sw=0.7)
        cv.text(cb_x + cb_w + 3.8, py + 2.5, cv_lbl, size=7.1, fill=C_INK)
    if "\n" in cbar_label:
        lines_cb = cbar_label.split("\n")
        cv.text(cb_x + cb_w / 2.0, y0 - 10.5, lines_cb[0], size=6.6, fill=C_TEXT_PRI, weight="600", anchor="middle")
        cv.text(cb_x + cb_w / 2.0, y0 - 3.2, lines_cb[1], size=6.0, fill=C_INK, weight="400", anchor="middle")
    else:
        cv.text(cb_x + cb_w / 2.0, y0 - 3.8, cbar_label, size=6.9, fill=C_TEXT_PRI, weight="600", anchor="middle")


def build_fig_r2_radial_kymographs(out_dir: Path) -> tuple[Path, Path, Path]:
    kc = json.loads((BASELINE_DIR / "baseline_radial_kymographs.json").read_text(encoding="utf-8"))
    ts = [float(x) for x in kc["times_h"]]
    rs_raw = [float(x) for x in kc["r_um"]]
    zs_raw = [float(x) for x in kc["z_pde_um"]]

    rs = [0.0] + rs_raw
    zs = [0.0] + zs_raw + [400.0]

    def ext_rt(g: list[list[float]]) -> list[list[float]]:
        return [[row[0]] + list(row) for row in g]

    def ext_rz(g: list[list[float]]) -> list[list[float]]:
        rows = [[row[0]] + list(row) + [row[-1]] for row in g]
        return [list(rows[0])] + rows

    rt_logV = ext_rt([[math.log10(max(v, 1e-4)) for v in row] for row in kc["rt_V"]])
    rt_logIFN3 = ext_rt([[math.log10(max(v, 1e-2)) for v in row] for row in kc["rt_IFN3"]])
    rt_finf = ext_rt(kc["rt_frac_inf"])
    rt_fnec = ext_rt(kc["rt_frac_nec"])
    rt_cgmp = ext_rt(kc["rt_cgamp"])
    rt_zbp1 = ext_rt(kc["rt_zbp1"])
    rt_mlkl = ext_rt(kc["rt_mpmlkl"])

    rz_IFN1 = ext_rz(kc["rz_96_IFN1"])
    rz_V = ext_rz(kc["rz_96_V"])
    rz_DAMP = ext_rz(kc["rz_96_DAMP"])
    rz_CX10 = ext_rz(kc["rz_96_CXCL10"])

    cv = SpatiotemporalSvg(DOUBLE_W_PT, 406.0)
    pw, ph = 108.0, 128.0
    xs_pos = [42.0, 206.0, 366.0]
    letters_x = [8.0, 182.0, 342.0]
    y_row1, y_row2 = 42.0, 234.0
    xticks_24h = [(0, "0"), (24, "24"), (48, "48"), (72, "72"), (96, "96"), (120, "120")]

    draw_heatmap_panel(
        cv,
        x0=xs_pos[0], y0=y_row1, w=pw, h=ph,
        xs=ts, ys=rs, grid=rt_logV,
        xlim=(0.0, 120.0), ylim=(0.0, 360.0),
        vmin=-4.0, vmax=-0.4, cmap=CMAP_SEQ_INDIGO,
        xticks=xticks_24h,
        yticks=[(0, "0"), (120, "120"), (240, "240"), (360, "360")],
        xlabel="Time (h)", ylabel="Radius r from center (µm)",
        cbar_label="Virus\nlog₁₀(virions/µm³)", cbar_ticks=[(-4.0, "−4"), (-2.0, "−2"), (-0.5, "−0.5")],
        panel_letter="A", panel_title="Viral wave and infected front",
        contours=[
            (rt_finf, 0.05, TOL["wine"], None),
            (rt_finf, 0.20, TOL["teal"], "3.5,2"),
        ],
        manual_labels=[
            (84.0, 218.0, "5% infected", TOL["wine"], "middle"),
            (88.0, 118.0, "20% infected", TOL["teal"], "middle"),
        ],
        ylabel_offset=27.0, letter_x=letters_x[0],
    )

    draw_heatmap_panel(
        cv,
        x0=xs_pos[1], y0=y_row1, w=pw, h=ph,
        xs=ts, ys=rs, grid=rt_logIFN3,
        xlim=(0.0, 120.0), ylim=(0.0, 360.0),
        vmin=-2.0, vmax=math.log10(50.0), cmap=CMAP_SEQ_INDIGO,
        xticks=xticks_24h,
        yticks=[(0, ""), (120, ""), (240, ""), (360, "")],
        xlabel="Time (h)", ylabel="",
        cbar_label="IFN-III\n(nM)",
        cbar_ticks=[(-2.0, "0.01"), (-1.0, "0.1"), (0.0, "1"), (1.0, "10"), (math.log10(50.0), "50")],
        panel_letter="B", panel_title="IFN-III dome and cGAMP",
        contours=[
            (rt_cgmp, 5.0, TOL["green"], "4.5,2"),
            (rt_cgmp, 200.0, TOL["wine"], None),
        ],
        manual_labels=[
            (64.0, 250.0, "cGAMP 5 nM", TOL["green"], "middle"),
            (88.0, 96.0, "cGAMP 200 nM", TOL["wine"], "middle"),
        ],
        ylabel_offset=14.0, letter_x=letters_x[1],
    )

    draw_heatmap_panel(
        cv,
        x0=xs_pos[2], y0=y_row1, w=pw, h=ph,
        xs=ts, ys=rs, grid=rt_zbp1,
        xlim=(0.0, 120.0), ylim=(0.0, 360.0),
        vmin=0.0, vmax=28.5, cmap=CMAP_SEQ_INDIGO,
        xticks=xticks_24h,
        yticks=[(0, ""), (120, ""), (240, ""), (360, "")],
        xlabel="Time (h)", ylabel="",
        cbar_label="ZBP1\n(nM)", cbar_ticks=[(0.0, "0"), (14.0, "14"), (28.0, "28")],
        panel_letter="C", panel_title="ZBP1 and focal mpMLKL",
        contours=[
            (rt_mlkl, 0.50, TOL["wine"], None),
            (rt_fnec, 0.05, TOL["teal"], "3.5,2"),
        ],
        manual_labels=[
            (78.0, 124.0, "mpMLKL 0.5 nM", TOL["wine"], "middle"),
            (86.0, 28.0, "5% necroptosis", TOL["teal"], "middle"),
        ],
        ylabel_offset=14.0, letter_x=letters_x[2],
    )

    draw_heatmap_panel(
        cv,
        x0=xs_pos[0], y0=y_row2, w=pw, h=ph,
        xs=rs, ys=zs, grid=rz_IFN1,
        xlim=(0.0, 360.0), ylim=(0.0, 400.0),
        vmin=0.0, vmax=1.75, cmap=CMAP_SEQ_INDIGO,
        xticks=[(0, "0"), (120, "120"), (240, "240"), (360, "360")],
        yticks=[(0, "0"), (135, "135"), (270, "270"), (400, "400")],
        xlabel="Radius r (µm)", ylabel="Height z (µm)",
        cbar_label="IFN-I\n(nM)", cbar_ticks=[(0.0, "0"), (0.85, "0.85"), (1.7, "1.7")],
        panel_letter="D", panel_title="IFN-I and viral spread (96 h)",
        contours=[(rz_V, 0.05, TOL["wine"], None)],
        manual_labels=[
            (116.0, 332.0, "Virus 0.05 virions/µm³", TOL["wine"], "start"),
            (348.0, 374.0, "Epithelium", C_INK, "end"),
            (348.0, 34.0, "Stroma", C_INK, "end"),
        ],
        hline_y=(270.0, C_INK, "Basement membrane"),
        ylabel_offset=27.0, letter_x=letters_x[0],
    )

    draw_heatmap_panel(
        cv,
        x0=xs_pos[1], y0=y_row2, w=pw, h=ph,
        xs=rs, ys=zs, grid=rz_DAMP,
        xlim=(0.0, 360.0), ylim=(0.0, 400.0),
        vmin=0.0, vmax=11.0, cmap=CMAP_SEQ_INDIGO,
        xticks=[(0, "0"), (120, "120"), (240, "240"), (360, "360")],
        yticks=[(0, ""), (135, ""), (270, ""), (400, "")],
        xlabel="Radius r (µm)", ylabel="",
        cbar_label="DAMP\n(nM)", cbar_ticks=[(0.0, "0"), (5.5, "5.5"), (11.0, "11")],
        panel_letter="E", panel_title="Vertical DAMP decay (96 h)",
        contours=[
            (rz_DAMP, 5.0, TOL["wine"], None),
            (rz_DAMP, 1.5, TOL["green"], "4,2"),
        ],
        manual_labels=[
            (100.0, 344.0, "5 nM", TOL["wine"], "start"),
            (168.0, 165.0, "1.5 nM", TOL["green"], "start"),
        ],
        hline_y=(270.0, C_INK, ""),
        ylabel_offset=14.0, letter_x=letters_x[1],
    )

    draw_heatmap_panel(
        cv,
        x0=xs_pos[2], y0=y_row2, w=pw, h=ph,
        xs=rs, ys=zs, grid=rz_CX10,
        xlim=(0.0, 360.0), ylim=(0.0, 400.0),
        vmin=0.0, vmax=10.6, cmap=CMAP_SEQ_INDIGO,
        xticks=[(0, "0"), (120, "120"), (240, "240"), (360, "360")],
        yticks=[(0, ""), (135, ""), (270, ""), (400, "")],
        xlabel="Radius r (µm)", ylabel="",
        cbar_label="CXCL10\n(nM)", cbar_ticks=[(0.0, "0"), (5.0, "5"), (10.5, "10.5")],
        panel_letter="F", panel_title="CXCL10 gradient (96 h)",
        contours=[
            (rz_CX10, 4.0, TOL["wine"], None),
            (rz_CX10, 1.5, TOL["green"], "4,2"),
        ],
        manual_labels=[
            (350.0, 358.0, "4 nM", TOL["wine"], "end"),
            (218.0, 184.0, "4 nM", TOL["wine"], "middle"),
            (282.0, 56.0, "1.5 nM", TOL["green"], "middle"),
        ],
        hline_y=(270.0, C_INK, ""),
        ylabel_offset=14.0, letter_x=letters_x[2],
    )

    return cv.save_all(out_dir / "fig_r2_radial_kymographs")


# ── Supplementary Figure S6: Numerical Convergence & Full-Domain Regime Bridge ─
def _svg_text(
    cv: SvgCanvas,
    x: float,
    y: float,
    raw_svg: str,
    size: float = FS_ANNOT,
    fill: str = C_TEXT_PRI,
    weight: str = "normal",
    anchor: str = "start",
) -> None:
    wt = f' font-weight="{weight}"' if weight != "normal" else ""
    cv.els.append(
        f'<text x="{x:.2f}" y="{y:.2f}" font-family=\'{FONT_STACK}\' font-size="{size:.2f}" '
        f'fill="{fill}" text-anchor="{anchor}"{wt}>{raw_svg}</text>'
    )


def build_fig_s2b_numerical_convergence(out_dir: Path) -> tuple[Path, Path, Path]:
    conv_summary = read_csv_rows(BASELINE_DIR / "numerical_convergence_full800_summary.csv")
    _conv_replicates = read_csv_rows(BASELINE_DIR / "numerical_convergence_full800_replicates.csv")
    s4_summary = read_csv_rows(SENS_DIR / "sensitivity_full800_regime_bridge_summary.csv")
    _s4_replicates = read_csv_rows(SENS_DIR / "sensitivity_full800_regime_bridge_replicates.csv")

    if not conv_summary or not _conv_replicates or not s4_summary or not _s4_replicates:
        raise RuntimeError("Missing convergence or full-domain regime bridge CSV tables.")

    cv = SvgCanvas(DOUBLE_W_PT, 468.0)
    by_aid = {sint(r["arm_id"]): r for r in conv_summary}

    # Panel A: Paired relative shift from baseline (Arms 2..6 vs Baseline)
    x_a, y_a, w_a, h_a = 44.0, 26.0, 200.0, 142.0
    cv.text(8.0, 16.0, "A", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(x_a + w_a * 0.5, 16.0, "Paired relative shift from baseline", size=FS_TITLE, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    sx_a, sy_a = cv.axes_2d(
        x_a, y_a, w_a, h_a,
        xlim=(1.5, 6.5), ylim=(-6.0, 6.0),
        xticks=[(2.0, ""), (3.0, ""), (4.0, ""), (5.0, ""), (6.0, "")],
        yticks=[(-5.0, "−5"), (-2.5, "−2.5"), (0.0, "0"), (2.5, "+2.5"), (5.0, "+5")],
        xlabel="Solver configuration", ylabel="Paired relative shift (%)",
        ylabel_offset=28.0, xlabel_offset=28.5,
    )
    for xv, l1, l2 in (
        (2.0, "ODE", "tol."),
        (3.0, "Diff.", "2×"),
        (4.0, "ODE", "thr."),
        (5.0, "Step", "Δt/2"),
        (6.0, "3D grid", "1.5×"),
    ):
        tx = sx_a(xv)
        cv.text(tx, y_a + h_a + 10.5, l1, size=7.4, fill=C_INK, anchor="middle")
        if l2:
            cv.text(tx, y_a + h_a + 18.2, l2, size=7.4, fill=C_INK, anchor="middle")
    cv.line(x_a, sy_a(5.0), x_a + w_a, sy_a(5.0), stroke=C_INK, sw=0.78, dash="3.5,2.2")
    cv.line(x_a, sy_a(-5.0), x_a + w_a, sy_a(-5.0), stroke=C_INK, sw=0.78, dash="3.5,2.2")
    cv.line(x_a, sy_a(0.0), x_a + w_a, sy_a(0.0), stroke=C_CLONE, sw=0.80, dash="2,2")

    obs_specs = [
        ("n_deaths", "Deaths", TOL["wine"], "circle", -0.21),
        ("r90_invaded_peak_um", 'Radius <tspan font-style="italic">r</tspan><tspan font-size="5.0" dy="1.3">90</tspan>', TOL["indigo"], "square", -0.07),
        ("v_tot_virions_auc", "Virion AUC", TOL["teal"], "triangle", 0.07),
        ("ifn_iii_fmol_auc", "IFN-III AUC", TOL["purple"], "diamond", 0.21),
    ]
    for mcol, _mlbl, col, shp, dx_off in obs_specs:
        for aid in range(2, 7):
            rec = by_aid.get(aid)
            if not rec:
                continue
            med = sfloat(rec[f"{mcol}_rel_pct_median"])
            q25 = sfloat(rec[f"{mcol}_rel_pct_q25"])
            q75 = sfloat(rec[f"{mcol}_rel_pct_q75"])
            px = sx_a(aid + dx_off)
            cv.line(px, sy_a(q25), px, sy_a(q75), stroke=col, sw=1.05)
            cv.marker(px, sy_a(med), 2.5, shape=shp, fill=col, stroke=C_BG, sw=0.45)

    leg1_y1 = y_a + h_a + 43.0
    leg1_y2 = leg1_y1 + 12.5
    leg_a_row1 = [
        (26.0, TOL["wine"], "circle", "Deaths"),
        (86.0, TOL["indigo"], "square", 'Radius <tspan font-style="italic">r</tspan><tspan font-size="5.0" dy="1.3">90</tspan>'),
        (164.0, TOL["teal"], "triangle", "Virion AUC"),
    ]
    for lx, col, shp, lbl_svg in leg_a_row1:
        cv.marker(lx, leg1_y1 - 2.3, 2.4, shape=shp, fill=col, stroke=C_BG, sw=0.4)
        _svg_text(cv, lx + 6.5, leg1_y1, lbl_svg, size=7.1, fill=C_TEXT_PRI)

    cv.marker(44.0, leg1_y2 - 2.3, 2.4, shape="diamond", fill=TOL["purple"], stroke=C_BG, sw=0.4)
    cv.text(50.5, leg1_y2, "IFN-III AUC", size=7.1, fill=C_TEXT_PRI)
    cv.line(118.0, leg1_y2 - 2.3, 132.0, leg1_y2 - 2.3, stroke=C_INK, sw=0.85, dash="3.5,2.2")
    cv.text(136.0, leg1_y2, "±5% tolerance", size=7.1, fill=C_TEXT_PRI)

    # Panel B: Plaque deaths (left) and invasion radius r90 (right)
    x_b, y_b, w_b, h_b = 290.0, 26.0, 172.0, 142.0
    cv.text(254.0, 16.0, "B", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(x_b + w_b * 0.5, 16.0, "Plaque deaths and invasion radius", size=FS_TITLE, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    yticks_s2b_b = [(0.0, "0"), (100.0, "100"), (200.0, "200"), (300.0, "300")]
    sx_b, sy_b = cv.axes_2d(
        x_b, y_b, w_b, h_b,
        xlim=(0.5, 6.5), ylim=(0.0, 340.0),
        xticks=[(1.0, ""), (2.0, ""), (3.0, ""), (4.0, ""), (5.0, ""), (6.0, "")],
        yticks=[],
        xlabel="Solver configuration", ylabel="",
        xgrid=True, ygrid=False,
        ylabel_offset=27.0, xlabel_offset=28.5,
    )
    for yv, _ in yticks_s2b_b:
        if yv > 0:
            cv.line(x_b, sy_b(yv), x_b + w_b, sy_b(yv), stroke=C_GRID, sw=0.45)
    cv.line(x_b, y_b, x_b, y_b + h_b, stroke=TOL["wine"], sw=SW_AXIS)
    for yv, lbl in yticks_s2b_b:
        py = sy_b(yv)
        cv.line(x_b - 3.0, py, x_b, py, stroke=TOL["wine"], sw=0.65)
        cv.text(x_b - 5.2, py + 2.4, lbl, size=FS_TICK, fill=TOL["wine"], anchor="end")
    cv.text(x_b - 27.0, y_b + 0.5 * h_b, "Plaque deaths", size=FS_LABEL, fill=TOL["wine"], weight="bold", anchor="middle", rotate=-90.0)
    for xv, l1, l2 in (
        (1.0, "Base", ""),
        (2.0, "ODE", "tol."),
        (3.0, "Diff.", "2×"),
        (4.0, "ODE", "thr."),
        (5.0, "Step", "Δt/2"),
        (6.0, "3D grid", "1.5×"),
    ):
        tx = sx_b(xv)
        cv.text(tx, y_b + h_b + 10.5, l1, size=7.2, fill=C_INK, anchor="middle")
        if l2:
            cv.text(tx, y_b + h_b + 18.2, l2, size=7.2, fill=C_INK, anchor="middle")
    sy_b_r = cv.right_axis(
        x_b + w_b, y_b, h_b,
        ylim=(0.0, 280.0),
        yticks=[(0.0, "0"), (70.0, "70"), (140.0, "140"), (210.0, "210"), (280.0, "280")],
        ylabel="", color=TOL["indigo"], ylabel_offset=30.0,
    )
    ry_mid = y_b + h_b * 0.5
    rx_lbl = x_b + w_b + 30.0
    cv.els.append(
        f'<text x="{rx_lbl:.2f}" y="{ry_mid:.2f}" font-family=\'{FONT_STACK}\' font-size="{FS_LABEL:.2f}" '
        f'font-weight="bold" fill="{TOL["indigo"]}" text-anchor="middle" '
        f'transform="rotate(-90 {rx_lbl:.2f} {ry_mid:.2f})">'
        'Invasion radius <tspan font-style="italic">r</tspan>'
        '<tspan font-size="6.0" dy="1.8">90</tspan>'
        '<tspan dx="2.0" dy="-1.8">(µm)</tspan></text>'
    )

    if 1 in by_aid:
        d_base = sfloat(by_aid[1]["n_deaths_median"])
        r_base = sfloat(by_aid[1]["r90_invaded_peak_um_median"])
        cv.line(x_b, sy_b(d_base), x_b + w_b, sy_b(d_base), stroke=TOL["wine"], sw=0.72, dash="3,2", opacity=0.55)
        cv.line(x_b, sy_b_r(r_base), x_b + w_b, sy_b_r(r_base), stroke=TOL["indigo"], sw=0.72, dash="3,2", opacity=0.55)

    pts_d, pts_r = [], []
    for aid in range(1, 7):
        rec = by_aid.get(aid)
        if not rec:
            continue
        dm, dq1, dq3 = sfloat(rec["n_deaths_median"]), sfloat(rec["n_deaths_q25"]), sfloat(rec["n_deaths_q75"])
        rm, rq1, rq3 = sfloat(rec["r90_invaded_peak_um_median"]), sfloat(rec["r90_invaded_peak_um_q25"]), sfloat(rec["r90_invaded_peak_um_q75"])
        px_d, px_r = sx_b(aid - 0.14), sx_b(aid + 0.14)
        cv.line(px_d, sy_b(dq1), px_d, sy_b(min(330.0, dq3)), stroke=TOL["wine"], sw=1.2)
        cv.marker(px_d, sy_b(dm), 2.7, shape="circle", fill=TOL["wine"], stroke=C_BG, sw=0.45)
        cv.line(px_r, sy_b_r(rq1), px_r, sy_b_r(min(270.0, rq3)), stroke=TOL["indigo"], sw=1.2)
        cv.marker(px_r, sy_b_r(rm), 2.7, shape="square", fill=TOL["indigo"], stroke=C_BG, sw=0.45)
        pts_d.append((px_d, sy_b(dm)))
        pts_r.append((px_r, sy_b_r(rm)))

    cv.polyline(pts_d, stroke=TOL["wine"], sw=1.05, opacity=0.8)
    cv.polyline(pts_r, stroke=TOL["indigo"], sw=1.05, dash="4,2", opacity=0.8)

    cv.marker(296.0, leg1_y1 - 2.3, 2.5, shape="circle", fill=TOL["wine"], stroke=C_BG, sw=0.4)
    cv.text(302.5, leg1_y1, "Plaque deaths", size=7.1, fill=C_TEXT_PRI)
    cv.marker(376.0, leg1_y1 - 2.3, 2.5, shape="square", fill=TOL["indigo"], stroke=C_BG, sw=0.4)
    _svg_text(
        cv, 382.5, leg1_y1,
        'Invasion radius <tspan font-style="italic">r</tspan><tspan font-size="5.0" dy="1.3">90</tspan>',
        size=7.1, fill=C_TEXT_PRI,
    )
    cv.line(352.0, leg1_y2 - 5.8, 352.0, leg1_y2 + 1.0, stroke=C_INK, sw=1.05)
    cv.marker(352.0, leg1_y2 - 2.4, 2.1, shape="circle", fill=C_INK, stroke=C_BG, sw=0.35)
    cv.text(358.5, leg1_y2, "Median (IQR)", size=7.0, fill=C_TEXT_PRI)

    # Panel C: Runtime per 120 h simulation
    x_c, y_c, w_c, h_c = 82.0, 272.0, 162.0, 144.0
    cv.text(8.0, 262.0, "C", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(x_c + w_c * 0.5, 262.0, "Runtime per 120 h simulation", size=FS_TITLE, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    c_rows = [
        (1, 5.0, "Baseline"),
        (2, 4.0, "100× ODE tolerances"),
        (3, 3.0, "2× diffusion steps"),
        (4, 2.0, "0.1× ODE threshold"),
        (5, 1.0, "Half time step (Δt/2)"),
        (6, 0.0, "1.5× finer 3D grid"),
    ]
    sx_c, sy_c = cv.axes_2d(
        x_c, y_c, w_c, h_c,
        xlim=(0.0, 240.0), ylim=(-0.55, 5.55),
        xticks=[(0.0, "0"), (50.0, "50"), (100.0, "100"), (150.0, "150"), (200.0, "200")],
        yticks=[(yv, "") for _aid, yv, _lbl in c_rows],
        xlabel="Wall-clock time (min)", ylabel="",
        ylabel_offset=28.0, xlabel_offset=22.5,
    )
    for _aid, yv, lbl in c_rows:
        cv.text(x_c - 5.0, sy_c(yv) + 2.4, lbl, size=7.1, fill=C_TEXT_PRI, anchor="end")

    c_base_gray = "#6E737B"
    bh_c = 13.5
    for aid, yv, _lbl in c_rows:
        rec = by_aid.get(aid)
        if not rec:
            continue
        wm = sfloat(rec["wall_s_median"]) / 60.0
        wq1 = sfloat(rec["wall_s_q25"]) / 60.0
        wq3 = sfloat(rec["wall_s_q75"]) / 60.0
        yc = sy_c(yv)
        col = c_base_gray if aid == 1 else TOL["indigo"]
        cv.rect(x_c, yc - 0.5 * bh_c, sx_c(wm) - x_c, bh_c, fill=col, stroke=C_INK, sw=0.60, opacity=1.0)
        cv.line(sx_c(wq1), yc, sx_c(wq3), yc, stroke=C_BG, sw=2.1)
        cv.line(sx_c(wq1), yc - 2.8, sx_c(wq1), yc + 2.8, stroke=C_BG, sw=2.0)
        cv.line(sx_c(wq3), yc - 2.8, sx_c(wq3), yc + 2.8, stroke=C_BG, sw=2.0)
        cv.line(sx_c(wq1), yc, sx_c(wq3), yc, stroke=C_TEXT_PRI, sw=0.95)
        cv.line(sx_c(wq1), yc - 2.6, sx_c(wq1), yc + 2.6, stroke=C_TEXT_PRI, sw=0.90)
        cv.line(sx_c(wq3), yc - 2.6, sx_c(wq3), yc + 2.6, stroke=C_TEXT_PRI, sw=0.90)
        cv.text(sx_c(wq3) + 3.8, yc + 2.4, f"{int(round(wm))}", size=6.8, fill=C_TEXT_PRI, anchor="start")

    leg2_y = y_c + h_c + 38.0
    cv.rect(86.0, leg2_y - 6.0, 9.5, 7.0, fill=c_base_gray, stroke=C_INK, sw=0.55, opacity=1.0)
    cv.text(99.0, leg2_y, "Baseline", size=7.1, fill=C_TEXT_PRI)
    cv.rect(146.0, leg2_y - 6.0, 9.5, 7.0, fill=TOL["indigo"], stroke=C_INK, sw=0.55, opacity=1.0)
    cv.text(159.0, leg2_y, "Stricter", size=7.1, fill=C_TEXT_PRI)
    cv.line(204.0, leg2_y - 2.5, 214.0, leg2_y - 2.5, stroke=C_TEXT_PRI, sw=0.90)
    cv.line(204.0, leg2_y - 5.0, 204.0, leg2_y, stroke=C_TEXT_PRI, sw=0.85)
    cv.line(214.0, leg2_y - 5.0, 214.0, leg2_y, stroke=C_TEXT_PRI, sw=0.85)
    cv.text(218.0, leg2_y, "IQR", size=7.1, fill=C_TEXT_PRI)

    # Panel D: Outcome regimes on 800 µm sheet
    x_d, y_d, w_d, h_d = 290.0, 272.0, 206.0, 144.0
    cv.text(254.0, 262.0, "D", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(x_d + w_d * 0.5, 262.0, "Outcome regimes on full domain", size=FS_TITLE, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    d_yticks_val = [
        (0.0, "0"),
        (math.log10(11.0), "10"),
        (math.log10(101.0), '10<tspan font-size="5.3" dy="-2.2">2</tspan>'),
        (math.log10(1001.0), '10<tspan font-size="5.3" dy="-2.2">3</tspan>'),
        (math.log10(10001.0), '10<tspan font-size="5.3" dy="-2.2">4</tspan>'),
    ]
    sx_d, sy_d = cv.axes_2d(
        x_d, y_d, w_d, h_d,
        xlim=(-0.5, 3.5), ylim=(-0.24, 4.60),
        xticks=[(0.0, "I. Rapid"), (1.0, "II. Local"), (2.0, "III. Persistent"), (3.0, "IV. Severe")],
        yticks=[(v, "") for v, _ in d_yticks_val],
        xlabel="Outcome regime", ylabel="Epithelial deaths",
        ylabel_offset=28.0, xlabel_offset=22.5,
    )
    for yv, ylbl_svg in d_yticks_val:
        _svg_text(cv, x_d - 5.2, sy_d(yv) + 2.6, ylbl_svg, size=FS_TICK, fill=C_TEXT_PRI, anchor="end")

    s4_lookup = {(str(r["regime_s4"]), sint(r["dose_ffu"])): r for r in s4_summary}
    for r_idx, (reg, _rlabel, col, _shp) in enumerate(REGIME_META):
        for dose, dx_o, is_filled in ((55, -0.18, True), (500, +0.18, False)):
            rec4 = s4_lookup.get((reg, dose))
            if not rec4:
                continue
            d_med = max(0.0, sfloat(rec4["est_patient_deaths_median"], 0.0))
            d_q25 = max(0.0, sfloat(rec4["est_patient_deaths_q25"], 0.0))
            d_q75 = max(0.0, sfloat(rec4["est_patient_deaths_q75"], 0.0))
            yh_med = math.log10(1.0 + d_med)
            yh_q25 = math.log10(1.0 + d_q25)
            yh_q75 = math.log10(1.0 + d_q75)
            bx = sx_d(r_idx + dx_o)

            pat_str = str(rec4.get("est_patient_meds_str", "")).strip()
            pat_vals = sorted(max(0.0, float(v)) for v in pat_str.split(";") if v.strip())
            pat_ys = [math.log10(1.0 + v) for v in pat_vals]
            clusters: list[list[float]] = []
            for yv in pat_ys:
                if clusters and abs(yv - clusters[-1][-1]) < 0.14:
                    clusters[-1].append(yv)
                else:
                    clusters.append([yv])
            for cl in clusters:
                k = len(cl)
                if k == 1:
                    offsets = [0.0]
                else:
                    span = min(5.6, 1.25 * (k - 1))
                    offsets = [-span + (2.0 * span) * i / (k - 1) for i in range(k)]
                for yv, xoff in zip(cl, offsets):
                    if is_filled:
                        cv.marker(bx + xoff, sy_d(yv), 1.68, shape="circle", fill=col, stroke=C_BG, sw=0.40, opacity=0.68)
                    else:
                        cv.marker(bx + xoff, sy_d(yv), 1.65, shape="circle", fill=C_BG, stroke=col, sw=0.95, opacity=0.78)

            if yh_q75 > yh_q25 + 0.03:
                y1p, y2p = sy_d(yh_q25), sy_d(yh_q75)
                cv.line(bx, y1p, bx, y2p, stroke=C_BG, sw=2.6, opacity=0.82)
                cv.line(bx, y1p, bx, y2p, stroke=col, sw=1.45, opacity=0.95)
                cv.line(bx - 3.3, y1p, bx + 3.3, y1p, stroke=col, sw=1.25, opacity=0.95)
                cv.line(bx - 3.3, y2p, bx + 3.3, y2p, stroke=col, sw=1.25, opacity=0.95)

            ym_p = sy_d(yh_med)
            cv.line(bx - 7.2, ym_p, bx + 7.2, ym_p, stroke=C_BG, sw=2.8)
            cv.line(bx - 7.0, ym_p, bx + 7.0, ym_p, stroke=C_TEXT_PRI, sw=1.65)

    cv.marker(292.0, leg2_y - 2.5, 2.4, shape="circle", fill="#444444", stroke=C_BG, sw=0.45)
    cv.text(298.5, leg2_y, "55 FFU", size=7.0, fill=C_TEXT_PRI)
    cv.marker(342.0, leg2_y - 2.5, 2.3, shape="circle", fill=C_BG, stroke="#444444", sw=1.15)
    cv.text(348.5, leg2_y, "500 FFU", size=7.0, fill=C_TEXT_PRI)
    cv.line(395.0, leg2_y - 2.5, 407.0, leg2_y - 2.5, stroke=C_TEXT_PRI, sw=1.65)
    cv.text(411.5, leg2_y, "Median", size=7.0, fill=C_TEXT_PRI)
    cv.line(453.0, leg2_y - 6.0, 453.0, leg2_y + 0.8, stroke="#444444", sw=1.25)
    cv.line(450.2, leg2_y - 6.0, 455.8, leg2_y - 6.0, stroke="#444444", sw=1.15)
    cv.line(450.2, leg2_y + 0.8, 455.8, leg2_y + 0.8, stroke="#444444", sw=1.15)
    cv.text(459.5, leg2_y, "IQR", size=7.0, fill=C_TEXT_PRI)

    return cv.export(out_dir / "fig_s2b_numerical_convergence")


def generate_all(out_dir: Path) -> list[Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    outputs: list[Path] = []
    for builder in (
        build_fig_r1_baseline_spatiotemporal,
        build_fig_r2_radial_kymographs,
        build_fig_s2_homeostasis_stability,
        build_fig_s2b_numerical_convergence,
    ):
        svg_p, pdf_p, png_p = builder(out_dir)
        outputs.extend([svg_p, pdf_p, png_p])
        print(f"Rendered {svg_p.stem} -> .svg, .pdf, .png")
    return outputs


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Generate Section 2.1 baseline, kymograph, homeostasis stability, and convergence figures."
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=HERE / "output",
        help="Output directory for .svg, .pdf, and .png figures (default: release_code/figures/output).",
    )
    args = parser.parse_args()
    generate_all(args.out_dir.resolve())


if __name__ == "__main__":
    main()
