#!/usr/bin/env python3
"""Strict journal-style 1920x1080 (16:9) compositor for Supporting Videos S1–S5
and 2x2 publication plate builder for Figure 3 & Figure 15.

Matches scientific_visual_style.yaml (Newt + Paul Tol Muted) and the approved
`preview_video_dashboard_1920x1080.png` / `preview_article_layout.png` layout:
  - Pure #FFFFFF canvas, zero rounded corners, monochrome #000000/#555555/#DDDDDD chrome
  - Top bar: bold title + live timestamp `t = XX.X / 120 h` + sharp #555555 progress bar
  - Panel A: 1920x1360 cropped 3D tissue & innate leukocytes + 2-row Tol Muted legend
  - Panels B & C: live journal time-series curves drawn strictly over 0..t (NO future ghost trace)
  - Panel D: 2x4 grid of all 8 synchronized 3D PDE fields with calibrated Tol Muted colorbars
  - Output H.264 MP4 (1920x1080, 30 fps, yuv420p, +faststart) guaranteed < 20 MB for PLOS Comp Biol.

Usage:
    # Stitch all 5 videos from an array job results directory:
    python3 figures/three_d/compose_supporting_videos.py --job-dir figures/output/supporting_videos --out-dir figures/output/videos

    # Stitch a single task directory:
    python3 figures/three_d/compose_supporting_videos.py --task-dir figures/output/supporting_videos/1 --out-dir figures/output/videos

    # Also build Figure 3 (8-panel A-H) and Figure 15 (4-panel A-D) plates into a chosen directory:
    python3 figures/three_d/compose_supporting_videos.py --job-dir figures/output/supporting_videos --out-dir figures/output/videos --figures-dir figures/output
"""
from __future__ import annotations

import argparse
import base64
import csv
import io
import json
import math
import subprocess
import sys
import tempfile
import time
from html import escape
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(REPO_ROOT / "figures"))
from plot_style import (  # noqa: E402
    C_BG,
    C_GRID,
    C_INK,
    C_TEXT_PRI,
    DOUBLE_W_PT,
    FONT_STACK,
    FS_LETTER,
)

# Exact approved crops matching `compose_3d_previews.py` (leveled horizon, focal_z = 248.0)
CROP_HI = (95, 240, 1808, 1210)   # from 1920x1360 -> 1713 x 970
CROP_FD = (40, 105, 793, 533)     # from 840x596   -> 753 x 428

FIELD_COLORS: dict[str, list[str]] = {
    "V":       ["#F7DCE3", "#E7A3B3", "#CC6677", "#882255", "#5C1238"],
    "IFN_III": ["#DCF3F5", "#9ADAD6", "#44AA99", "#267E72", "#13534B"],
    "IFN_I":   ["#DDE0F5", "#969EDB", "#5448A2", "#332288", "#1C1054"],
    "DAMP":    ["#FAF0C8", "#DDCC77", "#C99A2E", "#9E6414", "#6E3608"],
    "CXCL10":  ["#E3F4FC", "#88CCEE", "#499EC9", "#266E9A", "#154566"],
    "CXCL8":   ["#DFF2E4", "#7CC292", "#2E8F4E", "#117733", "#09471D"],
    "TNF":     ["#F5E2F1", "#D48DC8", "#AA4499", "#7C266E", "#4F1246"],
    "IFN_II":  ["#F4F4D8", "#CECE79", "#999933", "#6E6E1E", "#47470F"],
}

DEFAULT_FIELDS = [
    {"code": "V",       "label": "Virus (V)", "vmax_label": "5.2 µm⁻³"},
    {"code": "IFN_III", "label": "IFN-III",   "vmax_label": "48 nM"},
    {"code": "IFN_I",   "label": "IFN-I",     "vmax_label": "3.4 nM"},
    {"code": "DAMP",    "label": "DAMP",      "vmax_label": "28 nM"},
    {"code": "CXCL10",  "label": "CXCL10",    "vmax_label": "15 nM"},
    {"code": "CXCL8",   "label": "ΔCXCL8",    "vmax_label": "20 nM"},
    {"code": "TNF",     "label": "TNF",       "vmax_label": "80 pM"},
    {"code": "IFN_II",  "label": "IFN-γ",     "vmax_label": "5.0 pM"},
]


def hex_to_rgb(h: str) -> tuple[int, int, int]:
    s = h.lstrip("#")
    return (int(s[0:2], 16), int(s[2:4], 16), int(s[4:6], 16))


def text_w(label: str, fs: float, bold: bool = False) -> float:
    return len(label) * fs * (0.60 if bold else 0.54)


def find_bold_font(size: int) -> ImageFont.FreeTypeFont:
    candidates = [
        "/usr/share/fonts/liberation/LiberationSans-Bold.ttf",
        "/usr/share/fonts/TTF/DejaVuSans-Bold.ttf",
        "/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf",
        "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
        "/usr/share/fonts/noto/NotoSans-Bold.ttf",
    ]
    for p in candidates:
        if Path(p).exists():
            return ImageFont.truetype(p, size=size)
    return ImageFont.load_default()


def nice_axis_scale(raw_max: float, min_ceil: float = 10.0, prefer_k: bool = False) -> tuple[float, list[tuple[float, str]], bool]:
    """Compute clean journal axis ceiling and 4–5 evenly spaced ticks."""
    val = max(raw_max * 1.12, min_ceil)
    use_k = prefer_k and (val >= 1000.0)
    v_sc = val / 1000.0 if use_k else val

    # Choose clean step from {1, 2, 2.5, 5} * 10^n targeting 4..5 intervals
    exp = math.floor(math.log10(max(v_sc, 1e-9)))
    base = 10.0 ** exp
    best_step = base
    best_ceil = math.ceil(v_sc / base) * base
    for mult in (0.2, 0.25, 0.5, 1.0, 2.0, 2.5, 5.0):
        step = mult * base
        n_int = math.ceil(v_sc / step)
        if 3 <= n_int <= 5:
            best_step = step
            best_ceil = n_int * step
            break

    ticks: list[tuple[float, str]] = []
    n_ticks = int(round(best_ceil / best_step))
    for i in range(n_ticks + 1):
        tv = i * best_step
        if abs(tv - round(tv)) < 1e-6:
            lbl = f"{int(round(tv))}"
        else:
            lbl = f"{tv:.1f}"
        ticks.append((tv * 1000.0 if use_k else tv, lbl))
    return (best_ceil * 1000.0 if use_k else best_ceil), ticks, use_k


def load_timeseries(csv_path: Path) -> dict[str, list[float]]:
    data: dict[str, list[float]] = {
        "time_h": [],
        "n_infected": [],
        "n_necro": [],
        "n_apop": [],
        "damp_p95": [],
        "n_mac_act": [],
        "n_neu": [],
    }
    with csv_path.open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            data["time_h"].append(float(row["time_h"]))
            data["n_infected"].append(float(row["n_infected"]))
            data["n_necro"].append(float(row["n_necro"]))
            data["n_apop"].append(float(row["n_apop"]))
            data["damp_p95"].append(float(row["damp_stroma_p95_nM"]))
            data["n_mac_act"].append(float(row["n_mac_act"]))
            data["n_neu"].append(float(row["n_neu"]))
    return data


def compute_dashboard_geometry(ts: dict[str, list[float]]) -> dict:
    """Shared exact layout coordinates matching `preview_video_dashboard_1920x1080.png`."""
    W, H = 1920, 1080
    mx = 28.0
    lx, lw = mx, 922.0
    split_x = lx + lw + 18.0
    rx0 = split_x + 18.0
    rw_tot = W - mx - rx0  # 906

    # Panel A viewport
    ty0 = 62.0
    th_hdr = 26.0
    img_w = lw
    img_h = img_w * ((CROP_HI[3] - CROP_HI[1]) / (CROP_HI[2] - CROP_HI[0]))  # ~522.1
    iy = ty0 + th_hdr
    leg_y = iy + img_h + 10.0
    div_y = leg_y + 54.0

    # Panels B & C
    c2_y = div_y + 10.0
    c2_h = H - c2_y - 16.0
    chart_gap = 24.0
    half_w = (lw - chart_gap) / 2.0

    # Axis scaling from actual simulation timeseries
    epi_max = max(
        max(ts["n_infected"], default=0.0),
        max(ts["n_necro"], default=0.0),
        max(ts["n_apop"], default=0.0),
    )
    ymax_b, yticks_b, use_k_b = nice_axis_scale(epi_max, min_ceil=200.0, prefer_k=True)
    ylabel_b = "Cells (×10³)" if use_k_b else "Cells"

    damp_max = max(ts["damp_p95"], default=0.0)
    ymax_c_l, yticks_c_l, _ = nice_axis_scale(max(damp_max, 24.0), min_ceil=25.0, prefer_k=False)

    leuk_max = max(
        max(ts["n_mac_act"], default=0.0),
        max(ts["n_neu"], default=0.0),
    )
    ymax_c_r, yticks_c_r, _ = nice_axis_scale(leuk_max, min_ceil=40.0, prefer_k=False)

    # Chart B & C inner plot boxes
    def plot_box(ox: float, oy: float, cw: float, ch: float, dual: bool) -> dict[str, float]:
        pad_l = 52.0
        pad_r = 52.0 if dual else 12.0
        pad_t = 48.0
        pad_b = 44.0
        return {
            "ox": ox, "oy": oy, "cw": cw, "ch": ch,
            "px0": ox + pad_l, "py0": oy + pad_t,
            "pw": cw - pad_l - pad_r, "ph": ch - pad_t - pad_b,
        }

    box_b = plot_box(lx, c2_y, half_w, c2_h, dual=False)
    box_c = plot_box(lx + half_w + chart_gap, c2_y, half_w, c2_h, dual=True)

    # Panel D 2x4 grid
    ry0 = 62.0
    rh_hdr = 26.0
    grid_y0 = ry0 + rh_hdr
    rh_tot = H - grid_y0 - 16.0
    fg_x, fg_y = 12.0, 12.0
    cell_w = (rw_tot - fg_x) / 2.0
    cell_h = (rh_tot - 3.0 * fg_y) / 4.0

    # Progress bar box
    pb_w, pb_h = 220.0, 9.0
    pb_x = W - mx - pb_w
    pb_y = 24.5

    return {
        "W": W, "H": H, "mx": mx,
        "lx": lx, "lw": lw, "split_x": split_x, "rx0": rx0, "rw_tot": rw_tot,
        "ty0": ty0, "th_hdr": th_hdr, "iy": iy, "img_w": img_w, "img_h": img_h,
        "leg_y": leg_y, "div_y": div_y, "c2_y": c2_y, "c2_h": c2_h,
        "chart_gap": chart_gap, "half_w": half_w,
        "box_b": box_b, "box_c": box_c,
        "ymax_b": ymax_b, "yticks_b": yticks_b, "ylabel_b": ylabel_b,
        "ymax_c_l": ymax_c_l, "yticks_c_l": yticks_c_l,
        "ymax_c_r": ymax_c_r, "yticks_c_r": yticks_c_r,
        "ry0": ry0, "rh_hdr": rh_hdr, "grid_y0": grid_y0,
        "fg_x": fg_x, "fg_y": fg_y, "cell_w": cell_w, "cell_h": cell_h,
        "pb_x": pb_x, "pb_y": pb_y, "pb_w": pb_w, "pb_h": pb_h,
    }


def build_static_backdrop_svg(header_title: str, fields_meta: list[dict], geo: dict) -> str:
    """Render static vector chrome (header, frames, legends, axes, colorbars) once via rsvg-convert."""
    W, H = float(geo["W"]), float(geo["H"])
    mx = geo["mx"]
    lx, lw = geo["lx"], geo["lw"]
    rx0 = geo["rx0"]

    defs: list[str] = [
        (
            '<linearGradient id="vg_isg" x1="0%" y1="0%" x2="100%" y2="0%">'
            '<stop offset="0%" stop-color="#DCE5EE"/>'
            '<stop offset="28%" stop-color="#88CCEE"/>'
            '<stop offset="65%" stop-color="#5BB9B0"/>'
            '<stop offset="100%" stop-color="#44AA99"/>'
            "</linearGradient>"
        ),
        (
            '<linearGradient id="vg_inf" x1="0%" y1="0%" x2="100%" y2="0%">'
            '<stop offset="0%" stop-color="#E6A1AE"/>'
            '<stop offset="100%" stop-color="#CC6677"/>'
            "</linearGradient>"
        ),
        (
            '<linearGradient id="vg_neu" x1="0%" y1="0%" x2="100%" y2="0%">'
            '<stop offset="0%" stop-color="#5CA876"/>'
            '<stop offset="100%" stop-color="#117733"/>'
            "</linearGradient>"
        ),
    ]
    for fm in fields_meta:
        code = fm["code"]
        stops = FIELD_COLORS[code]
        s_xml = "".join(
            f'<stop offset="{int(100 * i / (len(stops) - 1))}%" stop-color="{col}"/>'
            for i, col in enumerate(stops)
        )
        defs.append(f'<linearGradient id="cb_{code}" x1="0%" y1="0%" x2="100%" y2="0%">{s_xml}</linearGradient>')

    els: list[str] = []

    # ---- Top header ----
    els.append(
        f'<text x="{mx:.1f}" y="35" font-family=\'{FONT_STACK}\' font-size="21" font-weight="bold" fill="{C_TEXT_PRI}">'
        f'{escape(header_title)}</text>'
    )
    # Empty sharp progress bar track (filled dynamically per frame)
    els.append(
        f'<rect x="{geo["pb_x"]:.1f}" y="{geo["pb_y"]:.1f}" width="{geo["pb_w"]:.1f}" height="{geo["pb_h"]:.1f}" '
        f'fill="#ECECEC" stroke="{C_INK}" stroke-width="0.9"/>'
    )
    els.append(f'<line x1="{mx:.1f}" y1="50" x2="{W - mx:.1f}" y2="50" stroke="{C_INK}" stroke-width="1.1"/>')

    # Vertical split
    els.append(f'<line x1="{geo["split_x"]:.1f}" y1="62" x2="{geo["split_x"]:.1f}" y2="{H - 18:.1f}" stroke="{C_GRID}" stroke-width="1.0"/>')

    # ---- Panel A header & frame ----
    ty0, iy, img_w, img_h = geo["ty0"], geo["iy"], geo["img_w"], geo["img_h"]
    els.append(
        f'<text x="{lx:.1f}" y="{ty0 + 18:.1f}" font-family=\'{FONT_STACK}\' font-size="22" '
        f'font-weight="bold" fill="{C_TEXT_PRI}">A</text>'
    )
    els.append(
        f'<text x="{lx + 26:.1f}" y="{ty0 + 17:.1f}" font-family=\'{FONT_STACK}\' font-size="17" '
        f'font-weight="bold" fill="{C_TEXT_PRI}">Epithelium and innate leukocytes</text>'
    )
    els.append(
        f'<text x="{lx + lw:.1f}" y="{ty0 + 17:.1f}" font-family=\'{FONT_STACK}\' font-size="13.5" '
        f'fill="{C_INK}" text-anchor="end">800 × 800 × 400 µm³</text>'
    )
    els.append(
        f'<rect x="{lx:.1f}" y="{iy:.1f}" width="{img_w:.1f}" height="{img_h:.1f}" '
        f'fill="{C_BG}" stroke="{C_GRID}" stroke-width="1.0"/>'
    )

    # 2-row sharp legend below Panel A
    leg_y = geo["leg_y"]

    def v_leg_row(yc: float, prefix: str, items: list[tuple[str, str, str]]) -> None:
        fs = 14.0
        gap = 17.0
        pw_l = text_w(prefix, fs, True) + 10.0
        iws = []
        for k, _, lbl in items:
            sw = 34.0 if k == "glong" else (24.0 if k == "g" else 12.0)
            iws.append(sw + 7.0 + text_w(lbl, fs, False))
        tot = pw_l + sum(iws) + gap * (len(items) - 1)
        cx = lx + (lw - tot) / 2.0
        els.append(
            f'<text x="{cx:.1f}" y="{yc + 4.8:.1f}" font-family=\'{FONT_STACK}\' font-size="{fs:.1f}" '
            f'font-weight="bold" fill="{C_TEXT_PRI}">{escape(prefix)}</text>'
        )
        cx += pw_l
        for (k, fill, lbl), iw in zip(items, iws):
            if k in ("g", "glong"):
                sw = 34.0 if k == "glong" else 24.0
                els.append(
                    f'<rect x="{cx:.1f}" y="{yc - 5.5:.1f}" width="{sw:.1f}" height="11.0" '
                    f'fill="url(#{fill})" stroke="{C_INK}" stroke-width="0.9"/>'
                )
                tx = cx + sw + 7.0
            elif k == "cg":
                els.append(
                    f'<circle cx="{cx + 6.0:.1f}" cy="{yc:.1f}" r="5.6" fill="url(#{fill})" stroke="{C_INK}" stroke-width="0.9"/>'
                )
                tx = cx + 19.0
            else:
                els.append(
                    f'<circle cx="{cx + 6.0:.1f}" cy="{yc:.1f}" r="5.6" fill="{fill}" stroke="{C_INK}" stroke-width="0.9"/>'
                )
                tx = cx + 19.0
            els.append(
                f'<text x="{tx:.1f}" y="{yc + 4.8:.1f}" font-family=\'{FONT_STACK}\' font-size="{fs:.1f}" '
                f'fill="{C_TEXT_PRI}">{escape(lbl)}</text>'
            )
            cx += iw + gap

    v_leg_row(
        leg_y + 11.0,
        "Epithelium:",
        [
            ("glong", "vg_isg", "Resting to IFN-protected"),
            ("g", "vg_inf", "Infected"),
            ("c", "#882255", "Necroptosis"),
            ("c", "#332288", "Apoptosis"),
        ],
    )
    v_leg_row(
        leg_y + 36.0,
        "Leukocytes:",
        [
            ("c", "#7D8B9B", "Patrolling macrophage"),
            ("c", "#232A35", "Activated M1"),
            ("c", "#999933", "Unlicensed NK"),
            ("c", "#DDCC77", "Licensed NK"),
            ("cg", "vg_neu", "Neutrophil"),
        ],
    )
    els.append(f'<line x1="{lx:.1f}" y1="{geo["div_y"]:.1f}" x2="{lx + lw:.1f}" y2="{geo["div_y"]:.1f}" stroke="{C_GRID}" stroke-width="1.0"/>')

    # ---- Static axes & legends for Panels B & C ----
    def draw_static_axes(
        box: dict[str, float],
        letter: str, title: str,
        ylabel_l: str, ymax_l: float, yticks_l: list[tuple[float, str]],
        legend_items: list[tuple[str, str]],
        ylabel_r: str | None = None,
        ymax_r: float | None = None,
        yticks_r: list[tuple[float, str]] | None = None,
        thresh_l: tuple[float, str] | None = None,
    ) -> None:
        ox, oy, cw = box["ox"], box["oy"], box["cw"]
        px0, py0, pw_c, ph_c = box["px0"], box["py0"], box["pw"], box["ph"]

        els.append(
            f'<text x="{ox:.1f}" y="{oy + 18:.1f}" font-family=\'{FONT_STACK}\' font-size="22" '
            f'font-weight="bold" fill="{C_TEXT_PRI}">{letter}</text>'
        )
        els.append(
            f'<text x="{ox + 26:.1f}" y="{oy + 17:.1f}" font-family=\'{FONT_STACK}\' font-size="15.5" '
            f'font-weight="bold" fill="{C_TEXT_PRI}">{escape(title)}</text>'
        )

        # Left Y ticks
        for val, lbl in yticks_l:
            gy = py0 + ph_c * (1.0 - val / ymax_l)
            els.append(f'<line x1="{px0 - 4.5:.1f}" y1="{gy:.1f}" x2="{px0:.1f}" y2="{gy:.1f}" stroke="{C_INK}" stroke-width="1.1"/>')
            els.append(
                f'<text x="{px0 - 8:.1f}" y="{gy + 4.2:.1f}" font-family=\'{FONT_STACK}\' font-size="12.5" '
                f'fill="{C_INK}" text-anchor="end">{escape(lbl)}</text>'
            )

        # Right Y ticks
        if ylabel_r is not None and ymax_r is not None and yticks_r is not None:
            rx_ax = px0 + pw_c
            els.append(f'<line x1="{rx_ax:.1f}" y1="{py0:.1f}" x2="{rx_ax:.1f}" y2="{py0 + ph_c:.1f}" stroke="{C_INK}" stroke-width="1.3"/>')
            for val, lbl in yticks_r:
                gy = py0 + ph_c * (1.0 - val / ymax_r)
                els.append(f'<line x1="{rx_ax:.1f}" y1="{gy:.1f}" x2="{rx_ax + 4.5:.1f}" y2="{gy:.1f}" stroke="{C_INK}" stroke-width="1.1"/>')
                els.append(
                    f'<text x="{rx_ax + 8:.1f}" y="{gy + 4.2:.1f}" font-family=\'{FONT_STACK}\' font-size="12.5" '
                    f'fill="{C_INK}" text-anchor="start">{escape(lbl)}</text>'
                )
            els.append(
                f'<text x="{ox + cw - 10:.1f}" y="{py0 + ph_c / 2:.1f}" font-family=\'{FONT_STACK}\' font-size="13.5" '
                f'fill="{C_INK}" text-anchor="middle" transform="rotate(90 {ox + cw - 10:.1f} {py0 + ph_c / 2:.1f})">{escape(ylabel_r)}</text>'
            )

        # X ticks
        for hr in (0, 24, 48, 72, 96, 120):
            gx = px0 + pw_c * (hr / 120.0)
            els.append(f'<line x1="{gx:.1f}" y1="{py0 + ph_c:.1f}" x2="{gx:.1f}" y2="{py0 + ph_c + 4.5:.1f}" stroke="{C_INK}" stroke-width="1.1"/>')
            els.append(
                f'<text x="{gx:.1f}" y="{py0 + ph_c + 18:.1f}" font-family=\'{FONT_STACK}\' font-size="12.5" '
                f'fill="{C_INK}" text-anchor="middle">{hr}</text>'
            )
        els.append(
            f'<text x="{px0 + pw_c / 2:.1f}" y="{py0 + ph_c + 36:.1f}" font-family=\'{FONT_STACK}\' font-size="13.5" '
            f'fill="{C_INK}" text-anchor="middle">Time (h)</text>'
        )

        # Primary L-axes
        els.append(f'<line x1="{px0:.1f}" y1="{py0:.1f}" x2="{px0:.1f}" y2="{py0 + ph_c:.1f}" stroke="{C_INK}" stroke-width="1.3"/>')
        els.append(f'<line x1="{px0:.1f}" y1="{py0 + ph_c:.1f}" x2="{px0 + pw_c:.1f}" y2="{py0 + ph_c:.1f}" stroke="{C_INK}" stroke-width="1.3"/>')
        els.append(
            f'<text x="{ox + 13:.1f}" y="{py0 + ph_c / 2:.1f}" font-family=\'{FONT_STACK}\' font-size="13.5" '
            f'fill="{C_INK}" text-anchor="middle" transform="rotate(-90 {ox + 13:.1f} {py0 + ph_c / 2:.1f})">{escape(ylabel_l)}</text>'
        )

        # Optional threshold line
        if thresh_l is not None:
            tv, tl = thresh_l
            if tv <= ymax_l:
                gy = py0 + ph_c * (1.0 - tv / ymax_l)
                els.append(
                    f'<line x1="{px0:.1f}" y1="{gy:.1f}" x2="{px0 + pw_c:.1f}" y2="{gy:.1f}" '
                    f'stroke="{C_INK}" stroke-width="1.2" stroke-dasharray="5,4"/>'
                )
                els.append(
                    f'<text x="{px0 + 6:.1f}" y="{gy - 5:.1f}" font-family=\'{FONT_STACK}\' font-size="11.5" '
                    f'fill="{C_INK}">{escape(tl)}</text>'
                )

        # Single-row legend above plot area
        lg_x = px0 + pw_c
        for name, col in reversed(legend_items):
            tw = text_w(name, 12.2, False)
            lg_x -= tw
            els.append(
                f'<text x="{lg_x:.1f}" y="{oy + 37:.1f}" font-family=\'{FONT_STACK}\' font-size="12.2" fill="{C_TEXT_PRI}">{escape(name)}</text>'
            )
            lg_x -= 16.0
            els.append(f'<line x1="{lg_x:.1f}" y1="{oy + 33:.1f}" x2="{lg_x + 12:.1f}" y2="{oy + 33:.1f}" stroke="{col}" stroke-width="2.5"/>')
            lg_x -= 16.0

    draw_static_axes(
        geo["box_b"], "B", "Epithelial dynamics",
        geo["ylabel_b"], geo["ymax_b"], geo["yticks_b"],
        [("Infected", "#CC6677"), ("Necroptosis", "#882255"), ("Apoptosis", "#332288")],
    )
    draw_static_axes(
        geo["box_c"], "C", "Stromal DAMP and leukocytes",
        "Stromal DAMP (nM)", geo["ymax_c_l"], geo["yticks_c_l"],
        [("DAMP", "#C99A2E"), ("M1 mac", "#232A35"), ("Neutrophils", "#117733")],
        ylabel_r="Leukocytes (cells)", ymax_r=geo["ymax_c_r"], yticks_r=geo["yticks_c_r"],
        thresh_l=(20.0, "K₀.₅ = 20 nM"),
    )

    # ---- Panel D header & 2x4 tiles with sharp colorbars ----
    ry0, grid_y0 = geo["ry0"], geo["grid_y0"]
    cell_w, cell_h, fg_x, fg_y = geo["cell_w"], geo["cell_h"], geo["fg_x"], geo["fg_y"]

    els.append(
        f'<text x="{rx0:.1f}" y="{ry0 + 18:.1f}" font-family=\'{FONT_STACK}\' font-size="22" '
        f'font-weight="bold" fill="{C_TEXT_PRI}">D</text>'
    )
    els.append(
        f'<text x="{rx0 + 26:.1f}" y="{ry0 + 17:.1f}" font-family=\'{FONT_STACK}\' font-size="17" '
        f'font-weight="bold" fill="{C_TEXT_PRI}">Extracellular reaction–diffusion fields</text>'
    )

    for idx, fm in enumerate(fields_meta):
        row, col = divmod(idx, 2)
        fx = rx0 + col * (cell_w + fg_x)
        fy = grid_y0 + row * (cell_h + fg_y)
        code = fm["code"]
        label = fm["label"]
        vmax_s = fm["vmax_label"]

        els.append(
            f'<rect x="{fx:.1f}" y="{fy:.1f}" width="{cell_w:.1f}" height="{cell_h:.1f}" '
            f'fill="{C_BG}" stroke="{C_GRID}" stroke-width="1.0"/>'
        )
        els.append(
            f'<text x="{fx + 10:.1f}" y="{fy + 20:.1f}" font-family=\'{FONT_STACK}\' font-size="15.0" '
            f'font-weight="bold" fill="{C_TEXT_PRI}">{escape(label)}</text>'
        )
        cb_w, cb_h = 84.0, 8.0
        cb_x = fx + cell_w - cb_w - 60.0
        cb_y = fy + 11.5
        els.append(
            f'<text x="{cb_x - 5:.1f}" y="{fy + 19.5:.1f}" font-family=\'{FONT_STACK}\' font-size="11.5" '
            f'fill="{C_INK}" text-anchor="end">0</text>'
        )
        els.append(
            f'<rect x="{cb_x:.1f}" y="{cb_y:.1f}" width="{cb_w:.1f}" height="{cb_h:.1f}" '
            f'fill="url(#cb_{code})" stroke="{C_INK}" stroke-width="0.7"/>'
        )
        els.append(
            f'<text x="{cb_x + cb_w + 5:.1f}" y="{fy + 19.5:.1f}" font-family=\'{FONT_STACK}\' font-size="11.5" '
            f'fill="{C_INK}" text-anchor="start">{escape(vmax_s)}</text>'
        )

    return (
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W:.0f}px" height="{H:.0f}px" viewBox="0 0 {W:.0f} {H:.0f}">\n'
        f"<defs>\n" + "\n".join(defs) + "\n</defs>\n"
        f'<rect x="0" y="0" width="{W:.0f}" height="{H:.0f}" fill="{C_BG}"/>\n'
        + "\n".join(els)
        + "\n</svg>\n"
    )


def render_svg_to_pil(svg_text: str, width: int, height: int) -> Image.Image:
    with tempfile.NamedTemporaryFile(suffix=".svg", mode="w", encoding="utf-8", delete=False) as tf:
        tf.write(svg_text)
        svg_p = Path(tf.name)
    png_p = svg_p.with_suffix(".png")
    try:
        subprocess.run(
            ["rsvg-convert", "-w", str(width), "-h", str(height), "-b", "white", "-f", "png", "-o", str(png_p), str(svg_p)],
            check=True,
        )
        return Image.open(png_p).convert("RGB")
    finally:
        svg_p.unlink(missing_ok=True)
        png_p.unlink(missing_ok=True)


def open_video_reader(mp4_path: Path, width: int, height: int) -> subprocess.Popen:
    cmd = [
        "ffmpeg", "-loglevel", "error",
        "-i", str(mp4_path),
        "-f", "rawvideo", "-pix_fmt", "rgb24",
        "-s", f"{width}x{height}",
        "-",
    ]
    return subprocess.Popen(cmd, stdout=subprocess.PIPE)


def open_video_writer(mp4_path: Path, width: int, height: int, fps: int, crf: int = 21) -> subprocess.Popen:
    mp4_path.parent.mkdir(parents=True, exist_ok=True)
    cmd = [
        "ffmpeg", "-y", "-loglevel", "error",
        "-f", "rawvideo", "-vcodec", "rawvideo", "-pix_fmt", "rgb24",
        "-s", f"{width}x{height}", "-r", str(fps), "-i", "-",
        "-an", "-c:v", "libx264", "-crf", str(crf), "-preset", "slow",
        "-pix_fmt", "yuv420p", "-movflags", "+faststart",
        str(mp4_path),
    ]
    return subprocess.Popen(cmd, stdin=subprocess.PIPE)


def read_exact(pipe, nbytes: int) -> bytes | None:
    chunks = []
    got = 0
    while got < nbytes:
        c = pipe.read(nbytes - got)
        if not c:
            return None
        chunks.append(c)
        got += len(c)
    return b"".join(chunks) if len(chunks) > 1 else chunks[0]


def draw_live_curves_aa(
    canvas: Image.Image,
    box: dict[str, float],
    times: list[float],
    frame_idx: int,
    series: list[tuple[list[float], float, str]],
) -> None:
    """2x supersampled anti-aliased real-time 0..t curves + endpoint dots + dashed playhead."""
    px0 = int(round(box["px0"]))
    py0 = int(round(box["py0"]))
    pw = int(round(box["pw"]))
    ph = int(round(box["ph"]))
    pad = 8

    # Crop region from canvas and render at 2x resolution for crisp anti-aliased strokes
    x_lo, y_lo = px0 - pad, py0 - pad
    x_hi, y_hi = px0 + pw + pad, py0 + ph + pad
    rw, rh = x_hi - x_lo, y_hi - y_lo
    patch = canvas.crop((x_lo, y_lo, x_hi, y_hi)).resize((rw * 2, rh * 2), Image.Resampling.BILINEAR)
    draw = ImageDraw.Draw(patch)

    ox2, oy2 = pad * 2, pad * 2
    pw2, ph2 = pw * 2, ph * 2
    t_now = times[frame_idx]

    # Dashed vertical playhead cursor at t_now
    cx = ox2 + pw2 * (t_now / 120.0)
    y_dash = oy2
    while y_dash < oy2 + ph2:
        y_end = min(y_dash + 6, oy2 + ph2)
        draw.line([(cx, y_dash), (cx, y_end)], fill=(0, 0, 0), width=3)
        y_dash += 12

    # Strict 0..t_now curves (ZERO future ghost trace!)
    for vals, ymax, col_hex in series:
        rgb = hex_to_rgb(col_hex)
        pts = []
        for i in range(frame_idx + 1):
            tx = ox2 + pw2 * (times[i] / 120.0)
            ty = oy2 + ph2 * (1.0 - min(vals[i], ymax) / max(ymax, 1e-9))
            pts.append((tx, ty))
        if len(pts) >= 2:
            draw.line(pts, fill=rgb, width=5, joint="curve")
        lx_p, ly_p = pts[-1]
        r_out, r_in = 9, 7
        draw.ellipse((lx_p - r_out, ly_p - r_out, lx_p + r_out, ly_p + r_out), fill=(255, 255, 255))
        draw.ellipse((lx_p - r_in, ly_p - r_in, lx_p + r_in, ly_p + r_in), fill=rgb)

    down = patch.resize((rw, rh), Image.Resampling.LANCZOS)
    canvas.paste(down, (x_lo, y_lo))


def compose_one_video(task_dir: Path, out_dir: Path, crf: int = 21) -> Path:
    t0 = time.time()
    meta_files = list(task_dir.glob("*_metadata.json"))
    if not meta_files:
        raise FileNotFoundError(f"No *_metadata.json found in {task_dir}")
    meta = json.loads(meta_files[0].read_text(encoding="utf-8"))

    scen_code = meta["scen_code"]
    video_id = meta["video_id"]
    header_title = meta["header_title"]
    fps = int(meta.get("fps", 30))
    cells_w, cells_h = meta.get("cells_resolution", [1920, 1360])
    field_w, field_h = meta.get("field_resolution", [840, 596])
    fields_meta = meta.get("fields", DEFAULT_FIELDS)

    ts_path = task_dir / f"{scen_code}_timeseries.csv"
    ts = load_timeseries(ts_path)
    n_frames = len(ts["time_h"])

    geo = compute_dashboard_geometry(ts)
    backdrop_svg = build_static_backdrop_svg(header_title, fields_meta, geo)
    backdrop = render_svg_to_pil(backdrop_svg, geo["W"], geo["H"])
    font_ts = find_bold_font(19)

    # Compute exact paste rectangles (inside 1px frames)
    pa_x = int(round(geo["lx"])) + 1
    pa_y = int(round(geo["iy"])) + 1
    pa_w = int(round(geo["img_w"])) - 2
    pa_h = int(round(geo["img_h"])) - 2

    tile_rects: list[tuple[int, int, int, int]] = []
    for idx in range(len(fields_meta)):
        row, col = divmod(idx, 2)
        fx = geo["rx0"] + col * (geo["cell_w"] + geo["fg_x"])
        fy = geo["grid_y0"] + row * (geo["cell_h"] + geo["fg_y"])
        # Preserve cropped PDE aspect ratio inside tile image box
        box_x, box_y = fx + 4.0, fy + 25.0
        box_w, box_h = geo["cell_w"] - 8.0, geo["cell_h"] - 28.0
        src_ar = (CROP_FD[2] - CROP_FD[0]) / (CROP_FD[3] - CROP_FD[1])
        if box_w / box_h > src_ar:
            th = int(round(box_h))
            tw = int(round(th * src_ar))
        else:
            tw = int(round(box_w))
            th = int(round(tw / src_ar))
        tx = int(round(box_x + (box_w - tw) / 2.0))
        ty = int(round(box_y + (box_h - th) / 2.0))
        tile_rects.append((tx, ty, tw, th))

    # Open 9 synchronized FFmpeg readers
    cells_mp4 = task_dir / f"{scen_code}_scene1_cells_and_immune.mp4"
    rd_cells = open_video_reader(cells_mp4, cells_w, cells_h)
    rd_fields = [
        open_video_reader(task_dir / f"{scen_code}_field_{fm['code']}.mp4", field_w, field_h)
        for fm in fields_meta
    ]

    scen_slug = scen_code[len(video_id) + 1:] if scen_code.startswith(f"{video_id}_") else scen_code
    out_mp4 = out_dir / f"{video_id}_Video_{scen_slug}.mp4"
    wr = open_video_writer(out_mp4, geo["W"], geo["H"], fps, crf=crf)

    nbytes_cells = cells_w * cells_h * 3
    nbytes_field = field_w * field_h * 3
    pb_x, pb_y, pb_w, pb_h = geo["pb_x"], geo["pb_y"], geo["pb_w"], geo["pb_h"]
    ink_rgb = hex_to_rgb(C_INK)

    series_b = [
        (ts["n_infected"], geo["ymax_b"], "#CC6677"),
        (ts["n_necro"],    geo["ymax_b"], "#882255"),
        (ts["n_apop"],     geo["ymax_b"], "#332288"),
    ]
    series_c = [
        (ts["damp_p95"],  geo["ymax_c_l"], "#C99A2E"),
        (ts["n_mac_act"], geo["ymax_c_r"], "#232A35"),
        (ts["n_neu"],     geo["ymax_c_r"], "#117733"),
    ]

    print(f"[{video_id}] Compositing {n_frames} frames -> {out_mp4.name} ...")
    written = 0
    for fidx in range(n_frames):
        raw_c = read_exact(rd_cells.stdout, nbytes_cells)
        if raw_c is None:
            break
        raw_fs = []
        eof = False
        for rf in rd_fields:
            buf = read_exact(rf.stdout, nbytes_field)
            if buf is None:
                eof = True
                break
            raw_fs.append(buf)
        if eof:
            break

        frame = backdrop.copy()

        # Paste Panel A (cells)
        im_c = Image.frombytes("RGB", (cells_w, cells_h), raw_c).crop(CROP_HI)
        im_c = im_c.resize((pa_w, pa_h), Image.Resampling.LANCZOS)
        frame.paste(im_c, (pa_x, pa_y))

        # Paste Panel D (8 PDE fields)
        for buf, (tx, ty, tw, th) in zip(raw_fs, tile_rects):
            im_f = Image.frombytes("RGB", (field_w, field_h), buf).crop(CROP_FD)
            im_f = im_f.resize((tw, th), Image.Resampling.LANCZOS)
            frame.paste(im_f, (tx, ty))

        # Draw dynamic timestamp & sharp progress bar fill
        draw = ImageDraw.Draw(frame)
        t_now = ts["time_h"][fidx]
        t_str = f"t = {t_now:5.1f} / 120 h"
        draw.text((int(round(pb_x - 16)), 34), t_str, fill=(0, 0, 0), font=font_ts, anchor="rs")
        fill_w = int(round(pb_w * min(max(t_now / 120.0, 0.0), 1.0)))
        if fill_w > 0:
            draw.rectangle(
                (int(round(pb_x)), int(round(pb_y)), int(round(pb_x)) + fill_w, int(round(pb_y + pb_h))),
                fill=ink_rgb,
            )

        # Draw live real-time curves (0..t_now ONLY) in Panels B & C
        draw_live_curves_aa(frame, geo["box_b"], ts["time_h"], fidx, series_b)
        draw_live_curves_aa(frame, geo["box_c"], ts["time_h"], fidx, series_c)

        wr.stdin.write(frame.tobytes())
        written += 1
        if written % 200 == 0 or written == n_frames:
            print(f"  [{video_id}] {written}/{n_frames} frames ({time.time() - t0:.1f}s)")

    wr.stdin.close()
    wr.wait()
    rd_cells.wait()
    for rf in rd_fields:
        rf.wait()

    size_mb = out_mp4.stat().st_size / (1024 * 1024)
    print(f"[{video_id}] Wrote {out_mp4} ({written} frames, {size_mb:.2f} MB in {time.time() - t0:.1f}s)")

    # Guarantee PLOS Computational Biology < 20 MB limit (target <= 18.5 MB)
    if size_mb > 18.5:
        print(f"  [{video_id}] Exceeds 18.5 MB ({size_mb:.2f} MB); re-encoding cleanly with CRF 24 + 3400k cap...")
        tmp_mp4 = out_mp4.with_suffix(".reenc.mp4")
        subprocess.run(
            [
                "ffmpeg", "-y", "-loglevel", "error",
                "-i", str(out_mp4),
                "-c:v", "libx264", "-crf", "24", "-maxrate", "3400k", "-bufsize", "6800k",
                "-preset", "slow", "-pix_fmt", "yuv420p", "-movflags", "+faststart",
                str(tmp_mp4),
            ],
            check=True,
        )
        tmp_mp4.replace(out_mp4)
        size_mb = out_mp4.stat().st_size / (1024 * 1024)
        print(f"  [{video_id}] Final PLOS-compliant size: {size_mb:.2f} MB")

    return out_mp4


# ---------------------------------------------------------------------------
# Publication 2x2 Plate Builder for Figure 3 & Figure 15 (strict Tol Muted)
# ---------------------------------------------------------------------------

def crop_b64_png(path: Path, box: tuple[int, int, int, int]) -> str:
    if not path.exists():
        raise FileNotFoundError(f"Missing 3D still PNG: {path}")
    im = Image.open(path).convert("RGBA").crop(box)
    bg = Image.new("RGBA", im.size, (255, 255, 255, 255))
    comp = Image.alpha_composite(bg, im).convert("RGB")
    buf = io.BytesIO()
    comp.save(buf, format="PNG", optimize=True)
    return "data:image/png;base64," + base64.b64encode(buf.getvalue()).decode("ascii")


def build_2x2_manuscript_plate(panels: list[tuple[str, str, Path]], out_stem: Path) -> None:
    """Build 180 mm double-column 2x2 3D plate (.svg/.pdf/.png) matching `preview_article_layout.png`."""
    W = DOUBLE_W_PT  # 510.24 pt (180 mm)
    mx, mt, cg, rg, hh = 6.0, 6.0, 10.0, 10.0, 16.5
    pw = (W - 2.0 * mx - cg) / 2.0
    ph = pw * ((CROP_HI[3] - CROP_HI[1]) / (CROP_HI[2] - CROP_HI[0]))
    leg_top, leg_h, mb = 10.0, 39.0, 6.0
    H = mt + 2.0 * (hh + ph) + rg + leg_top + leg_h + mb

    defs = [
        (
            '<linearGradient id="g_isg" x1="0%" y1="0%" x2="100%" y2="0%">'
            '<stop offset="0%" stop-color="#DCE5EE"/>'
            '<stop offset="28%" stop-color="#88CCEE"/>'
            '<stop offset="65%" stop-color="#5BB9B0"/>'
            '<stop offset="100%" stop-color="#44AA99"/>'
            "</linearGradient>"
        ),
        (
            '<linearGradient id="g_inf" x1="0%" y1="0%" x2="100%" y2="0%">'
            '<stop offset="0%" stop-color="#E6A1AE"/>'
            '<stop offset="100%" stop-color="#CC6677"/>'
            "</linearGradient>"
        ),
        (
            '<linearGradient id="g_neu" x1="0%" y1="0%" x2="100%" y2="0%">'
            '<stop offset="0%" stop-color="#5CA876"/>'
            '<stop offset="100%" stop-color="#117733"/>'
            "</linearGradient>"
        ),
    ]

    els: list[str] = []
    for idx, (letter, title, path) in enumerate(panels):
        r, c = divmod(idx, 2)
        x0 = mx + c * (pw + cg)
        y0 = mt + r * (hh + ph + rg)
        els.append(
            f'<text x="{x0 + 1.0:.2f}" y="{y0 + 12.0:.2f}" font-family=\'{FONT_STACK}\' '
            f'font-size="{FS_LETTER:.2f}" font-weight="bold" fill="{C_TEXT_PRI}">{letter}</text>'
        )
        els.append(
            f'<text x="{x0 + pw / 2.0:.2f}" y="{y0 + 11.6:.2f}" font-family=\'{FONT_STACK}\' '
            f'font-size="9.40" font-weight="bold" fill="{C_TEXT_PRI}" text-anchor="middle">{escape(title)}</text>'
        )
        uri = crop_b64_png(path, CROP_HI)
        iy = y0 + hh
        els.append(
            f'<image x="{x0:.2f}" y="{iy:.2f}" width="{pw:.2f}" height="{ph:.2f}" '
            f'href="{uri}" preserveAspectRatio="xMidYMid meet"/>'
        )
        els.append(
            f'<rect x="{x0:.2f}" y="{iy:.2f}" width="{pw:.2f}" height="{ph:.2f}" '
            f'fill="none" stroke="{C_GRID}" stroke-width="0.65"/>'
        )

    ly0 = mt + 2.0 * (hh + ph) + rg + leg_top
    els.append(
        f'<line x1="{mx:.2f}" y1="{ly0 - 3.5:.2f}" x2="{W - mx:.2f}" y2="{ly0 - 3.5:.2f}" '
        f'stroke="{C_GRID}" stroke-width="0.65"/>'
    )

    fs_l, gap = 7.40, 8.5

    def leg_row(yc: float, prefix: str, items: list[tuple[str, str, str]]) -> None:
        pw_lbl = text_w(prefix, fs_l, True) + 6.5
        iws = []
        for kind, _, lbl in items:
            sw = 22.0 if kind == "grad_long" else (15.0 if kind == "grad" else 7.0)
            iws.append(sw + 3.8 + text_w(lbl, fs_l, False))
        tot = pw_lbl + sum(iws) + gap * max(0, len(items) - 1)
        cx = (W - tot) / 2.0
        els.append(
            f'<text x="{cx:.2f}" y="{yc + 2.6:.2f}" font-family=\'{FONT_STACK}\' '
            f'font-size="{fs_l:.2f}" font-weight="bold" fill="{C_TEXT_PRI}">{escape(prefix)}</text>'
        )
        cx += pw_lbl
        for (kind, fill, lbl), iw in zip(items, iws):
            if kind in ("grad", "grad_long"):
                sw = 22.0 if kind == "grad_long" else 15.0
                els.append(
                    f'<rect x="{cx:.2f}" y="{yc - 3.1:.2f}" width="{sw:.2f}" height="6.20" '
                    f'fill="url(#{fill})" stroke="{C_INK}" stroke-width="0.55"/>'
                )
                tx = cx + sw + 3.8
            elif kind == "cgrad":
                els.append(
                    f'<circle cx="{cx + 3.5:.2f}" cy="{yc:.2f}" r="3.20" '
                    f'fill="url(#{fill})" stroke="{C_INK}" stroke-width="0.55"/>'
                )
                tx = cx + 10.8
            else:
                els.append(
                    f'<circle cx="{cx + 3.5:.2f}" cy="{yc:.2f}" r="3.20" '
                    f'fill="{fill}" stroke="{C_INK}" stroke-width="0.55"/>'
                )
                tx = cx + 10.8
            els.append(
                f'<text x="{tx:.2f}" y="{yc + 2.6:.2f}" font-family=\'{FONT_STACK}\' '
                f'font-size="{fs_l:.2f}" fill="{C_TEXT_PRI}">{escape(lbl)}</text>'
            )
            cx += iw + gap

    leg_row(
        ly0 + 10.0, "Epithelium:",
        [
            ("grad_long", "g_isg", "Resting to IFN-protected"),
            ("grad", "g_inf", "Infected"),
            ("circle", "#882255", "Necroptosis"),
            ("circle", "#332288", "Apoptosis"),
        ],
    )
    leg_row(
        ly0 + 26.5, "Leukocytes:",
        [
            ("circle", "#7D8B9B", "Patrolling macrophage"),
            ("circle", "#232A35", "Activated macrophage"),
            ("circle", "#999933", "Unlicensed NK"),
            ("circle", "#DDCC77", "Licensed NK"),
            ("cgrad", "g_neu", "Neutrophil"),
        ],
    )

    svg = (
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W:.2f}pt" height="{H:.2f}pt" viewBox="0 0 {W:.2f} {H:.2f}">\n'
        f"<defs>\n" + "\n".join(defs) + "\n</defs>\n"
        f'<rect x="0" y="0" width="{W:.2f}" height="{H:.2f}" fill="{C_BG}"/>\n'
        + "\n".join(els)
        + "\n</svg>\n"
    )
    out_stem.parent.mkdir(parents=True, exist_ok=True)
    svg_p = out_stem.with_suffix(".svg")
    pdf_p = out_stem.with_suffix(".pdf")
    png_p = out_stem.with_suffix(".png")
    svg_p.write_text(svg, encoding="utf-8")
    subprocess.run(["rsvg-convert", "-f", "pdf", "-o", str(pdf_p), str(svg_p)], check=True)
    subprocess.run(["rsvg-convert", "-d", "300", "-p", "300", "-b", "white", "-f", "png", "-o", str(png_p), str(svg_p)], check=True)
    print(f"Exported manuscript plate: {svg_p.name}, {pdf_p.name}, {png_p.name}")


def build_8panel_baseline_plate(
    cell_panels: list[tuple[str, str, Path]],
    field_panels: list[tuple[str, str, str, str, str, Path, list[str]]],
    out_stem: Path,
) -> None:
    """Build 180 mm double-column 8-panel Figure 3 plate (A-D cells + E-H 96 h Ultra-HD 3D fields)."""
    W = DOUBLE_W_PT  # 510.24 pt (180 mm)
    mx, mt, cg, rg, hh = 6.0, 6.0, 10.0, 9.0, 15.5
    pw = (W - 2.0 * mx - cg) / 2.0
    ph = pw * ((CROP_HI[3] - CROP_HI[1]) / (CROP_HI[2] - CROP_HI[0]))
    leg_gap, leg_h, tier_gap = 8.0, 34.0, 10.0
    fg = 7.0
    fw = (W - 2.0 * mx - 3.0 * fg) / 4.0
    fh = fw * ((CROP_HI[3] - CROP_HI[1]) / (CROP_HI[2] - CROP_HI[0]))
    f_hdr_h, f_cb_h, mb = 14.5, 15.5, 6.0

    top_end = mt + 2.0 * (hh + ph) + rg
    leg_y0 = top_end + leg_gap
    fields_y0 = leg_y0 + leg_h + tier_gap
    H = fields_y0 + f_hdr_h + fh + f_cb_h + mb

    defs = [
        (
            '<linearGradient id="g_isg" x1="0%" y1="0%" x2="100%" y2="0%">'
            '<stop offset="0%" stop-color="#DCE5EE"/>'
            '<stop offset="28%" stop-color="#88CCEE"/>'
            '<stop offset="65%" stop-color="#5BB9B0"/>'
            '<stop offset="100%" stop-color="#44AA99"/>'
            "</linearGradient>"
        ),
        (
            '<linearGradient id="g_inf" x1="0%" y1="0%" x2="100%" y2="0%">'
            '<stop offset="0%" stop-color="#E6A1AE"/>'
            '<stop offset="100%" stop-color="#CC6677"/>'
            "</linearGradient>"
        ),
        (
            '<linearGradient id="g_neu" x1="0%" y1="0%" x2="100%" y2="0%">'
            '<stop offset="0%" stop-color="#5CA876"/>'
            '<stop offset="100%" stop-color="#117733"/>'
            "</linearGradient>"
        ),
    ]
    for _, code, _, _, _, _, stops in field_panels:
        s_xml = "".join(
            f'<stop offset="{int(100 * i / (len(stops) - 1))}%" stop-color="{col}"/>'
            for i, col in enumerate(stops)
        )
        defs.append(f'<linearGradient id="cb_{code}" x1="0%" y1="0%" x2="100%" y2="0%">{s_xml}</linearGradient>')

    els: list[str] = []
    for idx, (letter, title, path) in enumerate(cell_panels):
        r, c = divmod(idx, 2)
        x0 = mx + c * (pw + cg)
        y0 = mt + r * (hh + ph + rg)
        els.append(
            f'<text x="{x0 + 1.0:.2f}" y="{y0 + 11.5:.2f}" font-family=\'{FONT_STACK}\' '
            f'font-size="{FS_LETTER:.2f}" font-weight="bold" fill="{C_TEXT_PRI}">{letter}</text>'
        )
        els.append(
            f'<text x="{x0 + pw / 2.0:.2f}" y="{y0 + 11.0:.2f}" font-family=\'{FONT_STACK}\' '
            f'font-size="9.20" font-weight="bold" fill="{C_TEXT_PRI}" text-anchor="middle">{escape(title)}</text>'
        )
        uri = crop_b64_png(path, CROP_HI)
        iy = y0 + hh
        els.append(
            f'<image x="{x0:.2f}" y="{iy:.2f}" width="{pw:.2f}" height="{ph:.2f}" '
            f'href="{uri}" preserveAspectRatio="xMidYMid meet"/>'
        )
        els.append(
            f'<rect x="{x0:.2f}" y="{iy:.2f}" width="{pw:.2f}" height="{ph:.2f}" '
            f'fill="none" stroke="{C_GRID}" stroke-width="0.65"/>'
        )

    fs_l, gap = 7.35, 8.5

    def leg_row(yc: float, prefix: str, items: list[tuple[str, str, str]]) -> None:
        pw_lbl = text_w(prefix, fs_l, True) + 6.5
        iws = []
        for kind, _, lbl in items:
            sw = 22.0 if kind == "grad_long" else (15.0 if kind == "grad" else 7.0)
            iws.append(sw + 3.8 + text_w(lbl, fs_l, False))
        tot = pw_lbl + sum(iws) + gap * max(0, len(items) - 1)
        cx = (W - tot) / 2.0
        els.append(
            f'<text x="{cx:.2f}" y="{yc + 2.5:.2f}" font-family=\'{FONT_STACK}\' '
            f'font-size="{fs_l:.2f}" font-weight="bold" fill="{C_TEXT_PRI}">{escape(prefix)}</text>'
        )
        cx += pw_lbl
        for (kind, fill, lbl), iw in zip(items, iws):
            if kind in ("grad", "grad_long"):
                sw = 22.0 if kind == "grad_long" else 15.0
                els.append(
                    f'<rect x="{cx:.2f}" y="{yc - 3.0:.2f}" width="{sw:.2f}" height="6.00" '
                    f'fill="url(#{fill})" stroke="{C_INK}" stroke-width="0.55"/>'
                )
                tx = cx + sw + 3.8
            elif kind == "cgrad":
                els.append(
                    f'<circle cx="{cx + 3.5:.2f}" cy="{yc:.2f}" r="3.10" '
                    f'fill="url(#{fill})" stroke="{C_INK}" stroke-width="0.55"/>'
                )
                tx = cx + 10.8
            else:
                els.append(
                    f'<circle cx="{cx + 3.5:.2f}" cy="{yc:.2f}" r="3.10" '
                    f'fill="{fill}" stroke="{C_INK}" stroke-width="0.55"/>'
                )
                tx = cx + 10.8
            els.append(
                f'<text x="{tx:.2f}" y="{yc + 2.5:.2f}" font-family=\'{FONT_STACK}\' '
                f'font-size="{fs_l:.2f}" fill="{C_TEXT_PRI}">{escape(lbl)}</text>'
            )
            cx += iw + gap

    leg_row(
        leg_y0 + 7.5, "Epithelium:",
        [
            ("grad_long", "g_isg", "Resting to IFN-protected"),
            ("grad", "g_inf", "Infected"),
            ("circle", "#882255", "Necroptosis"),
            ("circle", "#332288", "Apoptosis"),
        ],
    )
    leg_row(
        leg_y0 + 22.5, "Leukocytes:",
        [
            ("circle", "#7D8B9B", "Patrolling macrophage"),
            ("circle", "#232A35", "Activated macrophage"),
            ("circle", "#999933", "Unlicensed NK"),
            ("circle", "#DDCC77", "Licensed NK"),
            ("cgrad", "g_neu", "Neutrophil"),
        ],
    )
    els.append(
        f'<line x1="{mx:.2f}" y1="{fields_y0 - 5.0:.2f}" x2="{W - mx:.2f}" y2="{fields_y0 - 5.0:.2f}" '
        f'stroke="{C_GRID}" stroke-width="0.70"/>'
    )

    for idx, (letter, code, title, vmin_s, vmax_s, fpath, _) in enumerate(field_panels):
        fx = mx + idx * (fw + fg)
        fy = fields_y0
        els.append(
            f'<text x="{fx + 0.5:.2f}" y="{fy + 11.0:.2f}" font-family=\'{FONT_STACK}\' '
            f'font-size="{FS_LETTER:.2f}" font-weight="bold" fill="{C_TEXT_PRI}">{letter}</text>'
        )
        els.append(
            f'<text x="{fx + 14.0:.2f}" y="{fy + 10.6:.2f}" font-family=\'{FONT_STACK}\' '
            f'font-size="8.40" font-weight="bold" fill="{C_TEXT_PRI}">{escape(title)}</text>'
        )
        uri_f = crop_b64_png(fpath, CROP_HI)
        iy = fy + f_hdr_h
        els.append(
            f'<image x="{fx:.2f}" y="{iy:.2f}" width="{fw:.2f}" height="{fh:.2f}" '
            f'href="{uri_f}" preserveAspectRatio="xMidYMid meet"/>'
        )
        els.append(
            f'<rect x="{fx:.2f}" y="{iy:.2f}" width="{fw:.2f}" height="{fh:.2f}" '
            f'fill="none" stroke="{C_GRID}" stroke-width="0.65"/>'
        )
        cb_w, cb_h = 48.0, 5.0
        cb_y = iy + fh + 5.0
        cb_x = fx + (fw - cb_w) / 2.0 - 8.0
        els.append(
            f'<text x="{cb_x - 3.5:.2f}" y="{cb_y + 4.4:.2f}" font-family=\'{FONT_STACK}\' '
            f'font-size="6.80" fill="{C_INK}" text-anchor="end">{escape(vmin_s)}</text>'
        )
        els.append(
            f'<rect x="{cb_x:.2f}" y="{cb_y:.2f}" width="{cb_w:.2f}" height="{cb_h:.2f}" '
            f'fill="url(#cb_{code})" stroke="{C_INK}" stroke-width="0.50"/>'
        )
        els.append(
            f'<text x="{cb_x + cb_w + 3.5:.2f}" y="{cb_y + 4.4:.2f}" font-family=\'{FONT_STACK}\' '
            f'font-size="6.80" fill="{C_INK}" text-anchor="start">{escape(vmax_s)}</text>'
        )

    svg = (
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W:.2f}pt" height="{H:.2f}pt" viewBox="0 0 {W:.2f} {H:.2f}">\n'
        "<defs>\n" + "\n".join(defs) + "\n</defs>\n"
        f'<rect x="0" y="0" width="{W:.2f}" height="{H:.2f}" fill="{C_BG}"/>\n'
        + "\n".join(els)
        + "\n</svg>\n"
    )
    out_stem.parent.mkdir(parents=True, exist_ok=True)
    svg_p = out_stem.with_suffix(".svg")
    pdf_p = out_stem.with_suffix(".pdf")
    png_p = out_stem.with_suffix(".png")
    svg_p.write_text(svg, encoding="utf-8")
    subprocess.run(["rsvg-convert", "-f", "pdf", "-o", str(pdf_p), str(svg_p)], check=True)
    subprocess.run(["rsvg-convert", "-d", "300", "-p", "300", "-b", "white", "-f", "png", "-o", str(png_p), str(svg_p)], check=True)
    print(f"Exported 8-panel manuscript plate: {svg_p.name}, {pdf_p.name}, {png_p.name}")


def rebuild_figures_from_job(job_dir: Path, figures_dir: Path) -> None:
    s1 = job_dir / "1/stills_rgba"
    s4 = job_dir / "4/stills_rgba"
    s5 = job_dir / "5/stills_rgba"

    # Figure 3: Baseline 55 FFU uniform epithelium (A-D cells + E-H 96 h Ultra-HD 3D fields)
    build_8panel_baseline_plate(
        [
            ("A", "Early focal infection (24 h)",             s1 / "S1_Baseline_D055_CV00_cells_t024h.png"),
            ("B", "Initial necroptotic lysis (48 h)",         s1 / "S1_Baseline_D055_CV00_cells_t048h.png"),
            ("C", "IFN-protected zone and NK arrival (72 h)", s1 / "S1_Baseline_D055_CV00_cells_t072h.png"),
            ("D", "Localized necroptotic core (120 h)",       s1 / "S1_Baseline_D055_CV00_cells_t120h.png"),
        ],
        [
            ("E", "V",       "Virus (V), 96 h",  "0", "≥1.0 µm⁻³", s1 / "S1_Baseline_D055_CV00_field_V_t096h_uhd.png",       ["#F7DCE3", "#E7A3B3", "#CC6677", "#882255", "#5C1238"]),
            ("F", "IFN_III", "IFN-III, 96 h",    "0", "48 nM",     s1 / "S1_Baseline_D055_CV00_field_IFN_III_t096h_uhd.png", ["#DCF3F5", "#9ADAD6", "#44AA99", "#267E72", "#13534B"]),
            ("G", "DAMP",    "DAMP, 96 h",       "0", "28 nM",     s1 / "S1_Baseline_D055_CV00_field_DAMP_t096h_uhd.png",    ["#FAF0C8", "#DDCC77", "#C99A2E", "#9E6414", "#6E3608"]),
            ("H", "CXCL10",  "CXCL10, 96 h",     "0", "15 nM",     s1 / "S1_Baseline_D055_CV00_field_CXCL10_t096h_uhd.png",  ["#E3F4FC", "#88CCEE", "#499EC9", "#266E9A", "#154566"]),
        ],
        figures_dir / "fig_r1a_3d_baseline_snapshots",
    )

    # Figure 15: Heterogeneity CV = 30% at 55 FFU (S4) and 500 FFU (S5) at 48 and 120 h
    build_2x2_manuscript_plate(
        [
            ("A", "Low dose (55 FFU), 48 h",   s4 / "S4_Mosaic_D055_CV30_cells_t048h.png"),
            ("B", "Low dose (55 FFU), 120 h",  s4 / "S4_Mosaic_D055_CV30_cells_t120h.png"),
            ("C", "High dose (500 FFU), 48 h", s5 / "S5_Mosaic_D500_CV30_cells_t048h.png"),
            ("D", "High dose (500 FFU), 120 h", s5 / "S5_Mosaic_D500_CV30_cells_t120h.png"),
        ],
        figures_dir / "fig_r9b_3d_heterogeneity_snapshots",
    )


def main() -> None:
    ap = argparse.ArgumentParser(description="Compose 1920x1080 PLOS Supporting Videos S1–S5 and 3D manuscript plates.")
    ap.add_argument("--job-dir", type=Path, help="Array results directory containing task subdirectories 1..5.")
    ap.add_argument("--task-dir", type=Path, help="Single rendered task results directory.")
    ap.add_argument("--out-dir", type=Path, default=REPO_ROOT / "figures/output/videos")
    ap.add_argument("--figures-dir", type=Path, default=None, help="Optional output directory to rebuild Figure 3 & Figure 15 plates.")
    ap.add_argument("--crf", type=int, default=21, help="Initial H.264 CRF (auto-tightens if > 18.5 MB).")
    args = ap.parse_args()

    if not args.job_dir and not args.task_dir:
        ap.error("Provide either --job-dir or --task-dir")

    args.out_dir.mkdir(parents=True, exist_ok=True)
    if args.task_dir:
        compose_one_video(args.task_dir, args.out_dir, crf=args.crf)
    else:
        for tid in range(1, 6):
            td = args.job_dir / str(tid)
            if td.exists():
                compose_one_video(td, args.out_dir, crf=args.crf)
            else:
                print(f"[WARN] Missing task directory: {td}")
        if args.figures_dir is not None:
            rebuild_figures_from_job(args.job_dir, args.figures_dir)


if __name__ == "__main__":
    main()
