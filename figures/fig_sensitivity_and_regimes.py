#!/usr/bin/env python3
"""
Standalone publication figure generator for Section 2.3B (Global Sensitivity,
Unsupervised Outcome Regimes, Cell-Death Landscape, and Phase Diagrams):

  - Main Figure 9:  fig_r4_robustness_and_prcc.{svg,pdf,png}
  - Main Figure 10: fig_r5_virtual_tissue_phenotypes.{svg,pdf,png}
  - Main Figure 11: fig_r6_cell_death_landscape.{svg,pdf,png}
  - Supp Figure S10: fig_s3c_regime_phase_map.{svg,pdf,png}
  - Supp Figure S11: fig_s3d_pyroptosis_kinetic_gate.{svg,pdf,png}

Reads precomputed ensemble, PRCC, phase-plane, and kinetic-race tables strictly
from release_code/results/03_identifiability_and_sensitivity/.
"""

from __future__ import annotations

import argparse
import base64
import json
import math
import struct
import sys
import zlib
from collections import defaultdict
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
    SvgCanvas,
    interp_palette,
    read_csv_rows,
    sfloat,
    sint,
    summary_stats,
)

SEC23_DIR = RELEASE_ROOT / "results" / "03_identifiability_and_sensitivity"
SLICE_TIMES = [12.0, 24.0, 36.0, 48.0, 60.0, 72.0, 84.0, 96.0, 108.0, 120.0]

# Baseline parameter vector (theta_0) 10-seed ensemble mean on 150x150x300 um^3 (MOI = 2)
THETA0_SMALL3D = {
    "surv_pct": 55.50,
    "auc_v": 7.5018233,
    "n_necro_inf": 353.60,
    "n_apoptosis": 2.40,
}

REGIME_META = {
    "rapid_containment": ("I. Rapid IFN control", TOL["teal"], "triangle", "4,2"),
    "focal_clearance": ("II. Controlled local clearance", TOL["indigo"], "circle", ""),
    "viral_persistence": ("III. Viral persistence", TOL["olive"], "square", "2,2"),
    "hyperinflammatory": ("IV. Severe inflammatory damage", TOL["wine"], "diamond", ""),
}

REGIME_ORDER = [
    "rapid_containment",
    "focal_clearance",
    "viral_persistence",
    "hyperinflammatory",
]

DEATH_ARCH_META = {
    "inf_necroptosis": ("Infected necroptosis", TOL["indigo"], "circle", False),
    "inf_apo_redirect": ("Infected apoptosis", TOL["teal"], "square", False),
    "byst_apo_secnec": ("Bystander apoptosis", TOL["wine"], "diamond", False),
    "pyroptosis_niche": ("GSDME pyroptosis", TOL["olive"], "hexagon", False),
    "abortive_low": ("Minimal death (<5)", C_CLONE, "triangle", True),
}

DEATH_ARCH_ORDER = [
    "inf_necroptosis",
    "inf_apo_redirect",
    "byst_apo_secnec",
    "pyroptosis_niche",
]

REGIME_COLORS = {
    "rapid_containment": TOL["teal"],
    "focal_clearance": TOL["indigo"],
    "viral_persistence": TOL["olive"],
    "hyperinflammatory": TOL["wine"],
}

REGIME_TINTS_RGB = {
    "rapid_containment": (200, 235, 229),
    "focal_clearance": (201, 196, 228),
    "viral_persistence": (232, 232, 184),
    "hyperinflammatory": (231, 189, 209),
}

REGIME_DARK_TEXT = {
    "rapid_containment": "#176358",
    "focal_clearance": "#231766",
    "viral_persistence": "#5F5F14",
    "hyperinflammatory": "#6B1540",
}

TOKEN_DISPLAY = {
    "vrna": "vRNA", "avp": "AVP", "vir": "vir", "asm": "asm", "exp": "exp",
    "rep": "rep", "deg": "deg", "syn": "syn", "act": "act", "deact": "deact",
    "dis": "dis", "ins": "ins", "imp": "imp", "rec": "rec", "rel": "rel",
    "ub": "Ub", "inhib": "inh", "isgf3": "ISGF3", "adar1": "ADAR1",
    "asting": "aSTING", "sting": "STING", "amda5": "aMDA5", "mda5": "MDA5",
    "irf1": "IRF1", "cgamp": "cGAMP", "ikk": "IKK", "aikk": "aIKK",
    "pstat2": "pSTAT2", "stat1": "STAT1", "stat2": "STAT2",
    "ifnar": "IFNAR", "ifngr": "IFNGR", "ifnlr": "IFNLR",
    "zbp1": "ZBP1", "azbp1": "aZBP1", "tnfr1": "TNFR1",
    "c1": "CI", "ciap": "cIAP", "flipl": "FLIP-L", "flips": "FLIP-S",
    "ikb": "IκB", "nfkb": "NF-κB", "ripk1": "RIPK1", "rripk1": "rRIPK1",
    "fadd": "FADD", "casp8": "CASP8", "plat": "plat", "on": "on", "off": "off",
    "mlkl": "MLKL", "pmlkl": "pMLKL", "mpmlkl": "mpMLKL",
    "anec": "aNec", "snec": "sNec", "seed": "seed", "zna": "Z-RNA",
    "abaxbak": "aBAX/BAK", "baxbak": "BAX/BAK", "tbid": "tBID",
    "acasp9": "aCASP9", "casp9": "CASP9", "casp3": "CASP3", "acasp3": "aCASP3",
    "momp": "MOMP", "cparp": "cPARP", "prot": "prot", "cleav": "cleav",
    "xiap": "XIAP", "gsdme": "GSDME", "ros": "ROS", "damp": "DAMP",
    "gzmb": "GzmB", "gj": "gj", "cxcl10": "CXCL10", "coop": "coop",
    "mac": "mac", "il12": "IL-12", "sec": "sec", "nk": "NK", "recog": "recog",
    "half": "half", "neu": "neu", "fms": "FMS", "vital": "vital",
    "min": "min", "max": "max", "chemotaxis": "chemotax",
    "hs": "HS", "ecm": "ECM", "endo": "endo", "tnf": "TNF",
}


# ── Shared Math Typography, Geometry, and Raster Helpers ──────────────────────
def split_param_math(col_name: str) -> tuple[str, str]:
    """Return (head_symbol, subscript_text) for true SVG <tspan> subscript rendering."""
    param = col_name.split(".")[-1]
    special = {
        "k_c1_ub_dis": ("k", "CI-Ub,dis"),
        "k_ripk1_fadd_dis": ("k", "RIPK1:FADD,dis"),
        "k_casp8_flipl_on": ("k", "CASP8:FLIP-L,on"),
        "k_casp8_flipl_off": ("k", "CASP8:FLIP-L,off"),
        "k_casp8_flips_on": ("k", "CASP8:FLIP-S,on"),
        "k_casp8_flips_off": ("k", "CASP8:FLIP-S,off"),
    }
    if param in special:
        return special[param]
    parts = param.split("_")
    if parts[0] == "K50":
        subs = ",".join(["0.5"] + [TOKEN_DISPLAY.get(tok, tok) for tok in parts[1:]])
        return ("K", subs)
    head = {"tau": "τ"}.get(parts[0], parts[0])
    if len(parts) == 1:
        return (head, "")
    subs = ",".join(TOKEN_DISPLAY.get(tok, tok) for tok in parts[1:])
    return (head, subs)


def draw_param_math(
    cv: SvgCanvas,
    x: float,
    y: float,
    col_name: str,
    size: float = 7.4,
    anchor: str = "end",
    fill: str = C_TEXT_PRI,
) -> None:
    head, sub = split_param_math(col_name)
    sub_size = size * 0.74
    if sub:
        cv.els.append(
            f'<text x="{x:.2f}" y="{y:.2f}" font-family=\'{FONT_STACK}\' '
            f'font-size="{size:.2f}" fill="{fill}" text-anchor="{anchor}">'
            f'<tspan font-style="italic">{escape(head)}</tspan>'
            f'<tspan dy="1.9" font-size="{sub_size:.2f}">{escape(sub)}</tspan></text>'
        )
    else:
        cv.els.append(
            f'<text x="{x:.2f}" y="{y:.2f}" font-family=\'{FONT_STACK}\' '
            f'font-size="{size:.2f}" fill="{fill}" text-anchor="{anchor}" font-style="italic">{escape(head)}</text>'
        )


def _draw_math_inline(
    cv: SvgCanvas,
    x: float,
    y: float,
    parts: list[tuple[str, str, bool]],
    size: float = 7.0,
    anchor: str = "start",
    fill: str = C_TEXT_PRI,
    weight: str = "normal",
) -> None:
    """Render inline text with italic/subscript <tspan> runs: [(text, 'norm'|'sub', is_italic)]."""
    sub_size = size * 0.74
    chunks = []
    prev_sub = False
    for txt, kind, italic in parts:
        style = ' font-style="italic"' if italic else ""
        if kind == "sub":
            dy = ' dy="1.8"' if not prev_sub else ""
            chunks.append(f'<tspan{dy} font-size="{sub_size:.2f}"{style}>{escape(txt)}</tspan>')
            prev_sub = True
        else:
            dy = ' dy="-1.8"' if prev_sub else ""
            dx = ' dx="1.8"' if (prev_sub and txt.startswith(" ")) else ""
            out_txt = txt.lstrip(" ") if dx else txt
            chunks.append(f'<tspan{dy}{dx}{style}>{escape(out_txt)}</tspan>')
            prev_sub = False
    wt = f' font-weight="{weight}"' if weight != "normal" else ""
    cv.els.append(
        f'<text x="{x:.2f}" y="{y:.2f}" font-family=\'{FONT_STACK}\' '
        f'font-size="{size:.2f}" fill="{fill}" text-anchor="{anchor}"{wt}>{"".join(chunks)}</text>'
    )


def _median(xs: list[float]) -> float:
    if not xs:
        return 0.0
    s = sorted(xs)
    n = len(s)
    return 0.5 * (s[n // 2 - 1] + s[n // 2]) if n % 2 == 0 else s[n // 2]


def ellipse_90_points(xs: list[float], ys: list[float], n_pts: int = 72) -> list[tuple[float, float]]:
    """90% Mahalanobis ellipse (chi2_2,0.90 = 4.605) around the trimmed core of the narrow ±30% cloud."""
    if len(xs) < 5:
        return []
    mx = _median(xs)
    my = _median(ys)
    sx0 = max(1e-6, _median([abs(x - mx) for x in xs]) * 1.4826)
    sy0 = max(1e-6, _median([abs(y - my) for y in ys]) * 1.4826)
    core = [(x, y) for x, y in zip(xs, ys) if ((x - mx) / sx0) ** 2 + ((y - my) / sy0) ** 2 <= 9.0]
    if len(core) < 5:
        core = list(zip(xs, ys))
    cx = sum(p[0] for p in core) / len(core)
    cy = sum(p[1] for p in core) / len(core)
    m = len(core)
    vxx = sum((p[0] - cx) ** 2 for p in core) / m
    vyy = sum((p[1] - cy) ** 2 for p in core) / m
    vxy = sum((p[0] - cx) * (p[1] - cy) for p in core) / m

    tr = vxx + vyy
    det = max(0.0, vxx * vyy - vxy * vxy)
    disc = math.sqrt(max(0.0, 0.25 * tr * tr - det))
    l1 = max(1e-8, 0.5 * tr + disc)
    l2 = max(1e-8, 0.5 * tr - disc)
    ang = 0.5 * math.atan2(2.0 * vxy, vxx - vyy)
    r_scale = math.sqrt(4.60517)
    a = r_scale * math.sqrt(l1)
    b = r_scale * math.sqrt(l2)
    ca, sa = math.cos(ang), math.sin(ang)

    pts = []
    for i in range(n_pts + 1):
        t = 2.0 * math.pi * i / n_pts
        ct, st = math.cos(t), math.sin(t)
        px = cx + a * ct * ca - b * st * sa
        py = cy + a * ct * sa + b * st * ca
        pts.append((px, py))
    return pts


def _encode_png_rgb(width: int, height: int, rows_rgb: list[bytes]) -> str:
    """Pure-stdlib RGB PNG encoder returning a base64 string for inline SVG <image> embedding."""
    raw = b"".join(b"\x00" + row for row in rows_rgb)
    compressed = zlib.compress(raw, level=9)

    def chunk(tag: bytes, data: bytes) -> bytes:
        crc = zlib.crc32(tag + data) & 0xFFFFFFFF
        return struct.pack("!I", len(data)) + tag + data + struct.pack("!I", crc)

    ihdr = struct.pack("!IIBBBBB", width, height, 8, 2, 0, 0, 0)
    png = b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", ihdr) + chunk(b"IDAT", compressed) + chunk(b"IEND", b"")
    return base64.b64encode(png).decode("ascii")


# ══════════════════════════════════════════════════════════════════════════════
# MAIN FIGURE 9: Multivariate Robustness and Time-Resolved PRCC (fig_r4)
# ══════════════════════════════════════════════════════════════════════════════
def build_fig_r4(
    rob_bars: list[tuple[str, float, str]],
    n_prcc_tissues: int,
    param_cols: list[str],
    prcc_auc_v: tuple[list[float], list[float]],
    prcc_deaths: tuple[list[float], list[float]],
    dyn_v_mat: dict[int, list[float]],
    dyn_v_q: dict[int, list[float]],
    dyn_damp_mat: dict[int, list[float]],
    dyn_damp_q: dict[int, list[float]],
    out_stem: Path,
) -> tuple[Path, Path, Path]:
    cv = SvgCanvas(DOUBLE_W_PT, 528.0)

    # Panel A: Narrow ±30% 99D ensemble robustness
    ax_x, ax_y, ax_w, ax_h = 122.0, 30.0, 114.0, 162.0
    cv.text(12.0, 18.5, "A", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(ax_x + 0.5 * ax_w, 18.0, "Multivariate robustness (±30%)", size=9.4, fill=C_TEXT_PRI, weight="bold", anchor="middle")
    n_rb = max(1, len(rob_bars))
    sx_a, _ = cv.axes_2d(
        ax_x, ax_y, ax_w, ax_h,
        xlim=(0.0, 100.0), ylim=(0.0, float(n_rb)),
        xticks=[(0, "0%"), (25, "25%"), (50, "50%"), (75, "75%"), (100, "100%")],
        yticks=[],
        xlabel="Parameter sets passing (%)",
        ylabel="",
        xgrid=True, ygrid=False, xlabel_offset=23.0,
    )
    step_a = ax_h / n_rb
    for idx, (lbl, pct, _col) in enumerate(rob_bars):
        yc = ax_y + (idx + 0.5) * step_a
        bh = min(13.0, 0.64 * step_a)
        bw = max(0.8, sx_a(max(0.0, min(100.0, pct))) - ax_x)
        cv.rect(ax_x, yc - 0.5 * bh, bw, bh, fill=TOL["indigo"], stroke=C_INK, sw=0.55)
        cv.text(ax_x - 5.5, yc + 2.5, lbl, size=7.2, fill=C_TEXT_PRI, anchor="end")
        txt_x = ax_x + bw + 3.5 if pct < 80.0 else ax_x + bw - 4.0
        txt_anc = "start" if pct < 80.0 else "end"
        txt_col = C_TEXT_PRI if pct < 80.0 else C_BG
        pct_s = f"{pct:.1f}%" if 99.0 < pct < 100.0 else f"{pct:.0f}%"
        cv.text(txt_x, yc + 2.4, pct_s, size=6.9, fill=txt_col, anchor=txt_anc, weight="bold")

    # Panel B: Dual-outcome endpoint PRCC tornado at 120 h
    bx_x, bx_y, bx_w, bx_h = 348.0, 30.0, 144.0, 162.0
    prcc_mode = "PRCC" if n_prcc_tissues > len(param_cols) + 2 else "Rank r"
    cv.text(266.0, 18.5, "B", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(bx_x + 0.5 * bx_w, 18.0, "Global sensitivity at 120 h", size=9.4, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    rv_vec, _ = prcc_auc_v
    rd_vec, _ = prcc_deaths
    top_idx = sorted(
        range(len(param_cols)),
        key=lambda j: max(
            abs(rv_vec[j]) if math.isfinite(rv_vec[j]) else 0.0,
            abs(rd_vec[j]) if math.isfinite(rd_vec[j]) else 0.0,
        ),
        reverse=True,
    )[:12]

    lim_r = 0.85
    sx_b, _ = cv.axes_2d(
        bx_x, bx_y, bx_w, bx_h,
        xlim=(-lim_r, lim_r), ylim=(0.0, float(max(1, len(top_idx)))),
        xticks=[(-0.8, "−0.8"), (-0.4, "−0.4"), (0.0, "0"), (0.4, "+0.4"), (0.8, "+0.8")],
        yticks=[],
        xlabel=f"Partial rank correlation ({prcc_mode})",
        ylabel="",
        xgrid=True, ygrid=False, xlabel_offset=23.0,
    )
    x_zero = sx_b(0.0)
    cv.line(x_zero, bx_y, x_zero, bx_y + bx_h, stroke=C_INK, sw=0.8)

    step_b = bx_h / max(1, len(top_idx))
    for k, j in enumerate(top_idx):
        yc = bx_y + (k + 0.5) * step_b
        rv = max(-lim_r, min(lim_r, rv_vec[j] if math.isfinite(rv_vec[j]) else 0.0))
        rd = max(-lim_r, min(lim_r, rd_vec[j] if math.isfinite(rd_vec[j]) else 0.0))
        bh = min(4.6, 0.34 * step_b)

        xv = sx_b(rv)
        cv.rect(min(x_zero, xv), yc - bh - 0.5, max(0.7, abs(xv - x_zero)), bh, fill=TOL["indigo"])
        xd = sx_b(rd)
        cv.rect(min(x_zero, xd), yc + 0.5, max(0.7, abs(xd - x_zero)), bh, fill=TOL["rose"])

        draw_param_math(cv, bx_x - 5.0, yc + 2.0, param_cols[j], size=7.3, anchor="end")

    ly_b = bx_y + bx_h + 37.0
    cv.rect(bx_x - 16.0, ly_b - 6.2, 8.2, 6.2, fill=TOL["indigo"], stroke=C_INK, sw=0.45, rx=0.8)
    cv.text(bx_x - 5.0, ly_b - 0.6, "Extracellular viral AUC", size=7.3, fill=C_TEXT_PRI)
    cv.rect(bx_x + 86.0, ly_b - 6.2, 8.2, 6.2, fill=TOL["rose"], stroke=C_INK, sw=0.45, rx=0.8)
    cv.text(bx_x + 97.0, ly_b - 0.6, "Total deaths", size=7.3, fill=C_TEXT_PRI)

    # Panel C: Dynamic trajectory sensitivity heatmap PRCC(t)
    hm_y = 278.0
    hm_h = 176.0
    hm_w = 190.0
    hm_x1 = 88.0
    hm_x2 = 302.0
    cv.text(12.0, hm_y - 23.0, "C", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(
        0.5 * (hm_x1 + hm_x2 + hm_w), hm_y - 23.5,
        f"Time-resolved sensitivity {prcc_mode}(t)",
        size=9.5, fill=C_TEXT_PRI, weight="bold", anchor="middle",
    )
    cv.text(hm_x1 + 0.5 * hm_w, hm_y - 6.5, "Extracellular virus", size=8.4, fill=C_TEXT_PRI, anchor="middle", weight="bold")
    cv.text(hm_x2 + 0.5 * hm_w, hm_y - 6.5, "Stromal DAMP (p95)", size=8.4, fill=C_TEXT_PRI, anchor="middle", weight="bold")

    peak_mag: list[tuple[float, int, int]] = []
    for j in range(len(param_cols)):
        vs = [abs(v) for v in dyn_v_mat.get(j, []) if math.isfinite(v)]
        ds = [abs(v) for v in dyn_damp_mat.get(j, []) if math.isfinite(v)]
        mv = max(vs, default=0.0)
        md = max(ds, default=0.0)
        mx = max(mv, md)
        best_series = dyn_v_mat.get(j, [0.0] * 10) if mv >= md else dyn_damp_mat.get(j, [0.0] * 10)
        t_pk = max(range(len(best_series)), key=lambda ti: abs(best_series[ti]) if math.isfinite(best_series[ti]) else 0.0)
        peak_mag.append((mx, t_pk, j))

    chosen_dyn = sorted(peak_mag, key=lambda x: -x[0])[:15]
    chosen_dyn.sort(key=lambda x: (x[1], -x[0]))
    n_rows_hm = max(1, len(chosen_dyn))
    n_cols_hm = len(SLICE_TIMES)

    cell_w = hm_w / n_cols_hm
    cell_h = hm_h / n_rows_hm
    vmax_hm = 0.80

    for bi, (x_blk, mat_d, q_d) in enumerate([
        (hm_x1, dyn_v_mat, dyn_v_q),
        (hm_x2, dyn_damp_mat, dyn_damp_q),
    ]):
        for ri, (_, _, j) in enumerate(chosen_dyn):
            cy = hm_y + ri * cell_h
            vals_j = mat_d.get(j, [0.0] * n_cols_hm)
            qs_j = q_d.get(j, [1.0] * n_cols_hm)
            if bi == 0:
                draw_param_math(cv, hm_x1 - 5.5, cy + 0.5 * cell_h + 2.0, param_cols[j], size=7.3, anchor="end")
            for ti in range(n_cols_hm):
                cx = x_blk + ti * cell_w
                v = vals_j[ti] if ti < len(vals_j) and math.isfinite(vals_j[ti]) else 0.0
                u = 0.5 + 0.5 * max(-1.0, min(1.0, v / vmax_hm))
                col = interp_palette(CMAP_DIV_PRCC, u)
                cv.rect(cx, cy, cell_w + 0.25, cell_h + 0.25, fill=col)
                if ti < len(qs_j) and qs_j[ti] < 0.05:
                    dot_col = C_BG if abs(v) > 0.45 else C_TEXT_PRI
                    cv.marker(cx + 0.5 * cell_w, cy + 0.5 * cell_h, 1.2, shape="circle", fill=dot_col, stroke="none", sw=0.0)

        cv.rect(x_blk, hm_y, hm_w, hm_h, fill="none", stroke=C_INK, sw=0.85)
        for ti, th in enumerate(SLICE_TIMES):
            if ti % 2 == 1:
                px = x_blk + (ti + 0.5) * cell_w
                cv.line(px, hm_y + hm_h, px, hm_y + hm_h + 3.0, stroke=C_INK, sw=0.75)
                cv.text(px, hm_y + hm_h + 11.4, f"{int(th)}", size=FS_TICK, fill=C_INK, anchor="middle")
        cv.text(x_blk + 0.5 * hm_w, hm_y + hm_h + 23.0, "Time post-inoculation (h)", size=8.5, fill=C_TEXT_PRI, anchor="middle", weight="bold")

    center_c = 0.5 * (hm_x1 + hm_x2 + hm_w)
    cb_w = 166.0
    cb_x = center_c - 150.0
    cb_y = 502.0
    cv.colorbar_h(
        cb_x, cb_y, cb_w, 7.0,
        CMAP_DIV_PRCC,
        [(0.0, "−0.8"), (0.25, "−0.4"), (0.5, "0"), (0.75, "+0.4"), (1.0, "+0.8")],
        f"Signed {prcc_mode}(t)",
    )
    dot_x = cb_x + cb_w + 26.0
    sw_sz = 8.0
    cv.rect(dot_x, cb_y - 0.5, sw_sz, sw_sz, fill=C_BG, stroke=C_INK, sw=0.55)
    cv.marker(dot_x + 0.5 * sw_sz, cb_y - 0.5 + 0.5 * sw_sz, 1.35, shape="circle", fill=C_TEXT_PRI, stroke="none", sw=0.0)
    cv.text(dot_x + sw_sz + 5.5, cb_y + 6.2, "Significant (FDR q < 0.05)", size=7.4, fill=C_TEXT_PRI)

    return cv.export(out_stem)


def generate_fig_r4(out_dir: Path) -> list[Path]:
    viab_rows = read_csv_rows(SEC23_DIR / "sensitivity_viability_and_robustness_summary.csv")
    tissue_rows = read_csv_rows(SEC23_DIR / "sensitivity_ensemble_means.csv")
    end_rows = read_csv_rows(SEC23_DIR / "sensitivity_prcc_endpoints.csv")
    dyn_rows = read_csv_rows(SEC23_DIR / "sensitivity_prcc_dynamic_trajectories.csv")

    nar_v = next(r for r in viab_rows if r["cloud_type"] == "narrow_30pct")
    wide_v = next(r for r in viab_rows if r["cloud_type"] == "wide_viable")
    nar_t = [r for r in tissue_rows if r["cloud_type"] == "narrow_30pct"]
    n_nt = max(1, len(nar_t))
    pct_rest = sfloat(nar_v["resting_viable_pct"])

    rob_bars = [
        ("Stable uninfected homeostasis", pct_rest, TOL["indigo"]),
        ("Neutrophils precede Mac, NK", sfloat(nar_v["pct_order_ok"]), TOL["indigo"]),
        ("Infected fraction in necroptosis", sfloat(nar_v["pct_selective_necro"]), TOL["indigo"]),
        ("Infected fraction in apoptosis", sfloat(nar_v["pct_byst_apo_seg"]), TOL["indigo"]),
        ("IFN-restricted infected fraction", 100.0 * sum(1 for r in nar_t if 37.5 <= sfloat(r["gate_perm_low"], -1.0) <= 96.0) / n_nt, TOL["indigo"]),
        ("Peak interstitial DAMP", 100.0 * sum(1 for r in nar_t if 72.3 <= sfloat(r["gate_peak_damp"], -1.0) <= 417.8) / n_nt, TOL["indigo"]),
        ("≥10 of 12 validation benchmarks", sfloat(nar_v["pct_ge10_gates"]), TOL["indigo"]),
    ]

    param_cols: list[str] = []
    seen = set()
    for r in end_rows:
        pc = r["param_col"]
        if pc not in seen:
            seen.add(pc)
            param_cols.append(pc)
    pidx_of = {pc: i for i, pc in enumerate(param_cols)}
    n_p = len(param_cols)

    rv_auc, qv_auc = [0.0] * n_p, [1.0] * n_p
    rv_dth, qv_dth = [0.0] * n_p, [1.0] * n_p
    for r in end_rows:
        j = pidx_of[r["param_col"]]
        if r["observable"] == "auc_V":
            rv_auc[j] = sfloat(r["prcc"], 0.0)
            qv_auc[j] = sfloat(r["fdr_q"], 1.0)
        elif r["observable"] == "n_deaths":
            rv_dth[j] = sfloat(r["prcc"], 0.0)
            qv_dth[j] = sfloat(r["fdr_q"], 1.0)

    tidx_of = {int(t): ti for ti, t in enumerate(SLICE_TIMES)}
    dyn_v_mat = {j: [0.0] * len(SLICE_TIMES) for j in range(n_p)}
    dyn_v_q = {j: [1.0] * len(SLICE_TIMES) for j in range(n_p)}
    dyn_damp_mat = {j: [0.0] * len(SLICE_TIMES) for j in range(n_p)}
    dyn_damp_q = {j: [1.0] * len(SLICE_TIMES) for j in range(n_p)}
    for r in dyn_rows:
        ti = tidx_of.get(int(round(sfloat(r["time_h"], 0.0))))
        j = pidx_of.get(r["param_col"])
        if ti is None or j is None:
            continue
        if r["observable"] == "pde_V_mean":
            dyn_v_mat[j][ti] = sfloat(r["prcc"], 0.0)
            dyn_v_q[j][ti] = sfloat(r["fdr_q"], 1.0)
        elif r["observable"] == "stroma_DAMP_p95":
            dyn_damp_mat[j][ti] = sfloat(r["prcc"], 0.0)
            dyn_damp_q[j][ti] = sfloat(r["fdr_q"], 1.0)

    return list(
        build_fig_r4(
            rob_bars=rob_bars,
            n_prcc_tissues=sint(wide_v["n_t3d_viable"]),
            param_cols=param_cols,
            prcc_auc_v=(rv_auc, qv_auc),
            prcc_deaths=(rv_dth, qv_dth),
            dyn_v_mat=dyn_v_mat,
            dyn_v_q=dyn_v_q,
            dyn_damp_mat=dyn_damp_mat,
            dyn_damp_q=dyn_damp_q,
            out_stem=out_dir / "fig_r4_robustness_and_prcc",
        )
    )


# ══════════════════════════════════════════════════════════════════════════════
# MAIN FIGURE 10: Virtual Tissue Outcome Regimes & Transition Drivers (fig_r5)
# ══════════════════════════════════════════════════════════════════════════════
def build_fig_r5(
    wide_rows: list[dict[str, object]],
    narrow_rows: list[dict[str, object]],
    drivers_step1: list[tuple[str, float]],
    drivers_step2: list[tuple[str, float]],
    traj_by_regime: dict[str, dict[str, list[dict[str, float]]]],
    out_stem: Path,
) -> tuple[Path, Path, Path]:
    cv = SvgCanvas(DOUBLE_W_PT, 518.0)

    # Panel A: Uniform wide-cloud phase space + 4-regime stacked marginals
    ax_x, ax_y, ax_w, ax_h = 46.0, 62.0, 156.0, 144.0
    top_h = 26.0
    top_y = ax_y - top_h - 4.0
    rgt_w = 36.0
    rgt_x = ax_x + ax_w + 6.0

    cv.text(10.0, 19.0, "A", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(ax_x + 0.5 * ax_w, 18.5, "Outcome phase space", size=9.4, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    xlim_a = (-4.0, 2.2)
    ylim_a = (0.0, 104.0)
    sx_a, sy_a = cv.axes_2d(
        ax_x, ax_y, ax_w, ax_h,
        xlim=xlim_a, ylim=ylim_a,
        xticks=[(-4, "10⁻⁴"), (-2, "10⁻²"), (0, "10⁰"), (2, "10²")],
        yticks=[(0, "0"), (25, "25"), (50, "50"), (75, "75"), (100, "100")],
        xlabel="Extracellular viral AUC (virions·h/µm³)",
        ylabel="Epithelial survival at 120 h (%)",
        xgrid=True, ygrid=True, ylabel_offset=27.0, xlabel_offset=23.0,
    )

    # Top marginal: 4-regime stacked histogram on sqrt(count) height scale
    n_bx = 22
    dx_b = (xlim_a[1] - xlim_a[0]) / n_bx
    bins_x: list[dict[str, int]] = [{rk: 0 for rk in REGIME_ORDER} for _ in range(n_bx)]
    for r in wide_rows:
        xv = math.log10(max(1e-4, min(150.0, sfloat(r["auc_v_mean"], 1e-4))))
        bi = min(n_bx - 1, max(0, int((xv - xlim_a[0]) / dx_b)))
        bins_x[bi][str(r["regime"])] += 1
    max_nx = max((sum(b.values()) for b in bins_x), default=1)
    max_sx = math.sqrt(max(1.0, float(max_nx)))
    for bi, bdict in enumerate(bins_x):
        tot = sum(bdict.values())
        if tot == 0:
            continue
        x0_b = sx_a(xlim_a[0] + bi * dx_b)
        x1_b = sx_a(xlim_a[0] + (bi + 1) * dx_b)
        bw_b = max(0.8, x1_b - x0_b - 0.5)
        h_tot = (math.sqrt(float(tot)) / max_sx) * (top_h - 1.5)
        y_cur = top_y + top_h
        for rk in REGIME_ORDER:
            cnt_r = bdict[rk]
            if cnt_r == 0:
                continue
            seg_h = h_tot * (cnt_r / tot)
            _, col_r, _, _ = REGIME_META[rk]
            cv.rect(x0_b + 0.25, y_cur - seg_h, bw_b, seg_h, fill=col_r, stroke="none", sw=0.0, opacity=0.90)
            y_cur -= seg_h
    cv.line(ax_x, top_y + top_h, ax_x + ax_w, top_y + top_h, stroke=C_INK, sw=0.65)
    cv.line(ax_x, top_y + 1.5, ax_x, top_y + top_h, stroke=C_INK, sw=0.55)
    for tv in (25, 100):
        if tv <= max_nx:
            ty_t = top_y + top_h - (math.sqrt(float(tv)) / max_sx) * (top_h - 1.5)
            cv.line(ax_x - 2.6, ty_t, ax_x, ty_t, stroke=C_INK, sw=0.6)
            cv.text(ax_x - 4.2, ty_t + 2.4, str(tv), size=FS_TICK, fill=C_INK, anchor="end")

    # Right marginal: 4-regime stacked survival histogram on sqrt(count) width scale
    n_by = 20
    dy_b = 100.0 / n_by
    bins_y: list[dict[str, int]] = [{rk: 0 for rk in REGIME_ORDER} for _ in range(n_by)]
    for r in wide_rows:
        yv = min(99.999, max(0.0, 100.0 * sfloat(r["survival_frac_mean"], 1.0)))
        bi = min(n_by - 1, max(0, int(yv / dy_b)))
        bins_y[bi][str(r["regime"])] += 1
    max_ny = max((sum(b.values()) for b in bins_y), default=1)
    max_sy = math.sqrt(max(1.0, float(max_ny)))
    for bi, bdict in enumerate(bins_y):
        tot = sum(bdict.values())
        if tot == 0:
            continue
        y0_b = sy_a((bi + 1) * dy_b)
        y1_b = sy_a(bi * dy_b)
        bh_b = max(0.8, y1_b - y0_b - 0.5)
        w_tot = (math.sqrt(float(tot)) / max_sy) * (rgt_w - 1.5)
        x_cur = rgt_x
        for rk in REGIME_ORDER:
            cnt_r = bdict[rk]
            if cnt_r == 0:
                continue
            seg_w = w_tot * (cnt_r / tot)
            _, col_r, _, _ = REGIME_META[rk]
            cv.rect(x_cur, y0_b + 0.25, seg_w, bh_b, fill=col_r, stroke="none", sw=0.0, opacity=0.90)
            x_cur += seg_w
    cv.line(rgt_x, sy_a(0.0), rgt_x, sy_a(100.0), stroke=C_INK, sw=0.65)
    cv.line(rgt_x, sy_a(0.0), rgt_x + rgt_w - 1.5, sy_a(0.0), stroke=C_INK, sw=0.6)
    for tv in (50, 300):
        if tv <= max_ny:
            tx_t = rgt_x + (math.sqrt(float(tv)) / max_sy) * (rgt_w - 1.5)
            cv.line(tx_t, sy_a(0.0), tx_t, sy_a(0.0) + 2.8, stroke=C_INK, sw=0.6)
            cv.text(tx_t, sy_a(0.0) + 11.2, str(tv), size=FS_TICK, fill=C_INK, anchor="middle")
    cv.text(rgt_x + 0.5 * rgt_w, sy_a(0.0) + 23.0, "Count", size=FS_LABEL, fill=C_TEXT_PRI, anchor="middle", weight="bold")

    # Scatter uniform wide cloud (draw order I -> III -> II -> IV)
    draw_order = ["rapid_containment", "viral_persistence", "focal_clearance", "hyperinflammatory"]
    by_reg = defaultdict(list)
    for r in wide_rows:
        by_reg[str(r["regime"])].append(r)
    for reg in draw_order:
        _, col, shp, _ = REGIME_META[reg]
        for r in by_reg[reg]:
            av = max(1e-4, min(150.0, sfloat(r["auc_v_mean"], 1e-4)))
            sv = max(0.0, min(100.0, 100.0 * sfloat(r["survival_frac_mean"], 1.0)))
            cv.marker(
                sx_a(math.log10(av)), sy_a(sv),
                2.25, shape=shp, fill=col, stroke=C_BG, sw=0.40, opacity=0.88,
            )

    nar_x = [math.log10(max(1e-4, sfloat(r["auc_v_mean"], 1e-4))) for r in narrow_rows]
    nar_y = [max(0.0, min(100.0, 100.0 * sfloat(r["survival_frac_mean"], 1.0))) for r in narrow_rows]
    ell = ellipse_90_points(nar_x, nar_y)
    if ell:
        ell_px = [(sx_a(max(xlim_a[0], min(xlim_a[1], ex))), sy_a(max(0.0, min(102.0, ey)))) for ex, ey in ell]
        cv.polyline(ell_px, stroke=C_BG, sw=2.6, opacity=0.88)
        cv.polyline(ell_px, stroke=C_TEXT_PRI, sw=1.25, dash="3.4,2.0")

    bx_ref = sx_a(math.log10(max(1e-4, THETA0_SMALL3D["auc_v"])))
    by_ref = sy_a(THETA0_SMALL3D["surv_pct"])
    cv.marker(bx_ref, by_ref, 5.2, shape="star", fill=C_BG, stroke=C_TEXT_PRI, sw=1.35)

    # Panel B: Two-threshold regime transition drivers
    bx_x, bx_w = 348.0, 144.0
    b_top_y, b_top_h = 46.0, 68.0
    b_bot_y, b_bot_h = 138.0, 68.0
    bx_y_full = b_top_y
    bx_h_full = (b_bot_y + b_bot_h) - b_top_y

    cv.text(270.0, 19.0, "B", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(bx_x + 0.5 * bx_w, 18.5, "Drivers of regime transitions", size=9.4, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    lim_r = 0.85
    sx_b, _ = cv.axes_2d(
        bx_x, bx_y_full, bx_w, bx_h_full,
        xlim=(-lim_r, lim_r), ylim=(0.0, 10.0),
        xticks=[(-0.8, "−0.8"), (-0.4, "−0.4"), (0.0, "0"), (0.4, "+0.4"), (0.8, "+0.8")],
        yticks=[],
        xlabel="Rank-biserial correlation (r)",
        ylabel="",
        xgrid=True, ygrid=False, xlabel_offset=23.0,
    )
    xz_b = sx_b(0.0)
    cv.line(xz_b, b_top_y, xz_b, b_top_y + b_top_h, stroke=C_INK, sw=0.8)
    cv.line(xz_b, b_bot_y, xz_b, b_bot_y + b_bot_h, stroke=C_INK, sw=0.8)

    cv.text(bx_x + 0.5 * bx_w, b_top_y - 5.0, "I → II/IV: lytic infection", size=7.6, fill=C_TEXT_PRI, weight="bold", anchor="middle")
    step1 = b_top_h / max(1, len(drivers_step1))
    for k, (pcol, rb) in enumerate(drivers_step1):
        yc = b_top_y + (k + 0.5) * step1
        rb_c = max(-lim_r, min(lim_r, rb))
        xw = sx_b(rb_c)
        col = TOL["indigo"] if rb >= 0.0 else TOL["teal"]
        bh = min(8.2, 0.58 * step1)
        cv.rect(min(xz_b, xw), yc - 0.5 * bh, max(0.8, abs(xw - xz_b)), bh, fill=col, stroke=C_INK, sw=0.45)
        draw_param_math(cv, bx_x - 5.0, yc + 2.1, pcol, size=7.2, anchor="end")

    sep_y = 0.5 * ((b_top_y + b_top_h) + (b_bot_y - 12.0))
    cv.line(bx_x, sep_y, bx_x + bx_w, sep_y, stroke=C_INK, sw=0.6, dash="2.5,2.5")

    cv.text(bx_x + 0.5 * bx_w, b_bot_y - 5.0, "II → IV: bystander collapse", size=7.6, fill=C_TEXT_PRI, weight="bold", anchor="middle")
    step2 = b_bot_h / max(1, len(drivers_step2))
    for k, (pcol, rb) in enumerate(drivers_step2):
        yc = b_bot_y + (k + 0.5) * step2
        rb_c = max(-lim_r, min(lim_r, rb))
        xw = sx_b(rb_c)
        col = TOL["wine"] if rb >= 0.0 else TOL["indigo"]
        bh = min(8.2, 0.58 * step2)
        cv.rect(min(xz_b, xw), yc - 0.5 * bh, max(0.8, abs(xw - xz_b)), bh, fill=col, stroke=C_INK, sw=0.45)
        draw_param_math(cv, bx_x - 5.0, yc + 2.1, pcol, size=7.2, anchor="end")

    # Panel C: Regime-stratified trajectory ribbons across uniform wide cloud
    cy_top = 286.0
    cw_sub = 122.0
    ch_sub = 144.0
    cx_starts = [46.0, 208.0, 370.0]
    cv.text(10.0, cy_top - 25.0, "C", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(
        0.5 * (cx_starts[0] + cx_starts[-1] + cw_sub), cy_top - 25.5,
        "Kinetics across outcome regimes",
        size=9.5, fill=C_TEXT_PRI, weight="bold", anchor="middle",
    )

    sub_specs = [
        ("pde_v_mean", "Extracellular virus", "Virus (virions/µm³)", True, (-5.0, 0.15),
         [(-5, "10⁻⁵"), (-4, "10⁻⁴"), (-3, "10⁻³"), (-2, "10⁻²"), (-1, "10⁻¹"), (0, "10⁰")], None, 27.0),
        ("stroma_damp_p95_nm", "Stromal DAMP (p95)", "Stromal DAMP (nM)", False, (0.0, 100.0),
         [(0, "0"), (20, "20"), (50, "50"), (75, "75"), (100, "100")], 20.0, 25.5),
        ("cum_deaths_mean", "Cumulative epithelial deaths", "Dead epithelial cells", False, (0.0, 800.0),
         [(0, "0"), (200, "200"), (400, "400"), (600, "600"), (800, "800")], None, 27.5),
    ]

    for si, (key_obs, sub_t, y_lbl, is_log, ylim_s, ytks_s, h_thr, y_off) in enumerate(sub_specs):
        px0 = cx_starts[si]
        sx_c, sy_c = cv.axes_2d(
            px0, cy_top, cw_sub, ch_sub,
            xlim=(12.0, 120.0), ylim=ylim_s,
            xticks=[(24, "24"), (48, "48"), (72, "72"), (96, "96"), (120, "120")],
            yticks=ytks_s,
            xlabel="Time post-inoculation (h)",
            ylabel=y_lbl,
            xgrid=True, ygrid=True, ylabel_offset=y_off, xlabel_offset=22.5,
        )
        cv.text(px0 + 0.5 * cw_sub, cy_top - 6.0, sub_t, size=8.2, fill=C_TEXT_PRI, anchor="middle", weight="bold")

        if h_thr is not None:
            yth = sy_c(h_thr)
            cv.line(px0, yth, px0 + cw_sub, yth, stroke=C_INK, sw=0.90, dash="4,2.4")

        ya, yb = ylim_s
        for rk in REGIME_ORDER:
            series = traj_by_regime.get(rk, {}).get(key_obs, [])
            if not series:
                continue
            _, col, shp, dsh = REGIME_META[rk]
            med_pts = []
            up_pts = []
            lo_pts = []
            for ti, st_d in enumerate(series):
                if st_d["n"] < 1:
                    continue
                th = SLICE_TIMES[ti]
                med = st_d["median"]
                q25 = st_d["q25"]
                q75 = st_d["q75"]
                if is_log:
                    med = math.log10(max(10.0 ** ya, med))
                    q25 = math.log10(max(10.0 ** ya, q25))
                    q75 = math.log10(max(10.0 ** ya, q75))
                med = max(ya, min(yb, med))
                q25 = max(ya, min(yb, q25))
                q75 = max(ya, min(yb, q75))
                px = sx_c(th)
                med_pts.append((px, sy_c(med)))
                up_pts.append((px, sy_c(q75)))
                lo_pts.append((px, sy_c(q25)))
            if len(up_pts) >= 2:
                cv.polygon(up_pts + list(reversed(lo_pts)), fill=col, opacity=0.16)
                cv.polyline(med_pts, stroke=col, sw=SW_EMPH if not dsh else SW_LINE, dash=dsh)
                for mx_p, my_p in med_pts:
                    cv.marker(mx_p, my_p, 1.75, shape=shp, fill=col, stroke=C_BG, sw=0.38)

    # Unified 2-row bottom legend
    ly_bot = 485.0
    leg_xs = [16.0, 118.0, 246.0, 370.0]
    for ri, rk in enumerate(REGIME_ORDER):
        lbl, col, shp, dsh = REGIME_META[rk]
        lx = leg_xs[ri]
        cv.line(lx, ly_bot - 2.6, lx + 13.0, ly_bot - 2.6, stroke=col, sw=SW_EMPH, dash=dsh)
        cv.marker(lx + 6.5, ly_bot - 2.6, 2.25, shape=shp, fill=col, stroke=C_BG, sw=0.45)
        cv.text(lx + 16.0, ly_bot, lbl, size=7.1, fill=C_TEXT_PRI)

    ly_bot2 = 503.0
    lx_star = 18.0
    cv.marker(lx_star + 4.5, ly_bot2 - 2.8, 4.4, shape="star", fill=C_BG, stroke=C_TEXT_PRI, sw=1.15)
    _draw_math_inline(
        cv, lx_star + 12.5, ly_bot2,
        [("Baseline (", "norm", False), ("θ", "norm", True), ("0", "sub", False), (")", "norm", False)],
        size=7.0, anchor="start", fill=C_TEXT_PRI,
    )
    lx_cont = 96.0
    cv.line(lx_cont, ly_bot2 - 2.6, lx_cont + 14.0, ly_bot2 - 2.6, stroke=C_TEXT_PRI, sw=1.25, dash="3.4,2.0")
    cv.text(lx_cont + 17.5, ly_bot2, "±30% parameter variation", size=7.0, fill=C_TEXT_PRI)
    lx_iqr = 228.0
    cv.rect(lx_iqr, ly_bot2 - 6.6, 14.0, 8.0, fill=C_INK, opacity=0.22)
    cv.line(lx_iqr, ly_bot2 - 2.6, lx_iqr + 14.0, ly_bot2 - 2.6, stroke=C_TEXT_PRI, sw=1.3)
    cv.text(lx_iqr + 17.5, ly_bot2, "Median (IQR)", size=7.0, fill=C_TEXT_PRI)
    lx_thr = 318.0
    cv.line(lx_thr, ly_bot2 - 2.6, lx_thr + 14.0, ly_bot2 - 2.6, stroke=C_INK, sw=0.90, dash="4,2.4")
    _draw_math_inline(
        cv, lx_thr + 17.5, ly_bot2,
        [("Macrophage DAMP threshold (", "norm", False), ("K", "norm", True), ("0.5", "sub", False), (")", "norm", False)],
        size=7.0, anchor="start", fill=C_TEXT_PRI,
    )

    return cv.export(out_stem)


def generate_fig_r5(out_dir: Path) -> list[Path]:
    tissue_rows = read_csv_rows(SEC23_DIR / "sensitivity_ensemble_means.csv")
    drv_rows = read_csv_rows(SEC23_DIR / "sensitivity_regime_switch_drivers.csv")
    traj_rows = read_csv_rows(SEC23_DIR / "sensitivity_sample_trajectories.csv")

    wide_rows = [dict(r) for r in tissue_rows if r["cloud_type"] == "wide_viable"]
    narrow_rows = [dict(r) for r in tissue_rows if r["cloud_type"] == "narrow_30pct"]

    step1_all = [
        (r["param_col"], sfloat(r["rb_step1_lytic_vs_rapid"]))
        for r in drv_rows
        if math.isfinite(sfloat(r["rb_step1_lytic_vs_rapid"]))
    ]
    drivers_step1 = sorted(step1_all, key=lambda kv: -abs(kv[1]))[:5]

    step2_all = [
        (r["param_col"], sfloat(r["rb_step2_collapse_vs_focal"]))
        for r in drv_rows
        if math.isfinite(sfloat(r["rb_step2_collapse_vs_focal"]))
    ]
    drivers_step2 = sorted(step2_all, key=lambda kv: -abs(kv[1]))[:5]

    tidx_of = {int(t): ti for ti, t in enumerate(SLICE_TIMES)}
    obs_cols = ("pde_v_mean", "stroma_damp_p95_nm", "cum_deaths_mean")
    mean_traj_by_sid: dict[int, dict[str, list[float]]] = defaultdict(
        lambda: {obs: [math.nan] * len(SLICE_TIMES) for obs in obs_cols}
    )
    for tr in traj_rows:
        sid = sint(tr["sample_id"], -1)
        ti = tidx_of.get(int(round(sfloat(tr["time_h"], -1.0))))
        if sid >= 1 and ti is not None:
            for obs in obs_cols:
                mean_traj_by_sid[sid][obs][ti] = sfloat(tr[obs], 0.0)

    traj_by_regime: dict[str, dict[str, list[dict[str, float]]]] = {}
    for rk in REGIME_ORDER:
        sids_rk = [sint(r["sample_id"]) for r in wide_rows if r["regime"] == rk]
        traj_by_regime[rk] = {
            obs: [
                summary_stats(mean_traj_by_sid[s][obs][ti] for s in sids_rk)
                for ti in range(len(SLICE_TIMES))
            ]
            for obs in obs_cols
        }

    return list(
        build_fig_r5(
            wide_rows=wide_rows,
            narrow_rows=narrow_rows,
            drivers_step1=drivers_step1,
            drivers_step2=drivers_step2,
            traj_by_regime=traj_by_regime,
            out_stem=out_dir / "fig_r5_virtual_tissue_phenotypes",
        )
    )


# ══════════════════════════════════════════════════════════════════════════════
# MAIN FIGURE 11: Cell-Death Landscape & Efferocytosis Saturation (fig_r6)
# ══════════════════════════════════════════════════════════════════════════════
def build_fig_r6(
    wide_rows: list[dict[str, object]],
    narrow_rows: list[dict[str, object]],
    death_by_regime: list[dict[str, object]],
    param_cols: list[str],
    prcc_inf_apo: tuple[list[float], list[float]],
    prcc_sec_nec: tuple[list[float], list[float]],
    out_stem: Path,
) -> tuple[Path, Path, Path]:
    cv = SvgCanvas(DOUBLE_W_PT, 548.0)
    cv.add_def(
        f'<pattern id="secNecHatch" width="5.2" height="5.2" patternTransform="rotate(45)" patternUnits="userSpaceOnUse">'
        f'<rect x="0" y="0" width="5.2" height="5.2" fill="{C_BG}"/>'
        f'<line x1="0" y1="0" x2="0" y2="5.2" stroke="{C_INK}" stroke-width="1.5"/>'
        f'</pattern>'
    )

    # Panel A: Segregation of cell-death pathways across uniform wide cloud
    ax_x, ax_y, ax_w, ax_h = 46.0, 32.0, 186.0, 162.0
    cv.text(10.0, 19.0, "A", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(ax_x + 0.5 * ax_w, 18.5, "Cell death pathway segregation", size=9.4, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    z_order = {
        "abortive_low": 0,
        "inf_necroptosis": 1,
        "inf_apo_redirect": 2,
        "byst_apo_secnec": 3,
        "pyroptosis_niche": 4,
    }
    sorted_wide = sorted(wide_rows, key=lambda r: z_order.get(str(r["death_arch"]), 1))

    xlim_a = (-16.0, 405.0)
    ylim_a = (-32.0, 810.0)
    sx_a, sy_a = cv.axes_2d(
        ax_x, ax_y, ax_w, ax_h,
        xlim=xlim_a, ylim=ylim_a,
        xticks=[(0, "0"), (100, "100"), (200, "200"), (300, "300"), (400, "400")],
        yticks=[(0, "0"), (200, "200"), (400, "400"), (600, "600"), (800, "800")],
        xlabel="Infected necroptotic cells",
        ylabel="Total apoptotic cells",
        xgrid=True, ygrid=True, ylabel_offset=28.0, xlabel_offset=23.5,
    )
    for r in sorted_wide:
        arch = str(r["death_arch"])
        _, col, shp, is_open = DEATH_ARCH_META[arch]
        xv = max(0.0, min(400.0, sfloat(r["n_necro_inf_mean"], 0.0)))
        yv = max(0.0, min(800.0, sfloat(r["n_apoptosis_mean"], 0.0)))
        is_pyr = arch == "pyroptosis_niche"
        rad = 2.05 if is_open else (3.5 if is_pyr else (2.45 if arch in ("inf_apo_redirect", "byst_apo_secnec") else 2.20))
        cv.marker(
            sx_a(xv), sy_a(yv), rad,
            shape=shp,
            fill=C_BG if is_open else col,
            stroke=col if is_open else C_BG,
            sw=0.70 if is_open else (0.70 if is_pyr else 0.40),
            opacity=0.72 if is_open else (0.98 if is_pyr else 0.88),
        )
    nar_x = [max(0.0, min(400.0, sfloat(r["n_necro_inf_mean"], 0.0))) for r in narrow_rows]
    nar_y = [max(0.0, min(800.0, sfloat(r["n_apoptosis_mean"], 0.0))) for r in narrow_rows]
    ell = ellipse_90_points(nar_x, nar_y)
    if ell:
        ell_px = [(sx_a(max(-10.0, min(400.0, ex))), sy_a(max(-20.0, min(800.0, ey)))) for ex, ey in ell]
        cv.polyline(ell_px, stroke=C_BG, sw=2.6, opacity=0.88)
        cv.polyline(ell_px, stroke=C_TEXT_PRI, sw=1.25, dash="3.4,2.0")
    bx_ref = sx_a(THETA0_SMALL3D["n_necro_inf"])
    by_ref = sy_a(THETA0_SMALL3D["n_apoptosis"])
    cv.marker(bx_ref, by_ref, 5.0, shape="star", fill=C_BG, stroke=C_TEXT_PRI, sw=1.30)

    ly_a = ax_y + ax_h + 36.5
    leg_a_items = DEATH_ARCH_ORDER + ["abortive_low"]
    for ai, ak in enumerate(leg_a_items):
        lbl, col, shp, is_open = DEATH_ARCH_META[ak]
        if ai < 4:
            lx = 34.0 + (ai % 2) * 108.0
            ly = ly_a + (ai // 2) * 11.6
        else:
            lx = 12.0
            ly = ly_a + 2 * 11.6
        cv.marker(
            lx + 4.0,
            ly - 2.5,
            2.9 if shp == "hexagon" else (2.2 if is_open else 2.5),
            shape=shp,
            fill=C_BG if is_open else col,
            stroke=col if is_open else C_INK,
            sw=0.80 if is_open else 0.45,
        )
        cv.text(lx + 9.8, ly, lbl, size=6.75, fill=C_TEXT_PRI)
    ly_a3 = ly_a + 2 * 11.6
    cv.marker(101.0, ly_a3 - 2.7, 3.1, shape="star", fill=C_BG, stroke=C_TEXT_PRI, sw=1.0)
    _draw_math_inline(
        cv, 107.0, ly_a3,
        [("Baseline (", "norm", False), ("θ", "norm", True), ("0", "sub", False), (")", "norm", False)],
        size=6.75, anchor="start", fill=C_TEXT_PRI,
    )
    cv.line(161.0, ly_a3 - 2.6, 173.0, ly_a3 - 2.6, stroke=C_TEXT_PRI, sw=1.25, dash="3.4,2.0")
    cv.text(176.5, ly_a3, "±30% variation", size=6.75, fill=C_TEXT_PRI)

    # Panel B: Cohort breakdown & secondary necrosis by 4D K-means regime
    bx_x, bx_y, bx_w, bx_h = 304.0, 32.0, 188.0, 162.0
    cv.text(266.0, 19.0, "B", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(bx_x + 0.5 * bx_w, 18.5, "Cell fates and secondary necrosis", size=9.4, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    sx_b, sy_b = cv.axes_2d(
        bx_x, bx_y, bx_w, bx_h,
        xlim=(0.0, 4.0), ylim=(0.0, 800.0),
        xticks=[],
        yticks=[(0, "0"), (200, "200"), (400, "400"), (600, "600"), (800, "800")],
        xlabel="Outcome regime",
        ylabel="Mean dead epithelial cells",
        xgrid=False, ygrid=True, ylabel_offset=28.0, xlabel_offset=31.0,
    )
    reg_x_labels = [
        (0.5, "I. Rapid", "IFN control"),
        (1.5, "II. Local", "clearance"),
        (2.5, "III. Viral", "persistence"),
        (3.5, "IV. Severe", "damage"),
    ]
    for xv_r, l1, l2 in reg_x_labels:
        px_r = sx_b(xv_r)
        cv.line(px_r, bx_y + bx_h, px_r, bx_y + bx_h + 3.0, stroke=C_INK, sw=0.75)
        cv.text(px_r, bx_y + bx_h + 10.6, l1, size=6.6, fill=C_TEXT_PRI, anchor="middle")
        cv.text(px_r, bx_y + bx_h + 18.4, l2, size=6.6, fill=C_TEXT_PRI, anchor="middle")

    y_base = sy_b(0.0)
    has_vis_pyro = any(sfloat(dr["pyro_tot_mean"], 0.0) >= 0.5 for dr in death_by_regime)
    for ri, dr in enumerate(death_by_regime):
        xc = sx_b(ri + 0.5)
        nec_i = max(0.0, sfloat(dr["nec_inf_mean"], 0.0))
        apo_i = max(0.0, sfloat(dr["apo_inf_mean"], 0.0))
        apo_b = max(0.0, sfloat(dr["apo_byst_mean"], 0.0))
        pyr_t = max(0.0, sfloat(dr["pyro_tot_mean"], 0.0))
        sec_n = max(0.0, sfloat(dr["sec_nec_mean"], 0.0))
        tot_d = nec_i + apo_i + apo_b + pyr_t

        bw_l = 14.5
        xl = xc - bw_l - 1.2
        cur = 0.0
        for seg_v, seg_c in [
            (nec_i, TOL["indigo"]),
            (apo_i, TOL["teal"]),
            (apo_b, TOL["wine"]),
            (pyr_t, TOL["olive"]),
        ]:
            if seg_v < 0.5:
                continue
            y_top_seg = sy_b(min(800.0, cur + seg_v))
            y_bot_seg = sy_b(min(800.0, cur))
            seg_h = max(0.4, y_bot_seg - y_top_seg)
            cv.rect(xl, y_bot_seg - seg_h, bw_l, seg_h, fill=seg_c, stroke=C_INK, sw=0.45, opacity=0.92)
            cur += seg_v
        lbl_tot = f"{tot_d:.0f}" if tot_d >= 10.0 else f"{tot_d:.1f}"
        top_ref = max(cur, tot_d)
        y_lbl_l = min(y_base - 1.5, sy_b(min(800.0, top_ref))) - 3.0
        cv.text(xl + 0.5 * bw_l, y_lbl_l, lbl_tot, size=6.6, fill=C_TEXT_PRI, anchor="middle", weight="bold")

        bw_r = 13.5
        xr = xc + 1.2
        raw_h_sn = max(0.0, y_base - sy_b(min(800.0, sec_n)))
        if sec_n > 0.0:
            draw_h_sn = max(0.8, raw_h_sn)
            y_top_sn = y_base - draw_h_sn
            cv.rect(xr, y_top_sn, bw_r, draw_h_sn, fill="url(#secNecHatch)", stroke=C_INK, sw=0.65)
        else:
            y_top_sn = y_base
        lbl_sn = f"{sec_n:.0f}" if sec_n >= 10.0 else f"{sec_n:.1f}"
        cv.text(xr + 0.5 * bw_r, min(y_base - 1.5, y_top_sn) - 3.0, lbl_sn, size=6.6, fill=C_TEXT_PRI, anchor="middle", weight="bold")

    ly_b = bx_y + bx_h + 46.5
    b_leg = [
        ("Infected necroptosis", TOL["indigo"], False),
        ("Infected apoptosis", TOL["teal"], False),
        ("Bystander apoptosis", TOL["wine"], False),
        ("Uncleared secondary necrosis", "url(#secNecHatch)", True),
    ]
    if has_vis_pyro:
        b_leg.insert(3, ("GSDME pyroptosis", TOL["olive"], False))
    for bi, (blbl, bcol, is_hat) in enumerate(b_leg):
        lx = 290.0 + (bi % 2) * 100.0
        ly = ly_b + (bi // 2) * 12.2
        cv.rect(lx, ly - 6.0, 9.2, 5.8, fill=bcol, stroke=C_INK, sw=0.65 if is_hat else 0.45)
        cv.text(lx + 12.0, ly - 0.6, blbl, size=6.8, fill=C_TEXT_PRI)

    # Panel C: PRCC drivers of cell-death switches
    cx_x, cx_w = 104.0, 128.0
    c_top_y, c_top_h = 310.0, 70.0
    c_bot_y, c_bot_h = 406.0, 70.0
    cx_y_full = c_top_y
    cx_h_full = (c_bot_y + c_bot_h) - c_top_y

    cv.text(10.0, 290.0, "C", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(cx_x + 0.5 * cx_w, 289.5, "Cell death switch drivers", size=9.4, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    r_ia, _ = prcc_inf_apo
    r_sn, _ = prcc_sec_nec
    top_ia = sorted(range(len(param_cols)), key=lambda j: -(abs(r_ia[j]) if math.isfinite(r_ia[j]) else 0.0))[:5]
    top_sn = sorted(range(len(param_cols)), key=lambda j: -(abs(r_sn[j]) if math.isfinite(r_sn[j]) else 0.0))[:5]

    lim_c = 0.68
    sx_c = lambda v: cx_x + ((v - (-lim_c)) / (2.0 * lim_c)) * cx_w
    for xv_t, lbl_t in [(-0.6, "−0.6"), (-0.3, "−0.3"), (0.0, "0"), (0.3, "+0.3"), (0.6, "+0.6")]:
        px_t = sx_c(xv_t)
        cv.line(px_t, c_top_y, px_t, c_top_y + c_top_h, stroke=C_GRID, sw=0.45)
        cv.line(px_t, c_bot_y, px_t, c_bot_y + c_bot_h, stroke=C_GRID, sw=0.45)
        cv.line(px_t, cx_y_full + cx_h_full, px_t, cx_y_full + cx_h_full + 3.0, stroke=C_INK, sw=0.75)
        cv.text(px_t, cx_y_full + cx_h_full + 11.4, lbl_t, size=FS_TICK, fill=C_INK, anchor="middle")
    cv.line(cx_x, cx_y_full + cx_h_full, cx_x + cx_w, cx_y_full + cx_h_full, stroke=C_INK, sw=0.85)
    cv.text(cx_x + 0.5 * cx_w, cx_y_full + cx_h_full + 23.5, "Partial rank correlation (PRCC)", size=FS_LABEL, fill=C_TEXT_PRI, anchor="middle", weight="bold")

    xz_c = sx_c(0.0)
    cv.line(xz_c, c_top_y, xz_c, c_top_y + c_top_h, stroke=C_INK, sw=0.85)
    cv.line(xz_c, c_bot_y, xz_c, c_bot_y + c_bot_h, stroke=C_INK, sw=0.85)

    cv.text(xz_c - 5.0, c_top_y - 4.5, "← Infected necroptosis", size=6.8, fill=C_TEXT_PRI, anchor="end", weight="bold")
    cv.text(xz_c + 5.0, c_top_y - 4.5, "Infected apoptosis →", size=6.8, fill=C_TEXT_PRI, anchor="start", weight="bold")
    step_c1 = c_top_h / max(1, len(top_ia))
    for k, j in enumerate(top_ia):
        yc = c_top_y + (k + 0.5) * step_c1
        rv = max(-lim_c + 0.02, min(lim_c - 0.02, r_ia[j] if math.isfinite(r_ia[j]) else 0.0))
        xv = sx_c(rv)
        bcol = TOL["teal"] if rv >= 0 else TOL["indigo"]
        bh = min(8.2, 0.58 * step_c1)
        cv.rect(min(xz_c, xv), yc - 0.5 * bh, max(0.8, abs(xv - xz_c)), bh, fill=bcol, stroke=C_INK, sw=0.45)
        draw_param_math(cv, cx_x - 4.0, yc + 2.1, param_cols[j], size=7.1, anchor="end")

    sep_yc = 0.5 * ((c_top_y + c_top_h) + (c_bot_y - 11.5))
    cv.line(cx_x, sep_yc, cx_x + cx_w, sep_yc, stroke=C_INK, sw=0.6, dash="2.5,2.5")

    cv.text(xz_c - 5.0, c_bot_y - 4.5, "← Protection", size=6.8, fill=C_TEXT_PRI, anchor="end", weight="bold")
    cv.text(xz_c + 5.0, c_bot_y - 4.5, "Secondary necrosis →", size=6.8, fill=C_TEXT_PRI, anchor="start", weight="bold")
    step_c2 = c_bot_h / max(1, len(top_sn))
    for k, j in enumerate(top_sn):
        yc = c_bot_y + (k + 0.5) * step_c2
        rv = max(-lim_c + 0.02, min(lim_c - 0.02, r_sn[j] if math.isfinite(r_sn[j]) else 0.0))
        xv = sx_c(rv)
        bcol = TOL["wine"] if rv >= 0 else TOL["teal"]
        bh = min(8.2, 0.58 * step_c2)
        cv.rect(min(xz_c, xv), yc - 0.5 * bh, max(0.8, abs(xv - xz_c)), bh, fill=bcol, stroke=C_INK, sw=0.45)
        draw_param_math(cv, cx_x - 4.0, yc + 2.1, param_cols[j], size=7.1, anchor="end")

    # Panel D: Macrophage efferocytosis saturation
    dx_x, dx_y, dx_w, dx_h = 304.0, 306.0, 188.0, 170.0
    cv.text(266.0, 290.0, "D", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(dx_x + 0.5 * dx_w, 289.5, "Efferocytosis saturation", size=9.4, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    sx_d, sy_d = cv.axes_2d(
        dx_x, dx_y, dx_w, dx_h,
        xlim=(-28.0, 810.0), ylim=(-28.0, 810.0),
        xticks=[(0, "0"), (60, "60"), (200, "200"), (400, "400"), (600, "600"), (800, "800")],
        yticks=[(0, "0"), (200, "200"), (400, "400"), (600, "600"), (800, "800")],
        xlabel="Total apoptotic cells",
        ylabel="Uncleared secondary necrosis",
        xgrid=True, ygrid=True, ylabel_offset=28.0, xlabel_offset=23.5,
    )

    x_buf = sx_d(60.0)
    cv.line(x_buf, dx_y, x_buf, dx_y + dx_h, stroke=TOL["teal"], sw=1.0, dash="3,2")
    cv.line(sx_d(0.0), sy_d(0.0), sx_d(800.0), sy_d(800.0), stroke=C_INK, sw=0.9, dash="4,2.4")

    for r in sorted_wide:
        arch = str(r["death_arch"])
        _, col, shp, is_open = DEATH_ARCH_META[arch]
        ap_v = max(0.0, min(800.0, sfloat(r["n_apoptosis_mean"], 0.0)))
        sn_v = max(0.0, min(800.0, sfloat(r["n_sec_nec_mean"], 0.0)))
        is_pyr = arch == "pyroptosis_niche"
        rad = 1.95 if is_open else (3.2 if is_pyr else 2.2)
        cv.marker(
            sx_d(ap_v), sy_d(sn_v), rad,
            shape=shp,
            fill=C_BG if is_open else col,
            stroke=col if is_open else C_BG,
            sw=0.70 if is_open else (0.70 if is_pyr else 0.38),
            opacity=0.70 if is_open else (0.96 if is_pyr else 0.85),
        )

    nz_pts = sorted(
        (sfloat(r["n_apoptosis_mean"], 0.0), sfloat(r["n_sec_nec_mean"], 0.0))
        for r in wide_rows
        if sfloat(r["n_apoptosis_mean"], 0.0) >= 5.0
    )
    sat_pts: list[tuple[float, float]] = [(sx_d(0.0), sy_d(0.0))]
    if len(nz_pts) >= 10:
        xs = [p[0] for p in nz_pts]
        ys = [p[1] for p in nz_pts]
        k_nn = max(12, int(round(0.45 * len(xs))))
        for x0 in [float(v) for v in range(10, 801, 10)]:
            dists = sorted((abs(x - x0), i) for i, x in enumerate(xs))[:k_nn]
            h = max(dists[-1][0], 1e-6)
            sw = swx = swy = swxx = swxy = 0.0
            for d, idx in dists:
                u = d / h
                w = (1.0 - u ** 3) ** 3
                xi, yi = xs[idx], ys[idx]
                sw += w
                swx += w * xi
                swy += w * yi
                swxx += w * xi * xi
                swxy += w * xi * yi
            denom = sw * swxx - swx * swx
            if abs(denom) > 1e-12:
                slope = (sw * swxy - swx * swy) / denom
                intercept = (swy - slope * swx) / sw
                y_hat = intercept + slope * x0
            else:
                y_hat = swy / max(sw, 1e-12)
            y_hat = max(0.0, min(x0, y_hat))
            sat_pts.append((sx_d(x0), sy_d(y_hat)))
    if len(sat_pts) >= 2:
        cv.polyline(sat_pts, stroke=TOL["wine"], sw=SW_EMPH)

    ly_d1 = dx_y + dx_h + 39.0
    ly_d2 = ly_d1 + 12.2
    cv.line(dx_x + 4.0, ly_d1 - 2.6, dx_x + 17.0, ly_d1 - 2.6, stroke=TOL["wine"], sw=SW_EMPH)
    cv.text(dx_x + 21.0, ly_d1, "LOWESS trend", size=6.85, fill=C_TEXT_PRI)
    cv.line(dx_x + 92.0, ly_d1 - 2.6, dx_x + 105.0, ly_d1 - 2.6, stroke=C_INK, sw=0.9, dash="4,2.4")
    _draw_math_inline(
        cv, dx_x + 109.0, ly_d1,
        [("No clearance (", "norm", False), ("y", "norm", True), (" = ", "norm", False), ("x", "norm", True), (")", "norm", False)],
        size=6.85, anchor="start", fill=C_TEXT_PRI,
    )
    cv.line(dx_x + 36.0, ly_d2 - 2.6, dx_x + 49.0, ly_d2 - 2.6, stroke=TOL["teal"], sw=1.0, dash="3,2")
    cv.text(dx_x + 53.0, ly_d2, "Macrophage clearance limit", size=6.85, fill=C_TEXT_PRI)

    return cv.export(out_stem)


def generate_fig_r6(out_dir: Path) -> list[Path]:
    tissue_rows = read_csv_rows(SEC23_DIR / "sensitivity_ensemble_means.csv")
    mod_rows = read_csv_rows(SEC23_DIR / "sensitivity_death_modalities_by_regime.csv")
    dsw_rows = read_csv_rows(SEC23_DIR / "sensitivity_death_switch_prcc.csv")

    wide_rows = [dict(r) for r in tissue_rows if r["cloud_type"] == "wide_viable"]
    narrow_rows = [dict(r) for r in tissue_rows if r["cloud_type"] == "narrow_30pct"]

    mod_by_reg = {r["regime"]: dict(r) for r in mod_rows}
    death_by_regime = [mod_by_reg[rk] for rk in REGIME_ORDER if rk in mod_by_reg]

    param_cols: list[str] = []
    seen = set()
    for r in dsw_rows:
        pc = r["param_col"]
        if pc not in seen:
            seen.add(pc)
            param_cols.append(pc)
    pidx = {pc: i for i, pc in enumerate(param_cols)}
    n_p = len(param_cols)
    r_ia, q_ia = [0.0] * n_p, [1.0] * n_p
    r_sn, q_sn = [0.0] * n_p, [1.0] * n_p
    for r in dsw_rows:
        j = pidx[r["param_col"]]
        if r["switch_metric"] == "infected_apoptosis_share":
            r_ia[j] = sfloat(r["prcc"], 0.0)
            q_ia[j] = sfloat(r["fdr_q"], 1.0)
        elif r["switch_metric"] == "secondary_necrosis_count":
            r_sn[j] = sfloat(r["prcc"], 0.0)
            q_sn[j] = sfloat(r["fdr_q"], 1.0)

    return list(
        build_fig_r6(
            wide_rows=wide_rows,
            narrow_rows=narrow_rows,
            death_by_regime=death_by_regime,
            param_cols=param_cols,
            prcc_inf_apo=(r_ia, q_ia),
            prcc_sec_nec=(r_sn, q_sn),
            out_stem=out_dir / "fig_r6_cell_death_landscape",
        )
    )


# ══════════════════════════════════════════════════════════════════════════════
# SUPPLEMENTARY FIGURE S10: 2D Parameter Phase Diagrams (fig_s3c)
# ══════════════════════════════════════════════════════════════════════════════
def _interpolate_plane(pts: list[dict[str, object]], n_res: int = 180):
    """Classify-first Gaussian-kernel probability interpolation on [-2, 2]^2."""
    xs = [-2.0 + 4.0 * i / (n_res - 1) for i in range(n_res)]
    ys = [-2.0 + 4.0 * j / (n_res - 1) for j in range(n_res)]

    rk_to_idx = {rk: i for i, rk in enumerate(REGIME_ORDER)}
    inv_2sig2 = 1.0 / (2.0 * 0.24 * 0.24)
    p_coords = [
        (
            sfloat(p["log2_x"]),
            sfloat(p["log2_y"]),
            rk_to_idx[str(p["regime"])],
            sfloat(p["survival_pct"]),
            sfloat(p["necroptosis_pct"]),
            800.0 * (1.0 - sfloat(p["survival_pct"]) / 100.0),
        )
        for p in pts
    ]

    reg_grid = [[0] * n_res for _ in range(n_res)]
    surv_grid = [[0.0] * n_res for _ in range(n_res)]
    necro_grid = [[0.0] * n_res for _ in range(n_res)]

    for j, yv in enumerate(ys):
        for i, xv in enumerate(xs):
            w_sum = 0.0
            wd_sum = 0.0
            p0 = p1 = p2 = p3 = 0.0
            sv = nf = 0.0
            for px, py, pr, ps, pn, pnd in p_coords:
                d2 = (xv - px) ** 2 + (yv - py) ** 2
                if d2 > 1.8:
                    continue
                w = math.exp(-d2 * inv_2sig2)
                w_sum += w
                if pr == 0:
                    p0 += w
                elif pr == 1:
                    p1 += w
                elif pr == 2:
                    p2 += w
                else:
                    p3 += w
                sv += w * ps
                if pnd > 0.5:
                    wd_sum += w * pnd
                    nf += w * pnd * pn
            if w_sum <= 1e-18:
                nearest = min(p_coords, key=lambda t: (xv - t[0]) ** 2 + (yv - t[1]) ** 2)
                best_r = nearest[2]
                sv = nearest[3]
                nf = nearest[4] if nearest[5] > 0.5 else 0.0
            else:
                inv_w = 1.0 / w_sum
                sv *= inv_w
                nf = (nf / wd_sum) if wd_sum > 1e-12 else 0.0
                probs = (p0, p1, p2, p3)
                best_r = max(range(4), key=lambda r: probs[r])
            reg_grid[j][i] = best_r
            surv_grid[j][i] = sv
            necro_grid[j][i] = nf

    return xs, ys, reg_grid, surv_grid, necro_grid


def _marching_squares_segments(
    xs: list[float],
    ys: list[float],
    z_grid: list[list[float]],
    level: float,
) -> list[tuple[tuple[float, float], tuple[float, float]]]:
    ny = len(ys)
    nx = len(xs)
    segs: list[tuple[tuple[float, float], tuple[float, float]]] = []

    def interp(x1: float, y1: float, v1: float, x2: float, y2: float, v2: float) -> tuple[float, float]:
        dv = v2 - v1
        t = 0.5 if abs(dv) < 1e-12 else (level - v1) / dv
        t = max(0.0, min(1.0, t))
        return (x1 + t * (x2 - x1), y1 + t * (y2 - y1))

    for j in range(ny - 1):
        y0, y1 = ys[j], ys[j + 1]
        for i in range(nx - 1):
            x0, x1 = xs[i], xs[i + 1]
            v00 = z_grid[j][i]
            v10 = z_grid[j][i + 1]
            v11 = z_grid[j + 1][i + 1]
            v01 = z_grid[j + 1][i]
            b0 = v00 >= level
            b1 = v10 >= level
            b2 = v11 >= level
            b3 = v01 >= level
            code = (1 if b0 else 0) | (2 if b1 else 0) | (4 if b2 else 0) | (8 if b3 else 0)
            if code in (0, 15):
                continue
            pts_e = []
            if b0 != b1:
                pts_e.append(interp(x0, y0, v00, x1, y0, v10))
            if b1 != b2:
                pts_e.append(interp(x1, y0, v10, x1, y1, v11))
            if b2 != b3:
                pts_e.append(interp(x1, y1, v11, x0, y1, v01))
            if b3 != b0:
                pts_e.append(interp(x0, y1, v01, x0, y0, v00))
            if len(pts_e) == 2:
                segs.append((pts_e[0], pts_e[1]))
            elif len(pts_e) == 4:
                segs.append((pts_e[0], pts_e[1]))
                segs.append((pts_e[2], pts_e[3]))
    return segs


def _chain_segments(
    segs: list[tuple[tuple[float, float], tuple[float, float]]],
    tol: float = 1e-4,
) -> list[list[tuple[float, float]]]:
    if not segs:
        return []

    def qkey(pt: tuple[float, float]) -> tuple[int, int]:
        return (round(pt[0] / tol), round(pt[1] / tol))

    adj: dict[tuple[int, int], list[tuple[int, tuple[float, float], tuple[float, float]]]] = defaultdict(list)
    for idx, (a, b) in enumerate(segs):
        adj[qkey(a)].append((idx, a, b))
        adj[qkey(b)].append((idx, b, a))

    used = [False] * len(segs)
    polylines: list[list[tuple[float, float]]] = []

    for start_idx, (a, b) in enumerate(segs):
        if used[start_idx]:
            continue
        used[start_idx] = True
        chain = [a, b]
        while True:
            cur = chain[-1]
            nxt = None
            for idx, _u, v in adj[qkey(cur)]:
                if not used[idx]:
                    used[idx] = True
                    nxt = v
                    break
            if nxt is None:
                break
            chain.append(nxt)
        while True:
            cur = chain[0]
            prv = None
            for idx, _u, v in adj[qkey(cur)]:
                if not used[idx]:
                    used[idx] = True
                    prv = v
                    break
            if prv is None:
                break
            chain.insert(0, prv)
        polylines.append(chain)
    return polylines


def _smooth_polyline(pts: list[tuple[float, float]], iters: int = 3) -> list[tuple[float, float]]:
    if len(pts) < 4:
        return pts
    closed = math.hypot(pts[0][0] - pts[-1][0], pts[0][1] - pts[-1][1]) < 1e-3
    cur = list(pts)
    for _ in range(iters):
        nxt = list(cur)
        lo = 0 if closed else 1
        hi = len(cur) if closed else len(cur) - 1
        for k in range(lo, hi):
            p_prev = cur[(k - 1) % len(cur)]
            p_curr = cur[k]
            p_next = cur[(k + 1) % len(cur)]
            nxt[k] = (
                0.25 * p_prev[0] + 0.50 * p_curr[0] + 0.25 * p_next[0],
                0.25 * p_prev[1] + 0.50 * p_curr[1] + 0.25 * p_next[1],
            )
        cur = nxt
    return cur


def _extract_regime_boundaries(xs: list[float], ys: list[float], reg_grid: list[list[int]]):
    present = sorted({v for row in reg_grid for v in row})
    all_segs: list[tuple[tuple[float, float], tuple[float, float]]] = []
    seen_mid: set[tuple[int, int]] = set()
    for r_idx in present:
        z_bin = [[1.0 if reg_grid[j][i] == r_idx else 0.0 for i in range(len(xs))] for j in range(len(ys))]
        for a, b in _marching_squares_segments(xs, ys, z_bin, 0.5):
            mk = (round((a[0] + b[0]) * 200), round((a[1] + b[1]) * 200))
            if mk not in seen_mid:
                seen_mid.add(mk)
                all_segs.append((a, b))
    chains = _chain_segments(all_segs, tol=1e-3)
    return [_smooth_polyline(c, iters=4) for c in chains if len(c) >= 4]


def _draw_phase_star(cv: SvgCanvas, cx: float, cy: float, r_outer: float = 5.4, r_inner: float = 2.3) -> None:
    pts = []
    for k in range(10):
        ang = -math.pi / 2.0 + k * math.pi / 5.0
        r = r_outer if k % 2 == 0 else r_inner
        pts.append((cx + r * math.cos(ang), cy + r * math.sin(ang)))
    cv.polygon(pts, fill="#FFFFFF", opacity=1.0, stroke="#111111", sw=1.15)


def generate_fig_s3c(out_dir: Path) -> list[Path]:
    rows = read_csv_rows(SEC23_DIR / "regime_2d_phase_diagrams_summary.csv")
    by_plane: dict[str, list[dict[str, object]]] = defaultdict(list)
    for r in rows:
        by_plane[str(r["plane"])].append(dict(r))

    cv = SvgCanvas(DOUBLE_W_PT, 286.0)
    pw = 194.0
    ph = 194.0
    y_top = 24.0
    x_a = 42.0
    x_b = 304.0

    panels = [
        {
            "key": "bystander_collapse",
            "letter": "A",
            "title": "Viral–IFN balance and TNF–Casp8 priming",
            "ylabel": "TNF–Casp8 apoptotic priming",
            "x0": x_a,
            "contours": [
                (90.0, "90%", (-0.7, -0.2, -1.35, -0.75)),
                (50.0, "50%", (0.4, 1.5, -0.3, 0.8)),
                (20.0, "20%", (0.3, 1.4, 0.4, 1.3)),
            ],
            "contour_field": "surv",
            "romans": [
                (-1.28, 0.35, "I", "rapid_containment"),
                (0.95, 1.48, "IV", "hyperinflammatory"),
                (0.95, -1.05, "II", "focal_clearance"),
            ],
        },
        {
            "key": "necroptosis_escape",
            "letter": "B",
            "title": "Viral–IFN balance and Z-RNA–necroptosis",
            "ylabel": "Z-RNA–necroptosis drive",
            "x0": x_b,
            "contours": [
                (90.0, "90%", [(0.45, 1.45, -1.0, -0.35), (-0.65, -0.05, 0.85, 1.45)]),
                (60.0, "60%", [(0.25, 1.25, -0.55, 0.15)]),
            ],
            "contour_field": "surv",
            "romans": [
                (-1.28, 0.35, "I", "rapid_containment"),
                (0.95, 1.12, "II", "focal_clearance"),
                (0.95, -1.35, "III", "viral_persistence"),
            ],
        },
    ]

    tick_vals = [-2.0, -1.0, 0.0, 1.0, 2.0]
    tick_lbls = ["0.25×", "0.5×", "1×", "2×", "4×"]

    for p_idx, cfg in enumerate(panels):
        x0 = float(cfg["x0"])
        y0 = y_top
        pts = by_plane[str(cfg["key"])]
        xs, ys, reg_grid, surv_grid, necro_grid = _interpolate_plane(pts, n_res=180)
        n_res = len(xs)

        def sx(lx: float, _x0: float = x0) -> float:
            return _x0 + (lx + 2.0) / 4.0 * pw

        def sy(ly: float) -> float:
            return y0 + (2.0 - ly) / 4.0 * ph

        cv.text(x0 - 28.0, y0 - 9.5, str(cfg["letter"]), size=FS_LETTER, weight="bold", fill=C_TEXT_PRI, anchor="start")
        cv.text(x0 + 0.5 * pw, y0 - 9.5, str(cfg["title"]), size=8.3, weight="bold", fill=C_TEXT_PRI, anchor="middle")

        rows_rgb: list[bytes] = []
        for j in range(n_res - 1, -1, -1):
            buf = bytearray(n_res * 3)
            for i in range(n_res):
                rk = REGIME_ORDER[reg_grid[j][i]]
                r, g, b = REGIME_TINTS_RGB[rk]
                buf[3 * i] = r
                buf[3 * i + 1] = g
                buf[3 * i + 2] = b
            rows_rgb.append(bytes(buf))
        b64_png = _encode_png_rgb(n_res, n_res, rows_rgb)

        clip_id = f"clip_phase_{p_idx}"
        cv.add_def(
            f'<clipPath id="{clip_id}">'
            f'<rect x="{x0:.2f}" y="{y0:.2f}" width="{pw:.2f}" height="{ph:.2f}"/>'
            f"</clipPath>"
        )
        cv.els.append(
            f'<g clip-path="url(#{clip_id})">'
            f'<image x="{x0:.2f}" y="{y0:.2f}" width="{pw:.2f}" height="{ph:.2f}" '
            f'preserveAspectRatio="none" href="data:image/png;base64,{b64_png}"/>'
        )

        z_cont = surv_grid if cfg["contour_field"] == "surv" else necro_grid
        contour_pills = []
        for lv, lv_lbl, box_spec in cfg["contours"]:  # type: ignore[attr-defined]
            boxes = box_spec if isinstance(box_spec, list) else [box_spec]
            segs = _marching_squares_segments(xs, ys, z_cont, lv)
            chains = [_smooth_polyline(c, iters=3) for c in _chain_segments(segs, tol=1e-3) if len(c) >= 25]
            if not chains:
                continue
            best_chain = max(chains, key=len)
            for ch in chains:
                pts_px = [(sx(px), sy(py)) for px, py in ch]
                cv.polyline(pts_px, stroke="#333333", sw=0.80, dash="4.5,2.5", opacity=0.80)
            all_pts = [pt for ch in chains for pt in ch]
            for b_i, (xlo, xhi, ylo, yhi) in enumerate(boxes):
                cand = [p for p in all_pts if xlo <= p[0] <= xhi and ylo <= p[1] <= yhi]
                if not cand and b_i == 0:
                    cand = [p for p in best_chain if -1.7 <= p[0] <= 1.7 and -1.7 <= p[1] <= 1.7 and math.hypot(p[0], p[1]) > 0.35]
                if not cand:
                    continue
                mid_pt = cand[len(cand) // 2]
                lx_c, ly_c = sx(mid_pt[0]), sy(mid_pt[1])
                if p_idx == 0 and lv_lbl == "90%":
                    lx_c -= 5.0
                elif p_idx == 1 and lv_lbl == "90%" and b_i == 1:
                    lx_c -= 5.0
                contour_pills.append((lx_c, ly_c, lv_lbl))

        for chain in _extract_regime_boundaries(xs, ys, reg_grid):
            pts_px = [(sx(px), sy(py)) for px, py in chain]
            cv.polyline(pts_px, stroke="#1A1A1A", sw=1.60, opacity=0.92)

        for lx_c, ly_c, lv_lbl in contour_pills:
            cv.rect(lx_c - 9.5, ly_c - 4.8, 19.0, 9.2, fill="#FFFFFF", opacity=0.88, stroke="none", rx=2.0)
            cv.text(lx_c, ly_c + 2.2, lv_lbl, size=6.2, fill="#222222", weight="bold", anchor="middle")

        for lx_t, ly_t, rom, rk in cfg["romans"]:  # type: ignore[attr-defined]
            cv.text(sx(lx_t), sy(ly_t), rom, size=14.0, fill=REGIME_DARK_TEXT[rk], weight="bold", anchor="middle")

        _draw_phase_star(cv, sx(0.0), sy(0.0), r_outer=5.6, r_inner=2.4)
        cv.els.append("</g>")

        cv.rect(x0, y0, pw, ph, fill="none", stroke=C_INK, sw=0.9)
        for tv, tl in zip(tick_vals, tick_lbls):
            tx = sx(tv)
            cv.line(tx, y0 + ph, tx, y0 + ph + 3.2, stroke=C_INK, sw=0.75)
            cv.text(tx, y0 + ph + 11.2, tl, size=FS_TICK, fill=C_TEXT_PRI, anchor="middle")
            ty = sy(tv)
            cv.line(x0 - 3.2, ty, x0, ty, stroke=C_INK, sw=0.75)
            cv.text(x0 - 5.2, ty + 2.4, tl, size=FS_TICK, fill=C_TEXT_PRI, anchor="end")

        cv.text(x0 + 0.5 * pw, y0 + ph + 23.0, "Viral advantage over IFN", size=FS_LABEL, fill=C_TEXT_PRI, anchor="middle")
        cv.text(x0 - 31.0, y0 + 0.5 * ph, str(cfg["ylabel"]), size=FS_LABEL, fill=C_TEXT_PRI, anchor="middle", rotate=-90)

    leg_y1 = 258.0
    leg_y2 = 275.0
    r1_items = [
        ("rapid_containment", "I. Rapid IFN control"),
        ("focal_clearance", "II. Controlled local clearance"),
        ("viral_persistence", "III. Viral persistence / escape"),
        ("hyperinflammatory", "IV. Severe inflammatory damage"),
    ]
    r1_xs = [24.0, 128.0, 260.0, 386.0]
    for (rk, lbl), lx in zip(r1_items, r1_xs):
        r, g, b = REGIME_TINTS_RGB[rk]
        cv.rect(lx, leg_y1 - 6.0, 11.0, 7.8, fill=f"rgb({r},{g},{b})", stroke=REGIME_COLORS[rk], sw=0.95, rx=1.5)
        cv.text(lx + 14.5, leg_y1 + 0.4, lbl, size=6.9, fill=C_TEXT_PRI, anchor="start")

    lx2 = 94.0
    _draw_phase_star(cv, lx2 + 4.5, leg_y2 - 2.0, r_outer=4.5, r_inner=1.9)
    cv.text(lx2 + 12.5, leg_y2 + 0.4, "Baseline (1×)", size=6.9, fill=C_TEXT_PRI, anchor="start")

    lx3 = 186.0
    cv.line(lx3, leg_y2 - 2.0, lx3 + 16.0, leg_y2 - 2.0, stroke="#1A1A1A", sw=1.60)
    cv.text(lx3 + 20.0, leg_y2 + 0.4, "Regime boundary", size=6.9, fill=C_TEXT_PRI, anchor="start")

    lx4 = 294.0
    cv.line(lx4, leg_y2 - 2.0, lx4 + 16.0, leg_y2 - 2.0, stroke="#333333", sw=0.80, dash="4.5,2.5")
    cv.text(lx4 + 20.0, leg_y2 + 0.4, "Epithelial survival at 120 h (%)", size=6.9, fill=C_TEXT_PRI, anchor="start")

    return list(cv.export(out_dir / "fig_s3c_regime_phase_map"))


# ══════════════════════════════════════════════════════════════════════════════
# SUPPLEMENTARY FIGURE S11: Kinetic Gate of GSDME Pyroptosis (fig_s3d)
# ══════════════════════════════════════════════════════════════════════════════
def _render_triple_phase_raster_b64(grid: list[list[str]], up_w: int = 360, up_h: int = 360) -> str:
    """Smooth Gaussian-filtered probability interpolation across the [-2, +2]^2 log2 fate grid."""
    ny = len(grid)
    nx = len(grid[0])
    tints = {
        "pyroptosis": (224, 226, 166),
        "apoptosis": (203, 236, 230),
        "necroptosis": (203, 198, 230),
    }
    modes = ["pyroptosis", "apoptosis", "necroptosis"]

    sig = 0.90
    rad = 3
    smooth_p: dict[str, list[list[float]]] = {m: [[0.0] * nx for _ in range(ny)] for m in modes}
    for j in range(ny):
        for i in range(nx):
            wsum = 0.0
            acc = {m: 0.0 for m in modes}
            for dj in range(-rad, rad + 1):
                jj = max(0, min(ny - 1, j + dj))
                for di in range(-rad, rad + 1):
                    ii = max(0, min(nx - 1, i + di))
                    w = math.exp(-0.5 * (di * di + dj * dj) / (sig * sig))
                    wsum += w
                    gm = grid[jj][ii]
                    if gm in acc:
                        acc[gm] += w
            for m in modes:
                smooth_p[m][j][i] = acc[m] / max(wsum, 1e-12)

    rows_rgb: list[bytes] = []
    x_min, x_max = -2.08, 2.08
    y_min, y_max = -2.08, 2.08
    for py in range(up_h):
        l2y = y_max - (y_max - y_min) * (py / max(1, up_h - 1))
        fy = max(0.0, min(ny - 1.0001, ((l2y - (-2.0)) / 4.0) * (ny - 1)))
        j0 = int(math.floor(fy))
        wy = fy - j0
        row_b = bytearray(3 * up_w)
        for px in range(up_w):
            l2x = x_min + (x_max - x_min) * (px / max(1, up_w - 1))
            fx = max(0.0, min(nx - 1.0001, ((l2x - (-2.0)) / 4.0) * (nx - 1)))
            i0 = int(math.floor(fx))
            wx = fx - i0
            probs = {}
            for m in modes:
                f = smooth_p[m]
                probs[m] = (
                    f[j0][i0] * (1.0 - wx) * (1.0 - wy)
                    + f[j0][i0 + 1] * wx * (1.0 - wy)
                    + f[j0 + 1][i0] * (1.0 - wx) * wy
                    + f[j0 + 1][i0 + 1] * wx * wy
                )
            winner = max(modes, key=lambda m: probs[m])
            r_c, g_c, b_c = tints[winner]
            top2 = sorted(probs.values(), reverse=True)
            margin = top2[0] - top2[1]
            if margin < 0.030:
                r_c = int(round(0.50 * r_c + 0.50 * 70))
                g_c = int(round(0.50 * g_c + 0.50 * 70))
                b_c = int(round(0.50 * b_c + 0.50 * 70))
            row_b[3 * px : 3 * px + 3] = bytes((r_c, g_c, b_c))
        rows_rgb.append(bytes(row_b))
    return _encode_png_rgb(up_w, up_h, rows_rgb)


def generate_fig_s3d(out_dir: Path) -> list[Path]:
    triple_phase = json.loads((SEC23_DIR / "pyroptosis_triple_phase2d.json").read_text(encoding="utf-8"))
    clean_race = json.loads((SEC23_DIR / "pyroptosis_clean_race.json").read_text(encoding="utf-8"))
    rb_rows = read_csv_rows(SEC23_DIR / "pyroptosis_kinetic_gate_summary.csv")
    rb_ordered = sorted(rb_rows, key=lambda r: -sfloat(r["rank_biserial"]))

    cv = SvgCanvas(DOUBLE_W_PT, 502.0)

    # Panel A: Single-cell CASP3-GSDME execution race
    ax_x, ax_y, ax_w, ax_h = 48.0, 36.0, 186.0, 152.0
    cv.text(10.0, 19.0, "A", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(ax_x + 0.5 * ax_w, 18.5, "Single-cell execution race", size=9.4, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    sx_a, sy_a = cv.axes_2d(
        ax_x, ax_y, ax_w, ax_h,
        xlim=(-0.08, 4.08), ylim=(-0.055, 1.155),
        xticks=[(0, "0"), (1, "1"), (2, "2"), (3, "3"), (4, "4")],
        yticks=[(0.0, "0"), (0.25, "0.25"), (0.5, "0.5"), (0.75, "0.75"), (1.0, "1.0")],
        xlabel="Time after CASP3 onset (h)",
        ylabel="Fraction of death threshold",
        xgrid=True, ygrid=True, ylabel_offset=30.5, xlabel_offset=24.0,
    )
    cv.line(ax_x, sy_a(0.0), ax_x + ax_w, sy_a(0.0), stroke=C_GRID, sw=SW_GRID)
    cv.line(ax_x, sy_a(1.0), ax_x + ax_w, sy_a(1.0), stroke=C_TEXT_PRI, sw=1.15, dash="1.1,2.2")

    def clip_at_threshold_1(ts_in: list[float], ys_in: list[float]) -> tuple[list[float], list[float], float | None]:
        ts_o: list[float] = []
        ys_o: list[float] = []
        for k, (t, y) in enumerate(zip(ts_in, ys_in)):
            if k > 0 and y >= 1.0 and ys_o[-1] < 1.0:
                f = (1.0 - ys_o[-1]) / max(y - ys_o[-1], 1e-12)
                tc = ts_o[-1] + f * (t - ts_o[-1])
                ts_o.append(tc)
                ys_o.append(1.0)
                return ts_o, ys_o, tc
            ts_o.append(t)
            ys_o.append(y)
        return ts_o, ys_o, None

    rp = clean_race["pyroptotic"]
    tp_h = [m / 60.0 for m in rp["tmin"]]
    tp_ol, yp_ol, tc_pyro = clip_at_threshold_1(tp_h, rp["gsdme"])
    cv.polyline([(sx_a(t), sy_a(a)) for t, a in zip(tp_h, rp["apo"])], stroke=TOL["teal"], sw=1.60)
    cv.polyline([(sx_a(t), sy_a(g)) for t, g in zip(tp_ol, yp_ol)], stroke=TOL["olive"], sw=1.75)

    ra = clean_race["apoptotic"]
    ta_h = [m / 60.0 for m in ra["tmin"]]
    ta_tl, ya_tl, tc_apop = clip_at_threshold_1(ta_h, ra["apo"])
    cv.polyline([(sx_a(t), sy_a(g)) for t, g in zip(ta_h, ra["gsdme"])], stroke=C_BG, sw=2.6)
    cv.polyline([(sx_a(t), sy_a(g)) for t, g in zip(ta_h, ra["gsdme"])], stroke=TOL["olive"], sw=1.60, dash="4.2,2.2")
    cv.polyline([(sx_a(t), sy_a(a)) for t, a in zip(ta_tl, ya_tl)], stroke=TOL["teal"], sw=1.65, dash="4.2,2.2")

    if tc_apop is not None:
        px_ap = sx_a(tc_apop)
        py_1 = sy_a(1.0)
        cv.marker(px_ap, py_1, 3.1, shape="circle", fill=TOL["teal"], stroke=C_BG, sw=1.10)
        cv.marker(px_ap, py_1, 3.1, shape="circle", fill="none", stroke=C_TEXT_PRI, sw=0.95)
        cv.text(px_ap + 3.0, py_1 - 5.5, "Apoptosis", size=7.1, fill=C_TEXT_PRI, weight="bold", anchor="start")

    if tc_pyro is not None:
        px_py = sx_a(tc_pyro)
        py_1 = sy_a(1.0)
        cv.marker(px_py, py_1, 3.1, shape="circle", fill=TOL["olive"], stroke=C_BG, sw=1.10)
        cv.marker(px_py, py_1, 3.1, shape="circle", fill="none", stroke=C_TEXT_PRI, sw=0.95)
        cv.text(px_py - 2.0, py_1 - 5.5, "Pyroptosis", size=7.1, fill=C_TEXT_PRI, weight="bold", anchor="end")

    ly_hdr = ax_y + ax_h + 36.5
    cv.text(12.0, ly_hdr, "Baseline:", size=6.75, fill=C_TEXT_PRI, weight="bold")
    cv.text(124.0, ly_hdr, "High GSDME, slow CASP3:", size=6.75, fill=C_TEXT_PRI, weight="bold")

    ly_r1 = ly_hdr + 11.2
    cv.line(12.0, ly_r1 - 2.5, 26.0, ly_r1 - 2.5, stroke=TOL["teal"], sw=1.65, dash="3.8,1.9")
    cv.text(29.5, ly_r1, "CASP3 proteolysis", size=6.65, fill=C_TEXT_PRI)
    cv.line(124.0, ly_r1 - 2.5, 138.0, ly_r1 - 2.5, stroke=TOL["teal"], sw=1.60)
    cv.text(141.5, ly_r1, "CASP3 proteolysis", size=6.65, fill=C_TEXT_PRI)

    ly_r2 = ly_r1 + 11.0
    cv.line(12.0, ly_r2 - 2.5, 26.0, ly_r2 - 2.5, stroke=TOL["olive"], sw=1.60, dash="3.8,1.9")
    cv.text(29.5, ly_r2, "GSDME pore damage", size=6.65, fill=C_TEXT_PRI)
    cv.line(124.0, ly_r2 - 2.5, 138.0, ly_r2 - 2.5, stroke=TOL["olive"], sw=1.75)
    cv.text(141.5, ly_r2, "GSDME pore damage", size=6.65, fill=C_TEXT_PRI)

    ly_r3 = ly_r2 + 11.2
    cv.line(12.0, ly_r3 - 2.5, 26.0, ly_r3 - 2.5, stroke=C_TEXT_PRI, sw=1.15, dash="1.1,2.2")
    cv.text(29.5, ly_r3, "Death threshold", size=6.65, fill=C_TEXT_PRI)
    cv.marker(128.0, ly_r3 - 2.5, 2.3, shape="circle", fill=TOL["teal"], stroke=C_TEXT_PRI, sw=0.8)
    cv.marker(135.0, ly_r3 - 2.5, 2.3, shape="circle", fill=TOL["olive"], stroke=C_TEXT_PRI, sw=0.8)
    cv.text(141.5, ly_r3, "Fate commitment", size=6.65, fill=C_TEXT_PRI)

    # Panel B: Three-way cell-death phase map around baseline (theta_0)
    bx_x, bx_y, bx_w, bx_h = 304.0, 36.0, 186.0, 152.0
    cv.text(258.0, 19.0, "B", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(bx_x + 0.5 * bx_w, 18.5, "Cell death phase map", size=9.4, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    b64_map = _render_triple_phase_raster_b64(triple_phase["grid"], up_w=360, up_h=360)
    cv.els.append(
        f'<image x="{bx_x:.2f}" y="{bx_y:.2f}" width="{bx_w:.2f}" height="{bx_h:.2f}" '
        f'preserveAspectRatio="none" href="data:image/png;base64,{b64_map}"/>'
    )

    def sx_b(l2v: float) -> float:
        return bx_x + ((l2v - (-2.08)) / (2.08 - (-2.08))) * bx_w

    def sy_b(l2v: float) -> float:
        return bx_y + bx_h - ((l2v - (-2.08)) / (2.08 - (-2.08))) * bx_h

    for l2t, lbl_t in [(-2.0, "0.25"), (-1.0, "0.5"), (0.0, "1"), (1.0, "2"), (2.0, "4")]:
        px = sx_b(l2t)
        py = sy_b(l2t)
        if -1.99 < l2t < 1.99:
            cv.line(px, bx_y, px, bx_y + bx_h, stroke="#FFFFFF", sw=0.55, opacity=0.65)
            cv.line(bx_x, py, bx_x + bx_w, py, stroke="#FFFFFF", sw=0.55, opacity=0.65)
        cv.line(px, bx_y + bx_h, px, bx_y + bx_h + 3.4, stroke=C_INK, sw=SW_TICK)
        cv.text(px, bx_y + bx_h + 12.2, lbl_t, size=FS_TICK, fill=C_INK, anchor="middle")
        cv.line(bx_x - 3.4, py, bx_x, py, stroke=C_INK, sw=SW_TICK)
        cv.text(bx_x - 5.6, py + 2.8, lbl_t, size=FS_TICK, fill=C_INK, anchor="end")

    cv.rect(bx_x, bx_y, bx_w, bx_h, fill="none", stroke=C_INK, sw=SW_AXIS)
    cv.text(bx_x + 0.5 * bx_w, bx_y + bx_h + 24.0, "Relative ZBP1–MLKL necroptosis drive", size=FS_LABEL, fill=C_TEXT_PRI, anchor="middle", weight="bold")
    cv.text(bx_x - 28.0, bx_y + 0.5 * bx_h, "Relative GSDME / CASP3 drive", size=FS_LABEL, fill=C_TEXT_PRI, anchor="middle", rotate=-90.0, weight="bold")
    cv.marker(sx_b(0.0), sy_b(0.0), 4.7, shape="star", fill=C_BG, stroke=C_TEXT_PRI, sw=1.25)

    ly_b = bx_y + bx_h + 38.0
    b_swatches = [
        ("MLKL necroptosis", "#CBC6E6"),
        ("CASP3 apoptosis", "#CBECE6"),
        ("GSDME pyroptosis", "#E0E2A6"),
    ]
    for ci, (clbl, ccol) in enumerate(b_swatches):
        lx = 290.0 + (ci % 2) * 114.0 if ci < 2 else 290.0
        ly = ly_b + (ci // 2) * 11.8
        cv.rect(lx, ly - 5.8, 8.8, 5.6, fill=ccol, stroke=C_INK, sw=0.50)
        cv.text(lx + 11.5, ly - 0.5, clbl, size=6.75, fill=C_TEXT_PRI)

    ly_b2 = ly_b + 11.8
    cv.marker(408.5, ly_b2 - 2.6, 3.3, shape="star", fill=C_BG, stroke=C_TEXT_PRI, sw=1.10)
    _draw_math_inline(
        cv, 416.0, ly_b2,
        [("Baseline (", "norm", False), ("θ", "norm", True), ("0", "sub", False), (")", "norm", False)],
        size=6.75, anchor="start", fill=C_TEXT_PRI,
    )

    # Panel C: Centered intracellular drivers of pyroptosis across 650 global 3D mucosal tissues
    cx_x, cx_y, cx_w, cx_h = 196.0, 314.0, 172.0, 144.0
    cv.text(132.0, 290.0, "C", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(cx_x + 0.5 * cx_w, 289.5, "Intracellular drivers of pyroptosis", size=9.4, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    lim_c = 1.0
    sx_c = lambda v: cx_x + ((v - (-lim_c)) / (2.0 * lim_c)) * cx_w

    for xv_t, lbl_t in [(-1.0, "−1.0"), (-0.5, "−0.5"), (0.0, "0"), (0.5, "+0.5"), (1.0, "+1.0")]:
        px_t = sx_c(xv_t)
        cv.line(px_t, cx_y, px_t, cx_y + cx_h, stroke=C_GRID, sw=0.45)
        cv.line(px_t, cx_y + cx_h, px_t, cx_y + cx_h + 3.2, stroke=C_INK, sw=SW_TICK)
        cv.text(px_t, cx_y + cx_h + 12.2, lbl_t, size=FS_TICK, fill=C_INK, anchor="middle")

    cv.line(cx_x, cx_y + cx_h, cx_x + cx_w, cx_y + cx_h, stroke=C_INK, sw=SW_AXIS)
    cv.text(cx_x + 0.5 * cx_w, cx_y + cx_h + 24.5, "Rank-biserial correlation", size=FS_LABEL, fill=C_TEXT_PRI, anchor="middle", weight="bold")

    xz_c = sx_c(0.0)
    cv.line(xz_c, cx_y, xz_c, cx_y + cx_h, stroke=C_INK, sw=0.90)

    cv.text(xz_c - 5.0, cx_y - 6.0, "← Prevents pyroptosis", size=6.9, fill=C_TEXT_PRI, anchor="end", weight="bold")
    cv.text(xz_c + 5.0, cx_y - 6.0, "Promotes pyroptosis →", size=6.9, fill=C_TEXT_PRI, anchor="start", weight="bold")

    step_c = cx_h / max(1, len(rb_ordered))
    bh_c = min(10.8, 0.52 * step_c)
    for k, d in enumerate(rb_ordered):
        yc = cx_y + (k + 0.5) * step_c
        rv = sfloat(d["rank_biserial"], 0.0)
        xv = sx_c(rv)
        bcol = TOL["olive"] if rv >= 0.0 else TOL["teal"]
        cv.rect(min(xz_c, xv), yc - 0.5 * bh_c, max(0.8, abs(xv - xz_c)), bh_c, fill=bcol, stroke=C_INK, sw=0.48)
        draw_param_math(cv, cx_x - 5.5, yc + 2.3, str(d["param_col"]), size=7.4, anchor="end")

    return list(cv.export(out_dir / "fig_s3d_pyroptosis_kinetic_gate"))


# ══════════════════════════════════════════════════════════════════════════════
# PUBLIC ENTRYPOINT & CLI
# ══════════════════════════════════════════════════════════════════════════════
def generate_all(out_dir: Path) -> list[Path]:
    """Render all 5 global sensitivity, regime, and cell-death figures into out_dir."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    exported: list[Path] = []
    exported.extend(generate_fig_r4(out_dir))
    exported.extend(generate_fig_r5(out_dir))
    exported.extend(generate_fig_r6(out_dir))
    exported.extend(generate_fig_s3c(out_dir))
    exported.extend(generate_fig_s3d(out_dir))
    return exported


def main() -> None:
    ap = argparse.ArgumentParser(
        description="Render Section 2.3B global sensitivity, outcome regime, and phase-diagram figures (Figures 9-11, S10, S11)."
    )
    ap.add_argument(
        "--out-dir",
        type=Path,
        default=HERE / "output",
        help="Destination directory for rendered .svg, .pdf, and .png figures.",
    )
    args = ap.parse_args()
    paths = generate_all(args.out_dir)
    print(f"Generated {len(paths)} files ({len(paths) // 3} figures) in {args.out_dir}:")
    for p in paths:
        if p.suffix == ".pdf":
            print(f"  - {p.stem}.{{svg,pdf,png}}")


if __name__ == "__main__":
    main()
