#!/usr/bin/env python3
"""
Shared vector-SVG plotting primitives, statistical utilities, and standardized CSV loaders
compliant with scientific_visual_style.yaml (Newt + Paul Tol Muted).
"""

from __future__ import annotations

import csv
import math
import re
import subprocess
from html import escape
from pathlib import Path
from typing import Callable, Iterable, Sequence

# ── Visual Style Tokens (scientific_visual_style.yaml) ────────────────────────
C_BG = "#FFFFFF"
C_INK = "#555555"
C_TEXT_PRI = "#000000"
C_GRID = "#DDDDDD"
C_CLONE = "#707070"

TOL = {
    "indigo": "#332288",
    "teal": "#44AA99",
    "rose": "#CC6677",
    "green": "#117733",
    "purple": "#AA4499",
    "sand": "#DDCC77",
    "cyan": "#88CCEE",
    "wine": "#882255",
    "olive": "#999933",
}

HIGH_CONTRAST_CYCLE = [
    TOL["indigo"],
    TOL["teal"],
    TOL["rose"],
    TOL["green"],
    TOL["purple"],
    TOL["wine"],
    TOL["olive"],
]

FONT_STACK = 'Helvetica, Arial, "Nimbus Sans", "Liberation Sans", sans-serif'
FS_ANNOT = 7.65
FS_TICK = 8.10
FS_LABEL = 9.00
FS_TITLE = 10.20
FS_LETTER = 12.60

SW_GRID = 0.33
SW_TICK = 0.75
SW_AXIS = 0.9375
SW_LINE = 1.22
SW_EMPH = 1.50

SINGLE_W_PT = 249.45   # 88 mm
HALF15_W_PT = 374.17   # 132 mm
DOUBLE_W_PT = 510.24   # 180 mm

MODULE_SHORT = {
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


def to_snake_key(col: str) -> str:
    s = re.sub(r"[^A-Za-z0-9_]+", "_", col.strip())
    return re.sub(r"_+", "_", s).strip("_").lower()


class SnakeRow(dict):
    """Dictionary row supporting standardized lowercase snake_case column lookups."""

    def __getitem__(self, key: str):
        if super().__contains__(key):
            return super().__getitem__(key)
        sk = to_snake_key(key)
        if super().__contains__(sk):
            return super().__getitem__(sk)
        raise KeyError(key)

    def get(self, key: str, default=None):
        if super().__contains__(key):
            return super().__getitem__(key)
        sk = to_snake_key(key)
        if super().__contains__(sk):
            return super().__getitem__(sk)
        return default

    def __contains__(self, key: object) -> bool:
        if super().__contains__(key):
            return True
        if isinstance(key, str):
            return super().__contains__(to_snake_key(key))
        return False


# ── Safe CSV & Numeric Utilities ──────────────────────────────────────────────
def sfloat(val: object, default: float = math.nan) -> float:
    if val is None:
        return default
    if isinstance(val, (int, float)):
        return float(val)
    s = str(val).strip()
    if not s or s in ("NaN", "nan", "NA", "nothing"):
        return default
    if s == "Inf":
        return math.inf
    if s == "-Inf":
        return -math.inf
    try:
        return float(s)
    except ValueError:
        return default


def sint(val: object, default: int = 0) -> int:
    if val is None:
        return default
    s = str(val).strip()
    if not s or s in ("NaN", "nan"):
        return default
    if s.lower() == "true":
        return 1
    if s.lower() == "false":
        return 0
    try:
        return int(float(s))
    except ValueError:
        return default


def read_csv_rows(path: Path) -> list[SnakeRow]:
    if not path.is_file() or path.stat().st_size == 0:
        return []
    with path.open("r", encoding="utf-8", newline="") as f:
        return [SnakeRow(r) for r in csv.DictReader(f)]


def write_csv_rows(path: Path, fieldnames: Sequence[str], rows: Iterable[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    snake_fields = [to_snake_key(c) for c in fieldnames]
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(snake_fields)
        for r in rows:
            out_row = []
            for orig_k, sk in zip(fieldnames, snake_fields):
                v = r.get(orig_k, r.get(sk, ""))
                if isinstance(v, float):
                    if math.isnan(v):
                        out_row.append("")
                    elif math.isinf(v):
                        out_row.append("Inf" if v > 0 else "-Inf")
                    else:
                        out_row.append(f"{v:.7g}")
                else:
                    out_row.append("" if v is None else v)
            w.writerow(out_row)


# ── Descriptive & Nonparametric Statistics ────────────────────────────────────
def finite_vals(xs: Iterable[float]) -> list[float]:
    return [x for x in xs if math.isfinite(x)]


def quantile(sorted_xs: Sequence[float], q: float) -> float:
    n = len(sorted_xs)
    if n == 0:
        return math.nan
    if n == 1:
        return sorted_xs[0]
    pos = max(0.0, min(1.0, q)) * (n - 1)
    lo = int(math.floor(pos))
    hi = min(n - 1, lo + 1)
    frac = pos - lo
    return sorted_xs[lo] * (1.0 - frac) + sorted_xs[hi] * frac


def summary_stats(xs: Iterable[float]) -> dict[str, float]:
    vals = sorted(finite_vals(xs))
    n = len(vals)
    if n == 0:
        return {
            "n": 0.0, "mean": math.nan, "sd": math.nan, "sem": math.nan,
            "p05": math.nan, "q25": math.nan, "median": math.nan, "q75": math.nan, "p95": math.nan,
        }
    mu = sum(vals) / n
    var = sum((v - mu) ** 2 for v in vals) / (n - 1) if n > 1 else 0.0
    sd = math.sqrt(max(0.0, var))
    return {
        "n": float(n),
        "mean": mu,
        "sd": sd,
        "sem": sd / math.sqrt(n),
        "p05": quantile(vals, 0.05),
        "q25": quantile(vals, 0.25),
        "median": quantile(vals, 0.50),
        "q75": quantile(vals, 0.75),
        "p95": quantile(vals, 0.95),
    }


def average_ranks(xs: Sequence[float]) -> list[float]:
    """Compute 1-based tie-averaged mid-ranks centered to zero mean."""
    n = len(xs)
    if n == 0:
        return []
    order = sorted(range(n), key=lambda i: xs[i])
    ranks = [0.0] * n
    i = 0
    while i < n:
        j = i
        vi = xs[order[i]]
        while j + 1 < n and xs[order[j + 1]] == vi:
            j += 1
        mid = 0.5 * (i + j) + 1.0
        for k in range(i, j + 1):
            ranks[order[k]] = mid
        i = j + 1
    mean_r = 0.5 * (n + 1.0)
    return [r - mean_r for r in ranks]


def rank_biserial(group_pos: Sequence[float], group_neg: Sequence[float]) -> float:
    """Mann–Whitney rank-biserial correlation r_rb in [-1, +1]."""
    a = finite_vals(group_pos)
    b = finite_vals(group_neg)
    n1, n0 = len(a), len(b)
    if n1 == 0 or n0 == 0:
        return math.nan
    pooled = a + b
    n = n1 + n0
    order = sorted(range(n), key=lambda i: pooled[i])
    ranks = [0.0] * n
    i = 0
    while i < n:
        j = i
        vi = pooled[order[i]]
        while j + 1 < n and pooled[order[j + 1]] == vi:
            j += 1
        mid = 0.5 * (i + j) + 1.0
        for k in range(i, j + 1):
            ranks[order[k]] = mid
        i = j + 1
    r1 = sum(ranks[:n1])
    u1 = r1 - 0.5 * n1 * (n1 + 1.0)
    return (2.0 * u1) / (n1 * n0) - 1.0


def benjamini_hochberg(pvals: Sequence[float]) -> list[float]:
    """Benjamini–Hochberg false discovery rate (FDR) step-up adjustment."""
    m = len(pvals)
    if m == 0:
        return []
    order = sorted(range(m), key=lambda i: pvals[i])
    qvals = [1.0] * m
    running_min = 1.0
    for rank_rev in range(m - 1, -1, -1):
        idx = order[rank_rev]
        rank_1 = rank_rev + 1
        q = min(1.0, pvals[idx] * m / rank_1)
        running_min = min(running_min, q)
        qvals[idx] = running_min
    return qvals


# ── Colormaps & Vector SVG Canvas ─────────────────────────────────────────────
def hex_to_rgb(h: str) -> tuple[int, int, int]:
    h = h.lstrip("#")
    return (int(h[0:2], 16), int(h[2:4], 16), int(h[4:6], 16))


def interp_palette(stops: Sequence[tuple[float, str]], u: float) -> str:
    u = min(max(u, 0.0), 1.0)
    for i in range(len(stops) - 1):
        u0, c0 = stops[i]
        u1, c1 = stops[i + 1]
        if u <= u1 or i == len(stops) - 2:
            t = 0.0 if u1 <= u0 else (u - u0) / (u1 - u0)
            r0, g0, b0 = hex_to_rgb(c0)
            r1, g1, b1 = hex_to_rgb(c1)
            r = int(round(r0 + t * (r1 - r0)))
            g = int(round(g0 + t * (g1 - g0)))
            b = int(round(b0 + t * (b1 - b0)))
            return f"#{r:02X}{g:02X}{b:02X}"
    return stops[-1][1]


CMAP_DIV_PRCC = [
    (0.00, "#332288"),
    (0.25, "#8E84BF"),
    (0.50, "#FFFFFF"),
    (0.75, "#CC6677"),
    (1.00, "#882255"),
]

CMAP_SEQ_INDIGO = [
    (0.00, "#FFFFFF"),
    (0.25, "#EDEBF7"),
    (0.52, "#C8C1E2"),
    (0.78, "#7F74B4"),
    (1.00, "#332288"),
]

CMAP_SEQ_WINE = [
    (0.00, "#FFFFFF"),
    (0.24, "#FAF2DC"),
    (0.52, "#DDCC77"),
    (0.78, "#CC6677"),
    (1.00, "#882255"),
]


class SvgCanvas:
    """Direct physical-point vector SVG builder exporting .svg, .pdf, and 300 DPI .png."""

    def __init__(self, width_pt: float, height_pt: float) -> None:
        self.w = width_pt
        self.h = height_pt
        self.defs: list[str] = []
        self.els: list[str] = []

    def add_def(self, raw: str) -> None:
        self.defs.append(raw)

    def rect(
        self, x: float, y: float, w: float, h: float,
        fill: str = "none", stroke: str = "none", sw: float = 0.0,
        opacity: float = 1.0, rx: float = 0.0, dash: str = "",
    ) -> None:
        attrs = [f'x="{x:.2f}"', f'y="{y:.2f}"', f'width="{w:.2f}"', f'height="{h:.2f}"', f'fill="{fill}"']
        if stroke != "none" and sw > 0:
            attrs.extend([f'stroke="{stroke}"', f'stroke-width="{sw:.2f}"'])
        if opacity < 0.999:
            attrs.append(f'fill-opacity="{opacity:.3f}"')
        if rx > 0:
            attrs.append(f'rx="{rx:.2f}"')
        if dash:
            attrs.append(f'stroke-dasharray="{dash}"')
        self.els.append(f"<rect {' '.join(attrs)}/>")

    def line(
        self, x1: float, y1: float, x2: float, y2: float,
        stroke: str = C_INK, sw: float = SW_AXIS, dash: str = "", opacity: float = 1.0,
    ) -> None:
        attrs = [
            f'x1="{x1:.2f}"', f'y1="{y1:.2f}"', f'x2="{x2:.2f}"', f'y2="{y2:.2f}"',
            f'stroke="{stroke}"', f'stroke-width="{sw:.2f}"',
        ]
        if dash:
            attrs.append(f'stroke-dasharray="{dash}"')
        if opacity < 0.999:
            attrs.append(f'stroke-opacity="{opacity:.3f}"')
        self.els.append(f"<line {' '.join(attrs)}/>")

    def polyline(
        self, pts: Sequence[tuple[float, float]], stroke: str, sw: float = SW_LINE,
        dash: str = "", fill: str = "none", opacity: float = 1.0,
    ) -> None:
        if len(pts) < 2:
            return
        pstr = " ".join(f"{x:.2f},{y:.2f}" for x, y in pts)
        attrs = [
            f'points="{pstr}"', f'fill="{fill}"', f'stroke="{stroke}"', f'stroke-width="{sw:.2f}"',
            'stroke-linejoin="round"', 'stroke-linecap="round"',
        ]
        if dash:
            attrs.append(f'stroke-dasharray="{dash}"')
        if opacity < 0.999:
            attrs.append(f'stroke-opacity="{opacity:.3f}"')
        self.els.append(f"<polyline {' '.join(attrs)}/>")

    def polygon(
        self, pts: Sequence[tuple[float, float]], fill: str, opacity: float = 0.22,
        stroke: str = "none", sw: float = 0.0,
    ) -> None:
        if len(pts) < 3:
            return
        pstr = " ".join(f"{x:.2f},{y:.2f}" for x, y in pts)
        attrs = [f'points="{pstr}"', f'fill="{fill}"', f'fill-opacity="{opacity:.3f}"']
        if stroke != "none" and sw > 0:
            attrs.extend([f'stroke="{stroke}"', f'stroke-width="{sw:.2f}"'])
        else:
            attrs.append('stroke="none"')
        self.els.append(f"<polygon {' '.join(attrs)}/>")

    def marker(
        self, cx: float, cy: float, r: float, shape: str = "circle",
        fill: str = TOL["indigo"], stroke: str = C_INK, sw: float = 0.65, opacity: float = 1.0,
    ) -> None:
        op_attr = f' fill-opacity="{opacity:.3f}"' if opacity < 0.999 else ""
        st_attr = f' stroke="{stroke}" stroke-width="{sw:.2f}"' if stroke != "none" and sw > 0 else ' stroke="none"'
        if shape == "square":
            self.els.append(
                f'<rect x="{cx - r:.2f}" y="{cy - r:.2f}" width="{2 * r:.2f}" height="{2 * r:.2f}" '
                f'fill="{fill}"{op_attr}{st_attr}/>'
            )
        elif shape == "triangle":
            pts = [(cx, cy - 1.18 * r), (cx - 1.08 * r, cy + 0.90 * r), (cx + 1.08 * r, cy + 0.90 * r)]
            pstr = " ".join(f"{x:.2f},{y:.2f}" for x, y in pts)
            self.els.append(f'<polygon points="{pstr}" fill="{fill}"{op_attr}{st_attr}/>')
        elif shape == "diamond":
            pts = [(cx, cy - 1.25 * r), (cx + 1.15 * r, cy), (cx, cy + 1.25 * r), (cx - 1.15 * r, cy)]
            pstr = " ".join(f"{x:.2f},{y:.2f}" for x, y in pts)
            self.els.append(f'<polygon points="{pstr}" fill="{fill}"{op_attr}{st_attr}/>')
        elif shape == "hexagon":
            pts = [
                (cx + 1.22 * r * math.cos(k * math.pi / 3.0 - math.pi / 6.0),
                 cy + 1.22 * r * math.sin(k * math.pi / 3.0 - math.pi / 6.0))
                for k in range(6)
            ]
            pstr = " ".join(f"{x:.2f},{y:.2f}" for x, y in pts)
            self.els.append(f'<polygon points="{pstr}" fill="{fill}"{op_attr}{st_attr}/>')
        elif shape == "star":
            pts = []
            for k in range(10):
                ang = -0.5 * math.pi + k * (math.pi / 5.0)
                rad = 1.45 * r if k % 2 == 0 else 0.62 * r
                pts.append((cx + rad * math.cos(ang), cy + rad * math.sin(ang)))
            pstr = " ".join(f"{x:.2f},{y:.2f}" for x, y in pts)
            self.els.append(f'<polygon points="{pstr}" fill="{fill}"{op_attr}{st_attr}/>')
        else:
            self.els.append(
                f'<circle cx="{cx:.2f}" cy="{cy:.2f}" r="{r:.2f}" fill="{fill}"{op_attr}{st_attr}/>'
            )

    def text(
        self, x: float, y: float, txt: str, size: float = FS_LABEL,
        fill: str = C_TEXT_PRI, anchor: str = "start", weight: str = "normal",
        rotate: float = 0.0, italic: bool = False,
    ) -> None:
        attrs = [
            f'x="{x:.2f}"', f'y="{y:.2f}"', f'font-family=\'{FONT_STACK}\'',
            f'font-size="{size:.2f}"', f'fill="{fill}"', f'text-anchor="{anchor}"',
            'style="font-variant-numeric: tabular-nums;"',
        ]
        if weight != "normal":
            attrs.append(f'font-weight="{weight}"')
        if italic:
            attrs.append('font-style="italic"')
        if abs(rotate) > 1e-3:
            attrs.append(f'transform="rotate({rotate:.1f} {x:.2f} {y:.2f})"')
        self.els.append(f"<text {' '.join(attrs)}>{escape(txt)}</text>")

    def panel_header(self, x: float, y: float, letter: str, title: str, letter_dx: float = -24.0) -> None:
        if letter:
            self.text(x + letter_dx, y, letter, size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
        self.text(x, y - 0.5, title, size=FS_TITLE, fill=C_TEXT_PRI, weight="bold")

    def axes_2d(
        self, x0: float, y0: float, w: float, h: float,
        xlim: tuple[float, float], ylim: tuple[float, float],
        xticks: Sequence[tuple[float, str]], yticks: Sequence[tuple[float, str]],
        xlabel: str = "", ylabel: str = "",
        boxed: bool = False, xgrid: bool = True, ygrid: bool = True,
        ylabel_offset: float = 32.0, xlabel_offset: float = 24.0,
    ) -> tuple[Callable[[float], float], Callable[[float], float]]:
        xa, xb = xlim
        ya, yb = ylim

        def sx(v: float) -> float:
            return x0 + (v - xa) / max(xb - xa, 1e-30) * w

        def sy(v: float) -> float:
            return y0 + h - (v - ya) / max(yb - ya, 1e-30) * h

        self.rect(x0, y0, w, h, fill=C_BG)
        if xgrid:
            for xv, _ in xticks:
                if xa <= xv <= xb:
                    px = sx(xv)
                    self.line(px, y0, px, y0 + h, stroke=C_GRID, sw=SW_GRID)
        if ygrid:
            for yv, _ in yticks:
                if ya <= yv <= yb:
                    py = sy(yv)
                    self.line(x0, py, x0 + w, py, stroke=C_GRID, sw=SW_GRID)

        if boxed:
            self.rect(x0, y0, w, h, fill="none", stroke=C_INK, sw=SW_AXIS)
        else:
            self.line(x0, y0 + h, x0 + w, y0 + h, stroke=C_INK, sw=SW_AXIS)
            self.line(x0, y0, x0, y0 + h, stroke=C_INK, sw=SW_AXIS)

        for xv, xlbl in xticks:
            if xa - 1e-9 <= xv <= xb + 1e-9:
                px = sx(xv)
                self.line(px, y0 + h, px, y0 + h + 3.4, stroke=C_INK, sw=SW_TICK)
                if xlbl:
                    self.text(px, y0 + h + 12.2, xlbl, size=FS_TICK, fill=C_INK, anchor="middle")

        for yv, ylbl in yticks:
            if ya - 1e-9 <= yv <= yb + 1e-9:
                py = sy(yv)
                self.line(x0 - 3.4, py, x0, py, stroke=C_INK, sw=SW_TICK)
                if ylbl:
                    self.text(x0 - 5.6, py + 2.8, ylbl, size=FS_TICK, fill=C_INK, anchor="end")

        if xlabel:
            self.text(x0 + 0.5 * w, y0 + h + xlabel_offset, xlabel, size=FS_LABEL, fill=C_TEXT_PRI, anchor="middle", weight="bold")
        if ylabel:
            self.text(x0 - ylabel_offset, y0 + 0.5 * h, ylabel, size=FS_LABEL, fill=C_TEXT_PRI, anchor="middle", rotate=-90.0, weight="bold")
        return sx, sy

    def right_axis(
        self, x_right: float, y0: float, h: float,
        ylim: tuple[float, float], yticks: Sequence[tuple[float, str]],
        ylabel: str = "", color: str = TOL["indigo"], ylabel_offset: float = 28.0,
    ) -> Callable[[float], float]:
        ya, yb = ylim

        def sy_r(v: float) -> float:
            return y0 + h - (v - ya) / max(yb - ya, 1e-30) * h

        self.line(x_right, y0, x_right, y0 + h, stroke=color, sw=SW_AXIS)
        for yv, ylbl in yticks:
            if ya - 1e-9 <= yv <= yb + 1e-9:
                py = sy_r(yv)
                self.line(x_right, py, x_right + 3.2, py, stroke=color, sw=SW_TICK)
                if ylbl:
                    self.text(x_right + 5.0, py + 2.8, ylbl, size=FS_TICK, fill=color, anchor="start")
        if ylabel:
            self.text(x_right + ylabel_offset, y0 + 0.5 * h, ylabel, size=FS_LABEL, fill=color, anchor="middle", rotate=-90.0)
        return sy_r

    def colorbar_v(
        self, x: float, y: float, w: float, h: float,
        stops: Sequence[tuple[float, str]], ticks: Sequence[tuple[float, str]],
        title: str, title_offset: float = 24.0, n_seg: int = 48,
    ) -> None:
        seg_h = h / n_seg
        for k_s in range(n_seg):
            u_s = (k_s + 0.5) / n_seg
            self.rect(x, y + h - (k_s + 1) * seg_h, w, seg_h + 0.35, fill=interp_palette(stops, u_s))
        self.rect(x, y, w, h, fill="none", stroke=C_INK, sw=SW_TICK)
        for u_t, lbl in ticks:
            yc = y + h - min(1.0, max(0.0, u_t)) * h
            self.line(x + w, yc, x + w + 2.5, yc, stroke=C_INK, sw=SW_TICK)
            self.text(x + w + 4.2, yc + 2.5, lbl, size=6.8, fill=C_INK, anchor="start")
        if title:
            self.text(x + w + title_offset, y + 0.5 * h, title, size=FS_ANNOT, fill=C_TEXT_PRI, anchor="middle", rotate=-90.0)

    def colorbar_h(
        self, x: float, y: float, w: float, h: float,
        stops: Sequence[tuple[float, str]], ticks: Sequence[tuple[float, str]],
        title: str, n_seg: int = 64,
    ) -> None:
        seg_w = w / n_seg
        for i in range(n_seg):
            u = (i + 0.5) / n_seg
            col = interp_palette(stops, u)
            self.rect(x + i * seg_w, y, seg_w + 0.35, h, fill=col)
        self.rect(x, y, w, h, fill="none", stroke=C_INK, sw=SW_TICK)
        for u, lbl in ticks:
            px = x + u * w
            self.line(px, y + h, px, y + h + 2.8, stroke=C_INK, sw=SW_TICK)
            self.text(px, y + h + 10.6, lbl, size=FS_ANNOT, fill=C_INK, anchor="middle")
        self.text(x + 0.5 * w, y - 3.6, title, size=FS_ANNOT, fill=C_TEXT_PRI, anchor="middle", weight="bold")

    def export(self, out_stem: Path) -> tuple[Path, Path, Path]:
        out_stem.parent.mkdir(parents=True, exist_ok=True)
        svg_path = out_stem.with_suffix(".svg")
        pdf_path = out_stem.with_suffix(".pdf")
        png_path = out_stem.with_suffix(".png")

        defs_block = f"<defs>{''.join(self.defs)}</defs>" if self.defs else ""
        doc = (
            f'<?xml version="1.0" encoding="UTF-8"?>\n'
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{self.w:.2f}pt" height="{self.h:.2f}pt" '
            f'viewBox="0 0 {self.w:.2f} {self.h:.2f}">\n'
            f'{defs_block}\n'
            f'<rect x="0" y="0" width="{self.w:.2f}" height="{self.h:.2f}" fill="{C_BG}"/>\n'
            + "\n".join(self.els)
            + "\n</svg>\n"
        )
        svg_path.write_text(doc, encoding="utf-8")
        subprocess.run(["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)], check=True)
        subprocess.run(
            ["rsvg-convert", "-d", "300", "-p", "300", "-b", "white", "-f", "png", "-o", str(png_path), str(svg_path)],
            check=True,
        )
        return svg_path, pdf_path, png_path
