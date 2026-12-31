#!/usr/bin/env python3
"""
Standalone generator for model parameterization, calibration, validation, and numerical
schedule figures (Main Figures 6–7; Supplementary Figures S1–S4, S7).

Outputs into `--out-dir`:
  - Main Fig. 6:  fig_r2b_evidence_grounding.{svg,pdf,png}
  - Main Fig. 7:  fig_v1_validation_windows.{svg,pdf,png}
  - Supp Fig. S1: fig_s1_macrostep_schedule.{svg,pdf,png}
  - Supp Fig. S2: fig_s2_evidence_database_schema.{drawio,svg,pdf,png}
  - Supp Fig. S3: fig_s2b_evidence_coverage_atlas.{svg,pdf,png}
  - Supp Fig. S4: fig_s3_calibration_pipeline.{svg,pdf,png}
  - Supp Fig. S7: fig_v2_calibration_windows.{svg,pdf,png}
"""

from __future__ import annotations

import argparse
import html
import math
import re
import shutil
import sqlite3
import subprocess
import sys
import xml.etree.ElementTree as ET
from dataclasses import dataclass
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
    DOUBLE_W_PT,
    FONT_STACK,
    FS_LETTER,
    TOL,
    SvgCanvas,
    read_csv_rows,
    sfloat,
)

DB_PATH = RELEASE_ROOT / "data" / "evidence" / "evidence.sqlite"
OBS_CSV = RELEASE_ROOT / "results" / "02_calibration_and_validation" / "calibration_and_validation_observables.csv"
STAGE1_SCREEN_CSV = RELEASE_ROOT / "results" / "02_calibration_and_validation" / "calibration_perturbation_screening_83params.csv"


# ==============================================================================
# Shared SVG Export Helper (for custom multi-element SVG layouts)
# ==============================================================================
def _export_raw_svg(svg_doc: str, out_dir: Path, stem: str) -> list[Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    svg_path = out_dir / f"{stem}.svg"
    pdf_path = out_dir / f"{stem}.pdf"
    png_path = out_dir / f"{stem}.png"
    svg_path.write_text(svg_doc, encoding="utf-8")
    subprocess.run(["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)], check=True)
    subprocess.run(
        ["rsvg-convert", "-d", "300", "-p", "300", "-b", "white", "-f", "png", "-o", str(png_path), str(svg_path)],
        check=True,
    )
    return [svg_path, pdf_path, png_path]


def _arrow_head(
    cv: SvgCanvas, x: float, y: float, direction: str, sz: float = 4.0, fill: str = C_TEXT_PRI
) -> None:
    if direction == "right":
        pts = [(x, y), (x - sz, y - 0.56 * sz), (x - sz, y + 0.56 * sz)]
    elif direction == "left":
        pts = [(x, y), (x + sz, y - 0.56 * sz), (x + sz, y + 0.56 * sz)]
    elif direction == "down":
        pts = [(x, y), (x - 0.56 * sz, y - sz), (x + 0.56 * sz, y - sz)]
    else:
        pts = [(x, y), (x - 0.56 * sz, y + sz), (x + 0.56 * sz, y + sz)]
    cv.polygon(pts, fill=fill, opacity=1.0, stroke="none")


def _math_text(
    cv: SvgCanvas,
    x: float,
    y: float,
    raw_inner_svg: str,
    size: float = 7.0,
    fill: str = C_TEXT_PRI,
    weight: str = "normal",
    anchor: str = "start",
) -> None:
    wt = f' font-weight="{weight}"' if weight != "normal" else ""
    cv.els.append(
        f'<text x="{x:.2f}" y="{y:.2f}" font-family=\'{FONT_STACK}\' font-size="{size:.2f}" '
        f'fill="{fill}" text-anchor="{anchor}"{wt}>{raw_inner_svg}</text>'
    )


# ==============================================================================
# 1. Main Fig. 6 & Supp Fig. S3: Database Grounding and Evidence Coverage Atlas
# ==============================================================================
DB_MODULE_LABELS = {
    "macrophage": "Macrophages",
    "mechanics": "Cell mechanics",
    "epithelium": "Epithelium",
    "nk": "NK cells",
    "neutrophil": "Neutrophils",
    "extracellular": "Extracellular transport",
    "apoptosis": "Apoptosis",
    "signaling": "IFN / STING signaling",
    "pyroptosis": "Pyroptosis",
    "virus": "Viral replication",
    "tnf_nfkb": "TNFR1 / NF-κB",
    "necroptosis": "Necroptosis",
    "caspase_switch": "Caspase-8 switch",
    "stress": "Cellular stress",
}

TISSUE_MODULES = ["macrophage", "mechanics", "epithelium", "nk", "neutrophil", "extracellular"]
INTRA_MODULES = [
    "apoptosis",
    "signaling",
    "pyroptosis",
    "virus",
    "tnf_nfkb",
    "necroptosis",
    "caspase_switch",
    "stress",
]


def _esc(s: str) -> str:
    return html.escape(str(s), quote=True)


def _db_svg_header(w: float, h: float) -> list[str]:
    return [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}pt" height="{h}pt" viewBox="0 0 {w} {h}">',
        f'<rect x="0" y="0" width="{w}" height="{h}" fill="{C_BG}"/>',
        f'<g font-family=\'{FONT_STACK}\' fill="{C_INK}">',
    ]


def _db_text_el(
    x: float,
    y: float,
    txt: str,
    size: float = 9.0,
    weight: int = 400,
    anchor: str = "start",
    fill: str = C_INK,
    italic: bool = False,
) -> str:
    st = ' font-style="italic"' if italic else ""
    return (
        f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size:.2f}" font-weight="{weight}" '
        f'text-anchor="{anchor}" fill="{fill}"{st}>{_esc(txt)}</text>'
    )


def render_fig_r2b_evidence_grounding(conn: sqlite3.Connection, out_dir: Path) -> list[Path]:
    """Main Figure 6: Fixed vs calibrated parameters and experimental provenance by module."""
    cur = conn.cursor()

    param_stats: dict[str, tuple[int, int, int, int]] = {}
    for mod, d_cnt, der_cnt, cal_cnt, tot in cur.execute(
        """
        SELECT module,
               SUM(CASE WHEN value_source='direct' THEN 1 ELSE 0 END),
               SUM(CASE WHEN value_source='derived' THEN 1 ELSE 0 END),
               SUM(CASE WHEN value_source='calibrated' THEN 1 ELSE 0 END),
               COUNT(*)
        FROM model_targets
        WHERE target_type='parameter'
        GROUP BY module
        """
    ):
        param_stats[mod] = (d_cnt, der_cnt, cal_cnt, tot)

    prov_stats: dict[str, tuple[int, int, int, int, int]] = {}
    for mod in TISSUE_MODULES + INTRA_MODULES:
        rows = cur.execute(
            """
            SELECT bs.organism, bs.system_class, COUNT(*)
            FROM target_evidence te
            JOIN model_targets mt ON te.target_id = mt.target_id
            JOIN evidence e ON te.evidence_id = e.evidence_id
            JOIN biological_systems bs ON e.system_id = bs.system_id
            WHERE mt.module = ?
            GROUP BY bs.organism, bs.system_class
            """,
            (mod,),
        ).fetchall()
        h_int = 0
        h_lr = 0
        oth = 0
        mus = 0
        for org, scls, cnt in rows:
            if org == "Homo sapiens":
                if scls in ("clinical", "ex_vivo_tissue", "primary_ali", "primary_cells"):
                    h_int += cnt
                else:
                    h_lr += cnt
            elif org == "Mus musculus":
                mus += cnt
            else:
                oth += cnt
        tot = h_int + h_lr + oth + mus
        prov_stats[mod] = (h_int, h_lr, oth, mus, tot)

    tis_sorted = sorted(
        TISSUE_MODULES,
        key=lambda m: (param_stats[m][0] + param_stats[m][1]) / param_stats[m][3],
        reverse=True,
    )
    int_sorted = sorted(
        INTRA_MODULES,
        key=lambda m: (param_stats[m][0] + param_stats[m][1]) / param_stats[m][3],
        reverse=True,
    )
    ordered_mods = tis_sorted + int_sorted

    w_pt, h_pt = 740.0, 356.0
    out = _db_svg_header(w_pt, h_pt)

    ax_a0, ax_w = 142.0, 196.0
    ax_b0, ax_bw = 432.0, 196.0

    out.append(_db_text_el(14, 19, "A", size=12.6, weight=700, fill=C_TEXT_PRI))
    out.append(
        _db_text_el(
            ax_a0 + ax_w / 2.0,
            19,
            "Fixed and calibrated parameters",
            size=10.4,
            weight=600,
            anchor="middle",
            fill=C_TEXT_PRI,
        )
    )
    out.append(_db_text_el(404, 19, "B", size=12.6, weight=700, fill=C_TEXT_PRI))
    out.append(
        _db_text_el(
            ax_b0 + ax_bw / 2.0,
            19,
            "Experimental data sources",
            size=10.4,
            weight=600,
            anchor="middle",
            fill=C_TEXT_PRI,
        )
    )

    col_a = (TOL["indigo"], TOL["cyan"], TOL["rose"])
    col_b = (TOL["indigo"], TOL["cyan"], TOL["rose"], TOL["wine"])

    y_top = 44.0
    row_h = 15.2
    bar_h = 10.2
    gap_between_groups = 24.0
    y_grp1_bot = y_top + 6 * row_h - 2.0
    y_grp2_top = y_top + 6 * row_h + gap_between_groups
    y_bot = y_top + 14 * row_h + gap_between_groups

    for ax0, bw in ((ax_a0, ax_w), (ax_b0, ax_bw)):
        for pct in (0, 25, 50, 75, 100):
            gx = ax0 + bw * (pct / 100.0)
            sw = 0.94 if pct in (0, 100) else 0.45
            col = C_INK if pct == 0 else C_GRID
            out.append(
                f'<line x1="{gx:.2f}" y1="{y_top - 2:.2f}" x2="{gx:.2f}" y2="{y_grp1_bot:.2f}" '
                f'stroke="{col}" stroke-width="{sw}"/>'
            )
            out.append(
                f'<line x1="{gx:.2f}" y1="{y_grp2_top - 2:.2f}" x2="{gx:.2f}" y2="{y_bot:.2f}" '
                f'stroke="{col}" stroke-width="{sw}"/>'
            )
            out.append(_db_text_el(gx, y_bot + 11.5, f"{pct}%", size=8.0, anchor="middle", fill=C_INK))

    out.append(
        _db_text_el(
            ax_a0 + ax_w / 2, y_bot + 25.0, "Module parameters (%)", size=8.8, weight=600, anchor="middle", fill=C_TEXT_PRI
        )
    )
    out.append(
        _db_text_el(
            ax_b0 + ax_bw / 2, y_bot + 25.0, "Supporting records (%)", size=8.8, weight=600, anchor="middle", fill=C_TEXT_PRI
        )
    )
    out.append(_db_text_el(ax_a0 + ax_w + 6, y_top - 5.0, "Fixed / Total", size=7.9, weight=600, fill=C_TEXT_PRI))
    out.append(_db_text_el(ax_b0 + ax_bw + 6, y_top - 5.0, "Human (n)", size=7.9, weight=600, fill=C_TEXT_PRI))

    div_y = y_grp1_bot + 6.5
    out.append(
        f'<line x1="18" y1="{div_y:.2f}" x2="726" y2="{div_y:.2f}" '
        f'stroke="{C_INK}" stroke-width="0.7" stroke-dasharray="3,2.5"/>'
    )
    out.append(_db_text_el(18, y_top - 5.5, "Tissue-level modules", size=8.2, weight=600, fill=C_TEXT_PRI))
    out.append(_db_text_el(18, div_y + 12.0, "Intracellular ODE modules", size=8.2, weight=600, fill=C_TEXT_PRI))

    for idx, mod in enumerate(ordered_mods):
        ry = y_top + idx * row_h + (gap_between_groups if idx >= 6 else 0.0)
        by = ry + 1.5
        ty = by + 8.0

        out.append(_db_text_el(ax_a0 - 6.0, ty, DB_MODULE_LABELS[mod], size=8.3, anchor="end", fill=C_TEXT_PRI))

        d_cnt, der_cnt, cal_cnt, tot_p = param_stats[mod]
        cx = ax_a0
        for cnt, col in ((d_cnt, col_a[0]), (der_cnt, col_a[1]), (cal_cnt, col_a[2])):
            if cnt > 0:
                w_seg = ax_w * (cnt / tot_p)
                out.append(f'<rect x="{cx:.2f}" y="{by:.2f}" width="{w_seg:.2f}" height="{bar_h:.2f}" fill="{col}"/>')
                cx += w_seg
        out.append(
            f'<rect x="{ax_a0:.2f}" y="{by:.2f}" width="{ax_w:.2f}" height="{bar_h:.2f}" '
            f'fill="none" stroke="{C_INK}" stroke-width="0.55"/>'
        )
        fix_cnt = d_cnt + der_cnt
        fix_pct = round(100.0 * fix_cnt / tot_p)
        out.append(_db_text_el(ax_a0 + ax_w + 6.0, ty, f"{fix_cnt}/{tot_p} ({fix_pct}%)", size=7.9, fill=C_INK))

        h_int, h_lr, oth, mus, tot_l = prov_stats[mod]
        cx = ax_b0
        for cnt, col in ((h_int, col_b[0]), (h_lr, col_b[1]), (oth, col_b[2]), (mus, col_b[3])):
            if cnt > 0:
                w_seg = ax_bw * (cnt / tot_l)
                out.append(f'<rect x="{cx:.2f}" y="{by:.2f}" width="{w_seg:.2f}" height="{bar_h:.2f}" fill="{col}"/>')
                cx += w_seg
        out.append(
            f'<rect x="{ax_b0:.2f}" y="{by:.2f}" width="{ax_bw:.2f}" height="{bar_h:.2f}" '
            f'fill="none" stroke="{C_INK}" stroke-width="0.55"/>'
        )
        hum_pct = round(100.0 * (h_int + h_lr) / tot_l)
        out.append(_db_text_el(ax_b0 + ax_bw + 6.0, ty, f"{hum_pct}% ({tot_l})", size=7.9, fill=C_INK))

    out.append(
        f'<line x1="{ax_a0:.2f}" y1="{y_bot:.2f}" x2="{ax_a0 + ax_w:.2f}" y2="{y_bot:.2f}" '
        f'stroke="{C_INK}" stroke-width="0.94"/>'
    )
    out.append(
        f'<line x1="{ax_b0:.2f}" y1="{y_bot:.2f}" x2="{ax_b0 + ax_bw:.2f}" y2="{y_bot:.2f}" '
        f'stroke="{C_INK}" stroke-width="0.94"/>'
    )

    leg_y1 = y_bot + 36.5
    leg_y2 = leg_y1 + 14.0

    leg_a = [
        (col_a[0], "Direct", ax_a0 + 8.0),
        (col_a[1], "Derived", ax_a0 + 70.0),
        (col_a[2], "Calibrated", ax_a0 + 138.0),
    ]
    for col, lbl, lx in leg_a:
        out.append(
            f'<rect x="{lx:.1f}" y="{leg_y1:.1f}" width="8.5" height="8.5" rx="1.0" '
            f'fill="{col}" stroke="{C_INK}" stroke-width="0.5"/>'
        )
        out.append(_db_text_el(lx + 11.5, leg_y1 + 7.5, lbl, size=8.2, fill=C_TEXT_PRI))

    leg_b = [
        (col_b[0], "Human clinical / primary", ax_b0 - 4.0, leg_y1),
        (col_b[1], "Human cell line / recombinant", ax_b0 + 118.0, leg_y1),
        (col_b[2], "Other / biophysical", ax_b0 - 4.0, leg_y2),
        (col_b[3], "Mouse", ax_b0 + 118.0, leg_y2),
    ]
    for col, lbl, lx_b, ly_b in leg_b:
        out.append(
            f'<rect x="{lx_b:.1f}" y="{ly_b:.1f}" width="8.5" height="8.5" rx="1.0" '
            f'fill="{col}" stroke="{C_INK}" stroke-width="0.5"/>'
        )
        out.append(_db_text_el(lx_b + 11.5, ly_b + 7.5, lbl, size=8.1, fill=C_TEXT_PRI))

    out.append("</g></svg>")
    return _export_raw_svg("\n".join(out) + "\n", out_dir, "fig_r2b_evidence_grounding")


def render_fig_s2b_evidence_coverage_atlas(conn: sqlite3.Connection, out_dir: Path) -> list[Path]:
    """Supplementary Figure S3: Curated source timeline, roles, assays, and replication depth."""
    cur = conn.cursor()
    w_pt, h_pt = 740.0, 552.0
    out = _db_svg_header(w_pt, h_pt)

    # Panel A: Publication timeline of curated sources
    ax_x, ax_y, ax_w, ax_h = 50.0, 38.0, 290.0, 172.0
    out.append(_db_text_el(14, 18, "A", size=12.6, weight=600, fill=C_TEXT_PRI))
    out.append(
        _db_text_el(
            ax_x + ax_w / 2,
            18,
            "Publication timeline of curated sources",
            size=10.2,
            weight=600,
            anchor="middle",
            fill=C_TEXT_PRI,
        )
    )

    bins = [
        ("<1990", 0, 1989),
        ("90–94", 1990, 1994),
        ("95–99", 1995, 1999),
        ("00–04", 2000, 2004),
        ("05–09", 2005, 2009),
        ("10–14", 2010, 2014),
        ("15–19", 2015, 2019),
        ("20–26", 2020, 2030),
    ]
    bin_counts: list[tuple[str, int, int]] = []
    for lbl, y0, y1 in bins:
        rows = cur.execute(
            """
            SELECT REPLACE(lower(title), '\u2010', '-') LIKE '%sars-cov-2%'
                   OR lower(title) LIKE '%covid%'
                   OR lower(title) LIKE '%coronavirus%' AS is_cov,
                   COUNT(*)
            FROM sources
            WHERE year BETWEEN ? AND ?
            GROUP BY is_cov
            """,
            (y0, y1),
        ).fetchall()
        n_host, n_cov = 0, 0
        for is_cov, c in rows:
            if is_cov:
                n_cov += c
            else:
                n_host += c
        bin_counts.append((lbl, n_host, n_cov))

    ymax_a = 180.0
    for yv in (0, 45, 90, 135, 180):
        gy = ax_y + ax_h - ax_h * (yv / ymax_a)
        out.append(
            f'<line x1="{ax_x:.2f}" y1="{gy:.2f}" x2="{ax_x + ax_w:.2f}" y2="{gy:.2f}" '
            f'stroke="{C_GRID if yv > 0 else C_INK}" stroke-width="{0.45 if yv > 0 else 0.94}"/>'
        )
        out.append(_db_text_el(ax_x - 5.5, gy + 3.0, str(yv), size=8.0, anchor="end", fill=C_TEXT_PRI))
    out.append(
        f'<line x1="{ax_x:.2f}" y1="{ax_y:.2f}" x2="{ax_x:.2f}" y2="{ax_y + ax_h:.2f}" '
        f'stroke="{C_INK}" stroke-width="0.94"/>'
    )
    out.append(
        f'<text x="16" y="{ax_y + ax_h / 2:.1f}" font-size="8.8" font-weight="600" text-anchor="middle" '
        f'fill="{C_TEXT_PRI}" transform="rotate(-90 16 {ax_y + ax_h / 2:.1f})">Peer-reviewed studies</text>'
    )

    slot_w = ax_w / len(bin_counts)
    bw_a = slot_w * 0.66
    for i, (lbl, n_host, n_cov) in enumerate(bin_counts):
        bx = ax_x + i * slot_w + (slot_w - bw_a) / 2
        h_host = ax_h * (n_host / ymax_a)
        h_cov = ax_h * (n_cov / ymax_a)
        y_host = ax_y + ax_h - h_host
        y_cov = y_host - h_cov
        if n_host > 0:
            out.append(
                f'<rect x="{bx:.2f}" y="{y_host:.2f}" width="{bw_a:.2f}" height="{h_host:.2f}" '
                f'fill="{TOL["indigo"]}" stroke="{C_INK}" stroke-width="0.45"/>'
            )
        if n_cov > 0:
            out.append(
                f'<rect x="{bx:.2f}" y="{y_cov:.2f}" width="{bw_a:.2f}" height="{h_cov:.2f}" '
                f'fill="{TOL["wine"]}" stroke="{C_INK}" stroke-width="0.45"/>'
            )
        tot_b = n_host + n_cov
        out.append(_db_text_el(bx + bw_a / 2, y_cov - 3.5, str(tot_b), size=7.7, anchor="middle", fill=C_TEXT_PRI))
        out.append(_db_text_el(bx + bw_a / 2, ax_y + ax_h + 12.0, lbl, size=7.8, anchor="middle", fill=C_TEXT_PRI))
    out.append(
        _db_text_el(
            ax_x + ax_w / 2, ax_y + ax_h + 25.0, "Publication period", size=8.8, weight=600, anchor="middle", fill=C_TEXT_PRI
        )
    )

    leg_a_y = ax_y + ax_h + 36.5
    for lx, col, lbl in (
        (84.0, TOL["indigo"], "Host and cellular biology"),
        (216.0, TOL["wine"], "SARS-CoV-2 studies"),
    ):
        out.append(
            f'<rect x="{lx:.1f}" y="{leg_a_y:.1f}" width="8.5" height="8.5" rx="1.0" '
            f'fill="{col}" stroke="{C_INK}" stroke-width="0.5"/>'
        )
        out.append(_db_text_el(lx + 11.5, leg_a_y + 7.5, lbl, size=8.0, fill=C_TEXT_PRI))

    # Panel B: Evidence roles across all 14 model modules
    bx0, by0, bw0 = 492.0, 36.0, 200.0
    out.append(_db_text_el(374, 18, "B", size=12.6, weight=600, fill=C_TEXT_PRI))
    out.append(_db_text_el(572.0, 18, "Evidence roles by module", size=10.2, weight=600, anchor="middle", fill=C_TEXT_PRI))

    role_rows = cur.execute(
        """
        SELECT mt.module,
               SUM(CASE WHEN te.role = 'direct_parameterization' THEN 1 ELSE 0 END) AS n_dp,
               SUM(CASE WHEN te.role = 'indirect_parameterization' THEN 1 ELSE 0 END) AS n_ip,
               SUM(CASE WHEN te.role = 'calibration_constraint' THEN 1 ELSE 0 END) AS n_cc,
               SUM(CASE WHEN te.role = 'validation' THEN 1 ELSE 0 END) AS n_val,
               COUNT(*) AS n_tot
        FROM target_evidence te
        JOIN model_targets mt ON te.target_id = mt.target_id
        GROUP BY mt.module
        ORDER BY n_tot DESC, mt.module ASC
        """
    ).fetchall()

    r_step = 12.4
    bh_b = 8.4
    by_end = by0 + len(role_rows) * r_step
    xmax_b = 150.0
    for xv in (0, 50, 100, 150):
        gx = bx0 + bw0 * (xv / xmax_b)
        out.append(
            f'<line x1="{gx:.2f}" y1="{by0 - 2:.2f}" x2="{gx:.2f}" y2="{by_end:.2f}" '
            f'stroke="{C_GRID if xv > 0 else C_INK}" stroke-width="{0.45 if xv > 0 else 0.94}"/>'
        )
        out.append(_db_text_el(gx, by_end + 11.5, str(xv), size=7.8, anchor="middle", fill=C_TEXT_PRI))

    role_cols = (TOL["indigo"], TOL["cyan"], TOL["rose"], TOL["green"])
    for i, (mod, n_dp, n_ip, n_cc, n_val, n_tot) in enumerate(role_rows):
        ry = by0 + i * r_step + 1.6
        out.append(_db_text_el(bx0 - 6.0, ry + 6.9, DB_MODULE_LABELS[mod], size=7.9, anchor="end", fill=C_TEXT_PRI))
        cur_x = bx0
        for val, col in zip((n_dp, n_ip, n_cc, n_val), role_cols):
            if val > 0:
                ws = bw0 * (val / xmax_b)
                out.append(f'<rect x="{cur_x:.2f}" y="{ry:.2f}" width="{ws:.2f}" height="{bh_b:.2f}" fill="{col}"/>')
                cur_x += ws
        out.append(
            f'<rect x="{bx0:.2f}" y="{ry:.2f}" width="{bw0 * (n_tot / xmax_b):.2f}" height="{bh_b:.2f}" '
            f'fill="none" stroke="{C_INK}" stroke-width="0.48"/>'
        )
        out.append(_db_text_el(cur_x + 4.5, ry + 6.9, str(n_tot), size=7.6, fill=C_TEXT_PRI))

    out.append(
        f'<line x1="{bx0:.2f}" y1="{by_end:.2f}" x2="{bx0 + bw0:.2f}" y2="{by_end:.2f}" '
        f'stroke="{C_INK}" stroke-width="0.94"/>'
    )
    out.append(
        _db_text_el(bx0 + bw0 / 2, by_end + 24.5, "Target–evidence links", size=8.8, weight=600, anchor="middle", fill=C_TEXT_PRI)
    )

    leg_b_y1 = by_end + 35.5
    leg_b_y2 = leg_b_y1 + 13.0
    for lx, ly, col, lbl in (
        (466.0, leg_b_y1, role_cols[0], "Direct parameterization"),
        (594.0, leg_b_y1, role_cols[1], "Indirect parameterization"),
        (466.0, leg_b_y2, role_cols[2], "Calibration constraint"),
        (594.0, leg_b_y2, role_cols[3], "Validation"),
    ):
        out.append(
            f'<rect x="{lx:.1f}" y="{ly:.1f}" width="8.5" height="8.5" rx="1.0" '
            f'fill="{col}" stroke="{C_INK}" stroke-width="0.5"/>'
        )
        out.append(_db_text_el(lx + 11.5, ly + 7.5, lbl, size=7.9, fill=C_TEXT_PRI))

    # Panel C: Experimental assay modalities x value origin
    cx0, cy0, cw0 = 148.0, 316.0, 178.0
    out.append(_db_text_el(14, 298, "C", size=12.6, weight=600, fill=C_TEXT_PRI))
    out.append(
        _db_text_el(194.0, 298, "Assay modalities and value provenance", size=10.2, weight=600, anchor="middle", fill=C_TEXT_PRI)
    )

    assay_labels = {
        "imaging": "Live and tissue imaging",
        "biochemistry": "Biochemistry and kinetics",
        "biophysics": "Biophysics and rheology",
        "omics": "Quantitative omics",
        "immunoassay": "Cytokine immunoassays",
        "cellular": "Cellular functional",
        "other_exp": "Molecular, virology, other",
        "computational": "Kinetic model fits",
    }
    raw_assays = cur.execute(
        """
        SELECT COALESCE(a.category, 'other_exp'),
               COALESCE(e.value_origin, 'qualitative_or_series'),
               COUNT(*)
        FROM evidence e
        LEFT JOIN assays a ON e.assay_id = a.assay_id
        GROUP BY 1, 2
        """
    ).fetchall()

    agg_c: dict[str, list[int]] = {k: [0, 0, 0, 0] for k in assay_labels}
    for cat, orig, cnt in raw_assays:
        key = cat if cat in agg_c else "other_exp"
        if orig == "direct_measurement":
            agg_c[key][0] += cnt
        elif orig == "derived_from_measurement":
            agg_c[key][1] += cnt
        elif orig == "literature_model_fit":
            agg_c[key][2] += cnt
        else:
            agg_c[key][3] += cnt

    sorted_cats = sorted(agg_c.keys(), key=lambda k: sum(agg_c[k]), reverse=True)
    c_step = 21.0
    bh_c = 12.6
    cy_end = cy0 + len(sorted_cats) * c_step
    xmax_c = 200.0

    for xv in (0, 50, 100, 150, 200):
        gx = cx0 + cw0 * (xv / xmax_c)
        out.append(
            f'<line x1="{gx:.2f}" y1="{cy0 - 2:.2f}" x2="{gx:.2f}" y2="{cy_end:.2f}" '
            f'stroke="{C_GRID if xv > 0 else C_INK}" stroke-width="{0.45 if xv > 0 else 0.94}"/>'
        )
        out.append(_db_text_el(gx, cy_end + 11.5, str(xv), size=7.8, anchor="middle", fill=C_TEXT_PRI))

    for i, key in enumerate(sorted_cats):
        ry = cy0 + i * c_step + 3.2
        d0, d1, d2, d3 = agg_c[key]
        out.append(_db_text_el(cx0 - 6.0, ry + 9.2, assay_labels[key], size=8.0, anchor="end", fill=C_TEXT_PRI))
        cur_x = cx0
        for val, col in ((d0, TOL["indigo"]), (d1, TOL["cyan"]), (d2, TOL["rose"]), (d3, TOL["olive"])):
            if val > 0:
                ws = cw0 * (val / xmax_c)
                out.append(f'<rect x="{cur_x:.2f}" y="{ry:.2f}" width="{ws:.2f}" height="{bh_c:.2f}" fill="{col}"/>')
                cur_x += ws
        tot_cat = d0 + d1 + d2 + d3
        out.append(
            f'<rect x="{cx0:.2f}" y="{ry:.2f}" width="{cw0 * (tot_cat / xmax_c):.2f}" height="{bh_c:.2f}" '
            f'fill="none" stroke="{C_INK}" stroke-width="0.5"/>'
        )
        out.append(_db_text_el(cur_x + 4.5, ry + 9.2, str(tot_cat), size=7.8, fill=C_TEXT_PRI))

    out.append(
        f'<line x1="{cx0:.2f}" y1="{cy_end:.2f}" x2="{cx0 + cw0:.2f}" y2="{cy_end:.2f}" '
        f'stroke="{C_INK}" stroke-width="0.94"/>'
    )
    out.append(_db_text_el(cx0 + cw0 / 2, cy_end + 24.5, "Evidence records", size=8.8, weight=600, anchor="middle", fill=C_TEXT_PRI))

    leg_c_y1 = cy_end + 34.5
    leg_c_y2 = leg_c_y1 + 13.0
    for lx, ly, col, lbl in (
        (64.0, leg_c_y1, TOL["indigo"], "Direct measurement"),
        (196.0, leg_c_y1, TOL["cyan"], "Derived from measurement"),
        (64.0, leg_c_y2, TOL["rose"], "Literature model fit"),
        (196.0, leg_c_y2, TOL["olive"], "Qualitative (non-numeric)"),
    ):
        out.append(
            f'<rect x="{lx:.1f}" y="{ly:.1f}" width="8.5" height="8.5" rx="1.0" '
            f'fill="{col}" stroke="{C_INK}" stroke-width="0.5"/>'
        )
        out.append(_db_text_el(lx + 11.5, ly + 7.5, lbl, size=7.9, fill=C_TEXT_PRI))

    # Panel D: Multi-study replication per fixed parameter and observable
    dx0, dy0, dw0, dh0 = 428.0, 316.0, 288.0, 168.0
    out.append(_db_text_el(374, 298, "D", size=12.6, weight=600, fill=C_TEXT_PRI))
    out.append(
        _db_text_el(dx0 + dw0 / 2, 298, "Independent studies per target", size=10.2, weight=600, anchor="middle", fill=C_TEXT_PRI)
    )

    def study_bucket_pcts(where_sql: str) -> tuple[list[float], list[int], int]:
        rows = cur.execute(
            f"""
            SELECT mt.target_id, COUNT(DISTINCT e.source_citekey) AS np
            FROM model_targets mt
            LEFT JOIN target_evidence te ON te.target_id = mt.target_id
            LEFT JOIN evidence e ON te.evidence_id = e.evidence_id
            WHERE {where_sql}
            GROUP BY mt.target_id
            """
        ).fetchall()
        b = [0, 0, 0, 0]
        for _, np in rows:
            if np == 1:
                b[0] += 1
            elif np == 2:
                b[1] += 1
            elif np == 3:
                b[2] += 1
            elif np >= 4:
                b[3] += 1
        n_all = len(rows)
        return [100.0 * x / n_all for x in b], b, n_all

    p_pcts, p_cnts, _ = study_bucket_pcts("mt.target_type='parameter' AND mt.value_source IN ('direct','derived')")
    o_pcts, o_cnts, _ = study_bucket_pcts("mt.target_type='observable'")

    ymax_d = 75.0
    for yv in (0, 25, 50, 75):
        gy = dy0 + dh0 - dh0 * (yv / ymax_d)
        out.append(
            f'<line x1="{dx0:.2f}" y1="{gy:.2f}" x2="{dx0 + dw0:.2f}" y2="{gy:.2f}" '
            f'stroke="{C_GRID if yv > 0 else C_INK}" stroke-width="{0.45 if yv > 0 else 0.94}"/>'
        )
        out.append(_db_text_el(dx0 - 5.5, gy + 3.0, f"{yv}%", size=8.0, anchor="end", fill=C_TEXT_PRI))
    out.append(
        f'<line x1="{dx0:.2f}" y1="{dy0:.2f}" x2="{dx0:.2f}" y2="{dy0 + dh0:.2f}" '
        f'stroke="{C_INK}" stroke-width="0.94"/>'
    )
    out.append(
        f'<text x="390" y="{dy0 + dh0 / 2:.1f}" font-size="8.8" font-weight="600" text-anchor="middle" '
        f'fill="{C_TEXT_PRI}" transform="rotate(-90 390 {dy0 + dh0 / 2:.1f})">Share of targets (%)</text>'
    )

    d_labels = ["1 study", "2 studies", "3 studies", "4–8 studies"]
    slot_d = dw0 / 4.0
    bw_d = 22.0
    for i, dlbl in enumerate(d_labels):
        cx = dx0 + (i + 0.5) * slot_d
        hp = dh0 * (p_pcts[i] / ymax_d)
        yp = dy0 + dh0 - hp
        out.append(
            f'<rect x="{cx - bw_d - 1.5:.2f}" y="{yp:.2f}" width="{bw_d:.2f}" height="{hp:.2f}" '
            f'fill="{TOL["indigo"]}" stroke="{C_INK}" stroke-width="0.5"/>'
        )
        out.append(_db_text_el(cx - bw_d / 2 - 1.5, yp - 3.5, f"{p_cnts[i]}", size=7.6, anchor="middle", fill=C_TEXT_PRI))

        ho = dh0 * (o_pcts[i] / ymax_d)
        yo = dy0 + dh0 - ho
        out.append(
            f'<rect x="{cx + 1.5:.2f}" y="{yo:.2f}" width="{bw_d:.2f}" height="{ho:.2f}" '
            f'fill="{TOL["teal"]}" stroke="{C_INK}" stroke-width="0.5"/>'
        )
        out.append(_db_text_el(cx + bw_d / 2 + 1.5, yo - 3.5, f"{o_cnts[i]}", size=7.6, anchor="middle", fill=C_TEXT_PRI))
        out.append(_db_text_el(cx, dy0 + dh0 + 12.0, dlbl, size=7.9, anchor="middle", fill=C_TEXT_PRI))

    out.append(
        _db_text_el(
            dx0 + dw0 / 2,
            dy0 + dh0 + 25.0,
            "Supporting publications per target",
            size=8.8,
            weight=600,
            anchor="middle",
            fill=C_TEXT_PRI,
        )
    )

    leg_d_y = dy0 + dh0 + 36.5
    for lx, col, lbl in (
        (484.0, TOL["indigo"], "Fixed parameters"),
        (586.0, TOL["teal"], "Model observables"),
    ):
        out.append(
            f'<rect x="{lx:.1f}" y="{leg_d_y:.1f}" width="8.5" height="8.5" rx="1.0" '
            f'fill="{col}" stroke="{C_INK}" stroke-width="0.5"/>'
        )
        out.append(_db_text_el(lx + 11.5, leg_d_y + 7.5, lbl, size=8.0, fill=C_TEXT_PRI))

    out.append("</g></svg>")
    return _export_raw_svg("\n".join(out) + "\n", out_dir, "fig_s2b_evidence_coverage_atlas")


# ==============================================================================
# 2. Main Fig. 7 & Supp Fig. S7: Validation and Calibration Observable Windows
# ==============================================================================
C_BORDER = "#CCCCCC"

VALID_SCENARIO_ORDER: dict[str, tuple[str, ...]] = {
    "V1": (
        "peak_v_time",
        "permissiveness_classes",
        "p_infected_given_necroptosis",
        "p_infected_given_apoptosis",
        "damp_inflamed_tissue",
        "ifn_ii_onset_mucosa",
        "neutrophil_onset_after_insult",
        "neutrophil_peak_time",
        "neutrophil_tissue_density",
        "macrophage_onset_after_insult",
        "macrophage_peak_time",
        "nk_onset_after_insult",
        "nk_peak_time",
        "immune_arrival_order",
    ),
    "V5": (
        "aerosol_founder_bottleneck",
        "aerosol_establishment_fraction",
        "neutrophil_extravasation_latency",
        "macrophage_extravasation_latency",
        "nk_extravasation_latency",
        "ccl2_decay_length",
        "corpse_clearance_time",
    ),
    "V2": (
        "ali_lysis_reduction_mlkl_blockade",
        "ali_viral_shedding_gain_mlkl_blockade",
        "ali_viral_load_gain_jak_blockade",
        "tissue_death_reduction_sting_blockade",
        "nk_depletion_fraction",
        "nfkb_retention_partial_ciap_loss",
    ),
    "V3": (
        "necroptosis_fraction_gain_high_vs_low_vl",
        "neutrophil_density_virus_sensitivity",
        "mda5_ratio_ifn_i_vs_ifn_iii",
        "ifn_onset_after_replication",
        "viral_necroptosis_death_time",
    ),
    "V4": (
        "survival_fraction",
        "tnf_ifn_i_pyroptosis_time",
        "cxcl10_synergy_virus_ifn_ii",
        "irf1_fold_ifn_ii",
    ),
    "V6": (
        "death_mode_at_stimulus",
        "cflip_per_fadd",
        "nk_ifn_ii_onset",
    ),
}


def _opt_float(val: object) -> float | None:
    s = "" if val is None else str(val).strip()
    if not s:
        return None
    return sfloat(s)


def load_observables_table() -> list[dict[str, object]]:
    raw_rows = read_csv_rows(OBS_CSV)
    parsed: list[dict[str, object]] = []
    for r in raw_rows:
        parsed.append(
            {
                "scenario_id": str(r["scenario_id"]),
                "role": str(r["role"]),
                "scale": str(r["scale"]),
                "group_en": str(r["pathway_group"]),
                "obs_id": str(r["obs_id"]),
                "label_en": str(r["observable_label"]),
                "model_val": sfloat(r["model_val"]),
                "lo": _opt_float(r["lo"]),
                "hi": _opt_float(r["hi"]),
                "unit_en": str(r["unit"]),
                "z_norm": sfloat(r["z_norm"], 0.0),
                "norm_mode": str(r["norm_mode"]),
                "status": str(r["status"]),
            }
        )
    return parsed


def _fmt_num(x: float | None) -> str:
    if x is None:
        return "—"
    if math.isinf(x):
        return "∞"
    if x == 0:
        return "0"
    xr = math.copysign(abs(x) * (1.0 + 1e-12), x)
    ax = abs(xr)
    if ax >= 1e4:
        return f"{xr:.2e}".replace("+0", "").replace("+", "")
    if ax >= 100:
        return f"{xr:.0f}" if abs(xr - round(xr)) < 0.05 else f"{xr:.1f}"
    if ax >= 10:
        return f"{xr:.1f}"
    if ax >= 1:
        return f"{xr:.2f}".rstrip("0").rstrip(".") if abs(xr - round(xr)) < 1e-6 else f"{xr:.2f}"
    if ax >= 0.01:
        return f"{xr:.2f}" if abs(xr * 100 - round(xr * 100)) < 1e-3 else f"{xr:.3f}"
    return f"{xr:.2e}".replace("-0", "-")


def _flatten_sup_runs(tokens: list[tuple[str, str]], size: float) -> str:
    sup_sz = size * 0.72
    dy_up = -size * 0.30
    out: list[str] = []
    cur_dy = 0.0
    prev_sup = False
    for kind, txt in tokens:
        if not txt:
            continue
        target_dy = dy_up if kind == "sup" else 0.0
        ddy = target_dy - cur_dy
        cur_dy = target_dy
        if kind == "sup":
            esc_t = html.escape(txt)
            dy_attr = f' dy="{ddy:.2f}"' if abs(ddy) > 1e-3 else ""
            out.append(f'<tspan font-size="{sup_sz:.2f}"{dy_attr}>{esc_t}</tspan>')
            prev_sup = True
        else:
            has_lead_sp = prev_sup and txt.startswith(" ")
            esc_t = html.escape(txt.lstrip(" ") if has_lead_sp else txt)
            dx_attr = f' dx="{size * 0.27:.2f}"' if has_lead_sp else ""
            dy_attr = f' dy="{ddy:.2f}"' if abs(ddy) > 1e-3 else ""
            if dx_attr or dy_attr:
                out.append(f"<tspan{dx_attr}{dy_attr}>{esc_t}</tspan>")
            else:
                out.append(esc_t)
            prev_sup = False
    return "".join(out)


def _fmt_num_cal_tokens(x: float | None) -> list[tuple[str, str]]:
    if x is None:
        return [("normal", "—")]
    if math.isinf(x):
        return [("normal", "∞")]
    if x == 0:
        return [("normal", "0")]
    xr = math.copysign(abs(x) * (1.0 + 1e-12), x)
    ax = abs(xr)
    if ax >= 1e4 or ax < 1e-2:
        exp = int(math.floor(math.log10(ax)))
        mant = xr / (10.0**exp)
        exp_str = str(exp).replace("-", "−")
        if abs(mant - 1.0) < 1e-3:
            return [("normal", "10"), ("sup", exp_str)]
        m_str = f"{mant:.2f}".rstrip("0").rstrip(".")
        return [("normal", f"{m_str}×10"), ("sup", exp_str)]
    if ax >= 1000:
        s = f"{int(round(xr)):,}" if abs(xr - round(xr)) < 0.05 else f"{xr:,.1f}"
        return [("normal", s)]
    if ax >= 100:
        s = f"{xr:.0f}" if abs(xr - round(xr)) < 0.05 else f"{xr:.1f}"
        return [("normal", s)]
    if ax >= 10:
        return [("normal", f"{xr:.1f}")]
    if ax >= 1:
        s = f"{xr:.2f}".rstrip("0").rstrip(".") if abs(xr - round(xr)) < 1e-6 else f"{xr:.2f}"
        return [("normal", s)]
    s = f"{xr:.2f}" if abs(xr * 100 - round(xr * 100)) < 1e-3 else f"{xr:.3f}"
    return [("normal", s)]


def _label_to_svg(raw: str, size: float) -> str:
    sub_sz = size * 0.73
    dy_sub = size * 0.24
    if raw == r"Cytosolic pMLKL threshold ratio ($\mathrm{K_{0.5}}$)":
        return (
            'Cytosolic pMLKL threshold (<tspan font-style="italic">K</tspan>'
            f'<tspan font-size="{sub_sz:.2f}" dy="{dy_sub:.2f}">0.5</tspan>'
            f'<tspan dy="{-dy_sub:.2f}">)</tspan>'
        )
    if raw == r"$\mathrm{cFLIP_L}$ synthesis gain":
        return (
            'cFLIP<tspan font-size="'
            f'{sub_sz:.2f}" dy="{dy_sub:.2f}">L</tspan>'
            f'<tspan dx="{size * 0.26:.2f}" dy="{-dy_sub:.2f}">synthesis gain</tspan>'
        )
    if raw == r"$\mathrm{cFLIP_S}$ synthesis gain":
        return (
            'cFLIP<tspan font-size="'
            f'{sub_sz:.2f}" dy="{dy_sub:.2f}">S</tspan>'
            f'<tspan dx="{size * 0.26:.2f}" dy="{-dy_sub:.2f}">synthesis gain</tspan>'
        )
    return html.escape(raw)


def _unit_tokens(u: str) -> list[tuple[str, str]]:
    if not u:
        return []
    if u == "cells/mm²":
        return [("normal", " cells/mm"), ("sup", "2")]
    return [("normal", " " + u)]


def _svg_txt(
    x: float,
    y: float,
    inner_svg: str,
    size: float,
    fill: str = C_TEXT_PRI,
    weight: str = "400",
    anchor: str = "start",
) -> str:
    return (
        f'<text x="{x:.2f}" y="{y:.2f}" font-family=\'{FONT_STACK}\' font-size="{size:.2f}" '
        f'font-weight="{weight}" fill="{fill}" text-anchor="{anchor}" '
        f'style="font-variant-numeric: tabular-nums;">{inner_svg}</text>'
    )


def _svg_marker(x: float, y: float, shape: str, fill: str, size: float = 2.2) -> str:
    if shape == "circle":
        return f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{size:.2f}" fill="{fill}" stroke="#FFFFFF" stroke-width="0.55"/>'
    if shape == "square":
        s = size * 1.78
        return (
            f'<rect x="{x - s / 2:.2f}" y="{y - s / 2:.2f}" width="{s:.2f}" height="{s:.2f}" '
            f'fill="{fill}" stroke="#FFFFFF" stroke-width="0.55"/>'
        )
    if shape == "diamond":
        r = size * 1.28
        pts = f"{x:.2f},{y - r:.2f} {x + r:.2f},{y:.2f} {x:.2f},{y + r:.2f} {x - r:.2f},{y:.2f}"
        return f'<polygon points="{pts}" fill="{fill}" stroke="#FFFFFF" stroke-width="0.55"/>'
    if shape == "rarrow":
        r = size * 1.32
        pts = f"{x + r * 0.95:.2f},{y:.2f} {x - r * 0.85:.2f},{y - r * 0.85:.2f} {x - r * 0.85:.2f},{y + r * 0.85:.2f}"
        return f'<polygon points="{pts}" fill="{fill}" stroke="#FFFFFF" stroke-width="0.55"/>'
    return ""


def _render_forest_column(
    els: list[str],
    c0: float,
    entries: list[dict[str, object]],
    y_axis: float,
    is_calib: bool,
) -> None:
    x_lbl = c0 + 112.5
    x_b0 = c0 + 116.5
    x_b1 = c0 + 160.5
    x_bm = 0.5 * (x_b0 + x_b1)
    x_val = c0 + 165.0

    def zx(z: float) -> float:
        zc = max(-1.0, min(1.0, z))
        return x_b0 + 0.5 * (zc + 1.0) * (x_b1 - x_b0)

    sec_spans: list[tuple[float, float]] = []
    cur_ys: list[float] = []
    for it in entries:
        if it["kind"] == "row":
            cur_ys.append(float(it["y"]))
        else:
            if cur_ys:
                sec_spans.append((min(cur_ys) - 4.8, max(cur_ys) + 4.8))
                cur_ys = []
    if cur_ys:
        sec_spans.append((min(cur_ys) - 4.8, max(cur_ys) + 4.8))

    for yt, yb in sec_spans:
        els.append(
            f'<line x1="{x_b0:.2f}" y1="{yt:.2f}" x2="{x_b0:.2f}" y2="{yb:.2f}" '
            f'stroke="{C_INK}" stroke-width="0.65" stroke-dasharray="2.6,1.8" stroke-opacity="0.72"/>'
        )
        els.append(
            f'<line x1="{x_bm:.2f}" y1="{yt:.2f}" x2="{x_bm:.2f}" y2="{yb:.2f}" '
            f'stroke="{C_CLONE}" stroke-width="0.55" stroke-dasharray="1.3,1.6" stroke-opacity="0.68"/>'
        )
        els.append(
            f'<line x1="{x_b1:.2f}" y1="{yt:.2f}" x2="{x_b1:.2f}" y2="{yb:.2f}" '
            f'stroke="{C_INK}" stroke-width="0.65" stroke-dasharray="2.6,1.8" stroke-opacity="0.72"/>'
        )

    first_row_y = next(float(it["y"]) for it in entries if it["kind"] == "row")
    els.append(_svg_txt(x_val, first_row_y - 6.8, "Model [Target range]", size=6.1, fill=C_TEXT_PRI, weight="700", anchor="start"))

    fs_lbl = 6.15
    fs_val = 6.00
    for it in entries:
        y = float(it["y"])
        if it["kind"] == "header":
            els.append(_svg_txt(c0 + 2.0, y, html.escape(str(it["letter"])), size=10.5, fill=C_TEXT_PRI, weight="700", anchor="start"))
            els.append(_svg_txt(c0 + 124.5, y, html.escape(str(it["title"])), size=7.0, fill=C_TEXT_PRI, weight="700", anchor="middle"))
        else:
            r = it["data"]
            assert isinstance(r, dict)
            is_spatial = r["scale"] == "spatial"
            c_dot = TOL["indigo"] if is_spatial else TOL["wine"]
            norm_mode = str(r["norm_mode"])
            is_one_sided = norm_mode.startswith("lower_only")
            is_inf_val = norm_mode == "lower_only_inf"

            els.append(
                f'<line x1="{x_b0:.2f}" y1="{y:.2f}" x2="{x_b1:.2f}" y2="{y:.2f}" '
                f'stroke="{C_BORDER}" stroke-width="1.55" stroke-linecap="round"/>'
            )
            els.append(f'<line x1="{x_b0:.2f}" y1="{y - 1.6:.2f}" x2="{x_b0:.2f}" y2="{y + 1.6:.2f}" stroke="{C_INK}" stroke-width="0.75"/>')
            if is_one_sided and not is_inf_val:
                pts_cap = f"{x_b1 + 1.8:.2f},{y:.2f} {x_b1 - 2.2:.2f},{y - 2.0:.2f} {x_b1 - 2.2:.2f},{y + 2.0:.2f}"
                els.append(f'<polygon points="{pts_cap}" fill="{C_INK}"/>')
            elif not is_one_sided:
                els.append(f'<line x1="{x_b1:.2f}" y1="{y - 1.6:.2f}" x2="{x_b1:.2f}" y2="{y + 1.6:.2f}" stroke="{C_INK}" stroke-width="0.75"/>')

            px = zx(float(r["z_norm"]))
            if is_inf_val:
                els.append(_svg_marker(x_b1, y, "rarrow", c_dot, size=2.3))
            elif is_calib:
                els.append(_svg_marker(px, y, "circle" if is_spatial else "square", c_dot, size=2.15 if is_spatial else 2.05))
            else:
                els.append(_svg_marker(px, y, "circle" if is_spatial else "diamond", c_dot, size=2.25 if is_spatial else 2.15))

            els.append(_svg_txt(x_lbl, y + 2.05, _label_to_svg(str(r["label_en"]), fs_lbl), size=fs_lbl, fill=C_TEXT_PRI, anchor="end"))

            lo_v = r["lo"] if isinstance(r["lo"], float) else None
            hi_v = r["hi"] if isinstance(r["hi"], float) else None
            m_v = float(r["model_val"])
            unit_en = str(r["unit_en"])
            if norm_mode == "exact":
                annot_svg = "Neu &lt; Mac, NK"
            elif is_calib:
                lo_t = _fmt_num_cal_tokens(lo_v)
                hi_t = (
                    [("normal", "1.00")]
                    if r["obs_id"] == "pstat1_fraction_no_dephosphorylation"
                    else _fmt_num_cal_tokens(hi_v)
                )
                m_t = _fmt_num_cal_tokens(m_v)
                toks = m_t + [("normal", " [")] + lo_t + [("normal", ", ")] + hi_t + [("normal", "]")] + _unit_tokens(unit_en)
                annot_svg = _flatten_sup_runs(toks, fs_val)
            else:
                toks = [("normal", f"{_fmt_num(m_v)} [{_fmt_num(lo_v)}, {_fmt_num(hi_v)}]")] + _unit_tokens(unit_en)
                annot_svg = _flatten_sup_runs(toks, fs_val)
            els.append(_svg_txt(x_val, y + 2.0, annot_svg, size=fs_val, fill=C_INK, anchor="start"))

    els.append(f'<line x1="{x_b0:.2f}" y1="{y_axis:.2f}" x2="{x_b1:.2f}" y2="{y_axis:.2f}" stroke="{C_INK}" stroke-width="0.938"/>')
    for zt, tlbl, tlen in (
        (-1.0, "−1 (L)", 2.8),
        (-0.5, "", 1.9),
        (0.0, "0", 2.8),
        (0.5, "", 1.9),
        (1.0, "+1 (U)", 2.8),
    ):
        tx = zx(zt)
        els.append(f'<line x1="{tx:.2f}" y1="{y_axis:.2f}" x2="{tx:.2f}" y2="{y_axis + tlen:.2f}" stroke="{C_INK}" stroke-width="0.75"/>')
        if tlbl:
            els.append(_svg_txt(tx, y_axis + 9.6, tlbl, size=6.1, fill=C_INK, anchor="middle"))
    els.append(_svg_txt(x_bm, y_axis + 19.6, "Position in target range", size=6.8, fill=C_TEXT_PRI, weight="700", anchor="middle"))


def render_fig_v1_validation_windows(all_rows: list[dict[str, object]], out_dir: Path) -> list[Path]:
    """Main Figure 7: Held-out validation intervals across Scenarios V1–V6 (39/39 pass)."""
    valid_rows = [r for r in all_rows if r["role"] == "valid"]
    assert len(valid_rows) == 39, f"Expected 39 valid rows, got {len(valid_rows)}"
    assert all(r["status"] == "PASS" for r in valid_rows), "Found failing validation row!"

    col_left_sc = [("V1", "A"), ("V5", "B")]
    col_right_sc = [("V2", "C"), ("V3", "D"), ("V4", "E"), ("V6", "F")]

    def pack_col(sc_list: list[tuple[str, str]], sec_gap: float) -> tuple[list[dict[str, object]], float]:
        entries: list[dict[str, object]] = []
        y = 30.0
        for idx, (sc, letter) in enumerate(sc_list):
            sub = [r for r in valid_rows if r["scenario_id"] == sc]
            order_keys = VALID_SCENARIO_ORDER[sc]
            sub.sort(key=lambda x: order_keys.index(str(x["obs_id"])))
            if idx == 0:
                entries.append({"kind": "header", "y": 13.5, "letter": letter, "title": sub[0]["group_en"]})
            else:
                y += sec_gap
                entries.append({"kind": "header", "y": y, "letter": letter, "title": sub[0]["group_en"]})
                y += 11.2
            for j, r in enumerate(sub):
                entries.append({"kind": "row", "y": y, "data": r})
                if j < len(sub) - 1:
                    y += 11.2
        return entries, y

    left_entries, y_end_l = pack_col(col_left_sc, sec_gap=18.5)
    right_entries, y_end_r = pack_col(col_right_sc, sec_gap=15.0)
    y_axis = max(y_end_l, y_end_r) + 7.5
    h_pt = y_axis + 43.0

    els: list[str] = []
    _render_forest_column(els, 2.5, left_entries, y_axis, is_calib=False)
    _render_forest_column(els, 258.74, right_entries, y_axis, is_calib=False)

    ly = y_axis + 34.5
    els.append(_svg_marker(114.0, ly - 2.2, "circle", TOL["indigo"], size=2.5))
    els.append(_svg_txt(120.5, ly, "3D mucosal / tissue observable", size=6.8, fill=C_TEXT_PRI))
    els.append(_svg_marker(256.0, ly - 2.2, "diamond", TOL["wine"], size=2.4))
    els.append(_svg_txt(262.5, ly, "Intracellular signaling / cell-fate observable", size=6.8, fill=C_TEXT_PRI))

    svg_doc = (
        f'<?xml version="1.0" encoding="UTF-8"?>\n'
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{DOUBLE_W_PT:.2f}pt" height="{h_pt:.2f}pt" '
        f'viewBox="0 0 {DOUBLE_W_PT:.2f} {h_pt:.2f}">\n'
        f'<rect x="0" y="0" width="{DOUBLE_W_PT:.2f}" height="{h_pt:.2f}" fill="{C_BG}"/>\n'
        + "\n".join(els)
        + "\n</svg>\n"
    )
    return _export_raw_svg(svg_doc, out_dir, "fig_v1_validation_windows")


def render_fig_v2_calibration_windows(all_rows: list[dict[str, object]], out_dir: Path) -> list[Path]:
    """Supplementary Figure S7: Calibration constraints overview across 75 target intervals."""
    calib_rows = [r for r in all_rows if r["role"] == "calib"]
    assert len(calib_rows) == 75, f"Expected 75 calib rows, got {len(calib_rows)}"
    assert all(r["status"] == "PASS" for r in calib_rows), "Found failing calibration row!"

    col_left_grps = [
        ("A", "Necroptosis and pyroptosis"),
        ("B", "Extrinsic, mitochondrial, and granzyme B apoptosis"),
        ("C", "Viral replication kinetics"),
        ("D", "Spatial transport, eclipse, and viral restriction"),
    ]
    col_right_grps = [
        ("E", "Oxidative stress, caspase-8 switch, and TNFR1/NF-κB"),
        ("F", "JAK–STAT, cGAS–STING, and antiviral signaling"),
    ]

    def pack_cal_col(grp_list: list[tuple[str, str]]) -> tuple[list[dict[str, object]], float]:
        entries: list[dict[str, object]] = []
        y = 30.0
        for idx, (letter, title) in enumerate(grp_list):
            sub = [r for r in calib_rows if r["group_en"] == title]
            if idx == 0:
                entries.append({"kind": "header", "y": 13.5, "letter": letter, "title": title, "n": len(sub)})
            else:
                y += 14.5
                entries.append({"kind": "header", "y": y, "letter": letter, "title": title, "n": len(sub)})
                y += 10.4
            for j, r in enumerate(sub):
                entries.append({"kind": "row", "y": y, "data": r})
                if j < len(sub) - 1:
                    y += 10.1
        return entries, y

    left_e, y_end_l = pack_cal_col(col_left_grps)
    right_e, y_end_r = pack_cal_col(col_right_grps)
    plotted_n = sum(int(x["n"]) for x in left_e + right_e if x["kind"] == "header")
    assert plotted_n == 75, f"Expected all 75 calib rows plotted, got {plotted_n}"

    y_axis_l = y_end_l + 7.2
    y_axis_r = y_end_r + 7.2
    h_pt = y_axis_l + 26.5

    els: list[str] = []
    _render_forest_column(els, 2.5, left_e, y_axis_l, is_calib=True)
    _render_forest_column(els, 258.74, right_e, y_axis_r, is_calib=True)

    lx = 306.0
    ly0 = y_axis_r + 31.5
    els.append(_svg_marker(lx + 6.0, ly0 - 2.2, "square", TOL["wine"], size=2.2))
    els.append(_svg_txt(lx + 14.5, ly0, "Intracellular signaling and cell-fate observable", size=6.5, fill=C_TEXT_PRI))

    ly1 = ly0 + 9.8
    els.append(_svg_marker(lx + 6.0, ly1 - 2.2, "circle", TOL["indigo"], size=2.3))
    els.append(_svg_txt(lx + 14.5, ly1, "Spatial transport and tissue-block observable", size=6.5, fill=C_TEXT_PRI))

    ly2 = ly1 + 9.8
    els.append(
        f'<line x1="{lx:.2f}" y1="{ly2 - 2.2:.2f}" x2="{lx + 11.0:.2f}" y2="{ly2 - 2.2:.2f}" '
        f'stroke="{C_BORDER}" stroke-width="1.55" stroke-linecap="round"/>'
    )
    pts_cap = f"{lx + 12.2:.2f},{ly2 - 2.2:.2f} {lx + 8.4:.2f},{ly2 - 4.1:.2f} {lx + 8.4:.2f},{ly2 - 0.3:.2f}"
    els.append(f'<polygon points="{pts_cap}" fill="{C_INK}"/>')
    els.append(_svg_txt(lx + 14.5, ly2, "One-sided lower bound [L, ∞)", size=6.5, fill=C_TEXT_PRI))

    ly3 = ly2 + 9.8
    els.append(_svg_marker(lx + 6.0, ly3 - 2.2, "rarrow", TOL["wine"], size=2.3))
    els.append(_svg_txt(lx + 14.5, ly3, "Unbounded outcome (∞ at right boundary)", size=6.5, fill=C_TEXT_PRI))

    final_h = max(h_pt, ly3 + 8.5)
    svg_doc = (
        f'<?xml version="1.0" encoding="UTF-8"?>\n'
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{DOUBLE_W_PT:.2f}pt" height="{final_h:.2f}pt" '
        f'viewBox="0 0 {DOUBLE_W_PT:.2f} {final_h:.2f}">\n'
        f'<rect x="0" y="0" width="{DOUBLE_W_PT:.2f}" height="{final_h:.2f}" fill="{C_BG}"/>\n'
        + "\n".join(els)
        + "\n</svg>\n"
    )
    return _export_raw_svg(svg_doc, out_dir, "fig_v2_calibration_windows")


# ==============================================================================
# 3. Supp Fig. S4: Calibration Workflow and Stage 1 Sensitivity Screening
# ==============================================================================
def _load_stage1_screening() -> list[tuple[str, str, str, float, float]]:
    rows = read_csv_rows(STAGE1_SCREEN_CSV)
    rows_sorted = sorted(rows, key=lambda r: (str(r["module_code"]), str(r["parameter_id"])))
    pts = [
        (
            str(r["calibration_group"]),
            str(r["module_code"]),
            str(r["parameter_id"]),
            sfloat(r["max_elasticity"], 0.0),
            sfloat(r["benchmark_dominance_share"], 0.0),
        )
        for r in rows_sorted
    ]
    assert len(pts) == 83, f"Expected 83 Stage 1 parameters, got {len(pts)}"
    return pts


def _circle_s3(
    cv: SvgCanvas,
    cx: float,
    cy: float,
    r: float,
    fill: str,
    stroke: str = "none",
    sw: float = 0.7,
    opacity: float = 1.0,
) -> None:
    op = f' fill-opacity="{opacity:.2f}"' if opacity < 1.0 else ""
    cv.els.append(
        f'<circle cx="{cx:.2f}" cy="{cy:.2f}" r="{r:.2f}" fill="{fill}"{op} '
        f'stroke="{stroke}" stroke-width="{sw:.2f}"/>'
    )


def _square_s3(
    cv: SvgCanvas, cx: float, cy: float, half: float, fill: str, stroke: str = C_BG, sw: float = 0.7
) -> None:
    cv.rect(cx - half, cy - half, 2 * half, 2 * half, fill=fill, stroke=stroke, sw=sw, rx=0.6)


def _diamond_s3(
    cv: SvgCanvas, cx: float, cy: float, r: float, fill: str, stroke: str = C_BG, sw: float = 0.7
) -> None:
    pts = [(cx, cy - r), (cx + r, cy), (cx, cy + r), (cx - r, cy)]
    cv.polygon(pts, fill=fill, opacity=1.0, stroke=stroke, sw=sw)


def render_fig_s3_calibration_pipeline(out_dir: Path) -> list[Path]:
    """Supplementary Figure S4: Calibration/validation workflow and Stage 1 local screening."""
    c_band = "#EFF1F4"
    c_soft = "#F7F8FA"
    c_rule = "#CFD4DC"
    c_gray_pt = "#777777"

    w_pt = DOUBLE_W_PT
    h_pt = 384.0
    cv = SvgCanvas(w_pt, h_pt)

    # Panel A: Model calibration and validation workflow
    cv.text(8.0, 16.5, "A", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(255.0, 16.5, "Model calibration and validation workflow", size=9.4, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    bar_x, bar_y, bar_w, bar_h = 10.0, 39.0, 490.0, 11.5
    w_fix = bar_w * (286.0 / 385.0)
    w_s1 = bar_w * (83.0 / 385.0)
    w_s2 = bar_w - w_fix - w_s1

    cv.rect(bar_x, bar_y, w_fix, bar_h, fill=TOL["indigo"], stroke="none")
    cv.rect(bar_x + w_fix, bar_y, w_s1, bar_h, fill=TOL["cyan"], stroke="none")
    cv.rect(bar_x + w_fix + w_s1, bar_y, w_s2, bar_h, fill=TOL["rose"], stroke="none")
    cv.rect(bar_x, bar_y, bar_w, bar_h, fill="none", stroke=C_INK, sw=0.8)
    cv.line(bar_x + w_fix, bar_y, bar_x + w_fix, bar_y + bar_h, stroke=C_BG, sw=0.9)
    cv.line(bar_x + w_fix + w_s1, bar_y, bar_x + w_fix + w_s1, bar_y + bar_h, stroke=C_BG, sw=0.9)

    lbl_y = bar_y - 5.2
    seg_specs = [
        (bar_x + w_fix * 0.5, bar_x + w_fix * 0.5, "286 fixed from literature (74.3%)", "middle"),
        (bar_x + w_fix + w_s1 * 0.5, bar_x + w_fix + w_s1 * 0.5, "83 Stage 1", "middle"),
        (bar_x + bar_w, bar_x + w_fix + w_s1 + w_s2 * 0.5, "16 Stage 2", "end"),
    ]
    for tx, tick_x, txt, anc in seg_specs:
        cv.line(tick_x, bar_y - 3.2, tick_x, bar_y, stroke=C_INK, sw=0.7)
        cv.text(tx, lbl_y, txt, size=6.9, fill=C_TEXT_PRI, weight="bold", anchor=anc)

    sy = 71.0
    sh = 59.0
    sw_step = 109.0
    gap_small = 11.0
    wall_gap = 28.0

    xs = [
        10.0,
        10.0 + sw_step + gap_small,
        10.0 + 2 * sw_step + gap_small + wall_gap,
        10.0 + 3 * sw_step + 2 * gap_small + wall_gap,
    ]
    steps = [
        ("1. Stage 1: Intracellular", TOL["cyan"], "64 fitted, 19 held fixed", "Isolated cell protocols", "69 / 69 cellular targets"),
        ("2. Stage 2: Tissue", TOL["rose"], "12 set in bounds, 4 fitted", "Uninfected tissue, transport", "6 / 6 spatial (75 total)"),
        ("3. Homeostasis check", C_INK, "Linear stability and 240 h", "uninfected 3D mucosa", "9 / 9 resting baselines"),
        ("4. Validation (V1–V6)", TOL["indigo"], "Emergent 3D infected", "mucosa and immunity", "39 / 39 validation targets"),
    ]

    for i, (title, accent, l1, l2, outcome) in enumerate(steps):
        sx = xs[i]
        cv.rect(sx, sy, sw_step, sh, fill=c_soft, stroke=c_rule, sw=0.75, rx=3.0)
        cv.rect(sx, sy, sw_step, 3.0, fill=accent, stroke="none", rx=1.2)
        cv.text(sx + 6.0, sy + 13.5, title, size=7.1, fill=C_TEXT_PRI, weight="bold")
        cv.text(sx + 6.0, sy + 25.0, l1, size=6.45, fill=C_TEXT_PRI)
        cv.text(sx + 6.0, sy + 34.5, l2, size=6.45, fill=C_TEXT_PRI)
        cv.line(sx + 6.0, sy + 41.5, sx + sw_step - 6.0, sy + 41.5, stroke=c_rule, sw=0.6)
        cv.text(sx + 6.0, sy + 52.0, outcome, size=6.55, fill=C_TEXT_PRI, weight="bold")

    mid_sy = sy + sh * 0.5
    for i in (0, 2):
        ax1 = xs[i] + sw_step + 1.0
        ax2 = xs[i + 1] - 1.0
        cv.line(ax1, mid_sy, ax2 - 3.2, mid_sy, stroke=C_TEXT_PRI, sw=1.0)
        _arrow_head(cv, ax2, mid_sy, "right", sz=3.9, fill=C_TEXT_PRI)

    wall_x = (xs[1] + sw_step + xs[2]) * 0.5
    cv.line(wall_x, sy - 5.0, wall_x, sy + sh + 4.0, stroke=C_TEXT_PRI, sw=1.2, dash="3.2,2.2")
    cv.line(xs[1] + sw_step + 1.5, mid_sy, xs[2] - 4.2, mid_sy, stroke=C_TEXT_PRI, sw=0.9)
    _arrow_head(cv, xs[2] - 1.0, mid_sy, "right", sz=3.9, fill=C_TEXT_PRI)
    cv.text(wall_x, sy - 8.5, "All 385 parameters frozen", size=6.5, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    # Panel B: Stage 1 local sensitivity screening
    y_b_title = 152.0
    cv.text(8.0, y_b_title, "B", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(274.0, y_b_title, "Stage 1 local sensitivity screening", size=9.4, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    pts = _load_stage1_screening()

    bx0, by0, bw, bh = 62.0, 166.0, 424.0, 148.0
    bx1, by1 = bx0 + bw, by0 + bh

    x_zero = bx0 + 16.0
    x_log_start = bx0 + 40.0
    x_log_end = bx1 - 48.0
    x_cap = bx1 - 16.0
    lx_min, lx_max = -2.2, 1.0

    def map_x(e: float) -> float:
        if e <= 0.0:
            return x_zero
        if not math.isfinite(e):
            return x_cap
        t = (math.log10(e) - lx_min) / (lx_max - lx_min)
        t = max(0.0, min(1.0, t))
        return x_log_start + t * (x_log_end - x_log_start)

    y_zero = by1 - 10.0
    y_log_bot = by1 - 24.0
    y_log_top = by0 + 10.0
    ly_min, ly_max = -3.2, 0.0

    def map_y(d: float) -> float:
        if d <= 0.0:
            return y_zero
        t = (math.log10(d) - ly_min) / (ly_max - ly_min)
        t = max(0.0, min(1.0, t))
        return y_log_bot - t * (y_log_bot - y_log_top)

    qx_thr = map_x(0.05)
    qy_thr = map_y(0.10)
    cv.rect(qx_thr, by0, bx1 - qx_thr, qy_thr - by0, fill=c_band, stroke="none")

    for xv in (0.01, 0.1, 1.0, 10.0):
        gx = map_x(xv)
        cv.line(gx, by0, gx, by1, stroke=C_GRID, sw=0.45)
    for yv in (1e-3, 1e-2, 1e-1, 1.0):
        gy = map_y(yv)
        cv.line(bx0, gy, bx1, gy, stroke=C_GRID, sw=0.45)

    cv.line(qx_thr, by0, qx_thr, by1, stroke=C_INK, sw=0.9, dash="3.2,2.2")
    cv.line(bx0, qy_thr, bx1, qy_thr, stroke=C_INK, sw=0.9, dash="3.2,2.2")

    zero_idx = 0
    inf_idx = 0
    zero_offsets = [(-4.6, -2.8), (0.0, -2.8), (4.6, -2.8), (-4.6, 2.6), (0.0, 2.6), (4.6, 2.6)]
    inf_x_offsets = [-11.5, -6.9, -2.3, 2.3, 6.9, 11.5]

    order = {"INS": 0, "G3": 1, "G2": 2, "G1": 3}
    for grp, _mod, _pname, e, d in sorted(pts, key=lambda p: order[p[0]]):
        px = map_x(e)
        py = map_y(d)
        if e <= 0.0 and d <= 0.0:
            dx, dy = zero_offsets[zero_idx % len(zero_offsets)]
            zero_idx += 1
            px += dx
            py += dy
        elif math.isinf(e):
            px = x_cap + inf_x_offsets[inf_idx % len(inf_x_offsets)]
            py = map_y(1.0)
            inf_idx += 1

        if grp == "INS":
            _circle_s3(cv, px, py, 2.45, fill=C_BG, stroke=c_gray_pt, sw=0.9)
        elif grp == "G3":
            _circle_s3(cv, px, py, 3.0, fill=TOL["indigo"], stroke=C_BG, sw=0.55, opacity=0.88)
        elif grp == "G2":
            _square_s3(cv, px, py, 3.2, fill=TOL["wine"], stroke=C_BG, sw=0.65)
        else:
            _diamond_s3(cv, px, py, 4.2, fill=TOL["teal"], stroke=C_BG, sw=0.7)

    cv.line(bx0, by0, bx0, by1, stroke=C_INK, sw=0.94)
    cv.line(bx0, by1, bx1, by1, stroke=C_INK, sw=0.94)

    xb = (x_zero + x_log_start) * 0.5 - 1.0
    cv.rect(xb - 2.2, by1 - 2.2, 4.4, 4.4, fill=C_BG, stroke="none")
    cv.line(xb - 2.4, by1 + 2.8, xb - 0.2, by1 - 2.8, stroke=C_INK, sw=0.85)
    cv.line(xb + 0.6, by1 + 2.8, xb + 2.8, by1 - 2.8, stroke=C_INK, sw=0.85)

    xb_r = (x_log_end + (x_cap - 11.5)) * 0.5
    cv.rect(xb_r - 2.2, by1 - 2.2, 4.4, 4.4, fill=C_BG, stroke="none")
    cv.line(xb_r - 2.4, by1 + 2.8, xb_r - 0.2, by1 - 2.8, stroke=C_INK, sw=0.85)
    cv.line(xb_r + 0.6, by1 + 2.8, xb_r + 2.8, by1 - 2.8, stroke=C_INK, sw=0.85)

    yb = (y_zero + y_log_bot) * 0.5 + 1.0
    cv.rect(bx0 - 2.2, yb - 2.2, 4.4, 4.4, fill=C_BG, stroke="none")
    cv.line(bx0 - 2.8, yb + 2.4, bx0 + 2.8, yb + 0.2, stroke=C_INK, sw=0.85)
    cv.line(bx0 - 2.8, yb - 0.6, bx0 + 2.8, yb - 2.8, stroke=C_INK, sw=0.85)

    for lbl, tx in (
        ("0", x_zero),
        ("0.01", map_x(0.01)),
        ("0.05", map_x(0.05)),
        ("0.1", map_x(0.1)),
        ("1", map_x(1.0)),
        ("10", map_x(10.0)),
        ("∞ (switch)", x_cap),
    ):
        cv.line(tx, by1, tx, by1 + 3.0, stroke=C_INK, sw=0.85)
        cv.text(tx, by1 + 11.2, lbl, size=7.0, fill=C_TEXT_PRI, anchor="middle")

    for lbl_svg, ty in (
        ("0", y_zero),
        ('10<tspan font-size="5.0" dy="-2.2">−3</tspan>', map_y(1e-3)),
        ('10<tspan font-size="5.0" dy="-2.2">−2</tspan>', map_y(1e-2)),
        ("0.1", map_y(1e-1)),
        ("1", map_y(1.0)),
    ):
        cv.line(bx0 - 3.0, ty, bx0, ty, stroke=C_INK, sw=0.85)
        _math_text(cv, bx0 - 5.5, ty + 2.5, lbl_svg, size=7.0, fill=C_TEXT_PRI, anchor="end")

    _math_text(
        cv,
        (bx0 + bx1) * 0.5,
        by1 + 24.5,
        'Local sensitivity (relative elasticity <tspan font-style="italic">E</tspan>'
        '<tspan font-size="5.4" dy="1.4">mj</tspan><tspan dy="-1.4">)</tspan>',
        size=8.0,
        fill=C_TEXT_PRI,
        weight="bold",
        anchor="middle",
    )
    ymid_b = (by0 + by1) * 0.5
    cv.els.append(
        f'<text x="20.0" y="{ymid_b:.2f}" font-family=\'{FONT_STACK}\' font-size="8.0" font-weight="bold" '
        f'fill="{C_TEXT_PRI}" text-anchor="middle" transform="rotate(-90 20.0 {ymid_b:.2f})">'
        'Ratio to strongest driver (<tspan font-style="italic">E</tspan>'
        '<tspan font-size="5.4" dy="1.4">mj</tspan>'
        '<tspan dx="1.8" dy="-1.4">/ max</tspan>'
        '<tspan font-size="5.4" font-style="italic" dy="1.4">k</tspan>'
        '<tspan dx="2.0" dy="-1.4" font-style="italic">E</tspan>'
        '<tspan font-size="5.4" dy="1.4">mk</tspan><tspan dy="-1.4">)</tspan></text>'
    )

    leg_y1 = by1 + 42.5
    leg_y2 = leg_y1 + 14.5

    _circle_s3(cv, 44.0, leg_y1 - 2.3, 3.1, fill=TOL["indigo"], stroke=C_BG, sw=0.45)
    cv.text(51.5, leg_y1, "Core signaling and death (59)", size=7.2, fill=C_TEXT_PRI)

    _square_s3(cv, 178.0, leg_y1 - 2.3, 3.1, fill=TOL["wine"], stroke=C_BG, sw=0.45)
    cv.text(185.5, leg_y1, "DAMP–ROS stress (4)", size=7.2, fill=C_TEXT_PRI)

    _diamond_s3(cv, 286.0, leg_y1 - 2.3, 3.9, fill=TOL["teal"], stroke=C_BG, sw=0.45)
    _math_text(
        cv,
        294.0,
        leg_y1,
        'TNF–cFLIP<tspan font-size="5.0" dy="1.3">L</tspan><tspan dx="1.6" dy="-1.3">(1)</tspan>',
        size=7.2,
        fill=C_TEXT_PRI,
    )

    _circle_s3(cv, 366.0, leg_y1 - 2.3, 2.55, fill=C_BG, stroke=c_gray_pt, sw=0.9)
    cv.text(373.5, leg_y1, "Held fixed in Stage 1 (19)", size=7.2, fill=C_TEXT_PRI)

    cv.rect(108.0, leg_y2 - 6.6, 12.0, 8.2, fill=c_band, stroke=C_INK, sw=0.55, rx=0.8)
    cv.text(124.5, leg_y2, "Selected for Stage 1 (64)", size=7.2, fill=C_TEXT_PRI)

    cv.line(232.0, leg_y2 - 2.5, 248.0, leg_y2 - 2.5, stroke=C_INK, sw=1.0, dash="3.2,2.2")
    _math_text(
        cv,
        253.0,
        leg_y2,
        'Selection cutoffs (<tspan font-style="italic">E</tspan> = 0.05, ratio = 0.1)',
        size=7.2,
        fill=C_TEXT_PRI,
    )

    return list(cv.export(out_dir / "fig_s3_calibration_pipeline"))


# ==============================================================================
# 4. Supp Fig. S1: Multiscale Macro-Step Operator-Splitting Schedule
# ==============================================================================
def render_fig_s1_macrostep_schedule(out_dir: Path) -> list[Path]:
    """Supplementary Figure S1: Nested temporal discretization and 7-step operator splitting."""
    c_hdr_fill = "#EFF1F4"
    c_rule = "#CFD4DC"

    w_pt = DOUBLE_W_PT
    h_pt = 470.0
    cv = SvgCanvas(w_pt, h_pt)

    # Panel A: Nested temporal discretization
    cv.text(8.0, 18.0, "A", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    _math_text(
        cv,
        26.0,
        17.5,
        'Nested temporal discretization within one macro-step '
        '(<tspan font-style="italic">Δt</tspan><tspan font-size="6.4" dy="1.8">ABM</tspan>'
        '<tspan dx="2.4" dy="-1.8">= 0.1 h = 6 min)</tspan>',
        size=9.2,
        fill=C_TEXT_PRI,
        weight="bold",
    )

    tx0, tx1 = 166.0, 496.0
    tw = tx1 - tx0

    ty_axis = 38.0
    cv.line(tx0, ty_axis, tx1, ty_axis, stroke=C_INK, sw=0.9)
    time_ticks = [
        (0.00, '<tspan font-style="italic">t</tspan><tspan font-size="5.3" dy="1.5">n</tspan><tspan dx="2.0" dy="-1.5">(0 min)</tspan>', "start", C_TEXT_PRI, "bold"),
        (0.25, "1.5 min", "middle", C_TEXT_PRI, "normal"),
        (0.50, "3 min", "middle", C_TEXT_PRI, "normal"),
        (0.75, "4.5 min", "middle", C_TEXT_PRI, "normal"),
        (1.00, '<tspan font-style="italic">t</tspan><tspan font-size="5.3" dy="1.5">n+1</tspan><tspan dx="2.0" dy="-1.5">(6 min)</tspan>', "end", C_TEXT_PRI, "bold"),
    ]
    for frac, lbl, anc, col, wt in time_ticks:
        px = tx0 + frac * tw
        cv.line(px, ty_axis - 2.6, px, ty_axis + 2.6, stroke=C_INK, sw=0.85)
        _math_text(cv, px, ty_axis - 5.2, lbl, size=6.9, fill=col, weight=wt, anchor=anc)

    bh_txt = 15.0
    bh_sub = 9.0
    bh = bh_txt + bh_sub

    y1 = 48.0
    cv.text(10.0, y1 + 10.0, "Extracellular PDEs and receptors", size=7.6, fill=C_TEXT_PRI, weight="bold")
    cv.text(10.0, y1 + 20.0, "16 substeps (22.5 s each)", size=6.7, fill=C_TEXT_PRI)
    cv.rect(tx0, y1, tw, bh_txt, fill=C_BG, stroke="none")
    cv.rect(tx0, y1 + bh_txt, tw, bh_sub, fill=c_hdr_fill, stroke="none")
    cv.line(tx0, y1 + bh_txt, tx1, y1 + bh_txt, stroke=C_INK, sw=0.65)
    for m in range(17):
        px = tx0 + (m / 16.0) * tw
        if 0 < m < 16:
            cv.line(px, y1 + bh_txt, px, y1 + bh, stroke=C_INK, sw=0.75)
        cv.marker(px, y1 + bh, 1.55, shape="circle", fill=C_TEXT_PRI, stroke=C_BG, sw=0.3)
    cv.rect(tx0, y1, tw, bh, fill="none", stroke=C_INK, sw=0.95)
    cv.text(
        tx0 + 0.5 * tw,
        y1 + 10.2,
        "Exponential decay, coupled receptor–voxel exchange, and 3D LOD diffusion",
        size=6.9,
        fill=C_TEXT_PRI,
        weight="bold",
        anchor="middle",
    )

    y2 = 91.0
    for m in (0, 2, 14, 16):
        px = tx0 + (m / 16.0) * tw
        cv.line(px, y1 + bh + 2.2, px, y2 - 3.4, stroke=C_TEXT_PRI, sw=0.7, dash="2.0,1.6")
        _arrow_head(cv, px, y2 - 0.5, "down", sz=3.2, fill=C_TEXT_PRI)
    cv.text(
        tx0 + 0.5 * tw,
        y1 + bh + 11.8,
        "Piecewise-linear receptor trace stored at 17 checkpoints",
        size=6.7,
        fill=C_TEXT_PRI,
        anchor="middle",
    )

    cv.text(10.0, y2 + 10.0, "Intracellular ODEs", size=7.6, fill=C_TEXT_PRI, weight="bold")
    cv.text(10.0, y2 + 20.0, "Adaptive substeps", size=6.7, fill=C_TEXT_PRI)
    cv.rect(tx0, y2, tw, bh_txt, fill=C_BG, stroke="none")
    cv.rect(tx0, y2 + bh_txt, tw, bh_sub, fill=c_hdr_fill, stroke="none")
    cv.line(tx0, y2 + bh_txt, tx1, y2 + bh_txt, stroke=C_INK, sw=0.65)
    for frac in (0.04, 0.11, 0.21, 0.34, 0.49, 0.67, 0.82, 0.93):
        px = tx0 + frac * tw
        cv.line(px, y2 + bh_txt, px, y2 + bh, stroke=C_INK, sw=0.75)
    cv.rect(tx0, y2, tw, bh, fill="none", stroke=C_INK, sw=0.95)
    cv.text(
        tx0 + 0.5 * tw,
        y2 + 10.2,
        "Thread-parallel adaptive integration across active viable epithelial cells",
        size=6.9,
        fill=C_TEXT_PRI,
        weight="bold",
        anchor="middle",
    )

    y3 = 131.0
    cv.text(10.0, y3 + 10.0, "Cellular and immune rules", size=7.6, fill=C_TEXT_PRI, weight="bold")
    cv.text(10.0, y3 + 20.0, "1 macro-step (6 min)", size=6.7, fill=C_TEXT_PRI)
    cv.rect(tx0, y3, tw, bh_txt, fill=C_BG, stroke="none")
    cv.rect(tx0, y3 + bh_txt, tw, bh_sub, fill=c_hdr_fill, stroke="none")
    cv.line(tx0, y3 + bh_txt, tx1, y3 + bh_txt, stroke=C_INK, sw=0.65)
    ym3 = y3 + bh_txt + 0.5 * bh_sub
    cv.line(tx0 + 4.0, ym3, tx1, ym3, stroke=C_INK, sw=0.7, dash="2.5,2.0")
    cv.rect(tx0, y3, tw, bh, fill="none", stroke=C_INK, sw=0.95)
    x_tstar = tx0 + 0.68 * tw
    cv.marker(x_tstar, ym3, 3.0, shape="diamond", fill=C_TEXT_PRI, stroke=C_BG, sw=0.4)
    cv.marker(tx1, ym3, 2.5, shape="circle", fill=C_TEXT_PRI, stroke=C_BG, sw=0.4)
    _math_text(
        cv,
        tx0 + 0.5 * tw,
        y3 + 10.2,
        'Interpolated death time <tspan font-style="italic">t</tspan><tspan font-size="5.2" dy="-1.8">*</tspan>'
        '<tspan dx="2.0" dy="1.8">(◆); cGAMP, secretion, and leukocyte rules at</tspan>'
        '<tspan dx="2.2" font-style="italic">t</tspan><tspan font-size="5.2" dy="1.4">n+1</tspan><tspan dx="2.0" dy="-1.4">(●)</tspan>',
        size=6.8,
        fill=C_TEXT_PRI,
        weight="bold",
        anchor="middle",
    )

    y4 = 171.0
    cv.text(10.0, y4 + 10.0, "Mechanics and motility", size=7.6, fill=C_TEXT_PRI, weight="bold")
    cv.text(10.0, y4 + 20.0, "32 substeps (11.25 s each)", size=6.7, fill=C_TEXT_PRI)
    cv.rect(tx0, y4, tw, bh_txt, fill=C_BG, stroke="none")
    cv.rect(tx0, y4 + bh_txt, tw, bh_sub, fill=c_hdr_fill, stroke="none")
    cv.line(tx0, y4 + bh_txt, tx1, y4 + bh_txt, stroke=C_INK, sw=0.65)
    for m in range(1, 32):
        px = tx0 + (m / 32.0) * tw
        cv.line(px, y4 + bh_txt, px, y4 + bh, stroke=C_INK, sw=0.68)
    cv.rect(tx0, y4, tw, bh, fill="none", stroke=C_INK, sw=0.95)
    cv.text(
        tx0 + 0.5 * tw,
        y4 + 10.2,
        "Overdamped cell mechanics and persistent 3D chemotaxis",
        size=6.9,
        fill=C_TEXT_PRI,
        weight="bold",
        anchor="middle",
    )

    # Panel B: Seven-step operator-splitting sequence
    by_hdr = 228.0
    cv.text(8.0, by_hdr, "B", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    _math_text(
        cv,
        26.0,
        by_hdr - 0.5,
        'Seven-step operator-splitting sequence within '
        '[<tspan font-style="italic">t</tspan><tspan font-size="6.4" dy="1.8">n</tspan><tspan dy="-1.8">,</tspan>'
        '<tspan dx="2.2" font-style="italic">t</tspan><tspan font-size="6.4" dy="1.8">n+1</tspan><tspan dy="-1.8">]</tspan>',
        size=9.2,
        fill=C_TEXT_PRI,
        weight="bold",
    )

    def draw_card(x: float, y: float, w: float, h: float, title: str, bullets: list[str]) -> None:
        hdr_h = 20.0
        cv.rect(x, y, w, h, fill=C_BG, stroke=C_INK, sw=0.95, rx=3.2)
        cv.rect(x + 0.5, y + 0.5, w - 1.0, hdr_h, fill=c_hdr_fill, stroke="none", rx=2.6)
        cv.line(x, y + hdr_h, x + w, y + hdr_h, stroke=c_rule, sw=0.75)
        cv.rect(x, y, w, h, fill="none", stroke=C_INK, sw=0.95, rx=3.2)
        cv.text(x + 7.0, y + 13.0, title, size=7.5, fill=C_TEXT_PRI, weight="bold")

        yy = y + hdr_h + 12.5
        for b in bullets:
            if b.startswith("  "):
                cv.text(x + 12.5, yy, b.strip(), size=6.7, fill=C_TEXT_PRI)
                yy += 9.8
            else:
                cv.text(x + 6.5, yy, "•", size=6.8, fill=C_INK)
                cv.text(x + 12.5, yy, b, size=6.7, fill=C_TEXT_PRI)
                yy += 11.4

    r1_y = 240.0
    r1_h = 78.0
    c1_w = 108.0
    g1 = 13.33
    r1_xs = [24.0 + i * (c1_w + g1) for i in range(4)]

    row1_cards = [
        ("1. PDEs and receptors", ["16 substeps (22.5 s):", "  exact exponential decay", "Receptor–voxel exchange", "3D LOD diffusion (x, y, z)"]),
        ("2. Epithelial ODEs", ["Threshold wakeup & fields", "Parallel Rodas5P step", "  (84 ODEs)", "Non-lytic virion export"]),
        ("3. Gap junctions", ["Symmetric cGAMP flux", "  across cell contacts", "Activates resting", "  neighbor cells"]),
        ("4. Epithelial secretion", ["Basal IFN and", "  chemokine release", "Cytokine store update", "  and inducible release"]),
    ]
    for i, (ttl, blts) in enumerate(row1_cards):
        draw_card(r1_xs[i], r1_y, c1_w, r1_h, ttl, blts)
        if i < 3:
            ax_l = r1_xs[i] + c1_w
            ax_r = r1_xs[i + 1]
            ym = r1_y + 0.5 * r1_h
            cv.line(ax_l + 0.8, ym, ax_r - 3.8, ym, stroke=C_TEXT_PRI, sw=0.95)
            _arrow_head(cv, ax_r - 0.5, ym, "right", sz=4.4, fill=C_TEXT_PRI)

    r2_y = r1_y + r1_h + 28.0
    r2_h = 78.0
    c2_w = 148.0
    g2 = 14.0
    r2_xs = [24.0 + i * (c2_w + g2) for i in range(3)]

    row2_cards = [
        ("5. Cell fate and clearance", ["Interpolated death time (t*)", "Lytic virion and DAMP release", "Contact efferocytosis"]),
        ("6. Vascular and immune rules", ["Leukocyte lifespan and", "  endothelial activation", "Recruitment & effector steps", "  (Mac → NK → Neu)"]),
        ("7. Mechanics and motility", ["Overdamped repulsion, adhesion,", "  and domain boundaries (×32)", "Persistent 3D chemotaxis"]),
    ]
    for i, (ttl, blts) in enumerate(row2_cards):
        draw_card(r2_xs[i], r2_y, c2_w, r2_h, ttl, blts)
        if i < 2:
            ax_l = r2_xs[i] + c2_w
            ax_r = r2_xs[i + 1]
            ym = r2_y + 0.5 * r2_h
            cv.line(ax_l + 0.8, ym, ax_r - 3.8, ym, stroke=C_TEXT_PRI, sw=0.95)
            _arrow_head(cv, ax_r - 0.5, ym, "right", sz=4.4, fill=C_TEXT_PRI)

    x4_mid = r1_xs[3] + 0.5 * c1_w
    x5_mid = r2_xs[0] + 0.5 * c2_w
    y_mid_gap = r1_y + r1_h + 14.0
    cv.polyline(
        [(x4_mid, r1_y + r1_h), (x4_mid, y_mid_gap), (x5_mid, y_mid_gap), (x5_mid, r2_y - 3.8)],
        stroke=C_TEXT_PRI,
        sw=0.95,
    )
    _arrow_head(cv, x5_mid, r2_y - 0.5, "down", sz=4.4, fill=C_TEXT_PRI)

    x7_mid = r2_xs[2] + 0.5 * c2_w
    y_loop = r2_y + r2_h + 15.0
    x_left_ret = 12.0
    y1_mid = r1_y + 0.5 * r1_h
    cv.polyline(
        [(x7_mid, r2_y + r2_h), (x7_mid, y_loop), (x_left_ret, y_loop), (x_left_ret, y1_mid), (r1_xs[0] - 3.8, y1_mid)],
        stroke=C_TEXT_PRI,
        sw=0.95,
        dash="4,2.5",
    )
    _arrow_head(cv, r1_xs[0] - 0.5, y1_mid, "right", sz=4.4, fill=C_TEXT_PRI)

    _math_text(
        cv,
        0.5 * w_pt,
        y_loop + 13.5,
        'Next macro-step (<tspan font-style="italic">t</tspan><tspan font-size="5.2" dy="1.4">n+1</tspan>'
        '<tspan dx="2.0" dy="-1.4">→</tspan><tspan dx="2.0" font-style="italic">t</tspan><tspan font-size="5.2" dy="1.4">n+2</tspan>'
        '<tspan dy="-1.4">): updated secretion and uptake fluxes feed step 1 (PDEs and receptors)</tspan>',
        size=7.0,
        fill=C_TEXT_PRI,
        anchor="middle",
    )

    return list(cv.export(out_dir / "fig_s1_macrostep_schedule"))


# ==============================================================================
# 5. Supp Fig. S2: Relational Schema Diagram for evidence.sqlite
# ==============================================================================
ROW_DIVIDER = "#E2E5EA"

DOMAIN_STYLES = {
    "model": {"accent": TOL["indigo"], "header_fill": "#ECEAF6"},
    "bridge": {"accent": TOL["green"], "header_fill": "#E6F2EB"},
    "evidence": {"accent": TOL["wine"], "header_fill": "#F5E6EE"},
    "context": {"accent": TOL["teal"], "header_fill": "#E4F3F0"},
    "lookup": {"accent": C_CLONE, "header_fill": "#F1F3F5"},
}


@dataclass
class ColSpec:
    key: str
    name: str
    dtype: str


@dataclass
class TableBox:
    table_id: str
    title: str
    tag: str
    domain: str
    x: float
    y: float
    w: float
    cols: list[ColSpec]
    row_h: float = 20.0
    first_row_h: float | None = None
    header_h: float = 28.0
    accent_h: float = 3.5

    def row_height(self, idx: int) -> float:
        if idx == 0 and self.first_row_h is not None:
            return self.first_row_h
        return self.row_h

    def row_top_rel(self, idx: int) -> float:
        return self.header_h + sum(self.row_height(i) for i in range(idx))

    @property
    def h(self) -> float:
        return round(self.header_h + sum(self.row_height(i) for i in range(len(self.cols))))

    def col_index(self, col_name: str) -> int:
        for i, c in enumerate(self.cols):
            if c.name == col_name:
                return i
        raise KeyError(f"Column {col_name!r} not found in table {self.table_id!r}")

    def col_spec(self, col_name: str) -> ColSpec:
        return self.cols[self.col_index(col_name)]

    def row_y(self, col_name: str, dy: float = 0.0) -> float:
        idx = self.col_index(col_name)
        return self.y + self.row_top_rel(idx) + 0.5 * self.row_height(idx) + dy

    def port(self, col_name: str, side: str, dy: float = 0.0) -> tuple[float, float]:
        idx = self.col_index(col_name)
        px = self.x if side == "W" else (self.x + self.w)
        py = self.row_y(col_name, dy=dy)
        row_top = self.y + self.row_top_rel(idx)
        row_bot = row_top + self.row_height(idx)
        assert row_top + 2.0 <= py <= row_bot - 2.0, (
            f"Port dy={dy} pushes {self.table_id}.{col_name} outside its row slot"
        )
        return (px, py)


class MxBuilder:
    def __init__(self, width: int, height: int) -> None:
        self.mxfile = ET.Element("mxfile", host="Electron", version="24.0.0")
        diag = ET.SubElement(self.mxfile, "diagram", id="fig_s2_evidence_database_schema", name="Page-1")
        self.model = ET.SubElement(
            diag,
            "mxGraphModel",
            dx=str(width),
            dy=str(height),
            grid="1",
            gridSize="8",
            guides="1",
            tooltips="1",
            connect="1",
            arrows="1",
            fold="1",
            page="0",
            pageScale="1",
            pageWidth=str(width),
            pageHeight=str(height),
            background=C_BG,
            math="0",
            shadow="0",
        )
        self.root = ET.SubElement(self.model, "root")
        ET.SubElement(self.root, "mxCell", id="0")
        ET.SubElement(self.root, "mxCell", id="1", parent="0")
        self._seq = 0
        self.tables: dict[str, TableBox] = {}
        self.edge_polylines: list[tuple[str, str, str, list[tuple[float, float]]]] = []
        self.fk_pairs_drawn: set[tuple[str, str, str, str]] = set()

    def next_id(self, prefix: str = "c") -> str:
        self._seq += 1
        return f"{prefix}_{self._seq}"

    def add_vertex(
        self, cell_id: str, parent: str, value: str, style: str, x: float, y: float, w: float, h: float
    ) -> ET.Element:
        cell = ET.SubElement(self.root, "mxCell", id=cell_id, value=value, style=style, vertex="1", parent=parent)
        ET.SubElement(
            cell,
            "mxGeometry",
            x=f"{x:g}",
            y=f"{y:g}",
            width=f"{w:g}",
            height=f"{h:g}",
            **{"as": "geometry"},
        )
        return cell

    def add_line_inside(
        self,
        parent: str,
        x1: float,
        y1: float,
        x2: float,
        y2: float,
        color: str = ROW_DIVIDER,
        width: float = 0.75,
        extra_style: str = "",
    ) -> None:
        cid = self.next_id("ln")
        cell = ET.SubElement(
            self.root,
            "mxCell",
            id=cid,
            value="",
            style=(
                f"edgeStyle=none;rounded=0;html=0;strokeColor={color};"
                f"strokeWidth={width:g};endArrow=none;startArrow=none;{extra_style}"
            ),
            edge="1",
            parent=parent,
        )
        geom = ET.SubElement(cell, "mxGeometry", relative="1", **{"as": "geometry"})
        ET.SubElement(geom, "mxPoint", x=f"{x1:g}", y=f"{y1:g}", **{"as": "sourcePoint"})
        ET.SubElement(geom, "mxPoint", x=f"{x2:g}", y=f"{y2:g}", **{"as": "targetPoint"})

    def add_table(self, tb: TableBox) -> TableBox:
        self.tables[tb.table_id] = tb
        ds = DOMAIN_STYLES[tb.domain]
        gid = f"grp_{tb.table_id}"
        self.add_vertex(gid, "1", "", "group;html=0;", tb.x, tb.y, tb.w, tb.h)

        stroke_w = "1.5" if tb.domain in ("model", "bridge", "evidence") else "1.25"
        self.add_vertex(
            tb.table_id,
            gid,
            "",
            f"rounded=0;html=0;fillColor={C_BG};strokeColor={C_INK};strokeWidth={stroke_w};",
            0,
            0,
            tb.w,
            tb.h,
        )
        self.add_vertex(
            f"hdr_{tb.table_id}",
            gid,
            "",
            f"rounded=0;html=0;fillColor={ds['header_fill']};strokeColor={C_INK};strokeWidth={stroke_w};",
            0,
            0,
            tb.w,
            tb.header_h,
        )
        self.add_vertex(
            f"acc_{tb.table_id}",
            gid,
            "",
            f"rounded=0;html=0;fillColor={ds['accent']};strokeColor=none;",
            0.75,
            0.75,
            tb.w - 1.5,
            tb.accent_h,
        )
        self.add_vertex(
            f"ttl_{tb.table_id}",
            gid,
            tb.title,
            f"text;html=0;strokeColor=none;fillColor=none;align=left;verticalAlign=middle;spacingLeft=8;fontFamily=Helvetica;fontSize=11.5;fontStyle=1;fontColor={C_TEXT_PRI};",
            0,
            tb.accent_h,
            tb.w,
            tb.header_h - tb.accent_h,
        )

        key_w = 42.0
        type_col_w = 76.0
        for idx, col in enumerate(tb.cols):
            ry = tb.row_top_rel(idx)
            rh = tb.row_height(idx)
            if idx > 0:
                self.add_line_inside(gid, 0.75, ry, tb.w - 0.75, ry, ROW_DIVIDER, 0.75)
            if col.key:
                kcolor = TOL["indigo"] if "PK" in col.key else (TOL["wine"] if "FK" in col.key else C_INK)
                self.add_vertex(
                    self.next_id("ck"),
                    gid,
                    col.key,
                    f"text;html=0;strokeColor=none;fillColor=none;align=left;verticalAlign=middle;spacingLeft=7;fontFamily=Helvetica;fontSize=8.5;fontStyle=1;fontColor={kcolor};",
                    0,
                    ry,
                    key_w,
                    rh,
                )
            fstyle = "1" if "PK" in col.key else "0"
            self.add_vertex(
                self.next_id("cn"),
                gid,
                col.name,
                f"text;html=0;strokeColor=none;fillColor=none;align=left;verticalAlign=middle;fontFamily=Helvetica;fontSize=10;fontStyle={fstyle};fontColor={C_TEXT_PRI};",
                key_w,
                ry,
                tb.w - key_w - type_col_w + 6,
                rh,
            )
            self.add_vertex(
                self.next_id("ct"),
                gid,
                col.dtype,
                f"text;html=0;strokeColor=none;fillColor=none;align=right;verticalAlign=middle;spacingRight=7;fontFamily=Helvetica;fontSize=8.8;fontStyle=0;fontColor={C_INK};",
                tb.w - type_col_w,
                ry,
                type_col_w,
                rh,
            )
        return tb

    def add_row_fk(
        self,
        parent_table: str,
        pk_col: str,
        parent_side: str,
        child_table: str,
        fk_col: str,
        child_side: str,
        waypoints: list[tuple[float, float]] | None = None,
        parent_dy: float = 0.0,
        child_dy: float = 0.0,
        mandatory_child: bool = False,
    ) -> None:
        assert parent_side in ("E", "W") and child_side in ("E", "W")
        src = self.tables[parent_table]
        dst = self.tables[child_table]
        pk_spec = src.col_spec(pk_col)
        fk_spec = dst.col_spec(fk_col)
        assert "PK" in pk_spec.key, f"{parent_table}.{pk_col} is not a PK"
        assert "FK" in fk_spec.key, f"{child_table}.{fk_col} is not marked FK"

        sx, sy = src.port(pk_col, parent_side, dy=parent_dy)
        dx, dy = dst.port(fk_col, child_side, dy=child_dy)

        exit_x = (sx - src.x) / src.w
        exit_y = (sy - src.y) / src.h
        entry_x = (dx - dst.x) / dst.w
        entry_y = (dy - dst.y) / dst.h

        parent_nn = "NN" in fk_spec.dtype
        start_marker = "ERmandOne" if parent_nn else "ERzeroToOne"
        end_marker = "ERoneToMany" if mandatory_child else "ERzeroToMany"

        edge_id = f"fk_{child_table}_{fk_col}_to_{parent_table}"
        style = (
            f"edgeStyle=none;rounded=0;html=0;strokeColor={C_INK};strokeWidth=1.25;"
            f"exitX={exit_x:.6f};exitY={exit_y:.6f};exitPerimeter=0;"
            f"entryX={entry_x:.6f};entryY={entry_y:.6f};entryPerimeter=0;"
            f"startArrow={start_marker};startFill=0;startSize=8;"
            f"endArrow={end_marker};endFill=0;endSize=9;"
        )

        cell = ET.SubElement(
            self.root,
            "mxCell",
            id=edge_id,
            value="",
            style=style,
            edge="1",
            parent="1",
            source=parent_table,
            target=child_table,
        )
        geom = ET.SubElement(cell, "mxGeometry", relative="1", **{"as": "geometry"})
        pts = waypoints or []
        if pts:
            arr = ET.SubElement(geom, "Array", **{"as": "points"})
            for px, py in pts:
                ET.SubElement(arr, "mxPoint", x=f"{px:g}", y=f"{py:g}")

        poly = [(sx, sy)] + list(pts) + [(dx, dy)]
        self.edge_polylines.append((edge_id, parent_table, child_table, poly))
        self.fk_pairs_drawn.add((child_table, fk_col, parent_table, pk_col))


def _build_schema_diagram(conn: sqlite3.Connection) -> MxBuilder:
    tables = [r[0] for r in conn.execute("SELECT name FROM sqlite_master WHERE type='table' ORDER BY name")]
    cnt = {t: conn.execute(f"SELECT COUNT(*) FROM {t}").fetchone()[0] for t in tables}

    b = MxBuilder(1992, 716)

    # Column 1: Model specification lookups
    c1_x, c1_w = 32, 216
    b.add_table(
        TableBox("target_types", "target_types", f"LOOKUP · {cnt['target_types']}", "lookup", c1_x, 84, c1_w, [
            ColSpec("PK", "code", "TEXT NN"),
            ColSpec("", "description", "TEXT NN"),
        ])
    )
    b.add_table(
        TableBox("modules", "modules", f"LOOKUP · {cnt['modules']}", "lookup", c1_x, 172, c1_w, [
            ColSpec("PK", "code", "TEXT NN"),
            ColSpec("", "title", "TEXT NN"),
            ColSpec("", "description", "TEXT NN"),
        ])
    )
    b.add_table(
        TableBox("value_sources", "value_sources", f"LOOKUP · {cnt['value_sources']}", "lookup", c1_x, 272, c1_w, [
            ColSpec("PK", "code", "TEXT NN"),
            ColSpec("", "description", "TEXT NN"),
        ])
    )

    # Column 2: Core model domain
    mt = b.add_table(
        TableBox("model_targets", "model_targets", f"CORE · {cnt['model_targets']}", "model", 312, 112, 264, [
            ColSpec("PK", "target_id", "TEXT NN"),
            ColSpec("FK", "target_type", "TEXT NN"),
            ColSpec("FK", "module", "TEXT NN"),
            ColSpec("", "latex_symbol", "TEXT"),
            ColSpec("", "name", "TEXT NN"),
            ColSpec("", "description", "TEXT NN"),
            ColSpec("FK", "unit", "TEXT"),
            ColSpec("", "model_value", "REAL"),
            ColSpec("FK", "value_source", "TEXT"),
            ColSpec("", "expression", "TEXT"),
            ColSpec("", "notes", "TEXT"),
        ])
    )

    # Column 3: M:N role bridge and shared units
    c3_x, c3_w = 656, 236
    te = b.add_table(
        TableBox("target_evidence", "target_evidence", f"BRIDGE · {cnt['target_evidence']}", "bridge", c3_x, 92, c3_w, [
            ColSpec("PK,FK", "target_id", "TEXT NN"),
            ColSpec("PK,FK", "evidence_id", "TEXT NN"),
            ColSpec("FK", "role", "TEXT NN"),
        ])
    )
    rl = b.add_table(
        TableBox("roles", "roles", f"LOOKUP · {cnt['roles']}", "lookup", c3_x, 198, c3_w, [
            ColSpec("PK", "code", "TEXT NN"),
            ColSpec("", "description", "TEXT NN"),
        ])
    )
    un = b.add_table(
        TableBox("units", "units", f"LOOKUP · {cnt['units']}", "lookup", c3_x, 344, c3_w, [
            ColSpec("PK", "unit", "TEXT NN"),
            ColSpec("", "dimension", "TEXT NN"),
            ColSpec("", "description", "TEXT NN"),
        ], first_row_h=34.0)
    )

    # Column 4: Empirical evidence
    ev = b.add_table(
        TableBox("evidence", "evidence", f"CORE · {cnt['evidence']}", "evidence", 976, 168, 284, [
            ColSpec("PK", "evidence_id", "TEXT NN"),
            ColSpec("FK", "source_citekey", "TEXT NN"),
            ColSpec("", "statement", "TEXT NN"),
            ColSpec("FK", "data_type", "TEXT NN"),
            ColSpec("FK", "value_origin", "TEXT"),
            ColSpec("", "value", "REAL"),
            ColSpec("", "lower", "REAL"),
            ColSpec("", "upper", "REAL"),
            ColSpec("FK", "spread_type", "TEXT"),
            ColSpec("FK", "unit", "TEXT"),
            ColSpec("FK", "dataset_id", "TEXT"),
            ColSpec("FK", "system_id", "TEXT NN"),
            ColSpec("FK", "assay_id", "TEXT"),
            ColSpec("", "conditions", "TEXT"),
            ColSpec("", "source_location", "TEXT"),
            ColSpec("", "conversion", "TEXT"),
            ColSpec("", "notes", "TEXT"),
        ], row_h=22.0)
    )

    # Column 5: Sources and evidence vocabularies
    c5_x, c5_w = 1356, 244
    so = b.add_table(
        TableBox("sources", "sources", f"DATA · {cnt['sources']}", "context", c5_x, 16, c5_w, [
            ColSpec("PK", "citekey", "TEXT NN"),
            ColSpec("", "authors", "TEXT NN"),
            ColSpec("", "year", "INT NN"),
            ColSpec("", "title", "TEXT NN"),
            ColSpec("", "journal", "TEXT"),
            ColSpec("UQ", "doi", "TEXT"),
            ColSpec("UQ", "pmid", "TEXT"),
        ])
    )
    dt = b.add_table(
        TableBox("data_types", "data_types", f"LOOKUP · {cnt['data_types']}", "lookup", c5_x, 196, c5_w, [
            ColSpec("PK", "code", "TEXT NN"),
            ColSpec("", "description", "TEXT NN"),
        ])
    )
    vo = b.add_table(
        TableBox("value_origins", "value_origins", f"LOOKUP · {cnt['value_origins']}", "lookup", c5_x, 272, c5_w, [
            ColSpec("PK", "code", "TEXT NN"),
            ColSpec("", "description", "TEXT NN"),
        ])
    )
    sp = b.add_table(
        TableBox("spread_types", "spread_types", f"LOOKUP · {cnt['spread_types']}", "lookup", c5_x, 346, c5_w, [
            ColSpec("PK", "code", "TEXT NN"),
            ColSpec("", "description", "TEXT NN"),
        ])
    )
    bs = b.add_table(
        TableBox("biological_systems", "biological_systems", f"LOOKUP · {cnt['biological_systems']}", "lookup", c5_x, 442, c5_w, [
            ColSpec("PK", "system_id", "TEXT NN"),
            ColSpec("", "name", "TEXT NN"),
            ColSpec("", "organism", "TEXT NN"),
            ColSpec("", "system_class", "TEXT NN"),
            ColSpec("", "tissue", "TEXT"),
        ])
    )
    ay = b.add_table(
        TableBox("assays", "assays", f"LOOKUP · {cnt['assays']}", "lookup", c5_x, 580, c5_w, [
            ColSpec("PK", "assay_id", "TEXT NN"),
            ColSpec("", "category", "TEXT NN"),
            ColSpec("", "description", "TEXT NN"),
        ])
    )

    # Column 6: Tabular datasets and dataset points
    c6_x, c6_w = 1672, 252
    dp = b.add_table(
        TableBox("dataset_points", "dataset_points", f"DATA · {cnt['dataset_points']}", "context", c6_x, 84, c6_w, [
            ColSpec("PK,FK", "dataset_id", "TEXT NN"),
            ColSpec("PK", "point_index", "INT NN"),
            ColSpec("", "series_label", "TEXT"),
            ColSpec("", "replicate", "INT"),
            ColSpec("", "x_value", "REAL"),
            ColSpec("", "x_label", "TEXT"),
            ColSpec("", "y_value", "REAL"),
            ColSpec("", "y_lower", "REAL"),
            ColSpec("", "y_upper", "REAL"),
            ColSpec("FK", "spread_type", "TEXT"),
            ColSpec("", "n_samples", "INT"),
            ColSpec("", "notes", "TEXT"),
        ])
    )
    ds = b.add_table(
        TableBox("datasets", "datasets", f"DATA · {cnt['datasets']}", "context", c6_x, 389, c6_w, [
            ColSpec("PK", "dataset_id", "TEXT NN"),
            ColSpec("FK", "series_type", "TEXT NN"),
            ColSpec("", "x_name", "TEXT NN"),
            ColSpec("FK", "x_unit", "TEXT"),
            ColSpec("", "y_name", "TEXT NN"),
            ColSpec("FK", "y_unit", "TEXT NN"),
            ColSpec("", "normalization", "TEXT"),
        ])
    )
    st = b.add_table(
        TableBox("series_types", "series_types", f"LOOKUP · {cnt['series_types']}", "lookup", c6_x, 580, c6_w, [
            ColSpec("PK", "code", "TEXT NN"),
            ColSpec("", "description", "TEXT NN"),
        ])
    )

    # Bottom-left legend
    lx, ly, lw, lh = 32, 498, 410, 148
    lg_id = "grp_legend"
    b.add_vertex(lg_id, "1", "", "group;html=0;", lx, ly, lw, lh)
    b.add_vertex(
        "box_legend",
        lg_id,
        "",
        f"rounded=0;html=0;fillColor={C_BG};strokeColor={C_GRID};strokeWidth=1.0;",
        0,
        0,
        lw,
        lh,
    )

    domains_leg = [
        (TOL["indigo"], "#ECEAF6", "Model targets"),
        (TOL["green"], "#E6F2EB", "Target–evidence links"),
        (TOL["wine"], "#F5E6EE", "Literature evidence"),
        (TOL["teal"], "#E4F3F0", "Sources and datasets"),
        (C_CLONE, "#F1F3F5", "Reference tables"),
    ]
    sy = 12
    for acc, fill, label in domains_leg:
        b.add_vertex(b.next_id("sw"), lg_id, "", f"rounded=0;html=0;fillColor={fill};strokeColor={C_INK};strokeWidth=1;", 12, sy + 2, 16, 11)
        b.add_vertex(b.next_id("swa"), lg_id, "", f"rounded=0;html=0;fillColor={acc};strokeColor=none;", 12.5, sy + 2.5, 15, 3)
        b.add_vertex(
            b.next_id("swl"),
            lg_id,
            label,
            f"text;html=0;strokeColor=none;fillColor=none;align=left;verticalAlign=middle;fontFamily=Helvetica;fontSize=9.6;fontColor={C_TEXT_PRI};",
            36,
            sy,
            148,
            15,
        )
        sy += 19

    b.add_line_inside(lg_id, 196, 12, 196, 108, ROW_DIVIDER, 1.0)

    sym_rows = [
        ("startArrow=ERmandOne;startFill=0;startSize=8;endArrow=none;", "Exactly one (1)"),
        ("startArrow=ERzeroToOne;startFill=0;startSize=8;endArrow=none;", "Zero or one (0..1)"),
        ("startArrow=none;endArrow=ERoneToMany;endFill=0;endSize=9;", "One or many (1..N)"),
        ("startArrow=none;endArrow=ERzeroToMany;endFill=0;endSize=9;", "Zero or many (0..N)"),
    ]
    ry_sym = 14
    for arrow_style, desc in sym_rows:
        cid = b.next_id("sym")
        cell = ET.SubElement(
            b.root,
            "mxCell",
            id=cid,
            value="",
            style=f"edgeStyle=none;rounded=0;html=0;strokeColor={C_INK};strokeWidth=1.25;{arrow_style}",
            edge="1",
            parent=lg_id,
        )
        geom = ET.SubElement(cell, "mxGeometry", relative="1", **{"as": "geometry"})
        ET.SubElement(geom, "mxPoint", x="210", y=f"{ry_sym + 8:g}", **{"as": "sourcePoint"})
        ET.SubElement(geom, "mxPoint", x="248", y=f"{ry_sym + 8:g}", **{"as": "targetPoint"})
        b.add_vertex(
            b.next_id("syml"),
            lg_id,
            desc,
            f"text;html=0;strokeColor=none;fillColor=none;align=left;verticalAlign=middle;fontFamily=Helvetica;fontSize=9.6;fontColor={C_TEXT_PRI};",
            256,
            ry_sym,
            144,
            15,
        )
        ry_sym += 23

    b.add_line_inside(lg_id, 12, 116, lw - 12, 116, ROW_DIVIDER, 1.0)
    b.add_vertex(
        b.next_id("kb1"),
        lg_id,
        "PK: primary key  ·  FK: foreign key  ·  UQ: unique  ·  NN: not null",
        f"text;html=0;strokeColor=none;fillColor=none;align=center;verticalAlign=middle;fontFamily=Helvetica;fontSize=9.2;fontColor={C_TEXT_PRI};",
        10,
        122,
        lw - 20,
        18,
    )

    # All 20 row-level foreign-key edges
    tt = b.tables["target_types"]
    mo = b.tables["modules"]

    b.add_row_fk("target_types", "code", "E", "model_targets", "target_type", "W", waypoints=[(280, tt.row_y("code")), (280, mt.row_y("target_type"))])
    b.add_row_fk("modules", "code", "E", "model_targets", "module", "W", waypoints=[(280, mo.row_y("code")), (280, mt.row_y("module"))])
    b.add_row_fk("value_sources", "code", "E", "model_targets", "value_source", "W")
    b.add_row_fk("model_targets", "target_id", "E", "target_evidence", "target_id", "W", waypoints=[(616, mt.row_y("target_id")), (616, te.row_y("target_id"))])
    b.add_row_fk("roles", "code", "W", "target_evidence", "role", "W", waypoints=[(628, rl.row_y("code")), (628, te.row_y("role"))])
    b.add_row_fk("evidence", "evidence_id", "W", "target_evidence", "evidence_id", "E", waypoints=[(934, ev.row_y("evidence_id")), (934, te.row_y("evidence_id"))], mandatory_child=True)

    b.add_row_fk("units", "unit", "W", "model_targets", "unit", "E", parent_dy=-8.0, waypoints=[(616, un.row_y("unit", -8.0)), (616, mt.row_y("unit"))])
    b.add_row_fk("units", "unit", "E", "evidence", "unit", "W", parent_dy=-8.0, waypoints=[(934, un.row_y("unit", -8.0)), (934, ev.row_y("unit"))])
    b.add_row_fk("units", "unit", "W", "datasets", "x_unit", "E", parent_dy=8.0, waypoints=[(628, un.row_y("unit", 8.0)), (628, 696), (1964, 696), (1964, ds.row_y("x_unit"))])
    b.add_row_fk("units", "unit", "E", "datasets", "y_unit", "E", parent_dy=8.0, waypoints=[(922, un.row_y("unit", 8.0)), (922, 682), (1950, 682), (1950, ds.row_y("y_unit"))])

    b.add_row_fk("sources", "citekey", "W", "evidence", "source_citekey", "E", waypoints=[(1324, so.row_y("citekey")), (1324, ev.row_y("source_citekey"))])
    b.add_row_fk("data_types", "code", "W", "evidence", "data_type", "E", waypoints=[(1308, dt.row_y("code")), (1308, ev.row_y("data_type"))])
    b.add_row_fk("value_origins", "code", "W", "evidence", "value_origin", "E", waypoints=[(1308, vo.row_y("code")), (1308, ev.row_y("value_origin"))])
    b.add_row_fk("spread_types", "code", "W", "evidence", "spread_type", "E", waypoints=[(1308, sp.row_y("code")), (1308, ev.row_y("spread_type"))])
    b.add_row_fk("datasets", "dataset_id", "W", "evidence", "dataset_id", "E")
    b.add_row_fk("biological_systems", "system_id", "W", "evidence", "system_id", "E", waypoints=[(1320, bs.row_y("system_id")), (1320, ev.row_y("system_id"))])
    b.add_row_fk("assays", "assay_id", "W", "evidence", "assay_id", "E", waypoints=[(1304, ay.row_y("assay_id")), (1304, ev.row_y("assay_id"))])

    b.add_row_fk("spread_types", "code", "E", "dataset_points", "spread_type", "W", waypoints=[(1636, sp.row_y("code")), (1636, dp.row_y("spread_type"))])
    b.add_row_fk("datasets", "dataset_id", "E", "dataset_points", "dataset_id", "E", waypoints=[(1950, ds.row_y("dataset_id")), (1950, dp.row_y("dataset_id"))], mandatory_child=True)
    b.add_row_fk("series_types", "code", "W", "datasets", "series_type", "W", waypoints=[(1648, st.row_y("code")), (1648, ds.row_y("series_type"))])

    return b


def _strip_light_dark(svg_text: str) -> str:
    pat = re.compile(r"light-dark\(\s*([^,()]+?)\s*,\s*[^()]+\)")
    prev = None
    while prev != svg_text:
        prev = svg_text
        svg_text = pat.sub(r"\1", svg_text)
    return svg_text


def render_evidence_database_schema(conn: sqlite3.Connection, out_dir: Path) -> list[Path]:
    """Supplementary Figure S2: Row-level ER diagram of evidence.sqlite."""
    out_dir.mkdir(parents=True, exist_ok=True)
    drawio_path = out_dir / "fig_s2_evidence_database_schema.drawio"
    svg_path = out_dir / "fig_s2_evidence_database_schema.svg"
    pdf_path = out_dir / "fig_s2_evidence_database_schema.pdf"
    png_path = out_dir / "fig_s2_evidence_database_schema.png"

    builder = _build_schema_diagram(conn)
    ET.indent(builder.mxfile, space="  ")
    xml_bytes = ET.tostring(builder.mxfile, encoding="utf-8", xml_declaration=False)
    drawio_path.write_bytes(xml_bytes + b"\n")

    drawio_bin = shutil.which("drawio") or shutil.which("draw.io")
    bundled_svg = HERE / "schemes" / "fig_s2_evidence_database_schema.svg"
    exported_ok = False
    if drawio_bin:
        res = subprocess.run(
            [
                drawio_bin,
                "-x",
                "-f",
                "svg",
                "--svg-theme",
                "light",
                "--border",
                "16",
                "-o",
                str(svg_path),
                "--no-sandbox",
                str(drawio_path),
            ],
            capture_output=True,
            text=True,
        )
        exported_ok = res.returncode == 0 and svg_path.exists()
    if not exported_ok:
        if bundled_svg.exists():
            shutil.copyfile(bundled_svg, svg_path)
        else:
            raise RuntimeError(
                f"drawio CLI unavailable or headless export failed for {drawio_path}, and fallback {bundled_svg} not found"
            )
    svg_clean = _strip_light_dark(svg_path.read_text(encoding="utf-8"))
    assert "foreignObject" not in svg_clean, "Unexpected foreignObject in exported schema SVG!"
    assert "Text is not SVG" not in svg_clean, "Unexpected SVG text fallback warning!"
    svg_path.write_text(svg_clean, encoding="utf-8")

    subprocess.run(["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)], check=True)
    subprocess.run(
        ["rsvg-convert", "-d", "300", "-p", "300", "-b", "white", "-f", "png", "-o", str(png_path), str(svg_path)],
        check=True,
    )
    return [drawio_path, svg_path, pdf_path, png_path]


# ==============================================================================
# Public Entry Point & CLI
# ==============================================================================
def generate_all(out_dir: Path) -> list[Path]:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    generated: list[Path] = []

    with sqlite3.connect(f"file:{DB_PATH}?mode=ro", uri=True) as conn:
        generated.extend(render_fig_r2b_evidence_grounding(conn, out_dir))
        generated.extend(render_fig_s2b_evidence_coverage_atlas(conn, out_dir))
        generated.extend(render_evidence_database_schema(conn, out_dir))

    obs_rows = load_observables_table()
    generated.extend(render_fig_v1_validation_windows(obs_rows, out_dir))
    generated.extend(render_fig_v2_calibration_windows(obs_rows, out_dir))

    generated.extend(render_fig_s3_calibration_pipeline(out_dir))
    generated.extend(render_fig_s1_macrostep_schedule(out_dir))
    return generated


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Generate calibration, validation, database grounding, and macro-step figures."
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=HERE / "output",
        help="Output directory for exported figures (default: release_code/figures/output)",
    )
    args = parser.parse_args()
    outputs = generate_all(args.out_dir)
    print(f"Generated {len(outputs)} files in {args.out_dir}")


if __name__ == "__main__":
    main()
