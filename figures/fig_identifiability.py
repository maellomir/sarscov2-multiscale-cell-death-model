#!/usr/bin/env python3
"""
Standalone generator for practical and predictive parameter identifiability figures
(Main Figure 8; Supplementary Figures S8 and S9).

Outputs into `--out-dir`:
  - Main Fig. 8:  fig_r3_identifiability_overview.{svg,pdf,png}
  - Supp Fig. S8: fig_s3_identifiability_atlas_99params.{svg,pdf,png}
  - Supp Fig. S9: fig_s3b_profile_bowls_gallery.{svg,pdf,png}
"""

from __future__ import annotations

import argparse
import math
import statistics
import sys
from collections import Counter
from pathlib import Path
from typing import Sequence

HERE = Path(__file__).resolve().parent
RELEASE_ROOT = HERE.parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from plot_style import (  # noqa: E402
    C_BG,
    C_GRID,
    C_INK,
    C_TEXT_PRI,
    DOUBLE_W_PT,
    FONT_STACK,
    FS_LETTER,
    SW_AXIS,
    SW_EMPH,
    SW_GRID,
    SW_TICK,
    TOL,
    SnakeRow,
    SvgCanvas,
    read_csv_rows,
    sfloat,
    sint,
)

SEC23_DIR = RELEASE_ROOT / "results" / "03_identifiability_and_sensitivity"
MASTER_99_CSV = SEC23_DIR / "identifiability_master_99params.csv"
HALTON_450_CSV = SEC23_DIR / "identifiability_halton_450vectors.csv"
IMMUNE_SCANS_CSV = SEC23_DIR / "identifiability_immune_12params_scans.csv"
ENS_SMALL3D_CSV = SEC23_DIR / "identifiability_predictive_ensemble_small3d.csv"
ENS_FULL800_CSV = SEC23_DIR / "identifiability_predictive_ensemble_full800.csv"
PROFILES_DIR = SEC23_DIR / "identifiability_profiles"

CLASS_SPEC = {
    "two_sided": ("Two-sided", TOL["indigo"], "circle"),
    "lower_bounded": ("Lower-bounded", TOL["teal"], "triangle"),
    "upper_bounded": ("Upper-bounded", TOL["purple"], "square"),
    "prior_bounded": ("Prior-bounded", TOL["olive"], "diamond"),
    "plateau": ("Unconstrained", TOL["wine"], "hexagon"),
}

CLASS_ORDER = ("two_sided", "lower_bounded", "upper_bounded", "prior_bounded", "plateau")

PATHWAY_SUPERGROUPS = [
    ("Viral and IFN signaling", ("virus", "signaling")),
    ("TNF, NF-κB and apoptosis", ("tnf_nfkb", "caspase_switch", "apoptosis")),
    ("Necroptosis, GSDME and ROS", ("necroptosis", "pyroptosis", "stress")),
    ("Tissue and immune", ("epithelium", "macrophage", "nk", "neutrophil", "mechanics", "extracellular")),
]

TOKEN_DISPLAY = {
    "vrna": "vRNA",
    "avp": "AVP",
    "vir": "vir",
    "asm": "asm",
    "exp": "exp",
    "rep": "rep",
    "deg": "deg",
    "syn": "syn",
    "act": "act",
    "deact": "deact",
    "dis": "dis",
    "ins": "ins",
    "imp": "imp",
    "rec": "rec",
    "rel": "rel",
    "ub": "Ub",
    "inhib": "inh",
    "isgf3": "ISGF3",
    "adar1": "ADAR1",
    "asting": "aSTING",
    "sting": "STING",
    "amda5": "aMDA5",
    "mda5": "MDA5",
    "irf1": "IRF1",
    "cgamp": "cGAMP",
    "ikk": "IKK",
    "aikk": "aIKK",
    "pstat2": "pSTAT2",
    "stat1": "STAT1",
    "stat2": "STAT2",
    "ifnar": "IFNAR",
    "ifngr": "IFNGR",
    "ifnlr": "IFNLR",
    "zbp1": "ZBP1",
    "azbp1": "aZBP1",
    "tnfr1": "TNFR1",
    "c1": "CI",
    "c1_ub": "CI-Ub",
    "ciap": "cIAP",
    "flipl": "FLIP-L",
    "flips": "FLIP-S",
    "ikb": "IκB",
    "nfkb": "NF-κB",
    "ripk1": "RIPK1",
    "rripk1": "rRIPK1",
    "fadd": "FADD",
    "casp8": "CASP8",
    "plat": "plat",
    "on": "on",
    "off": "off",
    "mlkl": "MLKL",
    "pmlkl": "pMLKL",
    "mpmlkl": "mpMLKL",
    "anec": "aNec",
    "snec": "sNec",
    "seed": "seed",
    "zna": "Z-RNA",
    "abaxbak": "aBAX/BAK",
    "baxbak": "BAX/BAK",
    "tbid": "tBID",
    "acasp9": "aCASP9",
    "casp9": "CASP9",
    "casp3": "CASP3",
    "acasp3": "aCASP3",
    "momp": "MOMP",
    "cparp": "cPARP",
    "prot": "prot",
    "cleav": "cleav",
    "xiap": "XIAP",
    "gsdme": "GSDME",
    "ros": "ROS",
    "damp": "DAMP",
    "gzmb": "GzmB",
    "gj": "gj",
    "cxcl10": "CXCL10",
    "coop": "coop",
    "mac": "mac",
    "il12": "IL-12",
    "sec": "sec",
    "nk": "NK",
    "recog": "recog",
    "half": "half",
    "neu": "neu",
    "fms": "FMS",
    "vital": "vital",
    "min": "min",
    "max": "max",
    "chemotaxis": "chemotax",
    "hs": "HS",
    "ecm": "ECM",
    "endo": "endo",
    "tnf": "TNF",
}


def _xml_esc(s: str) -> str:
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def format_param_math_parts(param: str) -> tuple[str, str]:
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
        rest = ",".join(TOKEN_DISPLAY.get(tok, tok) for tok in parts[1:])
        return ("K", f"0.5,{rest}" if rest else "0.5")
    head_map = {"tau": "τ"}
    head = head_map.get(parts[0], parts[0])
    if len(parts) == 1:
        return (head, "")
    subs = ",".join(TOKEN_DISPLAY.get(tok, tok) for tok in parts[1:])
    return (head, subs)


def safe_log10_ratio(val: float, v0: float, zero_floor_mult: float = 1e-3) -> float:
    if v0 <= 0.0:
        return 0.0
    v_eff = max(val, v0 * zero_floor_mult) if val <= 0.0 else val
    return math.log10(v_eff / v0)


def load_master_99() -> list[SnakeRow]:
    rows = read_csv_rows(MASTER_99_CSV)
    rows.sort(key=lambda r: sint(r["param_idx"]))
    assert len(rows) == 99, f"Expected 99 rows in {MASTER_99_CSV.name}, got {len(rows)}"
    return rows


def load_halton_fail_distributions() -> list[tuple[str, list[int]]]:
    rows = read_csv_rows(HALTON_450_CSV)
    modes = [
        ("±10%", "pm10pct"),
        ("±30%", "pm30pct"),
        ("0.25–4×", "wide_x4"),
    ]
    out: list[tuple[str, list[int]]] = []
    for lbl, tag in modes:
        fails = sorted(sint(r["n_fail_75"]) for r in rows if str(r["cloud_mode"]) == tag)
        if fails:
            out.append((lbl, fails))
    return out


def load_axis_profile_points(axis_id: int) -> list[SnakeRow]:
    fp = PROFILES_DIR / f"axis_{axis_id:02d}_profile.csv"
    return read_csv_rows(fp)


def load_t3d_param_points(immune_scan_rows: Sequence[SnakeRow], param_idx: int, v0: float) -> list[tuple[float, float]]:
    pts = [(sfloat(r["val"]), sfloat(r["ens_sum_miss"])) for r in immune_scan_rows if sint(r["param_idx"]) == param_idx]
    pts.append((v0, 0.0))
    pts.sort(key=lambda x: x[0])
    dedup: list[tuple[float, float]] = []
    for v, j in pts:
        if not dedup or abs(v - dedup[-1][0]) > 1e-9 * max(1.0, abs(v)):
            dedup.append((v, j))
        else:
            dedup[-1] = (v, min(j, dedup[-1][1]))
    return dedup


def draw_math_param_title(cv: SvgCanvas, cx: float, y: float, param: str, subtitle: str, size: float = 8.8) -> None:
    head, sub = format_param_math_parts(param)
    if sub:
        sym = (
            f'<tspan font-style="italic" font-weight="bold">{_xml_esc(head)}</tspan>'
            f'<tspan font-size="{size * 0.70:.2f}" font-weight="bold" dy="1.8">{_xml_esc(sub)}</tspan>'
        )
    else:
        sym = f'<tspan font-style="italic" font-weight="bold">{_xml_esc(head)}</tspan>'
    cv.els.append(
        f'<text x="{cx:.2f}" y="{y:.2f}" font-family=\'{FONT_STACK}\' font-size="{size:.2f}" '
        f'fill="{C_TEXT_PRI}" text-anchor="middle">{sym}</text>'
    )
    if subtitle:
        cv.text(cx, y + 9.8, subtitle, size=7.2, fill=C_INK, anchor="middle")


def draw_theta_ratio_xlabel(cv: SvgCanvas, cx: float, y: float, size: float = 8.2) -> None:
    cv.els.append(
        f'<text x="{cx:.2f}" y="{y:.2f}" font-family=\'{FONT_STACK}\' font-size="{size:.2f}" '
        f'font-weight="bold" fill="{C_TEXT_PRI}" text-anchor="middle">'
        '<tspan font-style="italic">θ</tspan> / <tspan font-style="italic">θ</tspan>'
        f'<tspan font-size="{size * 0.68:.2f}" dy="1.6">0</tspan></text>'
    )


def choose_clean_log_ticks(lo_l10: float, hi_l10: float) -> list[tuple[float, str]]:
    span = hi_l10 - lo_l10
    cands: list[tuple[float, str]] = []
    if span <= 1.85:
        raw = [0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0, 20.0, 50.0]
        for rv in raw:
            lv = math.log10(rv)
            if lo_l10 - 0.02 <= lv <= hi_l10 + 0.02:
                lbl = f"{rv:g}"
                cands.append((lv, lbl))
        min_gap = max(0.18, span * 0.20)
        filtered: list[tuple[float, str]] = []
        for lv, lbl in cands:
            if not filtered or (lv - filtered[-1][0]) >= min_gap or lbl == "1":
                if filtered and lbl == "1" and (lv - filtered[-1][0]) < min_gap * 0.85:
                    filtered[-1] = (lv, lbl)
                else:
                    filtered.append((lv, lbl))
        return filtered
    if span <= 4.35:
        for exp in range(-4, 6):
            lv = float(exp)
            if lo_l10 - 0.04 <= lv <= hi_l10 + 0.04:
                if exp == 0:
                    lbl = "1"
                elif exp == -1:
                    lbl = "0.1"
                elif exp == -2 and hi_l10 <= 0.65:
                    lbl = "0.01"
                elif exp == 1:
                    lbl = "10"
                else:
                    lbl = f"10^{exp}"
                cands.append((lv, lbl))
        return cands
    step_e = 2 if span <= 7.2 else 3
    picked = [0]
    for k in range(1, 10):
        if -k * step_e >= lo_l10 - 0.08:
            picked.append(-k * step_e)
        if k * step_e <= hi_l10 + 0.08:
            picked.append(k * step_e)
    picked = sorted(set(picked))
    out: list[tuple[float, str]] = []
    for e in picked:
        if e == 0:
            out.append((0.0, "1"))
        elif e == -1:
            out.append((-1.0, "0.1"))
        elif e == 1:
            out.append((1.0, "10"))
        else:
            out.append((float(e), f"10^{e}"))
    return out


def render_log10_tick_text(cv: SvgCanvas, px: float, py: float, lbl: str, size: float = 7.6) -> None:
    if "^" in lbl:
        base, exp = lbl.split("^", 1)
        exp_disp = exp.replace("-", "−")
        cv.els.append(
            f'<text x="{px:.2f}" y="{py:.2f}" font-family=\'{FONT_STACK}\' font-size="{size:.2f}" '
            f'fill="{C_INK}" text-anchor="middle">'
            f'{base}<tspan font-size="{size * 0.72:.2f}" dy="-2.8">{exp_disp}</tspan></text>'
        )
    else:
        cv.text(px, py, lbl, size=size, fill=C_INK, anchor="middle")


def draw_reopt_profile_panel(
    cv: SvgCanvas,
    x0: float,
    y0: float,
    w: float,
    h: float,
    mrow: SnakeRow,
    immune_scan_rows: Sequence[SnakeRow],
    ymax: float,
    yticks: Sequence[tuple[float, str]],
    show_ylabel: bool = False,
    subtitle_override: str | None = None,
    xlim_l10_override: tuple[float, float] | None = None,
    ylabel_prefix: str = "Calibration penalty",
    ylabel_offset: float = 26.5,
) -> None:
    par = str(mrow["param"])
    v0 = sfloat(mrow["v0"])
    aid = sint(mrow["axis_id"])
    uclass = str(mrow["ident_class"])
    cls_lbl, _, _ = CLASS_SPEC[uclass]
    sub_lbl = subtitle_override if subtitle_override is not None else cls_lbl

    draw_math_param_title(cv, x0 + 0.5 * w, y0 - 13.0, par, sub_lbl, size=8.6)

    is_t3d_only = aid == 0
    froz_pts_raw: list[tuple[float, float]] = []
    reopt_pts_raw: list[tuple[float, float]] = []
    cap_hi = ymax * 20.0

    if not is_t3d_only:
        prows = load_axis_profile_points(aid)
        for r in prows:
            val = sfloat(r["val"])
            lr = safe_log10_ratio(val, v0, 1e-3)
            dp = sfloat(r["d_prior_self"], 0.0)
            jf = min(cap_hi, sfloat(r["j_frozen"]) + dp)
            jr = min(cap_hi, sfloat(r["j_total_with_prior"]))
            froz_pts_raw.append((lr, jf))
            reopt_pts_raw.append((lr, jr))
    else:
        pts3 = load_t3d_param_points(immune_scan_rows, sint(mrow["param_idx"]), v0)
        for val, jm in pts3:
            lr = safe_log10_ratio(val, v0, 1e-3)
            reopt_pts_raw.append((lr, min(cap_hi, jm)))

    all_lr = [p[0] for p in reopt_pts_raw]
    if xlim_l10_override is not None:
        xa, xb = xlim_l10_override
    else:
        xa = min(-0.35, min(all_lr) - 0.04)
        xb = max(0.35, max(all_lr) + 0.04)

    xticks = choose_clean_log_ticks(xa, xb)

    def sx(v: float) -> float:
        return x0 + (v - xa) / max(xb - xa, 1e-9) * w

    def sy_raw(v: float) -> float:
        return y0 + h - (v / max(ymax, 1e-9)) * h

    def sy(v: float) -> float:
        vc = min(max(v, 0.0), ymax)
        return y0 + h - (vc / max(ymax, 1e-9)) * h

    cv.rect(x0, y0, w, h, fill=C_BG)

    # Shaded feasible interval where J_prof == 0
    lo_l10 = max(xa, min(xb, safe_log10_ratio(sfloat(mrow["prof_lo"]), v0, 1e-3)))
    hi_l10 = max(xa, min(xb, safe_log10_ratio(sfloat(mrow["prof_hi"]), v0, 1e-3)))
    if hi_l10 > lo_l10 + 0.008:
        cv.rect(sx(lo_l10), y0, sx(hi_l10) - sx(lo_l10), h, fill=TOL["cyan"], opacity=0.22)

    for xv, _ in xticks:
        if xa <= xv <= xb:
            cv.line(sx(xv), y0, sx(xv), y0 + h, stroke=C_GRID, sw=SW_GRID)
    for yv, _ in yticks:
        if 0.0 <= yv <= ymax:
            cv.line(x0, sy(yv), x0 + w, sy(yv), stroke=C_GRID, sw=SW_GRID)

    # Vertical baseline reference line at theta / theta_0 = 1
    if xa <= 0.0 <= xb:
        bx = sx(0.0)
        cv.els.append(
            f'<line x1="{bx:.2f}" y1="{y0:.2f}" x2="{bx:.2f}" y2="{y0 + h:.2f}" '
            f'stroke="#888888" stroke-width="0.95" stroke-dasharray="0.1,2.6" stroke-linecap="round"/>'
        )

    # Clip penalty curves strictly to the plot frame
    pidx_cur = sint(mrow["param_idx"])
    clip_id = f"clip_p_{pidx_cur}_{int(round(x0))}_{int(round(y0))}"
    cv.els.append(
        f'<defs><clipPath id="{clip_id}">'
        f'<rect x="{x0:.2f}" y="{y0 - 2.5:.2f}" width="{w:.2f}" height="{h + 3.5:.2f}"/>'
        f'</clipPath></defs>'
        f'<g clip-path="url(#{clip_id})">'
    )

    # On axis #84 (k_cgamp_gj), frozen and re-optimized profiles virtually coincide;
    # apply a slight -1.6 pt offset with a white halo so both traces remain distinct.
    main_col = TOL["green"] if is_t3d_only else TOL["indigo"]
    if pidx_cur == 84 and len(froz_pts_raw) >= 2 and len(reopt_pts_raw) >= 2:
        cv.polyline([(sx(lx), sy_raw(jy)) for lx, jy in reopt_pts_raw], stroke=main_col, sw=SW_EMPH)
        froz_disp = [(sx(lx), sy_raw(jy) - (1.65 if jy > 1e-6 else 1.15)) for lx, jy in froz_pts_raw]
        cv.polyline(froz_disp, stroke=C_BG, sw=2.10, opacity=0.80)
        cv.polyline(froz_disp, stroke=C_INK, sw=1.18, dash="3.4,2.0")
    else:
        if froz_pts_raw and len(froz_pts_raw) >= 2:
            cv.polyline([(sx(lx), sy_raw(jy)) for lx, jy in froz_pts_raw], stroke=C_INK, sw=1.15, dash="3.4,2.0")
        if len(reopt_pts_raw) >= 2:
            cv.polyline([(sx(lx), sy_raw(jy)) for lx, jy in reopt_pts_raw], stroke=main_col, sw=SW_EMPH)

    cv.els.append("</g>")

    # Plot markers only for points inside the visible window [xa, xb] x [0, ymax]
    r_vis = [(lx, jy) for lx, jy in reopt_pts_raw if xa - 0.02 <= lx <= xb + 0.02 and 0.0 <= jy <= ymax + 1e-9]
    last_zero_px = -1e9
    for idx_pt, (lx, jy) in enumerate(r_vis):
        px_i, py_i = sx(lx), sy_raw(jy)
        is_flat_zero = (jy <= 1e-9) and (0 < idx_pt < len(r_vis) - 1) and (abs(lx) > 0.015)
        if is_flat_zero and (px_i - last_zero_px) < 4.8:
            continue
        cv.marker(px_i, py_i, 1.55, shape="circle", fill=main_col, stroke=C_BG, sw=0.38)
        if jy <= 1e-9:
            last_zero_px = px_i

    cv.line(x0, y0 + h, x0 + w, y0 + h, stroke=C_INK, sw=SW_AXIS)
    cv.line(x0, y0, x0, y0 + h, stroke=C_INK, sw=SW_AXIS)

    for xv, xlbl in xticks:
        if xa - 1e-6 <= xv <= xb + 1e-6:
            px = sx(xv)
            cv.line(px, y0 + h, px, y0 + h + 3.0, stroke=C_INK, sw=SW_TICK)
            render_log10_tick_text(cv, px, y0 + h + 11.2, xlbl, size=7.5)

    for yv, ylbl in yticks:
        if -1e-6 <= yv <= ymax + 1e-6:
            py = sy(yv)
            cv.line(x0 - 3.0, py, x0, py, stroke=C_INK, sw=SW_TICK)
            cv.text(x0 - 5.0, py + 2.6, ylbl, size=7.5, fill=C_INK, anchor="end")

    draw_theta_ratio_xlabel(cv, x0 + 0.5 * w, y0 + h + 22.5, size=8.0)
    if show_ylabel:
        cv.els.append(
            f'<text x="{x0 - ylabel_offset:.2f}" y="{y0 + 0.5 * h:.2f}" font-family=\'{FONT_STACK}\' font-size="8.3" '
            f'font-weight="bold" fill="{C_TEXT_PRI}" text-anchor="middle" '
            f'transform="rotate(-90.0 {x0 - ylabel_offset:.2f} {y0 + 0.5 * h:.2f})">'
            f'{_xml_esc(ylabel_prefix)} <tspan font-style="italic">J</tspan>(<tspan font-style="italic">θ</tspan>)</text>'
        )


# ==============================================================================
# 1. Main Fig. 8: Parameter Identifiability Overview (fig_r3)
# ==============================================================================
def render_fig_r3_identifiability_overview(
    master_rows: Sequence[SnakeRow],
    immune_scan_rows: Sequence[SnakeRow],
    out_dir: Path,
) -> list[Path]:
    w_r3 = 510.0
    cv = SvgCanvas(w_r3, 598.0)
    by_idx = {sint(r["param_idx"]): r for r in master_rows}

    # Panel A: Identifiability classes across four pathway supergroups
    ax_x0, ax_y0, ax_w, ax_h = 108.0, 28.0, 192.0, 102.0
    cv.text(8.0, 17.5, "A", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(ax_x0 + 0.5 * ax_w, 17.0, "Identifiability by pathway group", size=9.2, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    for pct in (0, 25, 50, 75, 100):
        px = ax_x0 + (pct / 100.0) * ax_w
        cv.line(px, ax_y0, px, ax_y0 + ax_h, stroke=C_GRID, sw=SW_GRID)

    bar_h = 16.5
    row_step = ax_h / 4.0
    for gi, (grp_lbl, mods) in enumerate(PATHWAY_SUPERGROUPS):
        yc = ax_y0 + (gi + 0.5) * row_step
        sub = [r for r in master_rows if r["module"] in mods]
        ntot = len(sub)
        cnts = Counter(str(r["ident_class"]) for r in sub)
        cv.text(ax_x0 - 5.5, yc + 2.7, grp_lbl, size=7.25, fill=C_TEXT_PRI, anchor="end")

        cur_x = ax_x0
        for ck in CLASS_ORDER:
            n_c = cnts[ck]
            if n_c == 0:
                continue
            seg_w = (n_c / float(ntot)) * ax_w
            _, col, _ = CLASS_SPEC[ck]
            cv.rect(cur_x, yc - 0.5 * bar_h, seg_w, bar_h, fill=col, stroke=C_BG, sw=0.55)
            if seg_w >= 6.4:
                cv.text(
                    cur_x + 0.5 * seg_w,
                    yc + 2.5,
                    str(n_c),
                    size=6.8 if seg_w < 10.0 else 7.1,
                    fill=C_BG,
                    weight="bold",
                    anchor="middle",
                )
            cur_x += seg_w

    cv.line(ax_x0, ax_y0, ax_x0, ax_y0 + ax_h, stroke=C_INK, sw=SW_AXIS)
    cv.line(ax_x0, ax_y0 + ax_h, ax_x0 + ax_w, ax_y0 + ax_h, stroke=C_INK, sw=SW_AXIS)
    for pct in (0, 25, 50, 75, 100):
        px = ax_x0 + (pct / 100.0) * ax_w
        cv.line(px, ax_y0 + ax_h, px, ax_y0 + ax_h + 3.0, stroke=C_INK, sw=SW_TICK)
        cv.text(px, ax_y0 + ax_h + 11.2, f"{pct}%", size=7.3, fill=C_INK, anchor="middle")
    cv.text(ax_x0 + 0.5 * ax_w, ax_y0 + ax_h + 22.5, "Calibrated parameters (%)", size=8.0, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    ly_a1, ly_a2 = 169.0, 182.0
    leg_a1 = [(84.0, "two_sided"), (148.0, "lower_bounded"), (224.0, "upper_bounded")]
    leg_a2 = [(122.0, "prior_bounded"), (200.0, "plateau")]
    for lx, ck in leg_a1:
        lbl, col, _ = CLASS_SPEC[ck]
        cv.rect(lx, ly_a1 - 6.1, 7.6, 6.8, fill=col, stroke=C_INK, sw=0.40, rx=0.8)
        cv.text(lx + 10.2, ly_a1 - 0.3, lbl, size=7.0, fill=C_TEXT_PRI)
    for lx, ck in leg_a2:
        lbl, col, _ = CLASS_SPEC[ck]
        cv.rect(lx, ly_a2 - 6.1, 7.6, 6.8, fill=col, stroke=C_INK, sw=0.40, rx=0.8)
        cv.text(lx + 10.2, ly_a2 - 0.3, lbl, size=7.0, fill=C_TEXT_PRI)

    # Panel B: Multivariate Halton perturbation audit across 450 joint vectors
    bx_x0, bx_y0, bx_w, bx_h = 358.0, 28.0, 140.0, 102.0
    cv.text(318.0, 17.5, "B", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(bx_x0 + 0.5 * bx_w, 17.0, "Joint parameter perturbations", size=9.2, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    halt_dists = load_halton_fail_distributions()
    ymax_b = 45.0
    xticks_b = [(1.0, "±10%"), (2.0, "±30%"), (3.0, "4-fold")]
    yticks_b = [(0.0, "0"), (15.0, "15"), (30.0, "30"), (45.0, "45")]
    sx_b, sy_b = cv.axes_2d(
        bx_x0,
        bx_y0,
        bx_w,
        bx_h,
        xlim=(0.45, 3.55),
        ylim=(-2.2, ymax_b),
        xticks=xticks_b,
        yticks=yticks_b,
        xlabel="Perturbation range",
        ylabel="Violated intervals",
        xgrid=False,
        ygrid=True,
        ylabel_offset=24.5,
        xlabel_offset=22.5,
    )
    cv.line(bx_x0, sy_b(0.0), bx_x0 + bx_w, sy_b(0.0), stroke=C_TEXT_PRI, sw=1.05, dash="3.2,2.0")

    bw = 16.0
    for idx_h, (_, fails) in enumerate(halt_dists, start=1):
        cx = sx_b(float(idx_h))
        f_min, f_max = float(min(fails)), float(max(fails))
        q = statistics.quantiles(fails, n=4, method="inclusive")
        q25, med, q75 = q[0], float(statistics.median(fails)), q[2]
        cv.line(cx, sy_b(f_min), cx, sy_b(q25), stroke=C_INK, sw=1.0)
        cv.line(cx, sy_b(q75), cx, sy_b(f_max), stroke=C_INK, sw=1.0)
        cv.line(cx - 4.2, sy_b(f_min), cx + 4.2, sy_b(f_min), stroke=C_INK, sw=0.95)
        cv.line(cx - 4.2, sy_b(f_max), cx + 4.2, sy_b(f_max), stroke=C_INK, sw=0.95)
        ry_top = sy_b(q75)
        ry_bot = sy_b(q25)
        cv.rect(cx - 0.5 * bw, ry_top, bw, max(1.5, ry_bot - ry_top), fill="#E4E7EC", stroke=C_INK, sw=0.95)
        cv.line(cx - 0.5 * bw, sy_b(med), cx + 0.5 * bw, sy_b(med), stroke=C_TEXT_PRI, sw=1.55)

    # Panel C: Three representative single-parameter scans and re-optimized profiles
    cv.text(8.0, 207.5, "C", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(0.5 * w_r3, 207.0, "Single-parameter scans and calibration profiles", size=9.4, fill=C_TEXT_PRI, weight="bold", anchor="middle")

    col_xs = [44.0, 206.0, 368.0]
    cw, ch = 122.0, 100.0
    cy0 = 233.0

    draw_reopt_profile_panel(
        cv,
        col_xs[0],
        cy0,
        cw,
        ch,
        by_idx[1],
        immune_scan_rows,
        ymax=14.0,
        yticks=[(0.0, "0"), (7.0, "7"), (14.0, "14")],
        show_ylabel=True,
        subtitle_override="Two-sided",
        xlim_l10_override=(-0.60, 0.22),
        ylabel_prefix="Calibration penalty",
        ylabel_offset=26.0,
    )
    draw_reopt_profile_panel(
        cv,
        col_xs[1],
        cy0,
        cw,
        ch,
        by_idx[58],
        immune_scan_rows,
        ymax=15.0,
        yticks=[(0.0, "0"), (5.0, "5"), (10.0, "10"), (15.0, "15")],
        show_ylabel=False,
        subtitle_override="Lower-bounded",
        xlim_l10_override=(-2.0, 0.25),
    )
    draw_reopt_profile_panel(
        cv,
        col_xs[2],
        cy0,
        cw,
        ch,
        by_idx[44],
        immune_scan_rows,
        ymax=36.0,
        yticks=[(0.0, "0"), (12.0, "12"), (24.0, "24"), (36.0, "36")],
        show_ylabel=False,
        subtitle_override="Unconstrained",
        xlim_l10_override=(-0.32, 1.72),
    )

    ly_c = 371.5
    cv.rect(68.0, ly_c - 6.5, 9.5, 7.2, fill=TOL["cyan"], opacity=0.28, stroke=C_INK, sw=0.45, rx=0.8)
    cv.els.append(
        f'<text x="81.0" y="{ly_c - 0.3:.2f}" font-family=\'{FONT_STACK}\' font-size="7.3" fill="{C_TEXT_PRI}">'
        'Feasible interval (<tspan font-style="italic">J</tspan> = 0)</text>'
    )
    cv.line(202.0, ly_c - 2.9, 218.0, ly_c - 2.9, stroke=C_INK, sw=1.15, dash="3.4,2.0")
    cv.text(222.0, ly_c - 0.3, "Single-parameter scan", size=7.3, fill=C_TEXT_PRI)
    cv.line(336.0, ly_c - 2.9, 352.0, ly_c - 2.9, stroke=TOL["indigo"], sw=SW_EMPH)
    cv.marker(344.0, ly_c - 2.9, 2.0, shape="circle", fill=TOL["indigo"], stroke=C_BG, sw=0.45)
    cv.text(356.0, ly_c - 0.3, "Calibration profile", size=7.3, fill=C_TEXT_PRI)

    # Panel D: Predictive consistency across 24 maximally separated feasible parameter sets
    cv.text(8.0, 399.5, "D", size=FS_LETTER, fill=C_TEXT_PRI, weight="bold")
    cv.text(
        0.5 * w_r3,
        399.0,
        "Consistency of mucosal predictions across 24 feasible parameter sets",
        size=9.4,
        fill=C_TEXT_PRI,
        weight="bold",
        anchor="middle",
    )

    sm_rows = read_csv_rows(ENS_SMALL3D_CSV)
    fl_rows = read_csv_rows(ENS_FULL800_CSV)
    sm_by_id = {sint(r["vec_id"]): r for r in sm_rows}
    fl_by_id = {sint(r["vec_id"]): r for r in fl_rows}

    ok_ids = sorted(
        [vid for vid, r in sm_by_id.items() if sfloat(r["t3d_gates_pass_median"]) >= 10.0],
        key=lambda vid: (0 if vid == 1 else 1, sfloat(sm_by_id[vid]["max_param_fold"])),
    )
    rej_ids = sorted(
        [vid for vid, r in sm_by_id.items() if sfloat(r["t3d_gates_pass_median"]) < 10.0],
        key=lambda vid: sfloat(sm_by_id[vid]["max_param_fold"]),
    )
    ordered_ids = ok_ids + rej_ids

    dy0 = 423.0
    dh = 102.0
    xticks_d = [(1.0, "Base"), (8.0, "8"), (15.0, "15"), (22.0, "22"), (24.0, "24")]
    c_neutral = "#3D4450"

    # Subpanel D1: Cell fate and survival on the canonical 3D mucosal block
    cv.text(col_xs[0] + 0.5 * cw, dy0 - 7.5, "Cell fate and survival", size=8.1, fill=C_TEXT_PRI, weight="bold", anchor="middle")
    sx_d1, sy_d1 = cv.axes_2d(
        col_xs[0],
        dy0,
        cw,
        dh,
        xlim=(0.3, 25.0),
        ylim=(-4.2, 105.0),
        xticks=xticks_d,
        yticks=[(0.0, "0"), (25.0, "25"), (50.0, "50"), (75.0, "75"), (100.0, "100")],
        xlabel="Parameter set index",
        ylabel="Percentage (%)",
        xgrid=False,
        ygrid=True,
        ylabel_offset=26.0,
        xlabel_offset=22.5,
    )
    cv.rect(sx_d1(22.5), dy0, col_xs[0] + cw - sx_d1(22.5), dh, fill=TOL["rose"], opacity=0.12)
    cv.line(sx_d1(22.5), dy0, sx_d1(22.5), dy0 + dh, stroke="#888888", sw=0.75, dash="1.8,2.2")

    for rk, vid in enumerate(ordered_ids, start=1):
        sr = sm_by_id[vid]
        ni = sfloat(sr["n_necr_inf_mean"])
        ai = sfloat(sr["n_apop_inf_mean"])
        necr_pct = 100.0 * ni / max(ni + ai, 1e-9)
        surv_pct = sfloat(sr["surv_pct_mean"])
        byst_pct = 100.0 * sfloat(sr["n_necr_bys_max"]) / 800.0
        px = sx_d1(float(rk))
        if rk <= 22:
            sw_m = 0.70 if rk == 1 else 0.35
            st_m = C_TEXT_PRI if rk == 1 else C_BG
            r_c = 1.90 if rk == 1 else 1.58
            r_s = 1.80 if rk == 1 else 1.48
            cv.marker(px, sy_d1(necr_pct), r_c, shape="circle", fill=TOL["teal"], stroke=st_m, sw=sw_m)
            cv.marker(px, sy_d1(surv_pct), r_s, shape="square", fill=TOL["indigo"], stroke=st_m, sw=sw_m)
            cv.marker(px, sy_d1(byst_pct), r_c, shape="triangle", fill=TOL["wine"], stroke=st_m, sw=sw_m)
        else:
            cv.marker(px, sy_d1(surv_pct), 1.55, shape="square", fill=C_BG, stroke=TOL["indigo"], sw=0.95)
            dx_z = 0.92 if abs(necr_pct - byst_pct) < 1.0 else 0.0
            cv.marker(px - dx_z, sy_d1(necr_pct), 1.42, shape="circle", fill=C_BG, stroke=TOL["teal"], sw=0.95)
            cv.marker(px + dx_z, sy_d1(byst_pct), 1.45, shape="triangle", fill=C_BG, stroke=TOL["wine"], sw=0.95)

    # Subpanel D2: Lesion radius on the full 800 x 800 x 400 um^3 mucosal sheet
    cv.text(col_xs[1] + 0.5 * cw, dy0 - 7.5, "Lesion size", size=8.1, fill=C_TEXT_PRI, weight="bold", anchor="middle")
    sx_d2, sy_d2 = cv.axes_2d(
        col_xs[1],
        dy0,
        cw,
        dh,
        xlim=(0.3, 25.0),
        ylim=(0.0, 250.0),
        xticks=xticks_d,
        yticks=[(0.0, "0"), (100.0, "100"), (173.1, "173"), (250.0, "250")],
        xlabel="Parameter set index",
        ylabel="Lesion radius (µm)",
        xgrid=False,
        ygrid=True,
        ylabel_offset=25.5,
        xlabel_offset=22.5,
    )
    cv.rect(sx_d2(22.5), dy0, col_xs[1] + cw - sx_d2(22.5), dh, fill=TOL["rose"], opacity=0.12)
    cv.line(sx_d2(22.5), dy0, sx_d2(22.5), dy0 + dh, stroke="#888888", sw=0.75, dash="1.8,2.2")
    base_r90 = sfloat(fl_by_id[1]["r90_inf_um_median"])
    y_r90 = sy_d2(base_r90)
    cv.els.append(
        f'<line x1="{col_xs[1]:.2f}" y1="{y_r90:.2f}" x2="{col_xs[1] + cw:.2f}" y2="{y_r90:.2f}" '
        f'stroke="{C_INK}" stroke-width="1.35" stroke-dasharray="0.1,3.2" stroke-linecap="round"/>'
    )

    for rk, vid in enumerate(ordered_ids, start=1):
        fr = fl_by_id[vid]
        med = sfloat(fr["r90_inf_um_median"])
        q1 = sfloat(fr["r90_inf_um_q1"])
        q3 = sfloat(fr["r90_inf_um_q3"])
        px = sx_d2(float(rk))
        col_w = TOL["rose"] if rk > 22 else c_neutral
        cv.line(px, sy_d2(q1), px, sy_d2(q3), stroke=col_w, sw=0.85, opacity=0.75)
        if rk == 1:
            cv.marker(px, sy_d2(med), 1.95, shape="circle", fill=C_TEXT_PRI, stroke=C_BG, sw=0.45)
        elif rk <= 22:
            cv.marker(px, sy_d2(med), 1.70, shape="circle", fill=c_neutral, stroke=C_BG, sw=0.40)
        else:
            cv.marker(px, sy_d2(med), 1.90, shape="circle", fill=C_BG, stroke=TOL["rose"], sw=1.05)

    # Subpanel D3: Peak 95th-percentile stromal DAMP concentration
    cv.text(col_xs[2] + 0.5 * cw, dy0 - 7.5, "Stromal DAMP level", size=8.1, fill=C_TEXT_PRI, weight="bold", anchor="middle")
    sx_d3, sy_d3 = cv.axes_2d(
        col_xs[2],
        dy0,
        cw,
        dh,
        xlim=(0.3, 25.0),
        ylim=(0.0, 25.0),
        xticks=xticks_d,
        yticks=[(0.0, "0"), (5.0, "5"), (10.0, "10"), (15.0, "15"), (20.0, "20"), (25.0, "25")],
        xlabel="Parameter set index",
        ylabel="Peak stromal DAMP (nM)",
        xgrid=False,
        ygrid=True,
        ylabel_offset=24.5,
        xlabel_offset=22.5,
    )
    cv.rect(sx_d3(22.5), dy0, col_xs[2] + cw - sx_d3(22.5), dh, fill=TOL["rose"], opacity=0.12)
    cv.line(sx_d3(22.5), dy0, sx_d3(22.5), dy0 + dh, stroke="#888888", sw=0.75, dash="1.8,2.2")
    cv.line(col_xs[2], sy_d3(20.0), col_xs[2] + cw, sy_d3(20.0), stroke=C_TEXT_PRI, sw=1.15, dash="5.5,2.8")

    for rk, vid in enumerate(ordered_ids, start=1):
        fr = fl_by_id[vid]
        med = sfloat(fr["peak_stroma_damp_p95_median"])
        mx = sfloat(fr["peak_stroma_damp_p95_max"])
        px = sx_d3(float(rk))
        col_d = TOL["rose"] if rk > 22 else c_neutral
        cv.line(px, sy_d3(med), px, sy_d3(mx), stroke=col_d, sw=0.85, opacity=0.75)
        if rk == 1:
            cv.marker(px, sy_d3(med), 1.95, shape="circle", fill=C_TEXT_PRI, stroke=C_BG, sw=0.45)
        elif rk <= 22:
            cv.marker(px, sy_d3(med), 1.70, shape="circle", fill=c_neutral, stroke=C_BG, sw=0.40)
        else:
            cv.marker(px, sy_d3(med), 1.90, shape="circle", fill=C_BG, stroke=TOL["rose"], sw=1.05)

    # Panel D legend below x-axes
    ly_d1 = 566.0
    cv.marker(20.0, ly_d1 - 2.5, 1.95, shape="circle", fill=TOL["teal"], stroke=C_BG, sw=0.4)
    cv.text(26.0, ly_d1, "Infected necroptosis", size=7.0, fill=C_TEXT_PRI)

    cv.marker(122.0, ly_d1 - 2.5, 1.85, shape="square", fill=TOL["indigo"], stroke=C_BG, sw=0.4)
    cv.text(128.0, ly_d1, "Epithelial survival", size=7.0, fill=C_TEXT_PRI)

    cv.marker(218.0, ly_d1 - 2.5, 1.95, shape="triangle", fill=TOL["wine"], stroke=C_BG, sw=0.4)
    cv.text(224.0, ly_d1, "Bystander necroptosis", size=7.0, fill=C_TEXT_PRI)

    cv.rect(322.0, ly_d1 - 6.3, 24.0, 7.4, fill=TOL["rose"], opacity=0.18, stroke="none", rx=0.8)
    cv.marker(326.5, ly_d1 - 2.5, 1.50, shape="circle", fill=C_BG, stroke=TOL["teal"], sw=0.95)
    cv.marker(334.0, ly_d1 - 2.5, 1.42, shape="square", fill=C_BG, stroke=TOL["indigo"], sw=0.95)
    cv.marker(341.5, ly_d1 - 2.3, 1.50, shape="triangle", fill=C_BG, stroke=TOL["wine"], sw=0.95)
    cv.text(349.5, ly_d1, "Inconsistent with mucosal data (open)", size=7.0, fill=C_TEXT_PRI)

    ly_d2 = 581.5
    cv.els.append(
        f'<line x1="100.0" y1="{ly_d2 - 2.5:.2f}" x2="117.0" y2="{ly_d2 - 2.5:.2f}" '
        f'stroke="{C_INK}" stroke-width="1.35" stroke-dasharray="0.1,3.2" stroke-linecap="round"/>'
    )
    cv.text(121.5, ly_d2, "Baseline lesion radius", size=7.0, fill=C_TEXT_PRI)

    cv.line(242.0, ly_d2 - 2.5, 260.0, ly_d2 - 2.5, stroke=C_TEXT_PRI, sw=1.15, dash="5.5,2.8")
    cv.text(264.5, ly_d2, "Macrophage TNF activation threshold", size=7.0, fill=C_TEXT_PRI)

    return list(cv.export(out_dir / "fig_r3_identifiability_overview"))


# ==============================================================================
# 2. Supp Fig. S8: Full 99-Parameter Identifiability Atlas (fig_s3)
# ==============================================================================
def render_fig_s3_identifiability_atlas_99(master_rows: Sequence[SnakeRow], out_dir: Path) -> list[Path]:
    cv = SvgCanvas(DOUBLE_W_PT, 664.0)

    y_top = 22.0
    col_h = 584.0
    n_slots = 51
    step = col_h / float(n_slots)

    left_slots: list[SnakeRow | str] = list(master_rows[0:51])
    right_slots: list[SnakeRow | str] = (
        list(master_rows[51:83]) + ["AIR", "AIR", "STAGE2_HDR"] + list(master_rows[83:99])
    )
    cols = [
        ("Stage 1: Intracellular", 112.0, 134.0, left_slots),
        ("Stage 1: Intracellular (continued)", 364.0, 134.0, right_slots),
    ]

    for col_hdr, x0, w, slots in cols:
        cv.text(x0 + 0.5 * w, y_top - 8.0, col_hdr, size=7.8, fill=C_TEXT_PRI, weight="bold", anchor="middle")

        def sx(v: float, _x0: float = x0, _w: float = w) -> float:
            return _x0 + ((v + 2.5) / 5.0) * _w

        row_parity = 0
        for k, slot in enumerate(slots):
            yc = y_top + (k + 0.5) * step
            if isinstance(slot, str):
                row_parity = 0
                continue
            if row_parity % 2 == 1:
                cv.rect(x0 - 100.0, yc - 0.5 * step, w + 102.0, step, fill="#F7F8FA")
            row_parity += 1

        first_str = next((i for i, s in enumerate(slots) if isinstance(s, str)), None)
        last_str = next((len(slots) - 1 - i for i, s in enumerate(reversed(slots)) if isinstance(s, str)), None)
        v_spans = (
            [(y_top, y_top + first_str * step), (y_top + (last_str + 1) * step, y_top + col_h)]
            if first_str is not None and last_str is not None
            else [(y_top, y_top + col_h)]
        )
        for ya, yb in v_spans:
            for xv in (-2.0, -1.0, 1.0, 2.0):
                cv.line(sx(xv), ya, sx(xv), yb, stroke=C_GRID, sw=0.55)
            cv.line(sx(0.0), ya, sx(0.0), yb, stroke=C_INK, sw=0.75, dash="2.5,2")

        y_bot = y_top + col_h
        cv.line(x0, y_bot, x0 + w, y_bot, stroke=C_INK, sw=SW_AXIS)
        for xv, xlbl in ((-2.0, "−2"), (-1.0, "−1"), (0.0, "0"), (1.0, "+1"), (2.0, "+2")):
            tx = sx(xv)
            cv.line(tx, y_bot, tx, y_bot + 2.8, stroke=C_INK, sw=SW_TICK)
            cv.text(tx, y_bot + 9.4, xlbl, size=6.8, fill=C_INK, anchor="middle")
        xl_cx = x0 + 0.5 * w
        xl_y = y_bot + 19.2
        cv.els.append(
            f'<text x="{xl_cx:.2f}" y="{xl_y:.2f}" font-family=\'{FONT_STACK}\' font-size="7.4" '
            f'font-weight="bold" fill="{C_TEXT_PRI}" text-anchor="middle">'
            'log<tspan font-size="5.2" dy="1.5">10</tspan>'
            '<tspan dy="-1.5">(<tspan font-style="italic">θ</tspan> / <tspan font-style="italic">θ</tspan></tspan>'
            '<tspan font-size="5.2" dy="1.5">0</tspan>'
            '<tspan dy="-1.5">)</tspan></text>'
        )

        for k, slot in enumerate(slots):
            yc = y_top + (k + 0.5) * step
            if isinstance(slot, str):
                if slot == "STAGE2_HDR":
                    cv.text(x0 + 0.5 * w, yc + 2.2, "Stage 2: Tissue and immune", size=7.8, fill=C_TEXT_PRI, weight="bold", anchor="middle")
                continue

            r = slot
            v0 = sfloat(r["v0"], 1.0)
            blo = max(-2.45, min(2.45, safe_log10_ratio(sfloat(r["box_lo"]), v0, 1e-3)))
            bhi = max(-2.45, min(2.45, safe_log10_ratio(sfloat(r["box_hi"]), v0, 1e-3)))
            cv.line(sx(blo), yc, sx(bhi), yc, stroke="#DCDFE4", sw=2.5)

            ck = str(r["ident_class"])
            _, col, shp = CLASS_SPEC[ck]
            plo = max(-2.45, min(2.45, safe_log10_ratio(sfloat(r["prof_lo"]), v0, 1e-3)))
            phi = max(-2.45, min(2.45, safe_log10_ratio(sfloat(r["prof_hi"]), v0, 1e-3)))

            cv.line(sx(plo), yc, sx(phi), yc, stroke=col, sw=2.35)
            cv.marker(sx(0.0), yc, 2.0, shape=shp, fill=col, stroke=C_BG, sw=0.45)

            head, sub = format_param_math_parts(str(r["param"]))
            if sub:
                sym_svg = (
                    f'<tspan font-style="italic">{_xml_esc(head)}</tspan>'
                    f'<tspan font-size="4.95" dy="1.35">{_xml_esc(sub)}</tspan>'
                )
            else:
                sym_svg = f'<tspan font-style="italic">{_xml_esc(head)}</tspan>'
            cv.els.append(
                f'<text x="{x0 - 4.5:.2f}" y="{yc + 2.1:.2f}" font-family=\'{FONT_STACK}\' font-size="6.75" '
                f'fill="{C_TEXT_PRI}" text-anchor="end">{sym_svg}</text>'
            )

    ly1 = 640.5
    leg_pos = [32.0, 114.0, 212.0, 312.0, 404.0]
    for lx, ck in zip(leg_pos, CLASS_ORDER):
        lbl, col, shp = CLASS_SPEC[ck]
        cv.line(lx, ly1 - 2.6, lx + 12.0, ly1 - 2.6, stroke=col, sw=2.3)
        cv.marker(lx + 6.0, ly1 - 2.6, 2.0, shape=shp, fill=col, stroke=C_BG, sw=0.45)
        cv.text(lx + 15.5, ly1, lbl, size=7.1, fill=C_TEXT_PRI)

    ly2 = 654.0
    cv.line(142.0, ly2 - 2.6, 156.0, ly2 - 2.6, stroke="#DCDFE4", sw=2.6)
    cv.els.append(
        f'<text x="160.0" y="{ly2:.2f}" font-family=\'{FONT_STACK}\' font-size="7.1" fill="{C_TEXT_PRI}">'
        'Search bounds [<tspan font-style="italic">b</tspan><tspan font-size="5.1" dy="1.3">min</tspan>'
        '<tspan dy="-1.3">,</tspan><tspan font-style="italic" dx="2.0">b</tspan><tspan font-size="5.1" dy="1.3">max</tspan>'
        '<tspan dy="-1.3">]</tspan></text>'
    )
    cv.line(292.0, ly2 - 2.6, 306.0, ly2 - 2.6, stroke=C_INK, sw=0.85, dash="2.5,2")
    cv.els.append(
        f'<text x="310.0" y="{ly2:.2f}" font-family=\'{FONT_STACK}\' font-size="7.1" fill="{C_TEXT_PRI}">'
        'Baseline (<tspan font-style="italic">θ</tspan><tspan font-size="5.1" dy="1.3">0</tspan>'
        '<tspan dy="-1.3">)</tspan></text>'
    )

    return list(cv.export(out_dir / "fig_s3_identifiability_atlas_99params"))


# ==============================================================================
# 3. Supp Fig. S9: 12-Parameter Profile Likelihood Gallery (fig_s3b)
# ==============================================================================
def render_fig_s3b_profile_bowls_gallery(
    master_rows: Sequence[SnakeRow],
    immune_scan_rows: Sequence[SnakeRow],
    out_dir: Path,
) -> list[Path]:
    w_s3b = 510.0
    cv = SvgCanvas(w_s3b, 658.0)
    by_idx = {sint(r["param_idx"]): r for r in master_rows}

    # Twelve representative parameters non-overlapping with Main Fig. 8C (#1, #58, #44)
    specs = [
        (4, 8.0, [(0.0, "0"), (4.0, "4"), (8.0, "8")], (-1.0, 0.8), None),
        (5, 6.0, [(0.0, "0"), (3.0, "3"), (6.0, "6")], (-2.0, 1.65), None),
        (11, 1.0, [(0.0, "0"), (0.5, "0.5"), (1.0, "1")], (-0.7, 0.7), None),
        (20, 1.0, [(0.0, "0"), (0.5, "0.5"), (1.0, "1")], (-0.9, 0.62), None),
        (35, 4.0, [(0.0, "0"), (2.0, "2"), (4.0, "4")], (-1.18, 0.58), None),
        (37, 3.2, [(0.0, "0"), (1.6, "1.6"), (3.2, "3.2")], (-2.12, 0.22), None),
        (45, 1.0, [(0.0, "0"), (0.5, "0.5"), (1.0, "1")], (-2.5, 4.35), "Unconstrained"),
        (70, 8.0, [(0.0, "0"), (4.0, "4"), (8.0, "8")], (-1.75, 1.58), None),
        (75, 28.0, [(0.0, "0"), (14.0, "14"), (28.0, "28")], (-3.0, 2.42), None),
        (84, 10.6, [(0.0, "0"), (5.0, "5"), (10.0, "10")], (-1.65, 1.08), None),
        (96, 1.4, [(0.0, "0"), (0.7, "0.7"), (1.4, "1.4")], (-2.25, 1.65), None),
        (86, 6.0, [(0.0, "0"), (3.0, "3"), (6.0, "6")], (-1.35, 2.30), "Two-sided (3D validation)"),
    ]

    col_xs = [44.0, 208.0, 372.0]
    cw, ch = 124.0, 102.0

    for i, (pidx, ym, yt, xlo, sub_ov) in enumerate(specs):
        r_i = i // 3
        c_i = i % 3
        px0 = col_xs[c_i]
        py0 = 30.0 + r_i * 158.0
        draw_reopt_profile_panel(
            cv,
            px0,
            py0,
            cw,
            ch,
            by_idx[pidx],
            immune_scan_rows,
            ymax=ym,
            yticks=yt,
            show_ylabel=(c_i == 0),
            subtitle_override=sub_ov,
            xlim_l10_override=xlo,
            ylabel_prefix="Penalty",
            ylabel_offset=26.0,
        )

    ly = 647.5
    cv.rect(14.0, ly - 6.5, 9.5, 7.2, fill=TOL["cyan"], opacity=0.28, stroke=C_INK, sw=0.45, rx=0.8)
    cv.els.append(
        f'<text x="27.0" y="{ly - 0.3:.2f}" font-family=\'{FONT_STACK}\' font-size="7.1" fill="{C_TEXT_PRI}">'
        'Feasible interval (<tspan font-style="italic">J</tspan> = 0)</text>'
    )

    cv.line(138.0, ly - 2.9, 153.0, ly - 2.9, stroke=C_INK, sw=1.15, dash="3.4,2.0")
    cv.text(157.0, ly - 0.3, "Single-parameter scan", size=7.1, fill=C_TEXT_PRI)

    cv.line(256.0, ly - 2.9, 271.0, ly - 2.9, stroke=TOL["indigo"], sw=SW_EMPH)
    cv.marker(263.5, ly - 2.9, 2.0, shape="circle", fill=TOL["indigo"], stroke=C_BG, sw=0.45)
    cv.text(275.0, ly - 0.3, "Calibration profile", size=7.1, fill=C_TEXT_PRI)

    cv.line(364.0, ly - 2.9, 379.0, ly - 2.9, stroke=TOL["green"], sw=SW_EMPH)
    cv.marker(371.5, ly - 2.9, 2.0, shape="circle", fill=TOL["green"], stroke=C_BG, sw=0.45)
    cv.text(383.0, ly - 0.3, "3D mucosal validation scan", size=7.1, fill=C_TEXT_PRI)

    return list(cv.export(out_dir / "fig_s3b_profile_bowls_gallery"))


# ==============================================================================
# Public Entry Point & CLI
# ==============================================================================
def generate_all(out_dir: Path) -> list[Path]:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    master_rows = load_master_99()
    immune_scan_rows = read_csv_rows(IMMUNE_SCANS_CSV)

    generated: list[Path] = []
    generated.extend(render_fig_r3_identifiability_overview(master_rows, immune_scan_rows, out_dir))
    generated.extend(render_fig_s3_identifiability_atlas_99(master_rows, out_dir))
    generated.extend(render_fig_s3b_profile_bowls_gallery(master_rows, immune_scan_rows, out_dir))
    return generated


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Generate practical and predictive identifiability figures (Main Fig. 8, Supp Figs. S8–S9)."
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
