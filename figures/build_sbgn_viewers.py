#!/usr/bin/env python3
"""Build standalone interactive HTML SBGN pathway viewers (S1–S3 File) from draw.io diagrams.

Usage:
    python3 build_sbgn_viewers.py schemes/intracellular_network_scheme.drawio --mode intracellular -o output/interactive_scheme.html
    python3 build_sbgn_viewers.py schemes/agent_tissue_scheme.drawio --mode agent -o output/interactive_agent_scheme.html
"""

import argparse
import base64
import hashlib
import html
import itertools
import json
import math
import re
import shutil
import subprocess
import tempfile
import urllib.parse
import xml.etree.ElementTree as ET
import zlib
from collections import defaultdict
from pathlib import Path

SVG_NS = "http://www.w3.org/2000/svg"
XLINK_NS = "http://www.w3.org/1999/xlink"

# Paul Tol Muted palette (scientific_visual_style.yaml, canonical series_order)
TOL_SERIES = [
    ("indigo", "#332288"),
    ("teal",   "#44AA99"),
    ("rose",   "#CC6677"),
    ("green",  "#117733"),
    ("purple", "#AA4499"),
    ("sand",   "#DDCC77"),
    ("cyan",   "#88CCEE"),
    ("wine",   "#882255"),
    ("olive",  "#999933"),
]
TOL_PALETTE = dict(TOL_SERIES)


def _srgb_to_oklch(hex_col: str) -> tuple[float, float, float, float, float, float]:
    h = hex_col.lstrip("#")
    r, g, b = (int(h[i:i + 2], 16) / 255.0 for i in (0, 2, 4))
    lin = lambda c: c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4
    rl, gl, bl = lin(r), lin(g), lin(b)
    rel_lum = 0.2126 * rl + 0.7152 * gl + 0.0722 * bl
    contrast_white = 1.05 / (rel_lum + 0.05)

    l = 0.4122214708 * rl + 0.5363325363 * gl + 0.0514459929 * bl
    m = 0.2119034982 * rl + 0.6806995451 * gl + 0.1073969566 * bl
    s = 0.0883024619 * rl + 0.2817188376 * gl + 0.6299787005 * bl
    l_, m_, s_ = l ** (1.0 / 3.0), m ** (1.0 / 3.0), s ** (1.0 / 3.0)

    L = 0.2104542553 * l_ + 0.7936177850 * m_ - 0.0040720468 * s_
    a = 1.9779984951 * l_ - 2.4285922050 * m_ + 0.4505937099 * s_
    b_ = 0.0259040371 * l_ + 0.7827717662 * m_ - 0.8086757660 * s_
    C = math.hypot(a, b_)
    hue_deg = math.degrees(math.atan2(b_, a)) % 360.0
    return L, a, b_, C, hue_deg, contrast_white


def select_distinct_tol_colors(k: int) -> list[str]:
    """Select k perceptually distinct colors from the Paul Tol Muted palette."""
    if k <= 0:
        return []
    if k >= len(TOL_SERIES):
        return [hx for _, hx in TOL_SERIES]

    metrics = {name: _srgb_to_oklch(hx) for name, hx in TOL_SERIES}
    if k == 1:
        return [TOL_PALETTE["indigo"]]

    # Exclude low-contrast tones (sand, cyan; contrast < 2.0 on white) when k <= 7
    # so 2.25 px pathway strokes remain legible on a white canvas.
    candidates = (
        [name for name, _ in TOL_SERIES if metrics[name][5] >= 2.0]
        if k <= 7
        else [name for name, _ in TOL_SERIES]
    )

    def score_subset(sub: tuple[str, ...]) -> tuple[float, float, float]:
        hues = sorted(metrics[n][4] for n in sub)
        hue_gaps = [hues[i + 1] - hues[i] for i in range(len(hues) - 1)]
        hue_gaps.append(360.0 - hues[-1] + hues[0])
        min_hue_gap = min(hue_gaps)

        oklab_dists = [
            math.sqrt(
                0.5 * (metrics[x][0] - metrics[y][0]) ** 2
                + (metrics[x][1] - metrics[y][1]) ** 2
                + (metrics[x][2] - metrics[y][2]) ** 2
            )
            for x, y in itertools.combinations(sub, 2)
        ]
        min_oklab = min(oklab_dists)
        min_contrast = min(metrics[n][5] for n in sub)
        return (round(min_hue_gap, 3), round(min_oklab, 4), round(min_contrast, 3))

    best_subset = max(itertools.combinations(candidates, k), key=score_subset)
    return [TOL_PALETTE[name] for name, _ in TOL_SERIES if name in best_subset]


INTRACELLULAR_BLOCKS = [
    {
        "id": "sem_viral",
        "label": "1. Viral infection & sensing",
        "raw_sections": [
            "Receptor binding and trafficking",
            "Viral entry, replication and assembly",
            "Pathogen sensing and cellular stress",
        ],
    },
    {
        "id": "sem_ifn",
        "label": "2. Interferon & antiviral signaling",
        "raw_sections": [
            "Interferon signaling and antiviral response",
        ],
    },
    {
        "id": "sem_tnf",
        "label": "3. TNF–NF-κB survival & chemokines",
        "raw_sections": [
            "TNF--NF-$\\kappa$B signaling and survival regulation",
        ],
    },
    {
        "id": "sem_necro",
        "label": "4. Necroptosis",
        "raw_sections": [
            "Necroptotic signaling and execution",
            "RIPK1/RIPK3--FADD--caspase-8 decision network",
        ],
    },
    {
        "id": "sem_apop",
        "label": "5. Apoptosis",
        "raw_sections": [
            "Apoptosis signaling and execution",
            "Cellular-level model",
        ],
    },
    {
        "id": "sem_pyro",
        "label": "6. Pyroptosis",
        "raw_sections": [
            "Pyroptosis signaling and execution",
        ],
    },
    {
        "id": "sem_stress",
        "label": "7. Oxidative stress & DAMP release",
        "raw_sections": [
            "Epithelial-cell activation, intercellular coupling, and secretion",
            "Epithelial cell-death commitment, post-mortem transitions, and clearance",
        ],
    },
]

AGENT_BLOCKS = [
    {
        "id": "sem_epi_viral",
        "label": "1. Viral infection & epithelial fate",
        "raw_sections": [
            "Epithelial state transitions, secretion, and clearance",
        ],
    },
    {
        "id": "sem_epi_sig",
        "label": "2. Epithelial interferon & chemokine signaling",
        "raw_sections": [],
    },
    {
        "id": "sem_mac",
        "label": "3. Macrophage recruitment & cytokines",
        "raw_sections": [
            "Immune effector dynamics, activation, and cytokine secretion",
        ],
    },
    {
        "id": "sem_clear",
        "label": "4. Phagocytosis & efferocytosis clearance",
        "raw_sections": [],
    },
    {
        "id": "sem_nk",
        "label": "5. NK cell licensing & cytotoxicity",
        "raw_sections": [],
    },
    {
        "id": "sem_neu",
        "label": "6. Neutrophil recruitment & NETosis",
        "raw_sections": [],
    },
    {
        "id": "sem_vasc_pde",
        "label": "7. Endothelial activation & PDE transport",
        "raw_sections": [
            "Extracellular transport, diffusion, and sinks",
            "Vascular recruitment and trans-epithelial migration",
        ],
    },
]


def _has_word(text: str, word: str) -> bool:
    return re.search(rf"\b{re.escape(word)}\b", text) is not None


def _classify_intracellular_process(pid: str, raw_section: str) -> set[str]:
    """Assign an intracellular process to complete end-to-end biological pathways
    (verified against src/intracellular/pathways/*.jl; zero loose-substring leaks)."""
    p = pid.lower()
    s = raw_section.lower()
    out: set[str] = set()

    # 1. Viral entry, replication & direct innate sensing (V/ACE2 -> vRNA -> virion export + MDA5/cGAMP-STING -> IFN-I/III/CXCL10)
    if (
        any(k in p for k in (
            "ace2", "vrna", "virus", "v degradation", "mda5", "cgamp", "sting",
            "epithelial to ifn i", "epithelial to ifn iii", "epithelial to cxcl10",
        ))
        and not any(k in p for k in ("sting adar1", "ikk activation"))
    ):
        out.add("sem_viral")

    # 2. Interferon & antiviral defense (IFN-I/III/II receptors -> JAK/STAT -> ISGF3/IRF1 -> all ISGs)
    if (
        any(k in p for k in (
            "ifnar", "ifnlr", "ifngr", "ifni", "ifnl", "ifng",
            "epithelial to ifn i", "epithelial to ifn iii", "epithelial to cxcl10",
            "stat1", "stat2", "isgf3", "irf1", "avp", "adar1",
        ))
        or "interferon" in s
    ):
        out.add("sem_ifn")

    # 3. TNF-NF-kB survival & inflammation (TNF -> TNFR1 -> Complex I <-> Complex I (Ub) (cIAP/CYLD) -> IKK/IkB/NFkB -> survival/chemokines)
    if any(k in p for k in (
        "tnfr1", "tnf to tnfr1", "complex i", "ciap", "cyld", "ikk", "ikb", "nfkb",
        "ripk1 ubiquitination", "ripk1 deubiquitination", "ripk1 synthesis", "ripk1 degradation",
        "ccl2", "cxcl8", "epithelial to cxcl10",
    )):
        out.add("sem_tnf")

    # 4. Complete end-to-end Necroptosis:
    #    - TNF arm: TNF -> aTNFR1 -> Complex I <-> Complex I (Ub) (CYLD) -> RIPK1 release -> Necrosome (TNFR)
    #    - Viral arm: V -> ACE2 -> vRNA -> cGAMP/STING -| ADAR1 & ZNA -> ZBP1 -> ZBP1-RIPK1 -> Necrosome (ZBP1)
    #    - Execution: RIPK3 -> Mature Necrosome -> MLKL -> pMLKL -> MLKL pores -> Membrane Damage -> DAMP/V
    #    - Direct brakes: CASP8/FLIPL cleavage of RIPK1 & RIPK3
    if (
        any(k in p for k in (
            "tnf to tnfr1", "tnfr1 ripk1", "ripk1 ubiquitination", "ripk1 deubiquitination",
            "cyld", "ripk1 release", "rripk1", "ripk1 synthesis", "ripk1 degradation", "ripk1 cleavage",
            "v to ace2", "ace2 internalization", "vrna replication",
            "virus cgamp synthesis", "sting activation", "sting adar1",
            "zna", "adar1 zna", "zbp1",
            "ripk3", "necrosome", "mlkl", "mpmlkl",
            "membrane damage", "membrane repair", "membrane rupture",
        ))
        or "necroptot" in s
    ) and "zbp1 fadd" not in p:
        out.add("sem_necro")

    # 5. Complete end-to-end Apoptosis:
    #    - TNF extrinsic arm: TNF -> aTNFR1 -> Complex I <-> Complex I (Ub) -> RIPK1 release -> FADD -> CASP8
    #    - Viral ZBP1 arm: V -> ACE2 -> vRNA -> ZNA -> ZBP1 -> ZBP1-RIPK1 -> FADD / CASP8 platform -> CASP8
    #    - NK & intrinsic ROS arm: NK -> GZMB + DAMP -> ROS -> BID/tBID -> BAXBAK -> CASP9 (XIAP)
    #    - Execution: CASP3 -> PARP/cPARP & proteolysis -> FMS
    if (
        any(k in p for k in (
            "tnf to tnfr1", "tnfr1 ripk1", "ripk1 ubiquitination", "ripk1 deubiquitination",
            "ripk1 release", "rripk1",
            "v to ace2", "ace2 internalization", "vrna replication",
            "zna production", "isgf3 zbp1", "zbp1 activation", "zbp1 ripk1", "zbp1 fadd",
            "fadd", "casp8", "flipl", "flips",
            "gzmb", "ros production", "bid", "baxbak", "momp", "casp9", "xiap",
            "casp3", "parp", "proteolysis", "fms",
        ))
        or "apoptos" in s
    ) and "ripk3 cleavage" not in p:
        out.add("sem_apop")

    # 6. Complete end-to-end Pyroptosis:
    #    - All upstream triggers into CASP3: TNF/Complex I/RIPK1 -> FADD -> CASP8,
    #      V -> ACE2 -> vRNA -> ZNA -> ZBP1 -> CASP8, NK -> GZMB, DAMP -> ROS -> BAXBAK -> MOMP/XIAP -> CASP9 -> CASP3
    #    - Transcriptional priming: ISGF3/IRF1 -> GSDME
    #    - Execution: CASP3 -> GSDME cleavage -> GSDME-N pores -> Membrane Damage -> DAMP/V rupture
    if (
        any(k in p for k in (
            "tnf to tnfr1", "tnfr1 ripk1", "ripk1 release", "fadd recruitment",
            "v to ace2", "ace2 internalization", "vrna replication",
            "zna production", "isgf3 zbp1", "zbp1 activation", "zbp1 ripk1", "zbp1 fadd",
            "casp8 platform", "casp8 activation",
            "nk to gzmb", "ros production", "bid cleavage", "baxbak activation",
            "momp xiap", "xiap casp9", "xiap_casp9", "casp9 activation",
            "casp3 activation", "casp3 cleavage", "xiap casp3", "xiap_casp3",
            "gsdme", "mgsdme", "pyroptos",
            "membrane damage", "membrane repair", "membrane rupture",
        ))
        or "pyroptos" in s
    ):
        out.add("sem_pyro")

    # 7. Oxidative stress & DAMP signaling (word-boundary \bros\b so 'necrosome' never leaks!)
    if (
        _has_word(p, "ros")
        or _has_word(p, "damp")
        or any(k in p for k in ("membrane damage", "membrane repair", "membrane rupture", "nk to gzmb"))
    ):
        out.add("sem_stress")

    if not out:
        raise ValueError(f"Unclassified intracellular process_id={pid!r} section={raw_section!r}")
    return out


def _classify_agent_process(pid: str, raw_section: str) -> set[str]:
    """Assign a tissue/agent process to 7 semantic biological pathways
    (verified against src/tissue/*.jl; zero substring leaks, zero fallbacks)."""
    p = pid.lower()
    s = raw_section.lower()

    # 7a. Extracellular transport, diffusion, and aggregate PDE sinks belong exclusively to sem_vasc_pde
    if "transport" in s or "diffusion" in s:
        return {"sem_vasc_pde"}

    out: set[str] = set()

    # 1. Viral infection & epithelial fate (entry, replication/secretion, alerting, death commitment, rupture, debris, FMS/DAMP corpse release)
    if any(k in p for k in (
        "v to ace2", "virus secretion", "tnf to tnfr1",
        "epithelial death commitment", "epithelial barrier outcome",
        "epithelial secondary necrosis", "epithelial death to damp",
        "epithelial apoptosis to fms", "epithelial debris passive decay",
    )):
        out.add("sem_epi_viral")

    # 2. Epithelial interferon & chemokine signaling (paracrine alerting + IFN-I/III, CCL2, CXCL8, CXCL10, DAMP secretion)
    if any(k in p for k in (
        "tnf to tnfr1", "cgamp intercellular",
        "epithelial to ifn i", "epithelial to ifn iii",
        "ccl2 production", "cxcl8 production",
        "epithelial to cxcl10", "epithelial secretion to damp",
    )):
        out.add("sem_epi_sig")

    # 3. Macrophage recruitment, activation, IFN-II priming, chemotaxis & cytokine secretion
    if (
        "macrophage" in p
        and not any(k in p for k in ("macrophage phagocytosis",))
    ):
        out.add("sem_mac")

    # 4. Phagocytosis & efferocytosis clearance (apoptotic FMS attractant, corpse uptake, efferocytic state transitions)
    if (
        any(k in p for k in ("phagocytosis", "epithelial apoptosis to fms"))
        or ("efferocytosis" in p and "macrophage to " not in p)
    ):
        out.add("sem_clear")

    # 5. NK cell recruitment, licensing, chemotaxis, IFN-II secretion & cytotoxicity
    if _has_word(p, "nk") or "gzmb" in p:
        out.add("sem_nk")

    # 6. Neutrophil recruitment, CXCL8 amplification, chemotaxis, lifespan FMS & NETosis
    #    (shared apoptotic/debris phagocytosis lives in Pathway 4 so pw6 stays purely neutrophil-owned)
    if any(k in p for k in ("neutrophil", "netosis")) and "phagocytosis" not in p:
        out.add("sem_neu")

    # 7b. Endothelial activation & endothelium-gated vascular recruitment
    if any(k in p for k in ("endothelial", "immune recruitment onset")):
        out.add("sem_vasc_pde")

    if not out:
        raise ValueError(f"Unclassified agent process_id={pid!r} section={raw_section!r}")
    return out


def clean_label(text: str) -> str:
    if not text:
        return ""
    text = html.unescape(text)
    text = re.sub(r"<br\s*/?>", " ", text, flags=re.IGNORECASE)
    text = re.sub(r"<[^>]+>", " ", text)
    text = text.replace("&nbsp;", " ").replace("\xa0", " ")
    return " ".join(text.split()).strip()


def stencil_name_from_style(style: str) -> str:
    match = re.search(r"(?:^|;)shape=stencil\(([^)]+)\)", style)
    if not match:
        return ""
    try:
        xml = urllib.parse.unquote(zlib.decompress(base64.b64decode(match.group(1)), -15).decode("utf-8"))
        return ET.fromstring(xml).attrib.get("name", "").lower()
    except (ValueError, ET.ParseError, zlib.error, UnicodeError):
        return ""


def infer_entity_type(cell, val: str) -> str:
    st = cell.attrib.get("style", "")
    name = stencil_name_from_style(st)
    lower = (name + " " + st).lower()
    val_clean = clean_label(val).lower()
    if "phenotype" in lower or "shape=hexagon" in lower or any(w in val_clean for w in ("damage", "proteolysis")):
        return "Phenotype"
    if "complex" in name:
        return "Complex Assembly"
    if "empty" in name:
        return "Source / Sink"
    if "association" in name or "dissociation" in name or "process" in name:
        return "Process / Transition"
    return "Entity"


def diagram_xml_root(drawio_path: Path):
    root = ET.parse(drawio_path).getroot()
    if root.tag.rsplit("}", 1)[-1] == "mxGraphModel":
        return root
    model = root.find(".//mxGraphModel")
    if model is not None:
        return model
    diagram = root.find(".//diagram")
    if diagram is not None and diagram.text and diagram.text.strip():
        data = diagram.text.strip()
        if data.startswith("<"):
            return ET.fromstring(data)
        raw = zlib.decompress(base64.b64decode(data), -15).decode("utf-8")
        return ET.fromstring(urllib.parse.unquote(raw))
    raise ValueError("Cannot find an mxGraphModel inside the draw.io file")


def export_native_svg(drawio_path: Path, svg_out_path: Path) -> Path:
    bundled = drawio_path.with_suffix(".native.svg")
    drawio_bin = shutil.which("drawio") or shutil.which("draw.io")
    if drawio_bin:
        cmd = [drawio_bin, "-x", "-f", "svg", "-o", str(svg_out_path), str(drawio_path), "--no-sandbox"]
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode == 0 and svg_out_path.exists():
            return svg_out_path
    if bundled.exists():
        if bundled.resolve() != svg_out_path.resolve():
            shutil.copyfile(bundled, svg_out_path)
        return svg_out_path
    raise RuntimeError(
        f"drawio CLI unavailable or headless export failed for {drawio_path}, and bundled fallback {bundled} not found"
    )


def parse_drawio_model(drawio_path: Path, mode: str = "auto", num_colors: int | None = None) -> dict:
    """Parse draw.io graph hierarchy, reaction metadata, and pathway color assignments."""
    root = diagram_xml_root(drawio_path)
    id_to_cell = {}
    id_to_obj = {}
    id_to_meta = {}
    parent_map = {}
    children_map = defaultdict(list)

    for obj in root.iter():
        if obj.tag.rsplit("}", 1)[-1].lower() not in ("object", "userobject"):
            continue
        cid = obj.attrib.get("id")
        cell = next((c for c in obj if c.tag.rsplit("}", 1)[-1] == "mxCell"), None)
        if not cid or cell is None:
            continue
        id_to_cell[cid] = cell
        id_to_obj[cid] = obj
        meta = {
            key: (obj.attrib.get(key) or cell.attrib.get(key) or "").strip()
            for key in ("process_id", "param_id", "rate_eq", "section")
        }
        if any(meta.values()):
            id_to_meta[cid] = meta

    for c in root.iter():
        if c.tag.rsplit("}", 1)[-1] != "mxCell":
            continue
        cid = c.attrib.get("id")
        if cid and cid not in id_to_cell:
            id_to_cell[cid] = c
            meta = {
                key: c.attrib.get(key, "").strip()
                for key in ("process_id", "param_id", "rate_eq", "section")
            }
            if any(meta.values()):
                id_to_meta[cid] = meta

    for cid, cell in id_to_cell.items():
        parent = cell.attrib.get("parent", "")
        parent_map[cid] = parent
        children_map[parent].append(cid)

    top_layers = {"0", "1"} | {cid for cid, c in id_to_cell.items() if c.attrib.get("parent") == "0"}
    compartment_ids = set()
    for cid, c in id_to_cell.items():
        style = c.attrib.get("style", "").lower()
        glyph = stencil_name_from_style(c.attrib.get("style", ""))
        # In the tissue diagram, pool_epi_fields and pool_str_fields act as active
        # transport nodes rather than background compartments (comp_*).
        if cid.startswith("comp_"):
            compartment_ids.add(cid)
            continue
        if cid.startswith("pool_"):
            continue
        if (
            cid not in top_layers
            and c.attrib.get("vertex") == "1"
            and (
                "container=1" in style
                or "swimlane" in style
                or "compartment" in glyph
                or "shape=swimlane" in style
                or "strokewidth=3.25" in style
                or cid == "cytosol"
            )
        ):
            compartment_ids.add(cid)

    def get_abs_box(cid):
        x = y = w = h = 0.0
        if cid not in id_to_cell:
            return x, y, w, h
        g = id_to_cell[cid].find("mxGeometry")
        if g is None:
            return x, y, w, h
        try:
            x, y, w, h = (float(g.attrib.get(k, 0)) for k in ("x", "y", "width", "height"))
        except ValueError:
            return 0.0, 0.0, 0.0, 0.0
        pid = parent_map.get(cid, "")
        seen = set()
        while pid and pid in id_to_cell and pid not in seen:
            seen.add(pid)
            parent = id_to_cell[pid]
            pg = parent.find("mxGeometry")
            if pg is not None and parent.attrib.get("vertex") == "1":
                try:
                    x += float(pg.attrib.get("x", 0))
                    y += float(pg.attrib.get("y", 0))
                except ValueError:
                    pass
            pid = parent_map.get(pid, "")
        return x, y, w, h

    def get_unit_root(cid):
        curr = cid
        seen = set()
        while curr in id_to_cell and curr not in seen:
            seen.add(curr)
            parent = parent_map.get(curr, "")
            if not parent or parent in top_layers or parent in compartment_ids:
                return curr
            curr = parent
        return cid

    unit_roots = {
        get_unit_root(cid)
        for cid, c in id_to_cell.items()
        if cid not in top_layers
        and cid not in compartment_ids
        and c.attrib.get("edge") != "1"
        and c.attrib.get("vertex") == "1"
        and not c.attrib.get("style", "").lstrip().startswith("text;")
    }
    unit_roots -= top_layers | compartment_ids

    # Group spatially nested subunits under their enclosing SBGN complex glyph
    # or tissue PDE pool box (pool_epi_fields / pool_str_fields).
    complex_boxes = []
    for uid in sorted(unit_roots):
        c = id_to_cell[uid]
        glyph_name = stencil_name_from_style(c.attrib.get("style", ""))
        if "complex" in glyph_name or uid.startswith("pool_"):
            x, y, w, h = get_abs_box(uid)
            if w > 20 and h > 20:
                complex_boxes.append((uid, x, y, w, h))
    complex_boxes.sort(key=lambda box: box[3] * box[4])
    inside_complex = {}
    for uid in sorted(unit_roots):
        x, y, w, h = get_abs_box(uid)
        if w < 1 or h < 1:
            continue
        for container_id, cx, cy, cw, ch in complex_boxes:
            if uid == container_id:
                continue
            if x >= cx - 1 and y >= cy - 1 and x + w <= cx + cw + 1 and y + h <= cy + ch + 1:
                inside_complex[uid] = container_id
                break
    unit_roots.difference_update(inside_complex)

    # Link any detached SBGN state/modification badge (P, A, U, Ub, E) straddling an entity border
    # directly to its host entity so hover and pathway highlighting always color body + badge together.
    small_badge_tokens = {"p", "a", "u", "ub", "e"}
    entity_hosts = []
    for uid in sorted(unit_roots):
        c = id_to_cell[uid]
        x, y, w, h = get_abs_box(uid)
        glyph_name = stencil_name_from_style(c.attrib.get("style", ""))
        if w >= 36 and h >= 20 and "process" not in glyph_name and "empty" not in glyph_name:
            entity_hosts.append((uid, x, y, w, h))
    for uid in sorted(list(unit_roots)):
        if uid in inside_complex:
            continue
        c = id_to_cell[uid]
        o = id_to_obj.get(uid)
        raw_lbl = clean_label(
            c.attrib.get("value", "")
            or ((o.attrib.get("label", "") or o.attrib.get("value", "")) if o is not None else "")
        ).lower()
        x, y, w, h = get_abs_box(uid)
        if raw_lbl in small_badge_tokens and w <= 28 and h <= 28 and w > 0 and h > 0:
            bcx, bcy = x + w * 0.5, y + h * 0.5
            best_host = None
            best_dist = 1e9
            for h_uid, hx, hy, hw, hh in entity_hosts:
                if h_uid == uid:
                    continue
                if hx - 6 <= bcx <= hx + hw + 6 and hy - 10 <= bcy <= hy + hh + 6:
                    dist = math.hypot(bcx - (hx + hw * 0.5), bcy - (hy + hh * 0.5))
                    if dist < best_dist:
                        best_dist = dist
                        best_host = h_uid
            if best_host is not None:
                inside_complex[uid] = best_host
    unit_roots.difference_update(inside_complex)

    def get_visible_root(cid):
        if not cid:
            return ""
        root_id = get_unit_root(cid)
        seen = set()
        while root_id in inside_complex and root_id not in seen:
            seen.add(root_id)
            root_id = inside_complex[root_id]
        return root_id

    sections_in_diagram = list(
        dict.fromkeys(meta["section"] for meta in id_to_meta.values() if meta.get("section"))
    )
    normalize = lambda x: " ".join(x.strip().split()).casefold()

    resolved_mode = mode
    if resolved_mode == "auto":
        agent_known = {normalize(s) for b in AGENT_BLOCKS for s in b["raw_sections"]}
        if sections_in_diagram and any(normalize(s) in agent_known for s in sections_in_diagram):
            resolved_mode = "agent"
        else:
            resolved_mode = "intracellular"

    preset_blocks = AGENT_BLOCKS if resolved_mode == "agent" else INTRACELLULAR_BLOCKS
    blocks = [{k: v for k, v in b.items()} for b in preset_blocks]

    palette_size = num_colors if (num_colors is not None and num_colors > 0) else len(blocks)
    chosen_colors = select_distinct_tol_colors(palette_size)
    for idx, blk in enumerate(blocks):
        blk["color"] = chosen_colors[idx % len(chosen_colors)] if chosen_colors else TOL_PALETTE["indigo"]

    node_sections = defaultdict(set)
    edge_sections = defaultdict(set)
    explicit_section = {}
    for cid, meta in id_to_meta.items():
        pid = meta.get("process_id", "")
        raw_sec = meta.get("section", "")
        if not pid and not raw_sec:
            continue
        sem_ids = (
            _classify_agent_process(pid, raw_sec)
            if resolved_mode == "agent"
            else _classify_intracellular_process(pid, raw_sec)
        )
        if sem_ids:
            explicit_section[cid] = set(sem_ids)
            node_sections[get_visible_root(cid)].update(sem_ids)

    edge_visible_endpoints = {}
    edge_kinds = {}
    modulation_arrows = {"oval", "basedash", "dash", "bar", "erone", "diamond", "diamondthin", "open"}
    for cid, cell in id_to_cell.items():
        if cell.attrib.get("edge") == "1":
            src, tgt = cell.attrib.get("source", ""), cell.attrib.get("target", "")
            src_vis = get_visible_root(src)
            tgt_vis = get_visible_root(tgt)
            edge_visible_endpoints[cid] = (src_vis, tgt_vis)

            st_low = cell.attrib.get("style", "")
            m_ea = re.search(r"(?:^|;)endArrow=([^;]+)", st_low)
            m_ef = re.search(r"(?:^|;)endFill=([^;]+)", st_low)
            end_arrow = m_ea.group(1).strip().lower() if m_ea else "classic"
            end_fill = m_ef.group(1).strip() if m_ef else "1"
            if end_arrow in modulation_arrows or (end_arrow == "block" and end_fill == "0"):
                edge_kinds[cid] = "modulation"
            else:
                edge_kinds[cid] = "flux"

            associated = set(explicit_section.get(cid, ()))
            for endpoint in (src, tgt, src_vis, tgt_vis):
                associated.update(explicit_section.get(endpoint, ()))
            if associated:
                edge_sections[cid].update(associated)
                for endpoint_vis in (src_vis, tgt_vis):
                    if endpoint_vis in unit_roots:
                        node_sections[endpoint_vis].update(associated)

    for cid, (src_vis, tgt_vis) in edge_visible_endpoints.items():
        if edge_sections[cid]:
            continue
        known = node_sections.get(src_vis, set()) | node_sections.get(tgt_vis, set())
        edge_sections[cid].update(known)

    complex_subunits = defaultdict(list)
    for sub_id in inside_complex:
        vis_owner = get_visible_root(sub_id)
        if vis_owner != sub_id:
            complex_subunits[vis_owner].append(sub_id)

    badge_tokens = {
        "p", "u", "a", "e", "res / rec", "resident", "recruited",
        "resting", "alerted", "infected", "apoptotic", "perforated", "debris", "netotic",
    }

    def extract_entity_label(uid_target: str) -> str:
        c_el = id_to_cell.get(uid_target)
        o_el = id_to_obj.get(uid_target)
        direct = clean_label(
            (c_el.attrib.get("value", "") if c_el is not None else "")
            or ((o_el.attrib.get("label", "") or o_el.attrib.get("value", "")) if o_el is not None else "")
        )
        if direct:
            return direct

        queue = list(children_map.get(uid_target, [])) + list(complex_subunits.get(uid_target, []))
        visited = set()
        collected = []
        while queue:
            cur_id = queue.pop(0)
            if cur_id in visited:
                continue
            visited.add(cur_id)
            sub_c = id_to_cell.get(cur_id)
            sub_o = id_to_obj.get(cur_id)
            sub_v = clean_label(
                (sub_c.attrib.get("value", "") if sub_c is not None else "")
                or ((sub_o.attrib.get("label", "") or sub_o.attrib.get("value", "")) if sub_o is not None else "")
            )
            if sub_v:
                bx, by, bw, bh = get_abs_box(cur_id)
                sub_st = (sub_c.attrib.get("style", "") if sub_c is not None else "").lower()
                is_badge = (
                    sub_v.lower() in badge_tokens
                    or "ellipse" in sub_st
                    or (bw * bh > 0 and bw <= 42 and bh <= 18)
                )
                collected.append((is_badge, round(by, 1), round(bx, 1), -len(sub_v), sub_v))
            queue.extend(children_map.get(cur_id, []))

        if not collected:
            return ""
        mains = []
        badges = []
        for is_b, _, _, _, txt in sorted(collected):
            if not is_b:
                if txt not in mains:
                    mains.append(txt)
            else:
                if txt not in badges and txt not in mains:
                    badges.append(txt)
        if not mains and badges:
            mains = [badges.pop(0)]
        base = " : ".join(mains)
        return f"{base} ({', '.join(badges)})" if badges else base

    node_labels = {}
    node_types = {}
    for uid in sorted(unit_roots):
        cell = id_to_cell.get(uid)
        if cell is None:
            continue
        label_val = extract_entity_label(uid)
        node_labels[uid] = label_val
        inferred = infer_entity_type(cell, label_val)
        if inferred == "Entity" and " : " in label_val:
            inferred = "Complex Assembly"
        node_types[uid] = inferred

    return {
        "mode": resolved_mode,
        "id_to_meta": id_to_meta,
        "compartment_ids": compartment_ids,
        "top_layers": top_layers,
        "unit_roots": unit_roots,
        "inside_complex_owner": {sub_id: get_visible_root(sub_id) for sub_id in inside_complex},
        "node_labels": node_labels,
        "node_types": node_types,
        "edge_visible_endpoints": edge_visible_endpoints,
        "edge_kinds": edge_kinds,
        "node_sections": {k: sorted(v) for k, v in node_sections.items()},
        "edge_sections": {k: sorted(v) for k, v in edge_sections.items()},
        "blocks": blocks,
    }


def _approx_char_width(ch: str) -> float:
    if ch in "ilI.,:;|!1' ":
        return 0.28
    if ch in "ftrj()[]{}":
        return 0.35
    if ch in "mwMW@%&":
        return 0.84
    if ch.isupper():
        return 0.68
    return 0.55


def _wrap_text_to_lines(text: str, max_width_px: float, font_size: float, target_lines: int) -> list[str]:
    words = text.split()
    if target_lines <= 1 or len(words) <= 1:
        return [text]
    lines = []
    cur = words[0]
    eff_limit = max(max_width_px, font_size * 2.0)
    for w in words[1:]:
        cand = cur + " " + w
        est = sum(_approx_char_width(c) for c in cand) * font_size
        if est <= eff_limit * 1.04:
            cur = cand
        else:
            lines.append(cur)
            cur = w
    lines.append(cur)
    if len(lines) == 1 and target_lines >= 2 and len(words) >= 2:
        mid = len(words) // 2
        lines = [" ".join(words[:mid]), " ".join(words[mid:])]
    return lines


def _extract_fo_lines_and_style(fo_el, img_el, is_phenotype: bool = False) -> ET.Element | None:
    """Convert a draw.io <foreignObject> label into a native SVG <text> element."""
    divs = [d for d in fo_el.iter() if d.tag.rsplit("}", 1)[-1] == "div"]
    if not divs:
        return None

    outer_style = divs[0].attrib.get("style", "")
    ai_m = re.search(r"align-items:\s*(?:unsafe\s+)?([a-z-]+)", outer_style)
    jc_m = re.search(r"justify-content:\s*(?:unsafe\s+)?([a-z-]+)", outer_style)
    w_m = re.search(r"(?:^|;\s*)width:\s*([0-9.]+)px", outer_style)
    pt_m = re.search(r"padding-top:\s*([-0-9.]+)px", outer_style)
    ml_m = re.search(r"margin-left:\s*([-0-9.]+)px", outer_style)

    if not (w_m and pt_m and ml_m):
        return None

    v_align = ai_m.group(1) if ai_m else "center"
    h_align = jc_m.group(1) if jc_m else "center"
    box_w = float(w_m.group(1))
    box_y = float(pt_m.group(1))
    box_x = float(ml_m.group(1))

    inner_div = divs[2] if len(divs) >= 3 else divs[-1]
    combined_style = "; ".join(el.attrib.get("style", "") for el in inner_div.iter())

    ff_m = re.search(r"font-family:\s*([^;\"']+)", combined_style)
    fs_matches = re.findall(r"font-size:\s*([0-9.]+)px", combined_style)
    col_matches = re.findall(
        r"(?:^|;\s*)color:\s*(?:light-dark\(\s*([^,)]+)|([^;\"']+))",
        combined_style,
    )

    font_family = ff_m.group(1).strip() if ff_m else "Helvetica"
    font_size = float(fs_matches[-1]) if fs_matches else 11.0
    is_bold = ("font-weight: bold" in combined_style) or ("font-weight: 700" in combined_style)
    is_italic = "font-style: italic" in combined_style
    is_wrap = "white-space: normal" in combined_style

    fill_color = "#000000"
    if col_matches:
        c1, c2 = col_matches[-1]
        cand = (c1 or c2).strip()
        if cand:
            fill_color = cand

    pb_matches = re.findall(r"padding-bottom:\s*([0-9.]+)px", "; ".join(d.attrib.get("style", "") for d in divs[3:]))
    pad_bottom = float(pb_matches[-1]) if pb_matches else 0.0

    lh_pct = re.search(r"line-height:\s*([0-9.]+)%", "; ".join(d.attrib.get("style", "") for d in divs[3:]))
    lh_mult = (float(lh_pct.group(1)) / 100.0) if lh_pct else 1.2

    inner_ser = ET.tostring(inner_div, encoding="unicode")
    inner_ser = re.sub(r"<(?:\w+:)?br\s*/?>", "\n", inner_ser, flags=re.IGNORECASE)
    inner_ser = re.sub(r"<[^>]+>", "", inner_ser)
    raw_text = html.unescape(inner_ser).replace("\xa0", " ").strip()
    if not raw_text:
        return None

    explicit_lines = [" ".join(line.split()) for line in raw_text.split("\n") if line.strip()]
    if not explicit_lines:
        return None

    target_lines = len(explicit_lines)
    if len(explicit_lines) == 1 and is_wrap and img_el is not None:
        try:
            im_h = float(img_el.attrib.get("height", "0"))
            measured = round((im_h - 3.0 - pad_bottom) / max(font_size * lh_mult, 6.0))
            if measured >= 2:
                target_lines = measured
        except ValueError:
            pass

    if len(explicit_lines) == 1 and target_lines >= 2:
        lines = _wrap_text_to_lines(explicit_lines[0], box_w, font_size, target_lines)
    else:
        lines = explicit_lines

    if h_align == "flex-start":
        tx = box_x
        anchor = "start"
    elif h_align == "flex-end":
        tx = box_x + box_w
        anchor = "end"
    else:
        tx = box_x + box_w / 2.0
        anchor = "middle"

    n_lines = len(lines)
    lh_px = font_size * lh_mult
    cap_offset = 0.35 * font_size

    if v_align == "flex-start":
        first_center_y = box_y + 0.5 * lh_px
    elif v_align == "flex-end":
        first_center_y = (box_y + 1.0 - pad_bottom) - (n_lines - 0.5) * lh_px
    else:
        center_y = box_y + 0.5 - (pad_bottom / 2.0) + (1.0 if is_phenotype else 0.0)
        first_center_y = center_y - ((n_lines - 1) * lh_px) / 2.0

    first_baseline_y = first_center_y + cap_offset

    attrs = {
        "x": f"{tx:.2f}",
        "y": f"{first_baseline_y:.2f}",
        "text-anchor": anchor,
        "font-family": f"{font_family}, Helvetica, Arial, sans-serif",
        "font-size": f"{font_size:g}px",
        "fill": fill_color,
        "pointer-events": "none",
    }
    if is_bold:
        attrs["font-weight"] = "700"
    if is_italic:
        attrs["font-style"] = "italic"

    text_el = ET.Element(f"{{{SVG_NS}}}text", attrs)
    if n_lines == 1:
        text_el.text = lines[0]
    else:
        for idx, line_str in enumerate(lines):
            ts = ET.SubElement(
                text_el,
                f"{{{SVG_NS}}}tspan",
                {
                    "x": f"{tx:.2f}",
                    "y": f"{first_baseline_y + idx * lh_px:.2f}",
                },
            )
            ts.text = line_str
    return text_el


def _svg_primitive_bbox(el: ET.Element) -> tuple[float, float, float, float] | None:
    tag = el.tag.rsplit("}", 1)[-1]
    try:
        if tag == "rect":
            x = float(el.attrib.get("x", 0))
            y = float(el.attrib.get("y", 0))
            w = float(el.attrib.get("width", 0))
            h = float(el.attrib.get("height", 0))
            return (x, y, w, h) if w > 0 and h > 0 else None
        if tag == "ellipse":
            cx = float(el.attrib.get("cx", 0))
            cy = float(el.attrib.get("cy", 0))
            rx = float(el.attrib.get("rx", 0))
            ry = float(el.attrib.get("ry", 0))
            return (cx - rx, cy - ry, 2 * rx, 2 * ry) if rx > 0 and ry > 0 else None
        if tag == "circle":
            cx = float(el.attrib.get("cx", 0))
            cy = float(el.attrib.get("cy", 0))
            r = float(el.attrib.get("r", 0))
            return (cx - r, cy - r, 2 * r, 2 * r) if r > 0 else None
        if tag == "path":
            d = el.attrib.get("d", "")
            nums = [float(v) for v in re.findall(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", d)]
            if len(nums) < 4:
                return None
            xs, ys = nums[0::2], nums[1::2]
            if not xs or not ys:
                return None
            x0, x1 = min(xs), max(xs)
            y0, y1 = min(ys), max(ys)
            return (x0, y0, max(x1 - x0, 0.5), max(y1 - y0, 0.5))
    except ValueError:
        return None
    return None


def _has_visible_stroke(el: ET.Element) -> bool:
    st = (el.attrib.get("stroke") or "").strip().lower()
    return bool(st) and st not in ("none", "transparent")


def enhance_native_svg(svg_content: str, model_data: dict) -> tuple[str, str]:
    """Annotate SVG nodes/edges, convert foreignObject labels, and add highlight outlines."""
    vb_match = re.search(r'viewBox="([^"]+)"', svg_content)
    view_box = vb_match.group(1) if vb_match else "0 0 2044 1788"

    def strip_light_dark(m):
        tag, attrs = m.group(1), m.group(2)
        clean_attrs = re.sub(r'\s*style="[^"]*light-dark[^"]*"', "", attrs)
        return f"<{tag} {clean_attrs}"

    cleaned_svg = re.sub(r"<(path|rect|ellipse|circle|polygon)\s+([^>]+)", strip_light_dark, svg_content)

    ET.register_namespace("", SVG_NS)
    ET.register_namespace("xlink", XLINK_NS)
    tree = ET.fromstring(cleaned_svg)

    svg_parent = {child: parent for parent in tree.iter() for child in parent}

    compartment_ids = model_data["compartment_ids"]
    top_layers = model_data["top_layers"]
    unit_roots = model_data["unit_roots"]
    inside_complex_owner = model_data.get("inside_complex_owner", {})
    node_labels = model_data["node_labels"]
    node_types = model_data["node_types"]
    id_to_meta = model_data["id_to_meta"]
    edge_vis = model_data["edge_visible_endpoints"]
    edge_kinds = model_data.get("edge_kinds", {})
    node_sec = model_data["node_sections"]
    edge_sec = model_data["edge_sections"]

    block_label_by_id = {
        b["id"]: re.sub(r"^\d+\.\s*", "", b["label"]).strip()
        for b in model_data["blocks"]
    }
    block_order = [b["id"] for b in model_data["blocks"]]

    unit_root_els = {}
    edge_els = {}
    phenotype_els = set()

    for g in tree.iter(f"{{{SVG_NS}}}g"):
        cid = g.attrib.get("data-cell-id")
        if not cid:
            continue
        g.set("data-id", cid)

        if cid in top_layers:
            g.set("class", "diagram-layer")
            continue
        if cid in compartment_ids:
            g.set("class", "compartment-node")
            continue
        if cid in edge_vis:
            g.set("class", "diagram-edge")
            src_vis, tgt_vis = edge_vis[cid]
            if src_vis:
                g.set("data-source", src_vis)
            if tgt_vis:
                g.set("data-target", tgt_vis)
            g.set("data-kind", edge_kinds.get(cid, "flux"))
            ordered_esecs = [bid for bid in block_order if bid in edge_sec.get(cid, [])]
            g.set("data-sec", json.dumps(ordered_esecs))
            edge_els[cid] = g
            continue

        if cid in unit_roots:
            cls_list = ["diagram-node"]
            ordered_nsecs = [bid for bid in block_order if bid in node_sec.get(cid, [])]
            g.set("data-sec", json.dumps(ordered_nsecs))
            lbl = node_labels.get(cid, "")
            ntype = node_types.get(cid, "")
            if lbl:
                g.set("data-label", lbl)
            if ntype == "Phenotype":
                cls_list.append("phenotype-node")
                phenotype_els.add(g)
            is_proc_meta = cid in id_to_meta and any(id_to_meta[cid].get(k) for k in ("process_id", "param_id", "rate_eq"))
            if is_proc_meta:
                cls_list.append("process-node")
                clean_meta = dict(id_to_meta[cid])
                clean_meta["section"] = " · ".join(
                    block_label_by_id[bid] for bid in ordered_nsecs if bid in block_label_by_id
                )
                g.set("data-meta", json.dumps(clean_meta))
            if is_proc_meta or ntype == "Process / Transition":
                g.set("data-proc-glyph", "1")
            if ntype == "Source / Sink":
                g.set("data-empty-set", "1")
            g.set("class", " ".join(cls_list))
            unit_root_els[cid] = g
        else:
            g.set("class", "diagram-subpart")
            if cid in inside_complex_owner:
                g.set("data-owner-root", inside_complex_owner[cid])

    switches = [el for el in tree.iter() if el.tag.rsplit("}", 1)[-1] == "switch"]
    for sw in switches:
        parent = svg_parent.get(sw)
        if parent is None:
            continue
        fo = next((c for c in sw if c.tag.rsplit("}", 1)[-1] == "foreignObject"), None)
        im = next((c for c in sw if c.tag.rsplit("}", 1)[-1] == "image"), None)
        idx = list(parent).index(sw)
        parent.remove(sw)
        if fo is None:
            continue
        anc = parent
        is_pheno = False
        while anc is not None:
            if anc in phenotype_els:
                is_pheno = True
                break
            anc = svg_parent.get(anc)
        text_el = _extract_fo_lines_and_style(fo, im, is_phenotype=is_pheno)
        if text_el is not None:
            # Add crisp white backing pill behind stoichiometry edge labels (e.g. N - 1, 2)
            # so connecting lines never slice through the text.
            in_edge_lbl = False
            anc2 = parent
            while anc2 is not None:
                if "diagram-edge" in anc2.attrib.get("class", ""):
                    in_edge_lbl = True
                    break
                anc2 = svg_parent.get(anc2)
            if in_edge_lbl:
                txt_str = "".join(text_el.itertext()).strip()
                if txt_str:
                    tx_c = float(text_el.attrib.get("x", "0").replace("px", "").strip() or "0")
                    ty_c = float(text_el.attrib.get("y", "0").replace("px", "").strip() or "0")
                    fs = float(text_el.attrib.get("font-size", "10").replace("px", "").strip() or "10")
                    est_w = max(12.0, sum(_approx_char_width(ch) for ch in txt_str) * fs + 7.0)
                    est_h = max(7.5, fs - 2.0)
                    bg_rect = ET.Element(
                        f"{{{SVG_NS}}}rect",
                        {
                            "x": f"{tx_c - est_w * 0.5:.2f}",
                            "y": f"{ty_c - fs * 0.72:.2f}",
                            "width": f"{est_w:.2f}",
                            "height": f"{est_h:.2f}",
                            "rx": "2",
                            "fill": "#FFFFFF",
                            "stroke": "none",
                            "class": "edge-label-bg",
                        },
                    )
                    parent.insert(idx, bg_rect)
                    svg_parent[bg_rect] = parent
                    idx += 1
            parent.insert(idx, text_el)
            svg_parent[text_el] = parent

    for a_el in [el for el in list(tree.iter()) if el.tag.rsplit("}", 1)[-1] == "a"]:
        if "svg-export-text-problems" in a_el.attrib.get(f"{{{XLINK_NS}}}href", "") or "Text is not SVG" in "".join(a_el.itertext()):
            par = svg_parent.get(a_el)
            if par is not None:
                par.remove(a_el)

    prim_tags = {"path", "rect", "ellipse", "circle", "polygon", "polyline", "line"}

    def nearest_diagram_owner(el: ET.Element):
        cur = svg_parent.get(el)
        while cur is not None:
            cls = cur.attrib.get("class", "")
            if "diagram-node" in cls or "diagram-edge" in cls:
                return cur
            cur = svg_parent.get(cur)
        return None

    def rel_translate_to_root(el: ET.Element, stop_el: ET.Element | None) -> tuple[float, float]:
        tx = ty = 0.0
        cur = el
        while cur is not None and cur is not stop_el:
            tr = cur.attrib.get("transform", "")
            if tr:
                m = re.search(r"translate\(\s*([-+]?\d*\.?\d+)\s*(?:,\s*([-+]?\d*\.?\d+))?\s*\)", tr)
                if m:
                    tx += float(m.group(1))
                    ty += float(m.group(2) or 0.0)
            cur = svg_parent.get(cur)
        return tx, ty

    def _is_clone_fill(el: ET.Element) -> bool:
        fl = (el.attrib.get("fill") or "").strip().lower()
        return fl in ("#707070", "rgb(112, 112, 112)", "rgb(112,112,112)")

    def _attach_outlines(target_g: ET.Element, only_outer_container: bool, is_subpart: bool = False) -> list[tuple[float, tuple[float, float, float, float], float, float, ET.Element]]:
        is_proc_node = target_g.attrib.get("data-proc-glyph") == "1"
        all_prims = [
            el for el in target_g.iter()
            if el.tag.rsplit("}", 1)[-1] in prim_tags
            and "pathway-outline" not in el.attrib.get("class", "")
            and (is_subpart or nearest_diagram_owner(el) is target_g)
        ]
        stroked = []
        for e in all_prims:
            # Skip #707070 clone bands on entities, but NEVER skip #707070-filled SBGN Association process circles!
            if _has_visible_stroke(e) and (is_proc_node or not _is_clone_fill(e)):
                b = _svg_primitive_bbox(e)
                if b is not None:
                    tx, ty = rel_translate_to_root(e, target_g)
                    tb = (b[0] + tx, b[1] + ty, b[2], b[3])
                    area = max(tb[2], 0.5) * max(tb[3], 0.5)
                    stroked.append((area, tb, tx, ty, e))

        stroked.sort(key=lambda item: -item[0])

        deduped = []
        for area, tb, tx, ty, e in stroked:
            if only_outer_container and deduped:
                break
            dup_idx = None
            for i, (_, sb, _, _, prev_e) in enumerate(deduped):
                if (
                    prev_e.tag == e.tag
                    and abs(sb[0] - tb[0]) < 0.75
                    and abs(sb[1] - tb[1]) < 0.75
                    and abs(sb[2] - tb[2]) < 0.75
                    and abs(sb[3] - tb[3]) < 0.75
                ):
                    dup_idx = i
                    break
            if dup_idx is not None:
                if (e.attrib.get("fill") or "").lower() == "none":
                    deduped[dup_idx] = (area, tb, tx, ty, e)
            else:
                deduped.append((area, tb, tx, ty, e))

        for _, _, _, _, cand_el in deduped:
            par = svg_parent.get(cand_el)
            if par is None:
                continue
            copy_el = ET.Element(cand_el.tag, dict(cand_el.attrib))
            copy_el.attrib.pop("id", None)
            copy_el.set("class", "pathway-outline")
            copy_el.set("fill", "none")
            copy_el.set("stroke-width", "2.25")
            copy_el.set("stroke-linecap", "round")
            copy_el.set("stroke-linejoin", "round")
            copy_el.set("pointer-events", "none")
            copy_el.set("style", "display:none;pointer-events:none;fill:none;stroke-width:2.25px")

            # Step past only immediately contiguous #707070 clone-band siblings so the clone band
            # never masks a cloned border, while multimer back-rectangles remain strictly behind
            # the front rectangle's white #FFFFFF fill!
            siblings = list(par)
            ins_idx = siblings.index(cand_el) + 1
            while ins_idx < len(siblings):
                sib = siblings[ins_idx]
                if sib.tag.rsplit("}", 1)[-1] in prim_tags and _is_clone_fill(sib):
                    ins_idx += 1
                else:
                    break
            par.insert(ins_idx, copy_el)
            svg_parent[copy_el] = par
        return deduped

    for cid, root_g in unit_root_els.items():
        # Highlight outer container ONLY for dashed Extracellular Field pools;
        # for complexes, highlight BOTH outer octagon AND enclosed subunits + state badges!
        only_outer = cid.startswith("pool_")
        deduped = _attach_outlines(root_g, only_outer_container=only_outer)
        if deduped:
            bx, by, bw, bh = deduped[0][1]
            root_g.set("data-cx", f"{bx + bw / 2.0:.1f}")
            root_g.set("data-cy", f"{by + bh / 2.0:.1f}")

        if "process-node" in root_g.attrib.get("class", "") and deduped:
            bx, by, bw, bh = deduped[0][1]
            hit = ET.Element(
                f"{{{SVG_NS}}}rect",
                {
                    "x": f"{bx - 6:.2f}",
                    "y": f"{by - 6:.2f}",
                    "width": f"{bw + 12:.2f}",
                    "height": f"{bh + 12:.2f}",
                    "class": "process-hitbox",
                    "fill": "transparent",
                    "pointer-events": "all",
                },
            )
            root_g.append(hit)

    # Also attach pathway outlines to spatially linked subparts/badges (data-owner-root)
    for sub_g in list(tree.iter(f"{{{SVG_NS}}}g")):
        if "diagram-subpart" in sub_g.attrib.get("class", "") and sub_g.attrib.get("data-owner-root"):
            _attach_outlines(sub_g, only_outer_container=False, is_subpart=True)

    # Collect orthogonal shaft segments from all edges and insert crisp white crossing gaps
    # on compartment borders wherever an edge crosses a compartment wall.
    def _extract_path_segments(d: str, ox: float, oy: float) -> list[tuple[float, float, float, float]]:
        tokens = re.findall(r"[MLHVZmlhvz]|[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", d)
        segs: list[tuple[float, float, float, float]] = []
        i = 0
        cx = cy = sx_m = sy_m = 0.0
        cmd = ""
        while i < len(tokens):
            tok = tokens[i]
            if tok.isalpha():
                cmd = tok
                i += 1
                if cmd in ("Z", "z"):
                    segs.append((cx + ox, cy + oy, sx_m + ox, sy_m + oy))
                    cx, cy = sx_m, sy_m
                continue
            if cmd in ("M", "m"):
                x, y = float(tokens[i]), float(tokens[i + 1])
                i += 2
                cx, cy = (cx + x, cy + y) if cmd == "m" else (x, y)
                sx_m, sy_m = cx, cy
                cmd = "l" if cmd == "m" else "L"
            elif cmd in ("L", "l"):
                x, y = float(tokens[i]), float(tokens[i + 1])
                i += 2
                nx, ny = (cx + x, cy + y) if cmd == "l" else (x, y)
                segs.append((cx + ox, cy + oy, nx + ox, ny + oy))
                cx, cy = nx, ny
            elif cmd in ("H", "h"):
                x = float(tokens[i])
                i += 1
                nx = cx + x if cmd == "h" else x
                segs.append((cx + ox, cy + oy, nx + ox, cy + oy))
                cx = nx
            elif cmd in ("V", "v"):
                y = float(tokens[i])
                i += 1
                ny = cy + y if cmd == "v" else y
                segs.append((cx + ox, cy + oy, cx + ox, ny + oy))
                cy = ny
            else:
                i += 1
        return segs

    edge_segs: list[tuple[float, float, float, float]] = []
    for edge_g in edge_els.values():
        paths = [
            el for el in edge_g.iter(f"{{{SVG_NS}}}path")
            if (el.attrib.get("fill") or "").lower() == "none" and el.attrib.get("d")
        ]
        for shaft in paths[:1]:
            ox, oy = rel_translate_to_root(shaft, None)
            edge_segs.extend(_extract_path_segments(shaft.attrib["d"], ox, oy))
            par = svg_parent.get(shaft)
            if par is None:
                continue
            hit_path = ET.Element(
                f"{{{SVG_NS}}}path",
                {
                    "d": shaft.attrib["d"],
                    "class": "edge-hitbox",
                    "fill": "none",
                    "stroke": "transparent",
                    "stroke-width": "10",
                    "pointer-events": "stroke",
                },
            )
            par.insert(0, hit_path)

    # Insert white wall-gap patches inside each compartment group right after its border shape
    for comp_g in list(tree.iter(f"{{{SVG_NS}}}g")):
        if "compartment-node" not in comp_g.attrib.get("class", ""):
            continue
        border_el = None
        border_box = None
        for el in comp_g.iter():
            if el.tag.rsplit("}", 1)[-1] in ("rect", "path") and _has_visible_stroke(el):
                b = _svg_primitive_bbox(el)
                if b is not None and b[2] >= 80 and b[3] >= 60:
                    border_el = el
                    ox, oy = rel_translate_to_root(el, None)
                    border_box = (b[0] + ox, b[1] + oy, b[2], b[3], ox, oy)
                    break
        if border_el is None or border_box is None:
            continue
        bx, by, bw, bh, ox, oy = border_box
        par = svg_parent.get(border_el)
        if par is None:
            continue
        ins_base = list(par).index(border_el) + 1
        gap_w, gap_h = 8.5, 5.5
        gaps_added: list[tuple[float, float, float, float]] = []
        for x1, y1, x2, y2 in edge_segs:
            if abs(x1 - x2) <= 2.5:  # vertical edge crossing top or bottom horizontal wall
                ex = 0.5 * (x1 + x2)
                ylo, yhi = min(y1, y2), max(y1, y2)
                for wy in (by, by + bh):
                    if ylo < wy - 2.0 and yhi > wy + 2.0 and (bx + 8.0) < ex < (bx + bw - 8.0):
                        gaps_added.append((ex - ox - gap_w * 0.5, wy - oy - gap_h * 0.5, gap_w, gap_h))
            elif abs(y1 - y2) <= 2.5:  # horizontal edge crossing left or right vertical wall
                ey = 0.5 * (y1 + y2)
                xlo, xhi = min(x1, x2), max(x1, x2)
                for wx in (bx, bx + bw):
                    if xlo < wx - 2.0 and xhi > wx + 2.0 and (by + 8.0) < ey < (by + bh - 8.0):
                        gaps_added.append((wx - ox - gap_h * 0.5, ey - oy - gap_w * 0.5, gap_h, gap_w))
        for gx, gy, gw, gh in gaps_added:
            gap_el = ET.Element(
                f"{{{SVG_NS}}}rect",
                {
                    "x": f"{gx:.2f}",
                    "y": f"{gy:.2f}",
                    "width": f"{gw:.2f}",
                    "height": f"{gh:.2f}",
                    "fill": "#FFFFFF",
                    "stroke": "none",
                    "class": "comp-wall-gap",
                    "pointer-events": "none",
                },
            )
            par.insert(ins_base, gap_el)
            svg_parent[gap_el] = par
            ins_base += 1

    svg_body = "".join(ET.tostring(child, encoding="unicode") for child in tree)
    return svg_body, view_box


def _build_legend_html(mode: str) -> str:
    if mode == "agent":
        return """
      <div class="legend-subhead">Agents, Pools &amp; States</div>
      <div class="legend-grid">
        <div class="legend-item" title="Cellular Agent (Epithelial, Neutrophil, NK, Macrophage)">
          <svg class="legend-icon" viewBox="0 0 34 18">
            <rect x="2" y="3" width="30" height="13" rx="4" fill="#FFFFFF" stroke="#555555" stroke-width="1.25"/>
            <text x="17" y="12" font-size="6.2" text-anchor="middle" fill="#000000">Agent</text>
          </svg>
          <span>Cellular agent</span>
        </div>
        <div class="legend-item" title="Cloned entity marker (dark lower band per SBGN PD)">
          <svg class="legend-icon" viewBox="0 0 34 18">
            <defs><clipPath id="leg-cl"><rect x="2" y="3" width="30" height="13" rx="4"/></clipPath></defs>
            <rect x="2" y="3" width="30" height="13" rx="4" fill="#FFFFFF" stroke="#555555" stroke-width="1.25"/>
            <rect x="2" y="12" width="30" height="5" fill="#707070" clip-path="url(#leg-cl)"/>
            <rect x="2" y="3" width="30" height="13" rx="4" fill="none" stroke="#555555" stroke-width="1.25"/>
          </svg>
          <span>Clone marker</span>
        </div>
        <div class="legend-item" title="Extracellular soluble mediator / PDE field (Cytokine, Chemokine, DAMP, Virus)">
          <svg class="legend-icon" viewBox="0 0 34 18">
            <rect x="5" y="3" width="24" height="12" rx="6" fill="#FFFFFF" stroke="#555555" stroke-width="1.25"/>
            <text x="17" y="11.2" font-size="5.8" text-anchor="middle" fill="#000000">CXCL8</text>
          </svg>
          <span>Soluble field</span>
        </div>
        <div class="legend-item" title="Anatomical layer / Compartment (Epithelium, Stroma, Vasculature)">
          <svg class="legend-icon" viewBox="0 0 34 18">
            <rect x="2" y="2" width="30" height="14" rx="3" fill="#FFFFFF" fill-opacity="0.5" stroke="#555555" stroke-width="2.25"/>
          </svg>
          <span>Compartment</span>
        </div>
        <div class="legend-item" title="Source / Basal recruitment or synthesis">
          <svg class="legend-icon" viewBox="0 0 34 18">
            <circle cx="8" cy="9" r="4.5" fill="#FFFFFF" stroke="#555555" stroke-width="1.25"/>
            <line x1="5" y1="12" x2="11" y2="6" stroke="#555555" stroke-width="1.25"/>
            <line x1="14" y1="9" x2="26" y2="9" stroke="#555555" stroke-width="1.25"/>
            <polygon points="25,7 31,9 25,11" fill="#555555"/>
          </svg>
          <span>Source</span>
        </div>
        <div class="legend-item" title="Sink / Clearance, uptake, or boundary outflow">
          <svg class="legend-icon" viewBox="0 0 34 18">
            <line x1="3" y1="9" x2="16" y2="9" stroke="#555555" stroke-width="1.25"/>
            <circle cx="24" cy="9" r="4.5" fill="#FFFFFF" stroke="#555555" stroke-width="1.25"/>
            <line x1="21" y1="12" x2="27" y2="6" stroke="#555555" stroke-width="1.25"/>
          </svg>
          <span>Sink / Clearance</span>
        </div>
        <div class="legend-item" title="Agent Lineage &amp; State Badges: Res/Rec, A (Activated), P (IFN-II Primed), E (Efferocytic)" style="grid-column: 1 / -1;">
          <svg class="legend-icon" viewBox="0 0 34 18">
            <rect x="2" y="5" width="30" height="11" rx="3" fill="#FFFFFF" stroke="#555555" stroke-width="1.25"/>
            <ellipse cx="12" cy="5" rx="7" ry="3.2" fill="#FFFFFF" stroke="#555555" stroke-width="1"/>
            <circle cx="25" cy="5" r="3.4" fill="#FFFFFF" stroke="#555555" stroke-width="1"/>
            <text x="25" y="6.8" font-size="4.8" font-weight="700" text-anchor="middle" fill="#000000">A</text>
          </svg>
          <div>
            <span>State badges</span>
            <span style="font-size: 8.5px; color: var(--ink); margin-left: 3px;">
              (<b style="color:#000000;">A</b>ctivated, <b style="color:#000000;">P</b>rimed, <b style="color:#000000;">E</b>fferocytic)
            </span>
          </div>
        </div>
      </div>

      <div class="legend-subhead">Processes &amp; Connecting Arcs</div>
      <div class="legend-grid">
        <div class="legend-item" title="State transition, transport, recruitment, or secretion process (hover for rate law)">
          <svg class="legend-icon" viewBox="0 0 34 18">
            <rect x="12" y="4" width="10" height="10" fill="#FFFFFF" stroke="#555555" stroke-width="1.25"/>
          </svg>
          <span>Process</span>
        </div>
        <div class="legend-item" title="Transition / Migration / Production arrow">
          <svg class="legend-icon" viewBox="0 0 34 18">
            <line x1="2" y1="9" x2="23" y2="9" stroke="#555555" stroke-width="1.25"/>
            <polygon points="22,6 30,9 22,12" fill="#555555" stroke="#555555" stroke-width="1"/>
          </svg>
          <span>Transition / Flux</span>
        </div>
        <div class="legend-item" title="Catalysis / Secretion / Phagocytic clearance">
          <svg class="legend-icon" viewBox="0 0 34 18">
            <line x1="2" y1="9" x2="24" y2="9" stroke="#555555" stroke-width="1.25"/>
            <circle cx="28" cy="9" r="3" fill="#FFFFFF" stroke="#555555" stroke-width="1.25"/>
          </svg>
          <span>Catalysis</span>
        </div>
        <div class="legend-item" title="Stimulation / Chemotaxis / Receptor-mediated trigger">
          <svg class="legend-icon" viewBox="0 0 34 18">
            <line x1="2" y1="9" x2="22" y2="9" stroke="#555555" stroke-width="1.25"/>
            <polygon points="22,5.8 30,9 22,12.2" fill="#FFFFFF" stroke="#555555" stroke-width="1.25"/>
          </svg>
          <span>Stimulation</span>
        </div>
      </div>
"""
    return """
      <div class="legend-subhead">Entities &amp; Cellular States</div>
      <div class="legend-grid">
        <div class="legend-item" title="Macromolecule (Protein, mRNA)">
          <svg class="legend-icon" viewBox="0 0 34 18">
            <rect x="2" y="2" width="30" height="14" rx="3.5" fill="#FFFFFF" stroke="#555555" stroke-width="1.25"/>
            <text x="17" y="12" font-size="6.5" text-anchor="middle" fill="#000000">Protein</text>
          </svg>
          <span>Macromolecule</span>
        </div>
        <div class="legend-item" title="Macromolecule Multimer / Homooligomer">
          <svg class="legend-icon" viewBox="0 0 34 18">
            <rect x="6" y="1" width="26" height="13" rx="3.5" fill="#FFFFFF" stroke="#555555" stroke-width="1.25"/>
            <rect x="2" y="4" width="26" height="13" rx="3.5" fill="#FFFFFF" stroke="#555555" stroke-width="1.25"/>
            <text x="15" y="13" font-size="6" text-anchor="middle" fill="#000000">Multimer</text>
          </svg>
          <span>Multimer</span>
        </div>
        <div class="legend-item" title="Simple Chemical (Small molecule, ROS, cGAMP)">
          <svg class="legend-icon" viewBox="0 0 34 18">
            <rect x="6" y="2" width="22" height="14" rx="7" fill="#FFFFFF" stroke="#555555" stroke-width="1.25"/>
          </svg>
          <span>Simple chemical</span>
        </div>
        <div class="legend-item" title="Complex (Multi-protein assembly with cut corners)">
          <svg class="legend-icon" viewBox="0 0 34 18">
            <path d="M 5 1 L 29 1 L 33 5 L 33 13 L 29 17 L 5 17 L 1 13 L 1 5 Z" fill="#FFFFFF" stroke="#555555" stroke-width="1.25"/>
            <rect x="4" y="4" width="11" height="10" rx="1.5" fill="#FFFFFF" stroke="#555555" stroke-width="0.8"/>
            <rect x="19" y="4" width="11" height="10" rx="1.5" fill="#FFFFFF" stroke="#555555" stroke-width="0.8"/>
          </svg>
          <span>Complex</span>
        </div>
        <div class="legend-item" title="Phenotype (Proteolysis, Membrane damage, Biological outcome)">
          <svg class="legend-icon" viewBox="0 0 34 18">
            <ellipse cx="17" cy="9" rx="15" ry="7.5" fill="#FFFFFF" stroke="#555555" stroke-width="1.25"/>
            <text x="17" y="11" font-size="6" text-anchor="middle" fill="#000000">Event</text>
          </svg>
          <span>Phenotype</span>
        </div>
        <div class="legend-item" title="Compartment (Plasma membrane, Cytosol, Endosome)">
          <svg class="legend-icon" viewBox="0 0 34 18">
            <rect x="2" y="2" width="30" height="14" rx="3" fill="#FFFFFF" fill-opacity="0.5" stroke="#555555" stroke-width="2.25"/>
          </svg>
          <span>Compartment</span>
        </div>
        <div class="legend-item" title="Source / Synthesis (Empty set with outgoing arrow)">
          <svg class="legend-icon" viewBox="0 0 34 18">
            <circle cx="8" cy="9" r="4.5" fill="#FFFFFF" stroke="#555555" stroke-width="1.25"/>
            <line x1="5" y1="12" x2="11" y2="6" stroke="#555555" stroke-width="1.25"/>
            <line x1="14" y1="9" x2="26" y2="9" stroke="#555555" stroke-width="1.25"/>
            <polygon points="25,7 31,9 25,11" fill="#555555"/>
          </svg>
          <span>Source</span>
        </div>
        <div class="legend-item" title="Sink / Degradation (Arrow into empty set)">
          <svg class="legend-icon" viewBox="0 0 34 18">
            <line x1="3" y1="9" x2="16" y2="9" stroke="#555555" stroke-width="1.25"/>
            <circle cx="24" cy="9" r="4.5" fill="#FFFFFF" stroke="#555555" stroke-width="1.25"/>
            <line x1="21" y1="12" x2="27" y2="6" stroke="#555555" stroke-width="1.25"/>
          </svg>
          <span>Sink</span>
        </div>
        <div class="legend-item" title="State Variable / Modification: P (Phosphorylated), U (Ubiquitinated), A (Activated)" style="grid-column: 1 / -1;">
          <svg class="legend-icon" viewBox="0 0 34 18">
            <rect x="3" y="5" width="28" height="11" rx="2.5" fill="#FFFFFF" stroke="#555555" stroke-width="1.25"/>
            <circle cx="10" cy="5" r="3.5" fill="#FFFFFF" stroke="#555555" stroke-width="1"/>
            <text x="10" y="7" font-size="5" font-weight="700" text-anchor="middle" fill="#000000">P</text>
          </svg>
          <div>
            <span>Modification</span>
            <span style="font-size: 8.5px; color: var(--ink); margin-left: 3px;">
              (<b style="color:#000000;font-weight:700;">P</b>hosphorylated, <b style="color:#000000;font-weight:700;">U</b>biquitinated, <b style="color:#000000;font-weight:700;">A</b>ctivated)
            </span>
          </div>
        </div>
      </div>

      <div class="legend-subhead">Processes &amp; Reactions</div>
      <div class="legend-grid">
        <div class="legend-item" title="Process / Biochemical reaction transition">
          <svg class="legend-icon" viewBox="0 0 34 18">
            <rect x="12" y="4" width="10" height="10" fill="#FFFFFF" stroke="#555555" stroke-width="1.25"/>
          </svg>
          <span>Process</span>
        </div>
        <div class="legend-item" title="Association / Complex assembly">
          <svg class="legend-icon" viewBox="0 0 34 18">
            <circle cx="17" cy="9" r="4.5" fill="#707070" stroke="#555555" stroke-width="1.25"/>
          </svg>
          <span>Association</span>
        </div>
        <div class="legend-item" title="Dissociation / Disassembly">
          <svg class="legend-icon" viewBox="0 0 34 18">
            <circle cx="17" cy="9" r="4.5" fill="#FFFFFF" stroke="#555555" stroke-width="1.25"/>
            <circle cx="17" cy="9" r="2" fill="none" stroke="#555555" stroke-width="1"/>
          </svg>
          <span>Dissociation</span>
        </div>
      </div>

      <div class="legend-subhead">Connecting Arcs</div>
      <div class="legend-grid">
        <div class="legend-item" title="Consumption / Substrate arc entering process">
          <svg class="legend-icon" viewBox="0 0 34 18">
            <line x1="2" y1="9" x2="30" y2="9" stroke="#555555" stroke-width="1.25"/>
          </svg>
          <span>Consumption</span>
        </div>
        <div class="legend-item" title="Production / Product arc leaving process">
          <svg class="legend-icon" viewBox="0 0 34 18">
            <line x1="2" y1="9" x2="23" y2="9" stroke="#555555" stroke-width="1.25"/>
            <polygon points="22,6 30,9 22,12" fill="#555555" stroke="#555555" stroke-width="1"/>
          </svg>
          <span>Production</span>
        </div>
        <div class="legend-item" title="Stimulation / Catalysis (Positive regulation / Enzymatic modulation)">
          <svg class="legend-icon" viewBox="0 0 34 18">
            <line x1="2" y1="9" x2="24" y2="9" stroke="#555555" stroke-width="1.25"/>
            <circle cx="28" cy="9" r="3" fill="#FFFFFF" stroke="#555555" stroke-width="1.25"/>
          </svg>
          <span>Stimulation / Catalysis</span>
        </div>
        <div class="legend-item" title="Inhibition (Negative modulation)">
          <svg class="legend-icon" viewBox="0 0 34 18">
            <line x1="2" y1="9" x2="27" y2="9" stroke="#555555" stroke-width="1.25"/>
            <line x1="27" y1="4" x2="27" y2="14" stroke="#555555" stroke-width="1.8"/>
          </svg>
          <span>Inhibition</span>
        </div>
      </div>
"""


def generate_interactive_html(svg_body: str, view_box: str, model_data: dict, out_path: Path):
    """Write a standalone HTML viewer with pathway filtering, search, and rate-law tooltips."""
    mode = model_data.get("mode", "intracellular")
    clean_blocks = [
        {"id": b["id"], "label": b["label"], "color": b["color"]}
        for b in model_data.get("blocks", [])
    ]
    blocks_json = json.dumps(clean_blocks, ensure_ascii=False)
    vb_parts = view_box.split()
    vb_w = float(vb_parts[2]) if len(vb_parts) >= 4 else 2044.0
    vb_h = float(vb_parts[3]) if len(vb_parts) >= 4 else 1788.0

    bitmap_pixels = vb_w * vb_h
    ratio = min(1.5, 3840.0 / max(vb_w, vb_h, 1.0), (9_000_000.0 / max(bitmap_pixels, 1.0)) ** 0.5)
    raster_w, raster_h = max(1, round(vb_w * ratio)), max(1, round(vb_h * ratio))

    page_title = (
        "Interactive SBGN Model — Tissue & Immune Agent Dynamics"
        if mode == "agent"
        else "Interactive SBGN Model — SARS-CoV-2 Intracellular Cell Death"
    )
    search_placeholder = (
        "Search cell state, mediator, reaction or param..."
        if mode == "agent"
        else "Search protein, complex, reaction or param..."
    )
    legend_html = _build_legend_html(mode)

    html_content = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>{html.escape(page_title)}</title>
<link rel="stylesheet" href="https://cdn.jsdelivr.net/npm/katex@0.16.9/dist/katex.min.css">
<script defer src="https://cdn.jsdelivr.net/npm/katex@0.16.9/dist/katex.min.js"></script>
<style>
  :root {{
    --ink: #555555;
    --bg: #FFFFFF;
    --grid: #DDDDDD;
    --clone: #707070;
  }}
  * {{ box-sizing: border-box; margin: 0; padding: 0; }}
  body {{
    width: 100vw;
    height: 100vh;
    overflow: hidden;
    background: var(--bg);
    font-family: Helvetica, Arial, "Nimbus Sans", "Liberation Sans", sans-serif;
    color: #000000;
    user-select: none;
  }}
  #viewport {{
    width: 100vw;
    height: 100vh;
    cursor: grab;
    background: var(--bg);
    position: relative;
    overflow: hidden;
    contain: strict;
  }}
  #viewport.dragging {{
    cursor: grabbing;
  }}
  #viewport.dragging * {{
    pointer-events: none !important;
  }}

  #canvas-container {{
    position: absolute;
    top: 0;
    left: 0;
    width: {vb_w:g}px;
    height: {vb_h:g}px;
    transform-origin: 0 0;
    will-change: transform;
    backface-visibility: hidden;
  }}

  /* Toggle visibility rather than display so the SVG layout tree stays intact after zooming. */
  #fast-cache {{
    position: absolute;
    left: 0;
    top: 0;
    width: {vb_w:g}px;
    height: {vb_h:g}px;
    visibility: hidden;
    pointer-events: none;
  }}
  svg#scheme-svg {{
    width: {vb_w:g}px;
    height: {vb_h:g}px;
    display: block;
    overflow: visible;
  }}
  body.zoom-gesture.cache-ready #fast-cache {{
    visibility: visible;
  }}
  body.zoom-gesture.cache-ready #scheme-svg {{
    visibility: hidden;
  }}
  body.zoom-gesture #tooltip {{
    display: none !important;
  }}

  body.filtering-active .diagram-node.dimmed,
  body.filtering-active .diagram-subpart.dimmed,
  body.filtering-active .diagram-edge.dimmed {{
    opacity: 0.45;
  }}
  .diagram-node.hover-focus,
  .diagram-subpart.hover-focus,
  .diagram-edge.hover-focus {{
    opacity: 1 !important;
  }}

  .compartment-node,
  .diagram-layer {{
    opacity: 1 !important;
  }}

  .process-node {{ cursor: pointer; }}
  .diagram-edge {{ cursor: pointer; }}
  .pathway-outline {{ pointer-events: none !important; }}

  #right-sidebar {{
    position: fixed;
    top: 14px;
    right: 14px;
    bottom: 14px;
    width: 335px;
    display: flex;
    flex-direction: column;
    gap: 10px;
    pointer-events: none;
    z-index: 25;
    overflow-y: auto;
    overflow-x: hidden;
  }}
  .sbgn-panel {{
    pointer-events: auto;
    background: rgba(255, 255, 255, 0.98);
    border: 3.25px solid var(--ink);
    border-radius: 10px;
    padding: 10px 12px;
    display: flex;
    flex-direction: column;
    gap: 7px;
    box-shadow: 0 4px 14px rgba(0,0,0,0.06);
    flex: 0 0 auto;
  }}
  .panel-header {{
    display: flex;
    align-items: center;
    justify-content: space-between;
    border-bottom: 1.25px solid var(--grid);
    padding-bottom: 4px;
  }}
  .panel-title {{
    font-size: 12px;
    font-weight: 700;
    color: #000000;
    letter-spacing: 0.01em;
  }}
  .panel-actions {{
    display: flex;
    gap: 5px;
  }}
  .mini-btn {{
    font-family: inherit;
    font-size: 10px;
    font-weight: 500;
    color: var(--ink);
    background: #FFFFFF;
    border: 1.25px solid var(--ink);
    border-radius: 4px;
    padding: 2px 7px;
    cursor: pointer;
  }}
  .mini-btn:hover {{ background: #F4F4F4; color: #000000; }}

  #search-box {{
    width: 100%;
    padding: 4px 8px;
    font-size: 10.5px;
    border: 1.25px solid var(--ink);
    border-radius: 5px;
    outline: none;
    font-family: inherit;
    background: #FFFFFF;
  }}
  #search-box:focus {{
    border-color: #000000;
    box-shadow: 0 0 0 2px rgba(68,170,153,0.25);
  }}

  #sections-list {{
    display: flex;
    flex-direction: column;
    gap: 4px;
  }}
  .section-chip {{
    display: flex;
    align-items: center;
    gap: 7px;
    padding: 5px 8px;
    border: 1.25px solid var(--ink);
    border-radius: 6px;
    background: #FFFFFF;
    color: #000000;
    font-size: 10.5px;
    line-height: 1.2;
    cursor: pointer;
    text-align: left;
  }}
  .section-chip:hover {{
    border-color: #000000;
  }}
  .chip-swatch {{
    width: 10px;
    height: 10px;
    border-radius: 50%;
    border: 1.25px solid var(--ink);
    background: #FFFFFF;
    flex-shrink: 0;
  }}
  .section-chip.active {{
    font-weight: 600;
    color: #FFFFFF;
  }}
  .section-chip.active .chip-swatch {{
    background: #FFFFFF !important;
    border-color: #FFFFFF !important;
  }}

  #legend-content {{
    display: flex;
    flex-direction: column;
    gap: 5px;
  }}
  .legend-subhead {{
    font-size: 9px;
    font-weight: 700;
    color: var(--ink);
    text-transform: uppercase;
    letter-spacing: 0.05em;
    border-bottom: 1px dashed var(--grid);
    padding-bottom: 2px;
    margin-top: 2px;
  }}
  .legend-grid {{
    display: grid;
    grid-template-columns: 1fr 1fr;
    gap: 4px 6px;
    font-size: 10px;
    color: #000000;
  }}
  .legend-item {{
    display: flex;
    align-items: center;
    gap: 6px;
    line-height: 1.15;
  }}
  .legend-icon {{
    width: 34px;
    height: 18px;
    flex-shrink: 0;
  }}

  #zoom-controls {{
    position: fixed;
    left: 16px;
    bottom: 16px;
    display: flex;
    gap: 6px;
    background: rgba(255, 255, 255, 0.98);
    border: 3.25px solid var(--ink);
    border-radius: 8px;
    padding: 5px;
    z-index: 20;
    box-shadow: 0 4px 14px rgba(0,0,0,0.06);
  }}
  .zoom-btn {{
    width: 28px;
    height: 28px;
    border: 1.25px solid var(--ink);
    border-radius: 5px;
    background: #FFFFFF;
    font-size: 14px;
    font-weight: 600;
    color: #000000;
    cursor: pointer;
  }}
  .zoom-btn:hover {{ background: #F2F2F2; }}

  #tooltip {{
    position: fixed;
    left: 0;
    top: 0;
    pointer-events: none;
    z-index: 100;
    background: rgba(255, 255, 255, 0.99);
    border: 2px solid var(--ink);
    border-radius: 8px;
    padding: 9px 12px;
    max-width: min(680px, calc(100vw - 32px));
    box-shadow: 0 4px 16px rgba(0,0,0,0.12);
    display: none;
    font-size: 11px;
    color: #000000;
    will-change: transform;
  }}
  #tooltip .tt-sec {{
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    gap: 4px 10px;
    font-size: 9.5px;
    font-weight: 700;
    color: var(--ink);
    letter-spacing: 0.01em;
    margin-bottom: 4px;
  }}
  #tooltip .tt-sec-tag {{
    display: inline-flex;
    align-items: center;
    gap: 4px;
  }}
  #tooltip .tt-sec-dot {{
    width: 7px;
    height: 7px;
    border-radius: 50%;
    flex-shrink: 0;
  }}
  #tooltip .tt-title {{
    font-weight: 700;
    font-size: 12px;
    margin-bottom: 4px;
    color: #000000;
    word-break: break-word;
  }}
  #tooltip .tt-eq {{
    padding-top: 5px;
    border-top: 1px solid var(--grid);
    font-size: 12px;
    overflow: hidden;
  }}
  #tooltip .tt-eq .katex-display {{
    margin: 0.35em 0;
  }}
</style>
</head>
<body>

<div id="viewport">
  <div id="canvas-container">
    <canvas id="fast-cache" width="{raster_w}" height="{raster_h}" aria-hidden="true"></canvas>
    <svg id="scheme-svg" viewBox="{view_box}">
      <defs id="pathway-stripe-defs"></defs>
      <g id="canvas-root">
        {svg_body}
      </g>
    </svg>
  </div>
</div>

<div id="right-sidebar">
  <div class="sbgn-panel" id="sections-panel">
    <div class="panel-header">
      <span class="panel-title">Model Pathways</span>
      <div class="panel-actions">
        <button class="mini-btn" id="btn-all">All</button>
        <button class="mini-btn" id="btn-clear">Clear</button>
      </div>
    </div>
    <input type="text" id="search-box" placeholder="{html.escape(search_placeholder)}" autocomplete="off">
    <div id="sections-list"></div>
  </div>

  <div class="sbgn-panel" id="legend-panel">
    <div class="panel-header">
      <span class="panel-title">Notation Legend</span>
    </div>
    <div id="legend-content">{legend_html}</div>
  </div>
</div>

<div id="zoom-controls">
  <button class="zoom-btn" id="zoom-in" title="Zoom In">+</button>
  <button class="zoom-btn" id="zoom-out" title="Zoom Out">&minus;</button>
  <button class="zoom-btn" id="zoom-reset" title="Reset View" style="width:auto;padding:0 8px;font-size:11px;">Reset</button>
</div>

<div id="tooltip">
  <div class="tt-sec" id="tt-sec"></div>
  <div class="tt-title" id="tt-title"></div>
  <div class="tt-eq" id="tt-eq"></div>
</div>

<script>
const BLOCKS = {blocks_json};
const DIAG_WIDTH = {vb_w};
const DIAG_HEIGHT = {vb_h};
const SVG_NS = 'http://www.w3.org/2000/svg';

const schemeSvg = document.getElementById('scheme-svg');
const svgDefs = document.getElementById('pathway-stripe-defs');
const fastCache = document.getElementById('fast-cache');
const cacheCtx = fastCache.getContext('2d', {{ alpha: false }});

const activeSections = new Set();
const sectionColors = new Map(BLOCKS.map(s => [s.id, s.color]));
const stripePatterns = new Map();

function hexToRgba(hex, alpha) {{
  const r = parseInt(hex.slice(1, 3), 16);
  const g = parseInt(hex.slice(3, 5), 16);
  const b = parseInt(hex.slice(5, 7), 16);
  return `rgba(${{r}}, ${{g}}, ${{b}}, ${{alpha}})`;
}}

function stripedStroke(sectionIds) {{
  const cols = sectionIds.map(id => sectionColors.get(id)).filter(Boolean);
  if (!cols.length) return '#332288';
  if (cols.length === 1) return cols[0];
  const key = cols.join('|');
  if (stripePatterns.has(key)) return `url(#${{stripePatterns.get(key)}})`;
  const id = 'pathway-stripes-' + stripePatterns.size;
  const pattern = document.createElementNS(SVG_NS, 'pattern');
  pattern.setAttribute('id', id);
  pattern.setAttribute('patternUnits', 'userSpaceOnUse');
  pattern.setAttribute('width', String(cols.length * 5));
  pattern.setAttribute('height', '8');
  pattern.setAttribute('patternTransform', 'rotate(45)');
  cols.forEach((col, index) => {{
    const stripe = document.createElementNS(SVG_NS, 'rect');
    stripe.setAttribute('x', String(index * 5));
    stripe.setAttribute('y', '0');
    stripe.setAttribute('width', '5');
    stripe.setAttribute('height', '8');
    stripe.setAttribute('fill', col);
    pattern.appendChild(stripe);
  }});
  svgDefs.appendChild(pattern);
  stripePatterns.set(key, id);
  return `url(#${{id}})`;
}}

const nodeById = new Map();
const incidentEdgesByNode = new Map();
const allNodes = [];
const allEdges = [];

for (const node of schemeSvg.querySelectorAll('.diagram-node')) {{
  const id = node.getAttribute('data-id');
  node._id = id;
  node._secs = JSON.parse(node.getAttribute('data-sec') || '[]');
  node._label = node.getAttribute('data-label') || '';
  node._isProcess = node.classList.contains('process-node');
  node._isProcGlyph = node._isProcess || node.hasAttribute('data-proc-glyph');
  node._isEmptySet = node.hasAttribute('data-empty-set');
  node._meta = node._isProcess ? JSON.parse(node.getAttribute('data-meta') || '{{}}') : null;
  node._eqHtmlCache = null;
  node._cx = parseFloat(node.getAttribute('data-cx') || 'NaN');
  node._cy = parseFloat(node.getAttribute('data-cy') || 'NaN');
  node._searchKey = (node._label + ' ' + (node.getAttribute('data-meta') || '')).toLowerCase();
  node._outlineParts = [...node.querySelectorAll('.pathway-outline')].filter(
    el => el.closest('.diagram-node') === node
  );
  node._subparts = [];

  node._baseHighlighted = false;
  node._baseDimmed = false;
  node._baseColor = '';

  nodeById.set(id, node);
  incidentEdgesByNode.set(id, []);
  allNodes.push(node);
}}

for (const sub of schemeSvg.querySelectorAll('[data-owner-root]')) {{
  const owner = nodeById.get(sub.getAttribute('data-owner-root'));
  if (owner) {{
    owner._subparts.push(sub);
    for (const op of sub.querySelectorAll('.pathway-outline')) {{
      owner._outlineParts.push(op);
    }}
  }}
}}

const EDGE_PRIM_SELECTOR = 'path:not(.edge-hitbox), rect:not(.edge-label-bg), ellipse, circle, polygon, polyline, line';
for (const edge of schemeSvg.querySelectorAll('.diagram-edge')) {{
  edge._id = edge.getAttribute('data-id');
  edge._secs = JSON.parse(edge.getAttribute('data-sec') || '[]');
  edge._srcRoot = edge.getAttribute('data-source') || '';
  edge._tgtRoot = edge.getAttribute('data-target') || '';
  edge._kind = edge.getAttribute('data-kind') || 'flux';
  edge._edgeTexts = [...edge.querySelectorAll('text')].map(el => ({{
    el,
    baseFill: el.style.fill || '',
  }}));
  edge._edgePrimitives = [...edge.querySelectorAll(EDGE_PRIM_SELECTOR)].map(el => {{
    const stAttr = (el.getAttribute('stroke') || '').toLowerCase();
    const flAttr = (el.getAttribute('fill') || '').toLowerCase();
    return {{
      el,
      baseStroke: el.style.stroke || '',
      baseWidth: el.style.strokeWidth || '',
      baseFill: el.style.fill || '',
      hasStroke: Boolean(stAttr) && stAttr !== 'none' && stAttr !== 'transparent',
      fillIsNone: !flAttr || flAttr === 'none' || flAttr === 'transparent',
    }};
  }});
  edge._baseHighlighted = false;
  edge._baseDimmed = false;
  edge._baseColor = '';

  allEdges.push(edge);
  if (incidentEdgesByNode.has(edge._srcRoot)) incidentEdgesByNode.get(edge._srcRoot).push(edge);
  if (edge._tgtRoot !== edge._srcRoot && incidentEdgesByNode.has(edge._tgtRoot)) {{
    incidentEdgesByNode.get(edge._tgtRoot).push(edge);
  }}
}}

function setNodeFocusClass(node, focused) {{
  node.classList.toggle('hover-focus', focused);
  if (node._subparts.length) {{
    for (const sp of node._subparts) sp.classList.toggle('hover-focus', focused);
  }}
}}

function applyNodeVisual(node, showOutline, strokeColor, widthPx) {{
  for (const outline of node._outlineParts) {{
    if (showOutline) {{
      outline.style.display = 'inline';
      outline.style.stroke = strokeColor;
      outline.style.strokeWidth = widthPx || '2.25px';
    }} else {{
      outline.style.display = 'none';
    }}
  }}
}}

function applyEdgeVisual(edge, active, strokeColor, widthPx) {{
  const w = widthPx || '2.25px';
  for (const p of edge._edgePrimitives) {{
    if (active) {{
      if (p.hasStroke) {{
        p.el.style.stroke = strokeColor;
        p.el.style.strokeWidth = w;
      }}
      if (!p.fillIsNone) {{
        p.el.style.fill = strokeColor;
      }}
    }} else {{
      p.el.style.stroke = p.baseStroke;
      p.el.style.strokeWidth = p.baseWidth;
      p.el.style.fill = p.baseFill;
    }}
  }}
  if (edge._edgeTexts && edge._edgeTexts.length) {{
    for (const t of edge._edgeTexts) {{
      t.el.style.fill = active ? strokeColor : t.baseFill;
    }}
  }}
}}

function restoreItemBaseState(item) {{
  if (item._edgePrimitives) {{
    item.classList.remove('hover-focus');
    applyEdgeVisual(item, item._baseHighlighted, item._baseColor, '2.25px');
  }} else {{
    setNodeFocusClass(item, false);
    applyNodeVisual(item, item._baseHighlighted, item._baseColor, '2.25px');
  }}
}}

let hoveredItems = [];

function clearHoverHighlight() {{
  if (!hoveredItems.length) return;
  for (const item of hoveredItems) restoreItemBaseState(item);
  hoveredItems = [];
}}

function findFluxProcessNode(edge) {{
  if (edge._kind !== 'flux') return null;
  const srcN = nodeById.get(edge._srcRoot);
  if (srcN && srcN._isProcGlyph) return srcN;
  const tgtN = nodeById.get(edge._tgtRoot);
  if (tgtN && tgtN._isProcGlyph) return tgtN;
  return null;
}}

function highlightEdgeOnHover(edge) {{
  clearHoverHighlight();
  const color = stripedStroke(edge._secs);

  // Flux arcs highlight the full state transition across the process node;
  // regulatory arcs highlight up to the process node only.
  const procNode = findFluxProcessNode(edge);
  if (procNode) {{
    setNodeFocusClass(procNode, true);
    applyNodeVisual(procNode, true, color, '2.5px');
    hoveredItems.push(procNode);

    const inc = incidentEdgesByNode.get(procNode._id) || [];
    for (const e of inc) {{
      if (e._kind !== 'flux') continue;
      if (!hoveredItems.includes(e)) {{
        e.classList.add('hover-focus');
        applyEdgeVisual(e, true, color, e === edge ? '2.75px' : '2.5px');
        hoveredItems.push(e);
      }}
      for (const endId of [e._srcRoot, e._tgtRoot]) {{
        const partner = nodeById.get(endId);
        if (partner && !hoveredItems.includes(partner)) {{
          setNodeFocusClass(partner, true);
          applyNodeVisual(partner, true, color, '2.5px');
          hoveredItems.push(partner);
        }}
      }}
    }}
    return;
  }}

  edge.classList.add('hover-focus');
  applyEdgeVisual(edge, true, color, '2.65px');
  hoveredItems.push(edge);

  for (const endId of [edge._srcRoot, edge._tgtRoot]) {{
    const endNode = nodeById.get(endId);
    if (endNode && !hoveredItems.includes(endNode)) {{
      setNodeFocusClass(endNode, true);
      applyNodeVisual(endNode, true, color, '2.5px');
      hoveredItems.push(endNode);
    }}
  }}
}}

function highlightReactionAroundProcess(procNode, color) {{
  if (!hoveredItems.includes(procNode)) {{
    setNodeFocusClass(procNode, true);
    applyNodeVisual(procNode, true, color, '2.5px');
    hoveredItems.push(procNode);
  }}
  const edges = incidentEdgesByNode.get(procNode._id) || [];
  for (const e of edges) {{
    if (!hoveredItems.includes(e)) {{
      e.classList.add('hover-focus');
      applyEdgeVisual(e, true, color, '2.35px');
      hoveredItems.push(e);
    }}
    for (const endId of [e._srcRoot, e._tgtRoot]) {{
      const partner = nodeById.get(endId);
      if (partner && !hoveredItems.includes(partner)) {{
        setNodeFocusClass(partner, true);
        applyNodeVisual(partner, true, color, '2.25px');
        hoveredItems.push(partner);
      }}
    }}
  }}
}}

function linkedProcessForEmptySet(node) {{
  const edges = incidentEdgesByNode.get(node._id) || [];
  for (const e of edges) {{
    for (const endId of [e._srcRoot, e._tgtRoot]) {{
      if (endId === node._id) continue;
      const partner = nodeById.get(endId);
      if (partner && partner._isProcess) return partner;
    }}
  }}
  return null;
}}

function highlightNodeOnHover(node) {{
  clearHoverHighlight();
  const color = stripedStroke(node._secs);
  setNodeFocusClass(node, true);
  applyNodeVisual(node, true, color, '2.5px');
  hoveredItems.push(node);

  if (node._isProcess) {{
    highlightReactionAroundProcess(node, color);
  }} else if (node._isEmptySet) {{
    // Highlight the entire synthesis/degradation reaction attached to this empty set (∅)
    const edges = incidentEdgesByNode.get(node._id) || [];
    for (const e of edges) {{
      if (!hoveredItems.includes(e)) {{
        e.classList.add('hover-focus');
        applyEdgeVisual(e, true, color, '2.35px');
        hoveredItems.push(e);
      }}
      for (const endId of [e._srcRoot, e._tgtRoot]) {{
        if (endId === node._id) continue;
        const partner = nodeById.get(endId);
        if (!partner) continue;
        if (partner._isProcess || partner._isProcGlyph) {{
          highlightReactionAroundProcess(partner, stripedStroke(partner._secs.length ? partner._secs : node._secs));
        }} else if (!hoveredItems.includes(partner)) {{
          setNodeFocusClass(partner, true);
          applyNodeVisual(partner, true, color, '2.25px');
          hoveredItems.push(partner);
        }}
      }}
    }}
  }}
}}

function updateHighlighting() {{
  clearHoverHighlight();
  document.querySelectorAll('.section-chip').forEach(btn => {{
    const id = btn.dataset.secId;
    const active = activeSections.has(id);
    const color = sectionColors.get(id);
    btn.classList.toggle('active', active);
    btn.style.background = active ? color : '#FFFFFF';
    btn.style.borderColor = active ? color : '#555555';
  }});

  const filtering = activeSections.size > 0;
  document.body.classList.toggle('filtering-active', filtering);

  for (const node of allNodes) {{
    const matched = filtering ? node._secs.filter(s => activeSections.has(s)) : [];
    node._baseHighlighted = filtering && matched.length > 0;
    node._baseDimmed = filtering && matched.length === 0;
    node._baseColor = node._baseHighlighted ? stripedStroke(matched) : '';
    node.classList.toggle('highlighted', node._baseHighlighted);
    node.classList.toggle('dimmed', node._baseDimmed);
    if (node._subparts.length) {{
      for (const sp of node._subparts) sp.classList.toggle('dimmed', node._baseDimmed);
    }}
    applyNodeVisual(node, node._baseHighlighted, node._baseColor, '2.25px');
  }}

  for (const edge of allEdges) {{
    const matched = filtering ? edge._secs.filter(s => activeSections.has(s)) : [];
    edge._baseHighlighted = filtering && matched.length > 0;
    edge._baseDimmed = filtering && matched.length === 0;
    edge._baseColor = edge._baseHighlighted ? stripedStroke(matched) : '';
    edge.classList.toggle('highlighted', edge._baseHighlighted);
    edge.classList.toggle('dimmed', edge._baseDimmed);
    applyEdgeVisual(edge, edge._baseHighlighted, edge._baseColor, '2.25px');
  }}

  scheduleFastCacheRefresh();
}}

let cacheGeneration = 0;
let cacheTimer = null;

function scheduleFastCacheRefresh() {{
  cacheGeneration += 1;
  document.body.classList.remove('cache-ready');
  if (cacheTimer !== null) clearTimeout(cacheTimer);
  const gen = cacheGeneration;
  const trigger = () => {{
    if ('requestIdleCallback' in window) {{
      requestIdleCallback(() => rebuildFastCache(gen), {{ timeout: 400 }});
    }} else {{
      rebuildFastCache(gen);
    }}
  }};
  cacheTimer = setTimeout(trigger, 140);
}}

async function rebuildFastCache(generation) {{
  if (!cacheCtx || generation !== cacheGeneration) return;
  try {{
    const clone = schemeSvg.cloneNode(true);
    clone.setAttribute('xmlns', SVG_NS);
    clone.setAttribute('width', String(DIAG_WIDTH));
    clone.setAttribute('height', String(DIAG_HEIGHT));
    if (activeSections.size > 0) {{
      const st = document.createElementNS(SVG_NS, 'style');
      st.textContent = '.diagram-node.dimmed,.diagram-subpart.dimmed,.diagram-edge.dimmed{{opacity:0.45}}';
      clone.insertBefore(st, clone.firstChild);
    }}
    const xml = new XMLSerializer().serializeToString(clone);
    const blob = new Blob([xml], {{ type: 'image/svg+xml;charset=utf-8' }});
    const url = URL.createObjectURL(blob);
    const img = new Image();
    await new Promise((resolve, reject) => {{
      img.onload = resolve;
      img.onerror = reject;
      img.src = url;
    }});
    URL.revokeObjectURL(url);
    if (generation !== cacheGeneration) return;
    cacheCtx.fillStyle = '#FFFFFF';
    cacheCtx.fillRect(0, 0, fastCache.width, fastCache.height);
    cacheCtx.drawImage(img, 0, 0, fastCache.width, fastCache.height);
    document.body.classList.add('cache-ready');
  }} catch (_) {{
    // Fall back to direct SVG rendering when offscreen rasterization is unavailable.
  }}
}}

function renderSectionsList() {{
  const listEl = document.getElementById('sections-list');
  listEl.innerHTML = '';
  BLOCKS.forEach(sec => {{
    const btn = document.createElement('button');
    btn.className = 'section-chip';
    btn.dataset.secId = sec.id;
    const swatchBg = hexToRgba(sec.color, 0.25);
    btn.innerHTML = `<span class="chip-swatch" style="border-color:${{sec.color}};background:${{swatchBg}}"></span><span>${{sec.label}}</span>`;
    btn.addEventListener('click', () => {{
      if (activeSections.has(sec.id)) activeSections.delete(sec.id);
      else activeSections.add(sec.id);
      updateHighlighting();
    }});
    listEl.appendChild(btn);
  }});
  updateHighlighting();
}}

document.getElementById('btn-all').addEventListener('click', () => {{
  BLOCKS.forEach(s => activeSections.add(s.id));
  updateHighlighting();
}});
document.getElementById('btn-clear').addEventListener('click', () => {{
  activeSections.clear();
  updateHighlighting();
}});

renderSectionsList();

document.getElementById('search-box').addEventListener('input', e => {{
  const query = e.target.value.trim().toLowerCase();
  if (!query) return;
  for (const node of allNodes) {{
    if (node._searchKey.includes(query)) {{
      let cx = node._cx, cy = node._cy;
      if (!Number.isFinite(cx) || !Number.isFinite(cy)) {{
        const b = node.getBBox();
        cx = b.x + b.width / 2;
        cy = b.y + b.height / 2;
      }}
      const region = getUsableRegion();
      panX = region.centerX - cx * scale;
      panY = region.centerY - cy * scale;
      clampPan();
      requestRender();
      highlightNodeOnHover(node);
      break;
    }}
  }}
}});

const viewport = document.getElementById('viewport');
const canvasContainer = document.getElementById('canvas-container');
let scale = 1, panX = 0, panY = 0;
let isDragging = false, startX = 0, startY = 0;
let rafId = null;
let zoomStopTimer = null;

function requestRender() {{
  if (rafId !== null) return;
  rafId = requestAnimationFrame(() => {{
    canvasContainer.style.transform = `translate3d(${{panX}}px, ${{panY}}px, 0) scale(${{scale}})`;
    rafId = null;
  }});
}}

function beginZoomGesture() {{
  document.body.classList.add('zoom-gesture');
  if (zoomStopTimer !== null) clearTimeout(zoomStopTimer);
  zoomStopTimer = setTimeout(() => {{
    zoomStopTimer = null;
    document.body.classList.remove('zoom-gesture');
  }}, 130);
}}

let usableRegionCache = null;
function getUsableRegion() {{
  if (usableRegionCache) return usableRegionCache;
  const v = viewport.getBoundingClientRect();
  const sidebar = document.getElementById('right-sidebar');
  let width = v.width;
  if (sidebar && getComputedStyle(sidebar).display !== 'none') {{
    const s = sidebar.getBoundingClientRect();
    if (s.left < v.right && s.right > v.left && s.top < v.bottom && s.bottom > v.top) {{
      const gap = Math.min(v.width, v.height) * 0.015;
      width = Math.max(v.width * 0.30, Math.min(v.width, s.left - v.left - gap));
    }}
  }}
  usableRegionCache = {{ width, height: v.height, centerX: width / 2, centerY: v.height / 2 }};
  return usableRegionCache;
}}

const MAX_EMPTY_VIEW_FRACTION = 0.45;
function clampAxis(position, diagramSize, availableSize) {{
  const maxEmpty = availableSize * MAX_EMPTY_VIEW_FRACTION;
  const minPosition = availableSize - maxEmpty - diagramSize;
  const maxPosition = maxEmpty;
  if (minPosition > maxPosition) return (availableSize - diagramSize) / 2;
  return Math.max(minPosition, Math.min(maxPosition, position));
}}

function clampPan() {{
  const region = getUsableRegion();
  panX = clampAxis(panX, DIAG_WIDTH * scale, region.width);
  panY = clampAxis(panY, DIAG_HEIGHT * scale, region.height);
}}

const MIN_ZOOM_RATIO = 0.85;
const MAX_SCALE = 4.5;

function getFitScale(region = getUsableRegion()) {{
  if (region.width <= 0 || region.height <= 0) return 0.5;
  const scaleX = region.width / DIAG_WIDTH;
  const scaleY = region.height / DIAG_HEIGHT;
  return Math.min(Math.min(scaleX, scaleY) * 0.94, 2.0);
}}

function getMinScale(region = getUsableRegion()) {{
  return Math.max(0.05, getFitScale(region) * MIN_ZOOM_RATIO);
}}

function fitDiagram() {{
  const region = getUsableRegion();
  scale = getFitScale(region);
  panX = region.centerX - DIAG_WIDTH * scale / 2;
  panY = region.centerY - DIAG_HEIGHT * scale / 2;
  clampPan();
  requestRender();
}}

function zoomAtCenter(factor) {{
  const region = getUsableRegion();
  const newScale = Math.max(getMinScale(region), Math.min(scale * factor, MAX_SCALE));
  if (newScale === scale) return;
  beginZoomGesture();
  panX = region.centerX - (region.centerX - panX) * (newScale / scale);
  panY = region.centerY - (region.centerY - panY) * (newScale / scale);
  scale = newScale;
  clampPan();
  requestRender();
}}

viewport.addEventListener('mousedown', e => {{
  if (e.button !== 0 || e.target.closest('#right-sidebar') || e.target.closest('#zoom-controls')) return;
  isDragging = true;
  startX = e.clientX - panX;
  startY = e.clientY - panY;
  viewport.classList.add('dragging');
  tooltip.style.display = 'none';
}});

window.addEventListener('mousemove', e => {{
  if (!isDragging) return;
  panX = e.clientX - startX;
  panY = e.clientY - startY;
  clampPan();
  requestRender();
}});

window.addEventListener('mouseup', () => {{
  if (!isDragging) return;
  isDragging = false;
  viewport.classList.remove('dragging');
}});

window.addEventListener('blur', () => {{
  isDragging = false;
  viewport.classList.remove('dragging');
  document.body.classList.remove('zoom-gesture');
}});

viewport.addEventListener('wheel', e => {{
  if (e.target.closest('#right-sidebar') || e.target.closest('#zoom-controls')) return;
  e.preventDefault();
  const factor = e.deltaY < 0 ? 1.15 : 0.87;
  const newScale = Math.min(Math.max(scale * factor, getMinScale()), MAX_SCALE);
  if (newScale === scale) return;

  beginZoomGesture();
  const rect = viewport.getBoundingClientRect();
  const mouseX = e.clientX - rect.left;
  const mouseY = e.clientY - rect.top;
  panX = mouseX - (mouseX - panX) * (newScale / scale);
  panY = mouseY - (mouseY - panY) * (newScale / scale);
  scale = newScale;
  clampPan();
  requestRender();
}}, {{ passive: false }});

document.getElementById('zoom-in').addEventListener('click', () => zoomAtCenter(1.25));
document.getElementById('zoom-out').addEventListener('click', () => zoomAtCenter(1 / 1.25));
document.getElementById('zoom-reset').addEventListener('click', fitDiagram);

window.addEventListener('resize', () => {{
  const oldRegion = getUsableRegion();
  usableRegionCache = null;
  const newRegion = getUsableRegion();
  const minScale = getMinScale(newRegion);
  if (scale < minScale) {{
    panX = oldRegion.centerX - (oldRegion.centerX - panX) * (minScale / scale);
    panY = oldRegion.centerY - (oldRegion.centerY - panY) * (minScale / scale);
    scale = minScale;
  }}
  panX += newRegion.centerX - oldRegion.centerX;
  panY += newRegion.centerY - oldRegion.centerY;
  clampPan();
  requestRender();
}});

window.addEventListener('load', fitDiagram);
fitDiagram();

const tooltip = document.getElementById('tooltip');
const ttSec = document.getElementById('tt-sec');
const ttTitle = document.getElementById('tt-title');
const ttEq = document.getElementById('tt-eq');

let activeHoverTarget = null;
let ttRaf = null;
let lastMouseX = 0, lastMouseY = 0;

function positionTooltip() {{
  ttRaf = null;
  const tw = tooltip.offsetWidth || 440;
  const th = tooltip.offsetHeight || 160;
  const x = Math.min(lastMouseX + 16, window.innerWidth - tw - 16);
  const y = Math.min(lastMouseY + 16, window.innerHeight - th - 16);
  tooltip.style.transform = `translate3d(${{Math.max(8, x)}}px, ${{Math.max(8, y)}}px, 0)`;
}}

function formatProcessTitle(raw) {{
  let s = (raw || '').trim();
  if (!s) return 'Reaction';
  s = s
    .replace(/\\bccl2\\b/g, 'CCL2')
    .replace(/\\bcxcl8\\b/g, 'CXCL8')
    .replace(/\\bcxcl10\\b/g, 'CXCL10')
    .replace(/\\bifn ii\\b/g, 'IFN-II')
    .replace(/\\bdamp\\b/g, 'DAMP')
    .replace(/\\bil18\\b/g, 'IL-18')
    .replace(/\\bace2\\b/g, 'ACE2')
    .replace(/\\bnetosis\\b/g, 'NETosis');
  if (/^[a-z]+(?:\\s|,|$)/.test(s)) {{
    s = s.charAt(0).toUpperCase() + s.slice(1);
  }}
  return s;
}}

const sectionLabelById = new Map(
  BLOCKS.map(s => [s.id, (s.label || '').replace(/^\\d+\\.\\s*/, '').trim()])
);

function showTooltipForProcessNode(node) {{
  if (!node._isProcess || !node._meta) {{
    tooltip.style.display = 'none';
    return;
  }}
  const meta = node._meta;
  if (!meta.process_id && !meta.rate_eq) {{
    tooltip.style.display = 'none';
    return;
  }}
  ttSec.replaceChildren();
  const secs = (node._secs && node._secs.length) ? node._secs : [];
  for (const sid of secs) {{
    const lbl = sectionLabelById.get(sid);
    if (!lbl) continue;
    const tag = document.createElement('span');
    tag.className = 'tt-sec-tag';
    const dot = document.createElement('span');
    dot.className = 'tt-sec-dot';
    dot.style.backgroundColor = sectionColors.get(sid) || '#555555';
    tag.appendChild(dot);
    tag.appendChild(document.createTextNode(lbl));
    ttSec.appendChild(tag);
  }}
  ttTitle.textContent = formatProcessTitle(meta.process_id);

  let rawEq = (meta.rate_eq || '').trim();
  if (rawEq.startsWith('$') && rawEq.endsWith('$')) rawEq = rawEq.slice(1, -1);
  if (rawEq) {{
    if (node._eqHtmlCache) {{
      ttEq.innerHTML = node._eqHtmlCache;
    }} else if (window.katex) {{
      try {{
        node._eqHtmlCache = katex.renderToString(rawEq, {{ throwOnError: false, displayMode: true }});
        ttEq.innerHTML = node._eqHtmlCache;
      }} catch (_) {{
        ttEq.textContent = rawEq;
      }}
    }} else {{
      ttEq.textContent = rawEq;
    }}
    ttEq.style.display = 'block';
  }} else {{
    ttEq.style.display = 'none';
  }}
  tooltip.style.display = 'block';
}}

schemeSvg.addEventListener('pointerover', e => {{
  if (isDragging) return;
  let item = e.target.closest('.diagram-node, .diagram-edge, [data-owner-root]');
  if (item && item.hasAttribute('data-owner-root')) {{
    item = nodeById.get(item.getAttribute('data-owner-root')) || null;
  }}
  if (item === activeHoverTarget) return;
  activeHoverTarget = item;
  if (!item) {{
    clearHoverHighlight();
    tooltip.style.display = 'none';
    return;
  }}
  lastMouseX = e.clientX;
  lastMouseY = e.clientY;
  if (item.classList.contains('diagram-edge')) {{
    highlightEdgeOnHover(item);
    tooltip.style.display = 'none';
  }} else {{
    highlightNodeOnHover(item);
    const procForTip = item._isProcess ? item : (item._isEmptySet ? linkedProcessForEmptySet(item) : null);
    if (procForTip) {{
      showTooltipForProcessNode(procForTip);
      positionTooltip();
    }} else {{
      tooltip.style.display = 'none';
    }}
  }}
}});

schemeSvg.addEventListener('pointermove', e => {{
  if (!activeHoverTarget || isDragging || tooltip.style.display === 'none') return;
  lastMouseX = e.clientX;
  lastMouseY = e.clientY;
  if (ttRaf === null) ttRaf = requestAnimationFrame(positionTooltip);
}});

schemeSvg.addEventListener('pointerleave', () => {{
  activeHoverTarget = null;
  clearHoverHighlight();
  tooltip.style.display = 'none';
}});
</script>
</body>
</html>
"""
    out_path.write_text(html_content, encoding="utf-8")


def _build_static_legend_svg(vb_x: float, vb_y: float, vb_w: float, vb_h: float, mode: str) -> tuple[str, float]:
    """Build a compact monochrome legend box for static publication SVG/PDF exports."""
    font = 'Helvetica, Arial, "Nimbus Sans", "Liberation Sans", sans-serif'
    parts: list[str] = ['<g id="sbgn-static-legend">']

    def draw_icon(kind: str, x0: float, cy: float) -> None:
        if kind == "entity":
            parts.append(f'<rect x="{x0:.1f}" y="{cy - 8:.1f}" width="32" height="16" rx="5" fill="#FFFFFF" stroke="#555555" stroke-width="1.25"/>')
        elif kind == "chem":
            parts.append(f'<rect x="{x0 + 2:.1f}" y="{cy - 7.5:.1f}" width="28" height="15" rx="7.5" fill="#FFFFFF" stroke="#555555" stroke-width="1.25"/>')
        elif kind == "complex":
            pts = f"{x0+4:.1f},{cy-8:.1f} {x0+28:.1f},{cy-8:.1f} {x0+32:.1f},{cy-4:.1f} {x0+32:.1f},{cy+4:.1f} {x0+28:.1f},{cy+8:.1f} {x0+4:.1f},{cy+8:.1f} {x0:.1f},{cy+4:.1f} {x0:.1f},{cy-4:.1f}"
            parts.append(f'<polygon points="{pts}" fill="#FFFFFF" stroke="#555555" stroke-width="1.25"/>')
        elif kind == "multimer":
            parts.append(f'<rect x="{x0 + 5:.1f}" y="{cy - 9:.1f}" width="27" height="14" rx="4" fill="#FFFFFF" stroke="#555555" stroke-width="1.25"/>')
            parts.append(f'<rect x="{x0:.1f}" y="{cy - 5:.1f}" width="27" height="14" rx="4" fill="#FFFFFF" stroke="#555555" stroke-width="1.25"/>')
        elif kind == "phenotype":
            parts.append(f'<ellipse cx="{x0 + 16:.1f}" cy="{cy:.1f}" rx="15" ry="7.5" fill="#FFFFFF" stroke="#555555" stroke-width="1.25"/>')
        elif kind == "clone":
            parts.append(f'<rect x="{x0:.1f}" y="{cy - 8:.1f}" width="32" height="16" rx="5" fill="#FFFFFF" stroke="#555555" stroke-width="1.25"/>')
            parts.append(f'<path d="M {x0+0.8:.1f} {cy+3:.1f} L {x0+31.2:.1f} {cy+3:.1f} L {x0+31.2:.1f} {cy+5.2:.1f} Q {x0+31.2:.1f} {cy+7.5:.1f} {x0+28.2:.1f} {cy+7.5:.1f} L {x0+3.8:.1f} {cy+7.5:.1f} Q {x0+0.8:.1f} {cy+7.5:.1f} {x0+0.8:.1f} {cy+5.2:.1f} Z" fill="#707070"/>')
        elif kind == "badge_intra":
            parts.append(f'<rect x="{x0:.1f}" y="{cy - 6:.1f}" width="32" height="14" rx="4" fill="#FFFFFF" stroke="#555555" stroke-width="1.25"/>')
            parts.append(f'<circle cx="{x0 + 9:.1f}" cy="{cy - 6:.1f}" r="5.5" fill="#FFFFFF" stroke="#555555" stroke-width="1.1"/>')
            parts.append(f'<text x="{x0 + 9:.1f}" y="{cy - 3.3:.1f}" font-family=\'{font}\' font-size="7.2" text-anchor="middle" fill="#000000">P</text>')
        elif kind == "badge_agent":
            parts.append(f'<rect x="{x0:.1f}" y="{cy - 5:.1f}" width="32" height="13" rx="4" fill="#FFFFFF" stroke="#555555" stroke-width="1.25"/>')
            parts.append(f'<rect x="{x0 + 4:.1f}" y="{cy - 9.5:.1f}" width="16" height="8" rx="4" fill="#FFFFFF" stroke="#555555" stroke-width="1.0"/>')
            parts.append(f'<circle cx="{x0 + 26:.1f}" cy="{cy - 5.5:.1f}" r="4.8" fill="#FFFFFF" stroke="#555555" stroke-width="1.0"/>')
            parts.append(f'<text x="{x0 + 26:.1f}" y="{cy - 3.0:.1f}" font-family=\'{font}\' font-size="6.8" text-anchor="middle" fill="#000000">A</text>')
        elif kind == "pool":
            parts.append(f'<rect x="{x0:.1f}" y="{cy - 8:.1f}" width="32" height="16" rx="4" fill="#FFFFFF" stroke="#555555" stroke-width="1.25" stroke-dasharray="3.5,2.5"/>')
        elif kind == "empty":
            parts.append(f'<circle cx="{x0 + 16:.1f}" cy="{cy:.1f}" r="7.5" fill="#FFFFFF" stroke="#555555" stroke-width="1.25"/>')
            parts.append(f'<line x1="{x0 + 10.5:.1f}" y1="{cy + 5.5:.1f}" x2="{x0 + 21.5:.1f}" y2="{cy - 5.5:.1f}" stroke="#555555" stroke-width="1.25"/>')
        elif kind == "proc":
            parts.append(f'<line x1="{x0:.1f}" y1="{cy:.1f}" x2="{x0 + 32:.1f}" y2="{cy:.1f}" stroke="#555555" stroke-width="1.25"/>')
            parts.append(f'<rect x="{x0 + 10.5:.1f}" y="{cy - 5.5:.1f}" width="11" height="11" fill="#FFFFFF" stroke="#555555" stroke-width="1.25"/>')
        elif kind == "assoc":
            parts.append(f'<line x1="{x0:.1f}" y1="{cy:.1f}" x2="{x0 + 32:.1f}" y2="{cy:.1f}" stroke="#555555" stroke-width="1.25"/>')
            parts.append(f'<circle cx="{x0 + 16:.1f}" cy="{cy:.1f}" r="5.5" fill="#707070" stroke="#555555" stroke-width="1.25"/>')
        elif kind == "dissoc":
            parts.append(f'<line x1="{x0:.1f}" y1="{cy:.1f}" x2="{x0 + 32:.1f}" y2="{cy:.1f}" stroke="#555555" stroke-width="1.25"/>')
            parts.append(f'<circle cx="{x0 + 16:.1f}" cy="{cy:.1f}" r="5.8" fill="#FFFFFF" stroke="#555555" stroke-width="1.25"/>')
            parts.append(f'<circle cx="{x0 + 16:.1f}" cy="{cy:.1f}" r="2.7" fill="#FFFFFF" stroke="#555555" stroke-width="1.15"/>')
        elif kind == "prod":
            parts.append(f'<line x1="{x0:.1f}" y1="{cy:.1f}" x2="{x0 + 24:.1f}" y2="{cy:.1f}" stroke="#555555" stroke-width="1.35"/>')
            parts.append(f'<polygon points="{x0+31:.1f},{cy:.1f} {x0+23:.1f},{cy-4.2:.1f} {x0+23:.1f},{cy+4.2:.1f}" fill="#555555" stroke="#555555" stroke-width="1.0"/>')
        elif kind == "stim":
            parts.append(f'<line x1="{x0:.1f}" y1="{cy:.1f}" x2="{x0 + 23:.1f}" y2="{cy:.1f}" stroke="#555555" stroke-width="1.35"/>')
            parts.append(f'<polygon points="{x0+31:.1f},{cy:.1f} {x0+23:.1f},{cy-4.2:.1f} {x0+23:.1f},{cy+4.2:.1f}" fill="#FFFFFF" stroke="#555555" stroke-width="1.25"/>')
        elif kind == "cat":
            parts.append(f'<line x1="{x0:.1f}" y1="{cy:.1f}" x2="{x0 + 23:.1f}" y2="{cy:.1f}" stroke="#555555" stroke-width="1.35"/>')
            parts.append(f'<circle cx="{x0 + 26.5:.1f}" cy="{cy:.1f}" r="3.8" fill="#FFFFFF" stroke="#555555" stroke-width="1.25"/>')
        elif kind == "inh":
            parts.append(f'<line x1="{x0:.1f}" y1="{cy:.1f}" x2="{x0 + 27:.1f}" y2="{cy:.1f}" stroke="#555555" stroke-width="1.35"/>')
            parts.append(f'<line x1="{x0 + 27:.1f}" y1="{cy - 5.5:.1f}" x2="{x0 + 27:.1f}" y2="{cy + 5.5:.1f}" stroke="#555555" stroke-width="1.5"/>')
        elif kind == "comp":
            parts.append(f'<rect x="{x0:.1f}" y="{cy - 7.5:.1f}" width="32" height="15" rx="4" fill="#FFFFFF" stroke="#555555" stroke-width="2.8"/>')

    def draw_row(items: list[tuple[str, str]], box_x: float, box_w: float, cy: float, lbl_fs: float) -> None:
        n = len(items)
        usable_w = box_w - 32.0
        col_w = usable_w / max(1, n)
        for idx, (kind, label) in enumerate(items):
            x0 = box_x + 16.0 + idx * col_w
            draw_icon(kind, x0, cy)
            parts.append(
                f'<text x="{x0 + 38:.1f}" y="{cy + 4.4:.1f}" font-family=\'{font}\' font-size="{lbl_fs:.1f}" fill="#000000">{html.escape(label)}</text>'
            )

    if mode == "agent":
        scale_f = max(1.0, vb_w / 1620.0)
        leg_h = 88.0 * scale_f
        gap = 18.0
        ly = vb_y + vb_h + gap
        pad_x = 12.0
        box_x = vb_x + pad_x
        box_w = vb_w - 2.0 * pad_x
        hdr_fs = 12.2 * scale_f
        lbl_fs = 11.4 * scale_f

        parts.append(f'<rect x="{box_x:.1f}" y="{ly:.1f}" width="{box_w:.1f}" height="{leg_h:.1f}" rx="8" fill="#FFFFFF" stroke="#555555" stroke-width="1.8"/>')
        parts.append(f'<text x="{box_x + 18:.1f}" y="{ly + 19.0 * scale_f:.1f}" font-family=\'{font}\' font-size="{hdr_fs:.1f}" font-weight="700" fill="#000000">Legend</text>')
        row1 = [
            ("entity", "Cellular agent"),
            ("chem", "Soluble PDE field"),
            ("clone", "Cloned entity"),
            ("badge_agent", "State / lineage badge"),
            ("pool", "Extracellular field pool"),
            ("empty", "Source / sink (∅)"),
        ]
        row2 = [
            ("comp", "Compartment"),
            ("proc", "Process / transition"),
            ("prod", "State transition / flux"),
            ("stim", "Stimulation / chemotaxis"),
            ("cat", "Catalysis / secretion"),
        ]
        draw_row(row1, box_x, box_w, ly + 41.0 * scale_f, lbl_fs)
        draw_row(row2, box_x, box_w, ly + 69.0 * scale_f, lbl_fs)
        parts.append("</g>")
        return "\n".join(parts), gap + leg_h + 10.0

    # Intracellular (M2): tuck a compact 3-row legend directly into the empty
    # bottom-left zone below Cytosol and to the left of the NK cell box (0 extra height!).
    box_x = vb_x + 201.0
    box_w = 1155.0
    leg_h = 128.0
    ly = vb_y + vb_h - leg_h - 4.0
    hdr_fs = 14.0
    lbl_fs = 12.5

    parts.append(f'<rect x="{box_x:.1f}" y="{ly:.1f}" width="{box_w:.1f}" height="{leg_h:.1f}" rx="8" fill="#FFFFFF" stroke="#555555" stroke-width="1.8"/>')
    parts.append(f'<text x="{box_x + 16:.1f}" y="{ly + 21.0:.1f}" font-family=\'{font}\' font-size="{hdr_fs:.1f}" font-weight="700" fill="#000000">Legend</text>')

    row1 = [
        ("entity", "Macromolecule"),
        ("chem", "Simple chemical"),
        ("complex", "Complex"),
        ("multimer", "Multimer"),
        ("phenotype", "Phenotype"),
    ]
    row2 = [
        ("clone", "Cloned entity"),
        ("badge_intra", "Modification (P, Ub, A)"),
        ("comp", "Compartment"),
        ("empty", "Source / sink (∅)"),
        ("proc", "Process"),
    ]
    row3 = [
        ("assoc", "Association"),
        ("dissoc", "Dissociation"),
        ("prod", "Production / flux"),
        ("stim", "Stimulation"),
        ("cat", "Catalysis"),
        ("inh", "Inhibition"),
    ]
    draw_row(row1, box_x, box_w, ly + 46.0, lbl_fs)
    draw_row(row2, box_x, box_w, ly + 77.0, lbl_fs)
    draw_row(row3, box_x, box_w, ly + 108.0, lbl_fs)
    parts.append("</g>")
    return "\n".join(parts), 0.0


def export_static_figure(svg_body: str, view_box: str, mode: str, static_stem: Path) -> None:
    """Write publication-grade static SVG + PDF with compartment gaps and SBGN notation legend."""
    parts = [float(x) for x in re.split(r"[\s,]+", view_box.strip()) if x]
    vb_x, vb_y, vb_w, vb_h = parts if len(parts) == 4 else (0.0, 0.0, 1600.0, 1400.0)
    legend_svg, extra_h = _build_static_legend_svg(vb_x, vb_y, vb_w, vb_h, mode)
    new_h = vb_h + extra_h
    new_vb = f"{vb_x:g} {vb_y:g} {vb_w:g} {new_h:g}"

    # Strip hidden interactive-only outlines/hitboxes from static SVG
    static_body = re.sub(r'<[^>]*(?:pathway-outline|process-hitbox|edge-hitbox)[^>]*/>', "", svg_body)
    static_svg = (
        f'<?xml version="1.0" encoding="UTF-8"?>\n'
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="{new_vb}" width="{vb_w:g}" height="{new_h:g}" style="background:#FFFFFF;">\n'
        f'<rect x="{vb_x:g}" y="{vb_y:g}" width="{vb_w:g}" height="{new_h:g}" fill="#FFFFFF"/>\n'
        f'{static_body}\n'
        f'{legend_svg}\n'
        f'</svg>\n'
    )
    svg_out = static_stem.with_suffix(".svg")
    pdf_out = static_stem.with_suffix(".pdf")
    svg_out.write_text(static_svg, encoding="utf-8")
    subprocess.run(["rsvg-convert", "-f", "pdf", "-o", str(pdf_out), str(svg_out)], check=True)
    print(f"Wrote static {svg_out} and {pdf_out}")


def build_interactive_scheme(
    drawio_path: Path,
    out_path: Path,
    svg_path: Path | None = None,
    mode: str = "auto",
    num_colors: int | None = None,
    static_stem: Path | None = None,
) -> Path:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    if svg_path and svg_path.exists():
        svg_content = svg_path.read_text(encoding="utf-8")
    else:
        with tempfile.TemporaryDirectory() as tmpdir:
            native_svg_path = Path(tmpdir) / f"{drawio_path.stem}.native.svg"
            print(f"Exporting SVG via draw.io CLI: {drawio_path.name}")
            export_native_svg(drawio_path, native_svg_path)
            svg_content = native_svg_path.read_text(encoding="utf-8")
    model_data = parse_drawio_model(drawio_path, mode=mode, num_colors=num_colors)
    enhanced_svg_body, view_box = enhance_native_svg(svg_content, model_data)
    generate_interactive_html(enhanced_svg_body, view_box, model_data, out_path)
    print(
        f"Wrote {out_path} ({model_data['mode']}, "
        f"{len(model_data['blocks'])} pathways, {out_path.stat().st_size // 1024} KB)"
    )
    if static_stem is not None:
        export_static_figure(enhanced_svg_body, view_box, model_data["mode"], static_stem)
    return out_path


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Build standalone interactive HTML from a draw.io SBGN diagram.")
    parser.add_argument(
        "drawio",
        type=Path,
        nargs="?",
        default=None,
        help="Path to .drawio diagram (defaults by --mode)",
    )
    parser.add_argument(
        "-m",
        "--mode",
        choices=["auto", "intracellular", "agent"],
        default="auto",
        help="Diagram preset: 'intracellular', 'agent', or 'auto'",
    )
    parser.add_argument(
        "-c",
        "--colors",
        "--num-colors",
        dest="num_colors",
        type=int,
        default=None,
        help="Explicit number of colors (1..9) from the Paul Tol Muted palette",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=None,
        help="Output HTML path (default: interactive_scheme.html or interactive_agent_scheme.html)",
    )
    parser.add_argument(
        "--svg",
        type=Path,
        default=None,
        help="Path to pre-exported native SVG (optional)",
    )
    parser.add_argument(
        "--static-out",
        type=Path,
        default=None,
        help="Optional output stem (without extension) for static .svg and .pdf with SBGN legend",
    )
    args = parser.parse_args()

    here = Path(__file__).resolve().parent
    if args.drawio is None:
        input_drawio = (
            here / "schemes" / "agent_tissue_scheme.drawio"
            if args.mode == "agent"
            else here / "schemes" / "intracellular_network_scheme.drawio"
        )
    else:
        input_drawio = args.drawio

    if not input_drawio.exists():
        parser.error(f"Input diagram does not exist: {input_drawio}")

    if args.output is None:
        is_agent = args.mode == "agent" or "agent" in input_drawio.stem.lower() or "tissue" in input_drawio.stem.lower()
        output_html = Path("interactive_agent_scheme.html" if is_agent else "interactive_scheme.html")
    else:
        output_html = args.output

    build_interactive_scheme(
        input_drawio,
        output_html,
        svg_path=args.svg,
        mode=args.mode,
        num_colors=args.num_colors,
        static_stem=args.static_out,
    )
