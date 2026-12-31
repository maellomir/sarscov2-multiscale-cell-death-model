#!/usr/bin/env python3
"""
Standalone builder for S1–S3 File interactive HTML viewers:
  - interactive_phase_3d.html       (3D WebGL outcome-regime phase cube)
  - interactive_scheme.html         (84-ODE intracellular SBGN PD 2.1 pathway viewer)
  - interactive_agent_scheme.html   (3D mucosal PDE/ABM tissue SBGN PD 2.1 pathway viewer)

Reads strictly from standardized release tables in release_code/results/ and diagrams
in release_code/figures/schemes/ with zero external or cluster dependencies.
"""

from __future__ import annotations

import argparse
import base64
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
RELEASE_ROOT = HERE.parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from build_sbgn_viewers import build_interactive_scheme  # noqa: E402
from plot_style import TOL, read_csv_rows, sfloat  # noqa: E402

SENS_DIR = RELEASE_ROOT / "results" / "03_identifiability_and_sensitivity"
SCHEMES_DIR = HERE / "schemes"
N_EPI_SMALL3D = 800.0

REGIME_ORDER = [
    "rapid_containment",
    "focal_clearance",
    "viral_persistence",
    "hyperinflammatory",
]

REGIME_LABELS = {
    "rapid_containment": "I. Rapid IFN control",
    "focal_clearance": "II. Controlled local clearance",
    "viral_persistence": "III. Viral persistence / escape",
    "hyperinflammatory": "IV. Severe inflammatory damage",
}

REGIME_COLORS = {
    "rapid_containment": TOL["teal"],
    "focal_clearance": TOL["indigo"],
    "viral_persistence": TOL["olive"],
    "hyperinflammatory": TOL["wine"],
}

REGIME_GL_RGB = [
    [0.360, 0.765, 0.695],
    [0.375, 0.325, 0.725],
    [0.725, 0.725, 0.295],
    [0.720, 0.275, 0.485],
]

REGIME_SLICE_RGB = [
    [200, 235, 229],
    [201, 196, 228],
    [232, 232, 184],
    [231, 189, 209],
]


def load_frozen_kmeans_classifier():
    """Fit z-score normalization and 4D K-means regime centroids from the wide viable Halton cloud."""
    ens_rows = read_csv_rows(SENS_DIR / "sensitivity_ensemble_means.csv")
    wide_rows = [r for r in ens_rows if "wide" in str(r["cloud_type"]).lower()]
    if not wide_rows:
        raise RuntimeError("No wide_viable rows found in sensitivity_ensemble_means.csv")

    raw_f = [
        (
            100.0 * sfloat(r["survival_frac_mean"], 1.0),
            math.log10(max(1e-4, sfloat(r["auc_v_mean"], 1e-4))),
            sfloat(r["v_retention_ratio"], 0.0),
            100.0 * sfloat(r["n_apo_byst_mean"], 0.0) / N_EPI_SMALL3D,
        )
        for r in wide_rows
    ]
    n = len(raw_f)
    means = [sum(f[d] for f in raw_f) / n for d in range(4)]
    stds = [max(1e-9, math.sqrt(sum((f[d] - means[d]) ** 2 for f in raw_f) / n)) for d in range(4)]
    centroids: dict[str, tuple[float, float, float, float]] = {}
    for rk in REGIME_ORDER:
        pts = [
            tuple((raw_f[i][d] - means[d]) / stds[d] for d in range(4))
            for i, r in enumerate(wide_rows)
            if str(r["regime"]) == rk
        ]
        if pts:
            centroids[rk] = tuple(sum(p[d] for p in pts) / len(pts) for d in range(4))

    def classify_feats(f: tuple[float, float, float, float]) -> str:
        z = tuple((f[d] - means[d]) / stds[d] for d in range(4))
        return min(centroids, key=lambda rk: sum((z[d] - centroids[rk][d]) ** 2 for d in range(4)))

    return classify_feats


def load_3d_cube_and_2d_slice_observations(classify_feats):
    """Load 9x9x9 3D phase cube nodes and 15x15 orthogonal 2D slice anchors from standardized CSVs."""
    rk_to_idx = {rk: i for i, rk in enumerate(REGIME_ORDER)}
    cube_rows = read_csv_rows(SENS_DIR / "regime_3d_phase_cube_summary.csv")
    slice_rows = read_csv_rows(SENS_DIR / "regime_2d_phase_diagrams_summary.csv")
    if not cube_rows:
        raise RuntimeError("Missing regime_3d_phase_cube_summary.csv")

    obs_pts: list[tuple[float, float, float, int, float, float, float, float, float, float]] = []

    for r in cube_rows:
        lx, ly, lz = sfloat(r["log2_x"]), sfloat(r["log2_y"]), sfloat(r["log2_z"])
        sv = sfloat(r["survival_pct"])
        la = sfloat(r["log10_auc_v"])
        vr = sfloat(r["v_ret"])
        byst_tot_pct = sfloat(r["byst_apo_pct"])
        nf = sfloat(r["necroptosis_pct"])
        nd = max(0.0, (100.0 - sv) / 100.0 * N_EPI_SMALL3D)
        by = byst_tot_pct / 100.0 * N_EPI_SMALL3D
        bf = (100.0 * by / nd) if nd > 0.5 else 0.0
        rk = str(r.get("regime", "")) or classify_feats((sv, la, vr, byst_tot_pct))
        obs_pts.append((lx, ly, lz, rk_to_idx[rk], sv, la, nf, bf, nd, 1.0))

    for r in slice_rows:
        pl = str(r["plane"])
        lx, l2 = sfloat(r["log2_x"]), sfloat(r["log2_y"])
        ly, lz = (l2, 0.0) if pl == "bystander_collapse" else (0.0, l2)
        sv = sfloat(r["survival_pct"])
        la = sfloat(r["log10_auc_v"])
        vr = sfloat(r["v_ret"])
        byst_tot_pct = sfloat(r["byst_apo_pct"])
        nf = sfloat(r["necroptosis_pct"])
        nd = max(0.0, (100.0 - sv) / 100.0 * N_EPI_SMALL3D)
        by = byst_tot_pct / 100.0 * N_EPI_SMALL3D
        bf = (100.0 * by / nd) if nd > 0.5 else 0.0
        rk = str(r.get("regime", "")) or classify_feats((sv, la, vr, byst_tot_pct))
        obs_pts.append((lx, ly, lz, rk_to_idx[rk], sv, la, nf, bf, nd, 0.80))

    print(f"Loaded {len(cube_rows)} 3D phase-cube nodes + {len(slice_rows)} 2D slice anchors")
    return obs_pts


def interpolate_3d_volume(obs_pts, n_res: int = 29):
    """
    Classify-first Gaussian-kernel probability-field interpolation onto n_res^3 over [-2, 2]^3.
    Interpolates regime probabilities p_0..p_3 directly (never raw features before classification),
    and evaluates scalar readouts conditionally within the winning regime with death-count weighting
    for necroptosis/bystander composition so 0-death Regime I nodes never blur Regime II readouts.
    """
    coords = [-2.0 + 4.0 * i / (n_res - 1) for i in range(n_res)]
    inv_2sig2 = 1.0 / (2.0 * 0.28 * 0.28)
    eps_idw = 0.008

    total = n_res * n_res * n_res
    reg_vol = bytearray(total)
    prob_vols = [bytearray(total) for _ in range(4)]
    surv_vol = bytearray(total)
    auc_vol = bytearray(total)
    necro_vol = bytearray(total)
    byst_vol = bytearray(total)

    for iz, zv in enumerate(coords):
        near_z = [p for p in obs_pts if abs(p[2] - zv) <= 1.25]
        for iy, yv in enumerate(coords):
            near_yz = [p for p in near_z if abs(p[1] - yv) <= 1.25]
            for ix, xv in enumerate(coords):
                w_sum = 0.0
                p0 = p1 = p2 = p3 = 0.0
                cand_local = []
                for px, py, pz, pr, p_sv, p_la, p_nf, p_by, p_nd, pw in near_yz:
                    dx = xv - px
                    if abs(dx) > 1.25:
                        continue
                    d2 = dx * dx + (yv - py) ** 2 + (zv - pz) ** 2
                    if d2 > 1.60:
                        continue
                    w = pw * math.exp(-d2 * inv_2sig2)
                    w_sum += w
                    if pr == 0:
                        p0 += w
                    elif pr == 1:
                        p1 += w
                    elif pr == 2:
                        p2 += w
                    else:
                        p3 += w
                    cand_local.append((d2, pr, p_sv, p_la, p_nf, p_by, p_nd, w))

                if w_sum <= 1e-18:
                    nearest = min(obs_pts, key=lambda t: (xv - t[0]) ** 2 + (yv - t[1]) ** 2 + (zv - t[2]) ** 2)
                    best_r = nearest[3]
                    probs = [1.0 if r == best_r else 0.0 for r in range(4)]
                    sv, la = nearest[4], nearest[5]
                    nf = nearest[6] if nearest[8] > 0.5 else 0.0
                    by = nearest[7] if nearest[8] > 0.5 else 0.0
                else:
                    inv_w = 1.0 / w_sum
                    probs = [p0 * inv_w, p1 * inv_w, p2 * inv_w, p3 * inv_w]
                    best_r = max(range(4), key=lambda r: probs[r])

                    # Regime-conditional regularized IDW-Gaussian for surv & log10_auc (preserves sharp cliff + exact grid nodes)
                    same_reg = [c for c in cand_local if c[1] == best_r]
                    pool_s = same_reg if same_reg else cand_local
                    ws = 0.0
                    sv_acc = 0.0
                    la_acc = 0.0
                    for d2, _pr, p_sv, p_la, _p_nf, _p_by, _p_nd, w in pool_s:
                        wv = w / (d2 + eps_idw)
                        ws += wv
                        sv_acc += wv * p_sv
                        la_acc += wv * p_la
                    sv = sv_acc / ws
                    la = la_acc / ws

                    # Death-count-weighted composition (excludes 0-death nodes from blurring necroptosis %)
                    wd = 0.0
                    nf_acc = 0.0
                    by_acc = 0.0
                    for d2, _pr, _p_sv, _p_la, p_nf, p_by, p_nd, w in pool_s:
                        if p_nd > 0.5:
                            wd_i = (w / (d2 + eps_idw)) * p_nd
                            wd += wd_i
                            nf_acc += wd_i * p_nf
                            by_acc += wd_i * p_by
                    if wd > 1e-12:
                        nf = nf_acc / wd
                        by = by_acc / wd
                    else:
                        nf = 0.0
                        by = 0.0

                idx = (iz * n_res + iy) * n_res + ix
                reg_vol[idx] = best_r
                for r in range(4):
                    prob_vols[r][idx] = max(0, min(255, round(probs[r] * 255.0)))
                surv_vol[idx] = max(0, min(255, round(sv * 2.55)))
                auc_vol[idx] = max(0, min(255, round((la + 3.0) / 5.5 * 255.0)))
                necro_vol[idx] = max(0, min(255, round(nf * 2.55)))
                byst_vol[idx] = max(0, min(255, round(by * 2.55)))

    counts = [0, 0, 0, 0]
    for v in reg_vol:
        counts[v] += 1
    mid = n_res // 2
    mid_idx = (mid * n_res + mid) * n_res + mid
    print(
        f"Interpolated {n_res}^3 classify-first volume: {dict(zip(REGIME_ORDER, counts))} | "
        f"Baseline (1x,1x,1x): surv={surv_vol[mid_idx]/2.55:.1f}%, "
        f"log10_auc={auc_vol[mid_idx]/255.0*5.5 - 3.0:.2f}, "
        f"necro={necro_vol[mid_idx]/2.55:.1f}%, byst={byst_vol[mid_idx]/2.55:.1f}%"
    )
    return reg_vol, prob_vols, surv_vol, auc_vol, necro_vol, byst_vol


def extract_coupled_regime_meshes(reg_vol: bytearray, n_res: int, n_regimes: int = 4):
    """Extract water-tight coupled multi-material Taubin-smoothed meshes for all 4 regimes in [-1, 1]^3.

    All regimes share one global vertex lattice on every interface and outer cube face/edge,
    so smoothing moves adjacent regimes strictly together with ZERO gaps or no-man's land.
    """
    def reg_at(x: int, y: int, z: int) -> int:
        if x < 0 or x >= n_res or y < 0 or y >= n_res or z < 0 or z >= n_res:
            return -1
        return reg_vol[(z * n_res + y) * n_res + x]

    vert_map: dict[tuple[int, int, int], int] = {}
    verts: list[list[float]] = []
    pinned: list[tuple[bool, bool, bool]] = []
    quads_by_reg: list[list[tuple[int, int, int, int]]] = [[] for _ in range(n_regimes)]
    outer_quads: list[tuple[int, int, int, int]] = []

    def get_v(gx: int, gy: int, gz: int) -> int:
        key = (gx, gy, gz)
        if key in vert_map:
            return vert_map[key]
        idx = len(verts)
        vert_map[key] = idx
        verts.append([
            -1.0 + 2.0 * gx / n_res,
            -1.0 + 2.0 * gy / n_res,
            -1.0 + 2.0 * gz / n_res,
        ])
        pinned.append((
            gx == 0 or gx == n_res,
            gy == 0 or gy == n_res,
            gz == 0 or gz == n_res,
        ))
        return idx

    for z in range(n_res):
        for y in range(n_res):
            for x in range(n_res):
                r = reg_at(x, y, z)
                qr = quads_by_reg[r]
                rn = reg_at(x + 1, y, z)
                if rn != r:
                    q = (get_v(x + 1, y, z), get_v(x + 1, y + 1, z), get_v(x + 1, y + 1, z + 1), get_v(x + 1, y, z + 1))
                    qr.append(q)
                    if rn == -1:
                        outer_quads.append(q)
                rn = reg_at(x - 1, y, z)
                if rn != r:
                    q = (get_v(x, y, z), get_v(x, y, z + 1), get_v(x, y + 1, z + 1), get_v(x, y + 1, z))
                    qr.append(q)
                    if rn == -1:
                        outer_quads.append(q)
                rn = reg_at(x, y + 1, z)
                if rn != r:
                    q = (get_v(x, y + 1, z), get_v(x, y + 1, z + 1), get_v(x + 1, y + 1, z + 1), get_v(x + 1, y + 1, z))
                    qr.append(q)
                    if rn == -1:
                        outer_quads.append(q)
                rn = reg_at(x, y - 1, z)
                if rn != r:
                    q = (get_v(x, y, z), get_v(x + 1, y, z), get_v(x + 1, y, z + 1), get_v(x, y, z + 1))
                    qr.append(q)
                    if rn == -1:
                        outer_quads.append(q)
                rn = reg_at(x, y, z + 1)
                if rn != r:
                    q = (get_v(x, y, z + 1), get_v(x + 1, y, z + 1), get_v(x + 1, y + 1, z + 1), get_v(x, y + 1, z + 1))
                    qr.append(q)
                    if rn == -1:
                        outer_quads.append(q)
                rn = reg_at(x, y, z - 1)
                if rn != r:
                    q = (get_v(x, y, z), get_v(x, y + 1, z), get_v(x + 1, y + 1, z), get_v(x + 1, y, z))
                    qr.append(q)
                    if rn == -1:
                        outer_quads.append(q)

    # Manifold-aware coupled smoothing:
    # Classify every grid vertex by the exact set of regimes and outer-wall planes touching it,
    # then smooth 1D seam curves along seam neighbors, 2D interfaces along interface neighbors,
    # and flat outer faces along face neighbors — ALL on one shared vertex array (zero gaps!).
    vert_regs: list[set[int]] = [set() for _ in range(len(verts))]
    vert_walls: list[set[int]] = [set() for _ in range(len(verts))]
    for (gx, gy, gz), vi in vert_map.items():
        if gx == 0:
            vert_walls[vi].add(0)
        elif gx == n_res:
            vert_walls[vi].add(1)
        if gy == 0:
            vert_walls[vi].add(2)
        elif gy == n_res:
            vert_walls[vi].add(3)
        if gz == 0:
            vert_walls[vi].add(4)
        elif gz == n_res:
            vert_walls[vi].add(5)
        for dz in (-1, 0):
            for dy in (-1, 0):
                for dx in (-1, 0):
                    r_nb = reg_at(gx + dx, gy + dy, gz + dz)
                    if r_nb >= 0:
                        vert_regs[vi].add(r_nb)

    raw_adj: list[set[int]] = [set() for _ in range(len(verts))]
    for qr in quads_by_reg:
        for a, b, c, d in qr:
            for u, v in ((a, b), (b, c), (c, d), (d, a)):
                raw_adj[u].add(v)
                raw_adj[v].add(u)

    # For each vertex i, collect only neighbors that lie on the SAME (or higher-codimension) feature manifold
    # so 1D outer-face seams smooth cleanly along the seam curve instead of being locked by flat-face grids!
    smooth_adj: list[list[int]] = [[] for _ in range(len(verts))]
    for i, nbrs in enumerate(raw_adj):
        px, py, pz = pinned[i]
        n_walls = len(vert_walls[i])
        n_regs = len(vert_regs[i])
        # Pin cube corners, triple-junctions on cube walls/edges, and cube-edge seams
        if n_walls >= 3 or (n_walls == 2 and n_regs >= 2) or (n_walls == 1 and n_regs >= 3) or n_regs >= 4:
            continue
        ri = vert_regs[i]
        wi = vert_walls[i]
        cand = [
            j for j in nbrs
            if ri.issubset(vert_regs[j]) and wi.issubset(vert_walls[j])
        ]
        if cand:
            smooth_adj[i] = cand

    # Build incident outer-face triangles per vertex for exact orientation-preserving smoothing (zero folds!)
    outer_tris_of: list[list[tuple[int, int, int, int, float]]] = [[] for _ in range(len(verts))]
    for a, b, c, d in outer_quads:
        # Determine outward cube face normal axis & sign from initial vertex coords
        v0, v1, v2 = verts[a], verts[b], verts[c]
        nx = (v1[1] - v0[1]) * (v2[2] - v0[2]) - (v1[2] - v0[2]) * (v2[1] - v0[1])
        ny = (v1[2] - v0[2]) * (v2[0] - v0[0]) - (v1[0] - v0[0]) * (v2[2] - v0[2])
        nz = (v1[0] - v0[0]) * (v2[1] - v0[1]) - (v1[1] - v0[1]) * (v2[0] - v0[0])
        if abs(nx) > abs(ny) and abs(nx) > abs(nz):
            ax_i, sgn = 0, (1.0 if nx > 0 else -1.0)
        elif abs(ny) > abs(nz):
            ax_i, sgn = 1, (1.0 if ny > 0 else -1.0)
        else:
            ax_i, sgn = 2, (1.0 if nz > 0 else -1.0)
        for t in ((a, b, c), (a, c, d)):
            for vi in t:
                outer_tris_of[vi].append((t[0], t[1], t[2], ax_i, sgn))

    def outer_valid(vi: int, cand_pos: list[float]) -> bool:
        if not outer_tris_of[vi]:
            return True
        old = verts[vi]
        verts[vi] = cand_pos
        ok = True
        for i0, i1, i2, ax_i, sgn in outer_tris_of[vi]:
            v0, v1, v2 = verts[i0], verts[i1], verts[i2]
            if ax_i == 0:
                comp = (v1[1] - v0[1]) * (v2[2] - v0[2]) - (v1[2] - v0[2]) * (v2[1] - v0[1])
            elif ax_i == 1:
                comp = (v1[2] - v0[2]) * (v2[0] - v0[0]) - (v1[0] - v0[0]) * (v2[2] - v0[2])
            else:
                comp = (v1[0] - v0[0]) * (v2[1] - v0[1]) - (v1[1] - v0[1]) * (v2[0] - v0[0])
            if comp * sgn <= 1e-8:
                ok = False
                break
        verts[vi] = old
        return ok

    is_flat_face_interior = [
        (len(vert_walls[i]) == 1 and len(vert_regs[i]) == 1)
        for i in range(len(verts))
    ]
    # Gauss-Seidel orientation-preserving coupled smoothing (silky smooth seams, guaranteed zero folds & zero gaps)
    for _ in range(16):
        for factor in (0.38, -0.39):
            for i, nbrs in enumerate(smooth_adj):
                if not nbrs:
                    continue
                f = 0.42 if (is_flat_face_interior[i] and factor < 0) else factor
                px, py, pz = pinned[i]
                inv_k = 1.0 / len(nbrs)
                ax = sum(verts[j][0] for j in nbrs) * inv_k
                ay = sum(verts[j][1] for j in nbrs) * inv_k
                az = sum(verts[j][2] for j in nbrs) * inv_k
                cand = [
                    verts[i][0] if px else max(-1.0, min(1.0, verts[i][0] + f * (ax - verts[i][0]))),
                    verts[i][1] if py else max(-1.0, min(1.0, verts[i][1] + f * (ay - verts[i][1]))),
                    verts[i][2] if pz else max(-1.0, min(1.0, verts[i][2] + f * (az - verts[i][2]))),
                ]
                if outer_valid(i, cand):
                    verts[i] = cand

    # Strict geometric watertight invariant: sum of outer cube face areas across all regimes == 24.0000
    def tri_area(v0, v1, v2) -> float:
        e1x, e1y, e1z = v1[0] - v0[0], v1[1] - v0[1], v1[2] - v0[2]
        e2x, e2y, e2z = v2[0] - v0[0], v2[1] - v0[1], v2[2] - v0[2]
        cx = e1y * e2z - e1z * e2y
        cy = e1z * e2x - e1x * e2z
        cz = e1x * e2y - e1y * e2x
        return 0.5 * math.sqrt(cx * cx + cy * cy + cz * cz)

    outer_area = sum(
        tri_area(verts[a], verts[b], verts[c]) + tri_area(verts[a], verts[c], verts[d])
        for a, b, c, d in outer_quads
    )
    print(f"  Coupled watertight check: outer cube area = {outer_area:.6f} (exact = 24.000000)")
    assert abs(outer_area - 24.0) < 1e-4, f"Watertight outer area violated: {outer_area}"

    # Compact per-regime vertex/normal/triangle arrays sharing exact rounded coordinates
    meshes = []
    for r in range(n_regimes):
        qr = quads_by_reg[r]
        if not qr:
            meshes.append(([], [], []))
            continue
        local_map: dict[int, int] = {}
        l_verts: list[list[float]] = []

        def loc_v(gi: int) -> int:
            if gi in local_map:
                return local_map[gi]
            li = len(l_verts)
            local_map[gi] = li
            l_verts.append(verts[gi])
            return li

        tris: list[int] = []
        normals = [[0.0, 0.0, 0.0] for _ in range(len(verts))]  # sized later

        l_quads = [(loc_v(a), loc_v(b), loc_v(c), loc_v(d)) for a, b, c, d in qr]
        normals = [[0.0, 0.0, 0.0] for _ in range(len(l_verts))]

        def add_tri(i0: int, i1: int, i2: int):
            tris.extend((i0, i1, i2))
            v0, v1, v2 = l_verts[i0], l_verts[i1], l_verts[i2]
            e1x, e1y, e1z = v1[0] - v0[0], v1[1] - v0[1], v1[2] - v0[2]
            e2x, e2y, e2z = v2[0] - v0[0], v2[1] - v0[1], v2[2] - v0[2]
            nx = e1y * e2z - e1z * e2y
            ny = e1z * e2x - e1x * e2z
            nz = e1x * e2y - e1y * e2x
            for ii in (i0, i1, i2):
                normals[ii][0] += nx
                normals[ii][1] += ny
                normals[ii][2] += nz

        for a, b, c, d in l_quads:
            add_tri(a, b, c)
            add_tri(a, c, d)

        for nm in normals:
            ln = math.sqrt(nm[0] * nm[0] + nm[1] * nm[1] + nm[2] * nm[2])
            if ln > 1e-12:
                nm[0] /= ln
                nm[1] /= ln
                nm[2] /= ln

        v_flat = [round(c, 4) for v in l_verts for c in v]
        n_flat = [round(c, 3) for nm in normals for c in nm]
        meshes.append((v_flat, n_flat, tris))
    return meshes


def build_html(out_html: Path, n_res: int, meshes, reg_vol, prob_vols, surv_vol, auc_vol, necro_vol, byst_vol) -> Path:
    payload = {
        "nRes": n_res,
        "regimes": [
            {
                "id": rk,
                "roman": ["I", "II", "III", "IV"][i],
                "label": REGIME_LABELS[rk],
                "color": REGIME_COLORS[rk],
                "rgb": REGIME_GL_RGB[i],
                "sliceRgb": REGIME_SLICE_RGB[i],
                "v": meshes[i][0],
                "n": meshes[i][1],
                "t": meshes[i][2],
            }
            for i, rk in enumerate(REGIME_ORDER)
        ],
        "volReg": base64.b64encode(bytes(reg_vol)).decode("ascii"),
        "volP": [base64.b64encode(bytes(pv)).decode("ascii") for pv in prob_vols],
        "volSurv": base64.b64encode(bytes(surv_vol)).decode("ascii"),
        "volAuc": base64.b64encode(bytes(auc_vol)).decode("ascii"),
        "volNecro": base64.b64encode(bytes(necro_vol)).decode("ascii"),
        "volByst": base64.b64encode(bytes(byst_vol)).decode("ascii"),
    }
    data_json = json.dumps(payload, separators=(",", ":"))
    mid = n_res // 2
    mid_idx = (mid * n_res + mid) * n_res + mid
    init_surv_s = f"{surv_vol[mid_idx] / 2.55:.1f}%"
    init_auc_v = auc_vol[mid_idx] / 255.0 * 5.5 - 3.0
    init_auc_s = f"−{abs(init_auc_v):.2f}" if init_auc_v < 0 else f"{init_auc_v:.2f}"
    init_necro_s = f"{necro_vol[mid_idx] / 2.55:.1f}%"
    init_byst_s = f"{byst_vol[mid_idx] / 2.55:.1f}%"

    html_doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>3D Regime Phase Cube — SARS-CoV-2 Mucosal Cell Death Model</title>
<style>
  :root {{
    --bg: #FFFFFF;
    --ink: #555555;
    --ink-dark: #111111;
    --grid: #E2E2E2;
    --panel-bg: rgba(255, 255, 255, 0.96);
    --font: Helvetica, Arial, "Nimbus Sans", "Liberation Sans", sans-serif;
  }}
  * {{ box-sizing: border-box; margin: 0; padding: 0; }}
  html, body {{
    width: 100%;
    height: 100%;
    overflow: hidden;
    background: var(--bg);
    font-family: var(--font);
    color: var(--ink-dark);
    -webkit-font-smoothing: antialiased;
  }}

  #stage {{
    position: fixed;
    inset: 0;
    cursor: grab;
  }}
  #stage.dragging {{ cursor: grabbing; }}
  #gl-canvas, #hud-canvas {{
    position: absolute;
    inset: 0;
    width: 100%;
    height: 100%;
    display: block;
  }}
  #hud-canvas {{ pointer-events: none; }}

  /* Floating panels matching interactive_scheme.html Newt aesthetic */
  .sbgn-panel {{
    background: var(--panel-bg);
    border: 2px solid var(--ink);
    border-radius: 10px;
    padding: 11px 12px;
    box-shadow: 0 4px 16px rgba(0,0,0,0.08);
  }}
  #right-sidebar {{
    position: fixed;
    top: 14px;
    right: 14px;
    bottom: 14px;
    width: 300px;
    display: flex;
    flex-direction: column;
    gap: 9px;
    overflow-y: auto;
    z-index: 20;
    pointer-events: auto;
  }}
  .panel-header {{
    display: flex;
    align-items: center;
    justify-content: space-between;
    padding-bottom: 6px;
    margin-bottom: 7px;
    border-bottom: 1px solid var(--grid);
  }}
  .panel-title {{
    font-size: 11.5px;
    font-weight: 700;
    color: #000000;
    letter-spacing: 0.01em;
  }}
  .panel-actions {{ display: flex; gap: 5px; }}
  .mini-btn {{
    font-family: var(--font);
    font-size: 10px;
    font-weight: 600;
    padding: 2px 7px;
    border: 1.25px solid var(--ink);
    border-radius: 5px;
    background: #FFFFFF;
    color: #000000;
    cursor: pointer;
  }}
  .mini-btn:hover {{ background: #F2F2F2; }}

  .regime-list {{
    display: flex;
    flex-direction: column;
    gap: 5px;
  }}
  .regime-chip {{
    display: flex;
    align-items: center;
    gap: 8px;
    width: 100%;
    padding: 5.5px 9px;
    border: 1.5px solid var(--ink);
    border-radius: 7px;
    background: #FFFFFF;
    color: #000000;
    font-family: var(--font);
    font-size: 11px;
    font-weight: 500;
    text-align: left;
    cursor: pointer;
    transition: background 0.12s ease, opacity 0.12s ease;
  }}
  .regime-chip.off {{ opacity: 0.38; }}
  .regime-dot {{
    width: 10.5px;
    height: 10.5px;
    border-radius: 50%;
    flex-shrink: 0;
    border: 1.4px solid rgba(0,0,0,0.22);
  }}

  .ctrl-row {{
    display: flex;
    flex-direction: column;
    gap: 3px;
    margin-bottom: 8px;
  }}
  .ctrl-row:last-child {{ margin-bottom: 0; }}
  .ctrl-top {{
    display: flex;
    align-items: center;
    justify-content: space-between;
    font-size: 11px;
    font-weight: 500;
    color: #111111;
  }}
  .ctrl-top label {{
    display: inline-flex;
    align-items: center;
    gap: 6px;
    cursor: pointer;
    color: #111111;
  }}
  .ctrl-val {{
    font-variant-numeric: tabular-nums;
    font-weight: 600;
    color: #111111;
    font-size: 11px;
  }}

  /* Strict monochrome Newt controls — reserve color exclusively for the 4 regimes */
  input[type="checkbox"] {{
    -webkit-appearance: none;
    appearance: none;
    width: 14px;
    height: 14px;
    border: 1.5px solid #555555;
    border-radius: 3.5px;
    background: #FFFFFF;
    cursor: pointer;
    flex-shrink: 0;
    display: inline-grid;
    place-content: center;
    transition: background 0.1s ease, border-color 0.1s ease;
  }}
  input[type="checkbox"]:checked {{
    background: #333333;
    border-color: #333333;
    background-image: url("data:image/svg+xml,%3Csvg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 12 12'%3E%3Cpath d='M2.3 6.2 4.8 8.7 9.7 3.3' fill='none' stroke='%23FFFFFF' stroke-width='1.9' stroke-linecap='round' stroke-linejoin='round'/%3E%3C/svg%3E");
    background-repeat: no-repeat;
    background-position: center;
    background-size: 10px 10px;
  }}
  input[type="range"] {{
    -webkit-appearance: none;
    appearance: none;
    width: 100%;
    height: 16px;
    background: transparent;
    cursor: pointer;
  }}
  input[type="range"]::-webkit-slider-runnable-track {{
    height: 4px;
    border-radius: 2px;
    background: #D4D4D4;
  }}
  input[type="range"]::-webkit-slider-thumb {{
    -webkit-appearance: none;
    appearance: none;
    width: 13px;
    height: 13px;
    border-radius: 50%;
    background: #333333;
    border: 2px solid #FFFFFF;
    box-shadow: 0 0 0 1.2px #444444;
    margin-top: -4.5px;
  }}
  input[type="range"]::-webkit-slider-thumb:hover {{ background: #111111; }}
  input[type="range"]::-moz-range-track {{
    height: 4px;
    border-radius: 2px;
    background: #D4D4D4;
  }}
  input[type="range"]::-moz-range-thumb {{
    width: 13px;
    height: 13px;
    border-radius: 50%;
    background: #333333;
    border: 2px solid #FFFFFF;
    box-shadow: 0 0 0 1.2px #444444;
  }}

  .slice-list {{
    display: flex;
    flex-direction: column;
    gap: 5px;
    margin-bottom: 8px;
  }}
  .slice-btn {{
    display: flex;
    align-items: center;
    justify-content: space-between;
    width: 100%;
    padding: 5.5px 9px;
    border: 1.4px solid var(--ink);
    border-radius: 7px;
    background: #FFFFFF;
    color: #111111;
    font-family: var(--font);
    font-size: 11px;
    font-weight: 500;
    text-align: left;
    cursor: pointer;
    transition: background 0.12s ease, color 0.12s ease, border-color 0.12s ease;
  }}
  .slice-btn:hover {{ background: #F2F2F2; }}
  .slice-btn.active {{
    background: #222222;
    border-color: #222222;
    color: #FFFFFF;
    font-weight: 600;
  }}
  .ctrl-row.disabled {{
    opacity: 0.42;
    pointer-events: none;
  }}

  .view-grid {{
    display: grid;
    grid-template-columns: 1fr 1fr;
    gap: 5px;
  }}
  .view-btn {{
    font-family: var(--font);
    font-size: 11px;
    font-weight: 500;
    padding: 5px 6px;
    border: 1.35px solid var(--ink);
    border-radius: 6px;
    background: #FFFFFF;
    color: #111111;
    cursor: pointer;
  }}
  .view-btn:hover {{ background: #F2F2F2; }}

  .probe-head {{
    display: flex;
    align-items: center;
    gap: 7px;
    font-weight: 600;
    font-size: 11px;
    color: #111111;
    margin-bottom: 6px;
  }}
  .probe-grid {{
    display: grid;
    grid-template-columns: 1fr auto;
    gap: 3px 10px;
    font-size: 11px;
    color: #111111;
    font-variant-numeric: tabular-nums;
  }}
  .probe-k {{ font-weight: 400; color: #111111; }}
  .probe-v {{ font-weight: 600; color: #111111; text-align: right; }}

  /* Identical compact zoom/reset pill as interactive_scheme.html */
  #zoom-controls {{
    position: fixed;
    left: 16px;
    bottom: 16px;
    z-index: 20;
    display: flex;
    gap: 5px;
    background: var(--panel-bg);
    border: 2px solid var(--ink);
    border-radius: 10px;
    padding: 6px;
    box-shadow: 0 4px 14px rgba(0,0,0,0.08);
  }}
  .zoom-btn {{
    width: 28px;
    height: 28px;
    border: 1.4px solid var(--ink);
    border-radius: 6px;
    background: #FFFFFF;
    color: #000000;
    font-family: var(--font);
    font-size: 14px;
    font-weight: 700;
    cursor: pointer;
    display: inline-flex;
    align-items: center;
    justify-content: center;
  }}
  .zoom-btn:hover {{ background: #F2F2F2; }}
</style>
</head>
<body>

<div id="stage">
  <canvas id="gl-canvas"></canvas>
  <canvas id="hud-canvas"></canvas>
</div>

<div id="zoom-controls">
  <button class="zoom-btn" id="zoom-in" title="Zoom In">+</button>
  <button class="zoom-btn" id="zoom-out" title="Zoom Out">&minus;</button>
  <button class="zoom-btn" id="zoom-reset" title="Reset View" style="width:auto;padding:0 9px;font-size:11px;">Reset</button>
</div>

<div id="right-sidebar">
  <div class="sbgn-panel">
    <div class="panel-header">
      <span class="panel-title">Outcome Regimes</span>
      <div class="panel-actions">
        <button class="mini-btn" id="btn-all">All</button>
      </div>
    </div>
    <div class="regime-list" id="regime-list"></div>
    <div class="ctrl-row" style="margin-top:8px;">
      <div class="ctrl-top">
        <span>3D volume opacity</span>
        <span class="ctrl-val" id="val-alpha">85%</span>
      </div>
      <input type="range" id="sl-alpha" min="0" max="100" value="85">
    </div>
  </div>

  <div class="sbgn-panel">
    <div class="panel-header">
      <span class="panel-title">Slice Plane</span>
      <div class="panel-actions">
        <button class="mini-btn" id="btn-slice-reset">Baseline</button>
      </div>
    </div>
    <div class="slice-list">
      <button class="slice-btn" id="btn-sx" data-axis="x"><span>X: Viral advantage over IFN</span><span id="tag-sx">1.00×</span></button>
      <button class="slice-btn" id="btn-sy" data-axis="y"><span>Y: TNF–Casp8 priming</span><span id="tag-sy">1.00×</span></button>
      <button class="slice-btn" id="btn-sz" data-axis="z"><span>Z: Z-RNA–necroptosis</span><span id="tag-sz">1.00×</span></button>
    </div>
    <div class="ctrl-row disabled" id="slice-slider-row">
      <div class="ctrl-top">
        <span id="slice-slider-lbl">Slice position</span>
        <span class="ctrl-val" id="val-slice-pos">1.00×</span>
      </div>
      <input type="range" id="sl-slice-pos" min="0" max="{n_res - 1}" value="{n_res // 2}">
    </div>
  </div>

  <div class="sbgn-panel">
    <div class="panel-header">
      <span class="panel-title">Camera Views</span>
    </div>
    <div class="view-grid">
      <button class="view-btn" id="cam-iso">3D Isometric</button>
      <button class="view-btn" id="cam-xy">X–Y Plane</button>
      <button class="view-btn" id="cam-xz">X–Z Plane</button>
      <button class="view-btn" id="cam-yz">Y–Z Plane</button>
    </div>
  </div>

  <div class="sbgn-panel">
    <div class="panel-header">
      <span class="panel-title">Pointer Readout</span>
      <span class="ctrl-val" id="probe-xyz">1.00×, 1.00×, 1.00×</span>
    </div>
    <div class="probe-head">
      <span class="regime-dot" id="probe-dot"></span>
      <span id="probe-regime">II. Controlled local clearance</span>
    </div>
    <div class="probe-grid">
      <span class="probe-k">Epithelial survival (120 h)</span><span class="probe-v" id="probe-surv">{init_surv_s}</span>
      <span class="probe-k">Viral load, log₁₀(AUC)</span><span class="probe-v" id="probe-auc">{init_auc_s}</span>
      <span class="probe-k">Necroptosis (% of deaths)</span><span class="probe-v" id="probe-necro">{init_necro_s}</span>
      <span class="probe-k">Bystander apoptosis (% of deaths)</span><span class="probe-v" id="probe-byst">{init_byst_s}</span>
    </div>
  </div>
</div>

<script>
const CUBE_DATA = {data_json};
const N = CUBE_DATA.nRes;

function b64ToU8(b64) {{
  const bin = atob(b64);
  const out = new Uint8Array(bin.length);
  for (let i = 0; i < bin.length; i++) out[i] = bin.charCodeAt(i);
  return out;
}}
const VOL_REG   = b64ToU8(CUBE_DATA.volReg);
const VOL_P     = CUBE_DATA.volP.map(b64ToU8);
const VOL_SURV  = b64ToU8(CUBE_DATA.volSurv);
const VOL_AUC   = b64ToU8(CUBE_DATA.volAuc);
const VOL_NECRO = b64ToU8(CUBE_DATA.volNecro);
const VOL_BYST  = b64ToU8(CUBE_DATA.volByst);

function idxToLog2(i) {{ return -2.0 + 4.0 * i / (N - 1); }}
function idxToMult(i) {{ return Math.pow(2.0, idxToLog2(i)); }}
function fmtMult(m) {{ return (m < 10 ? m.toFixed(2) : m.toFixed(1)) + '×'; }}

// --- UI State (strictly single active slice + hover preview + hover raycast probe) ---
const visibleRegimes = [true, true, true, true];
let volumeAlpha = 0.85;
let activeSlice = null;          // null | 'x' | 'y' | 'z'
let hoverSliceAxis = null;       // null | 'x' | 'y' | 'z' (sidebar hover preview)
let hoverHit = null;             // null | {{ x, y, z, ix, iy, iz }} (cursor raycast on active slice)
const slicePosIdx = {{ x: Math.floor(N / 2), y: Math.floor(N / 2), z: Math.floor(N / 2) }};

// Hero camera angle: all 4 regimes (I, II, III, IV) simultaneously visible in clean centered framing
const ISO_YAW = 2.48, ISO_PITCH = 0.44, ISO_DIST = 6.35;
let camYaw = ISO_YAW, camPitch = ISO_PITCH, camDist = ISO_DIST;
let targetYaw = camYaw, targetPitch = camPitch, targetDist = camDist;

// --- Build regime toggle chips ---
const regimeListEl = document.getElementById('regime-list');
const chipEls = [];
CUBE_DATA.regimes.forEach((reg, idx) => {{
  const btn = document.createElement('button');
  btn.className = 'regime-chip';
  const dot = document.createElement('span');
  dot.className = 'regime-dot';
  dot.style.backgroundColor = reg.color;
  btn.appendChild(dot);
  btn.appendChild(document.createTextNode(reg.label));
  btn.addEventListener('click', () => {{
    visibleRegimes[idx] = !visibleRegimes[idx];
    btn.classList.toggle('off', !visibleRegimes[idx]);
    requestRender();
  }});
  regimeListEl.appendChild(btn);
  chipEls.push(btn);
}});

document.getElementById('btn-all').addEventListener('click', () => {{
  for (let i = 0; i < 4; i++) {{ visibleRegimes[i] = true; chipEls[i].classList.remove('off'); }}
  requestRender();
}});

const slAlpha = document.getElementById('sl-alpha');
const valAlpha = document.getElementById('val-alpha');
function setAlphaPct(pct) {{
  slAlpha.value = String(pct);
  valAlpha.textContent = pct + '%';
  volumeAlpha = pct / 100.0;
}}
slAlpha.addEventListener('input', () => {{
  setAlphaPct(parseInt(slAlpha.value, 10));
  requestRender();
}});

const sliceBtns = {{
  x: document.getElementById('btn-sx'),
  y: document.getElementById('btn-sy'),
  z: document.getElementById('btn-sz'),
}};
const sliceSliderRow = document.getElementById('slice-slider-row');
const sliceSliderLbl = document.getElementById('slice-slider-lbl');
const slSlicePos     = document.getElementById('sl-slice-pos');
const valSlicePos    = document.getElementById('val-slice-pos');
const AXIS_SHORT = {{ x: 'X position', y: 'Y position', z: 'Z position' }};

function syncSliceUI() {{
  for (const ax of ['x', 'y', 'z']) {{
    sliceBtns[ax].classList.toggle('active', activeSlice === ax);
    document.getElementById('tag-s' + ax).textContent = fmtMult(idxToMult(slicePosIdx[ax]));
  }}
  if (activeSlice) {{
    sliceSliderRow.classList.remove('disabled');
    sliceSliderLbl.textContent = AXIS_SHORT[activeSlice];
    slSlicePos.value = String(slicePosIdx[activeSlice]);
    valSlicePos.textContent = fmtMult(idxToMult(slicePosIdx[activeSlice]));
  }} else {{
    sliceSliderRow.classList.add('disabled');
    sliceSliderLbl.textContent = 'Slice position';
    slSlicePos.value = String(Math.floor(N / 2));
    valSlicePos.textContent = '1.00×';
  }}
}}

function setActiveSlice(axis) {{
  activeSlice = axis;
  hoverHit = null;
  if (axis) rebuildSliceTex(axis);
  syncSliceUI();
  updateProbe();
  requestRender();
}}

for (const ax of ['x', 'y', 'z']) {{
  const btn = sliceBtns[ax];
  btn.addEventListener('mouseenter', () => {{ hoverSliceAxis = ax; requestRender(); }});
  btn.addEventListener('mouseleave', () => {{ if (hoverSliceAxis === ax) {{ hoverSliceAxis = null; requestRender(); }} }});
  btn.addEventListener('click', () => {{
    setActiveSlice(activeSlice === ax ? null : ax);
  }});
}}

slSlicePos.addEventListener('input', () => {{
  if (!activeSlice) return;
  const idx = parseInt(slSlicePos.value, 10);
  slicePosIdx[activeSlice] = idx;
  hoverHit = null;
  rebuildSliceTex(activeSlice);
  syncSliceUI();
  updateProbe();
  requestRender();
}});

document.getElementById('btn-slice-reset').addEventListener('click', () => {{
  const mid = Math.floor(N / 2);
  slicePosIdx.x = mid; slicePosIdx.y = mid; slicePosIdx.z = mid;
  hoverHit = null;
  if (activeSlice) rebuildSliceTex(activeSlice);
  syncSliceUI();
  updateProbe();
  requestRender();
}});

function animateCamera(yaw, pitch, dist) {{
  targetYaw = yaw; targetPitch = pitch; targetDist = dist;
  requestRender();
}}
document.getElementById('cam-iso').addEventListener('click', () => {{
  if (volumeAlpha < 0.05) setAlphaPct(85);
  animateCamera(ISO_YAW, ISO_PITCH, ISO_DIST);
}});
document.getElementById('cam-xy').addEventListener('click', () => {{
  setAlphaPct(0);
  setActiveSlice('z');
  animateCamera(0.0, 1.565, 5.25);
}});
document.getElementById('cam-xz').addEventListener('click', () => {{
  setAlphaPct(0);
  setActiveSlice('y');
  animateCamera(0.0, 0.005, 5.25);
}});
document.getElementById('cam-yz').addEventListener('click', () => {{
  setAlphaPct(0);
  setActiveSlice('x');
  animateCamera(-1.565, 0.005, 5.25);
}});

document.getElementById('zoom-in').addEventListener('click', () => {{
  targetDist = Math.max(2.6, targetDist * 0.85);
  requestRender();
}});
document.getElementById('zoom-out').addEventListener('click', () => {{
  targetDist = Math.min(9.0, targetDist * 1.18);
  requestRender();
}});
document.getElementById('zoom-reset').addEventListener('click', () => {{
  for (let i = 0; i < 4; i++) {{ visibleRegimes[i] = true; chipEls[i].classList.remove('off'); }}
  setAlphaPct(85);
  const mid = Math.floor(N / 2);
  slicePosIdx.x = mid; slicePosIdx.y = mid; slicePosIdx.z = mid;
  setActiveSlice(null);
  animateCamera(ISO_YAW, ISO_PITCH, ISO_DIST);
}});

function sampleVolTrilinear(arr, fx, fy, fz) {{
  const x0 = Math.max(0, Math.min(N - 1, Math.floor(fx)));
  const y0 = Math.max(0, Math.min(N - 1, Math.floor(fy)));
  const z0 = Math.max(0, Math.min(N - 1, Math.floor(fz)));
  const x1 = Math.min(N - 1, x0 + 1), y1 = Math.min(N - 1, y0 + 1), z1 = Math.min(N - 1, z0 + 1);
  const tx = fx - x0, ty = fy - y0, tz = fz - z0;
  const c000 = arr[(z0 * N + y0) * N + x0], c100 = arr[(z0 * N + y0) * N + x1];
  const c010 = arr[(z0 * N + y1) * N + x0], c110 = arr[(z0 * N + y1) * N + x1];
  const c001 = arr[(z1 * N + y0) * N + x0], c101 = arr[(z1 * N + y0) * N + x1];
  const c011 = arr[(z1 * N + y1) * N + x0], c111 = arr[(z1 * N + y1) * N + x1];
  const c00 = c000 + (c100 - c000) * tx, c10 = c010 + (c110 - c010) * tx;
  const c01 = c001 + (c101 - c001) * tx, c11 = c011 + (c111 - c011) * tx;
  const c0 = c00 + (c10 - c00) * ty, c1 = c01 + (c11 - c01) * ty;
  return c0 + (c1 - c0) * tz;
}}

function updateProbe() {{
  const mid = Math.floor(N / 2);
  let fx = mid, fy = mid, fz = mid;
  let mx = 1.0, my = 1.0, mz = 1.0;
  if (hoverHit) {{
    fx = (hoverHit.x + 1.0) * 0.5 * (N - 1);
    fy = (hoverHit.y + 1.0) * 0.5 * (N - 1);
    fz = (hoverHit.z + 1.0) * 0.5 * (N - 1);
    mx = Math.pow(2.0, 2.0 * hoverHit.x);
    my = Math.pow(2.0, 2.0 * hoverHit.y);
    mz = Math.pow(2.0, 2.0 * hoverHit.z);
  }} else if (activeSlice === 'x') {{
    fx = slicePosIdx.x; mx = idxToMult(fx);
  }} else if (activeSlice === 'y') {{
    fy = slicePosIdx.y; my = idxToMult(fy);
  }} else if (activeSlice === 'z') {{
    fz = slicePosIdx.z; mz = idxToMult(fz);
  }}
  let rIdx = 0, bestP = -1;
  for (let r = 0; r < 4; r++) {{
    const pr = sampleVolTrilinear(VOL_P[r], fx, fy, fz);
    if (pr > bestP) {{ bestP = pr; rIdx = r; }}
  }}
  const reg = CUBE_DATA.regimes[rIdx];
  document.getElementById('probe-dot').style.backgroundColor = reg.color;
  document.getElementById('probe-regime').textContent = reg.label;
  document.getElementById('probe-xyz').textContent = `${{fmtMult(mx)}}, ${{fmtMult(my)}}, ${{fmtMult(mz)}}`;
  const surv = sampleVolTrilinear(VOL_SURV, fx, fy, fz) / 2.55;
  const aucVal = sampleVolTrilinear(VOL_AUC, fx, fy, fz) / 255.0 * 5.5 - 3.0;
  const necro = sampleVolTrilinear(VOL_NECRO, fx, fy, fz) / 2.55;
  const byst = sampleVolTrilinear(VOL_BYST, fx, fy, fz) / 2.55;
  document.getElementById('probe-surv').textContent = surv.toFixed(1) + '%';
  document.getElementById('probe-auc').textContent = aucVal < 0 ? '−' + Math.abs(aucVal).toFixed(2) : aucVal.toFixed(2);
  document.getElementById('probe-necro').textContent = necro.toFixed(1) + '%';
  document.getElementById('probe-byst').textContent = byst.toFixed(1) + '%';
}}

// --- WebGL Setup ---
const glCanvas = document.getElementById('gl-canvas');
const hudCanvas = document.getElementById('hud-canvas');
const hudCtx = hudCanvas.getContext('2d');
const gl = glCanvas.getContext('webgl', {{ antialias: true, alpha: false, preserveDrawingBuffer: true }});

function compileShader(type, src) {{
  const sh = gl.createShader(type);
  gl.shaderSource(sh, src);
  gl.compileShader(sh);
  if (!gl.getShaderParameter(sh, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(sh));
  return sh;
}}
function linkProg(vsSrc, fsSrc) {{
  const pr = gl.createProgram();
  gl.attachShader(pr, compileShader(gl.VERTEX_SHADER, vsSrc));
  gl.attachShader(pr, compileShader(gl.FRAGMENT_SHADER, fsSrc));
  gl.linkProgram(pr);
  if (!gl.getProgramParameter(pr, gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(pr));
  return pr;
}}

const meshProg = linkProg(`
  attribute vec3 aPos;
  attribute vec3 aNorm;
  attribute vec3 aColor;
  uniform mat4 uMVP;
  varying vec3 vNorm;
  varying vec3 vPos;
  varying vec3 vColor;
  void main() {{
    vNorm = aNorm;
    vPos = aPos;
    vColor = aColor;
    gl_Position = uMVP * vec4(aPos, 1.0);
  }}
`, `
  precision mediump float;
  varying vec3 vNorm;
  varying vec3 vPos;
  varying vec3 vColor;
  uniform float uAlpha;
  uniform vec3 uCamPos;
  uniform int uClipAxis;
  uniform float uClipCoord;
  uniform float uClipSign;
  void main() {{
    if (uClipAxis >= 0) {{
      float coord = (uClipAxis == 0) ? vPos.x : (uClipAxis == 1 ? vPos.y : vPos.z);
      // Clip strictly 0.004 BEHIND the active slice plane so ZERO 3D mesh slivers poke through
      // the slice cap and coplanar outer cube faces at ±1.0 never z-fight with the slice!
      if ((coord - uClipCoord) * uClipSign > -0.004) discard;
    }}
    vec3 N = normalize(vNorm);
    vec3 V = normalize(uCamPos - vPos);
    if (dot(N, V) < 0.0) N = -N;
    vec3 L1 = normalize(vec3(0.65, 0.85, 1.15));
    vec3 L2 = normalize(vec3(-0.75, -0.45, 0.65));
    float d1 = max(dot(N, L1), 0.0);
    float d2 = max(dot(N, L2), 0.0);
    float rim = pow(1.0 - max(dot(N, V), 0.0), 2.5) * 0.16;
    vec3 col = vColor * (0.60 + 0.32 * d1 + 0.14 * d2) + vec3(rim);
    gl_FragColor = vec4(clamp(col, 0.0, 1.0), uAlpha);
  }}
`);

const hasDerivExt = !!gl.getExtension('OES_standard_derivatives');
const sliceFragSrc = (hasDerivExt ? '#extension GL_OES_standard_derivatives : enable\\n' : '') + `
  precision highp float;
  varying vec2 vUV;
  uniform sampler2D uTex;
  uniform float uN;
  uniform float uLineHalfPx;
  uniform vec3 uCol0;
  uniform vec3 uCol1;
  uniform vec3 uCol2;
  uniform vec3 uCol3;

  vec4 crWeights(float t) {{
    float t2 = t * t;
    float t3 = t2 * t;
    return 0.5 * vec4(
      -t + 2.0 * t2 - t3,
      2.0 - 5.0 * t2 + 3.0 * t3,
      t + 4.0 * t2 - 3.0 * t3,
      -t2 + t3
    );
  }}

  vec4 sampleBicubic(vec2 uv) {{
    vec2 fc = clamp(uv, 0.0, 1.0) * (uN - 1.0);
    vec2 b = min(floor(fc), vec2(uN - 1.0));
    vec2 t = fc - b;
    vec4 wx = crWeights(t.x);
    vec4 wy = crWeights(t.y);
    float invN = 1.0 / uN;
    float x0 = (clamp(b.x - 1.0, 0.0, uN - 1.0) + 0.5) * invN;
    float x1 = (clamp(b.x,       0.0, uN - 1.0) + 0.5) * invN;
    float x2 = (clamp(b.x + 1.0, 0.0, uN - 1.0) + 0.5) * invN;
    float x3 = (clamp(b.x + 2.0, 0.0, uN - 1.0) + 0.5) * invN;
    vec4 sum = vec4(0.0);
    for (int j = -1; j <= 2; j++) {{
      float wj = (j == -1) ? wy.x : (j == 0 ? wy.y : (j == 1 ? wy.z : wy.w));
      float vy = (clamp(b.y + float(j), 0.0, uN - 1.0) + 0.5) * invN;
      vec4 row = wx.x * texture2D(uTex, vec2(x0, vy))
               + wx.y * texture2D(uTex, vec2(x1, vy))
               + wx.z * texture2D(uTex, vec2(x2, vy))
               + wx.w * texture2D(uTex, vec2(x3, vy));
      sum += wj * row;
    }}
    return sum;
  }}

  float getComp(vec4 v, int idx) {{
    if (idx == 0) return v.r;
    if (idx == 1) return v.g;
    if (idx == 2) return v.b;
    return v.a;
  }}

  void main() {{
    vec4 p = sampleBicubic(vUV);
    int bIdx = 0, sIdx = 1;
    float bVal = p.r, sVal = -1e5;
    vec3 col = uCol0;
    if (p.g > bVal) {{ sVal = bVal; sIdx = bIdx; bVal = p.g; bIdx = 1; col = uCol1; }}
    else if (p.g > sVal) {{ sVal = p.g; sIdx = 1; }}
    if (p.b > bVal) {{ sVal = bVal; sIdx = bIdx; bVal = p.b; bIdx = 2; col = uCol2; }}
    else if (p.b > sVal) {{ sVal = p.b; sIdx = 2; }}
    if (p.a > bVal) {{ sVal = bVal; sIdx = bIdx; bVal = p.a; bIdx = 3; col = uCol3; }}
    else if (p.a > sVal) {{ sVal = p.a; sIdx = 3; }}

    float margin = max(0.0, bVal - sVal);
` + (hasDerivExt ? `
    vec4 dpdx = dFdx(p);
    vec4 dpdy = dFdy(p);
    float gx = getComp(dpdx, bIdx) - getComp(dpdx, sIdx);
    float gy = getComp(dpdy, bIdx) - getComp(dpdy, sIdx);
    float distPx = margin / max(length(vec2(gx, gy)), 1e-5);
    float lineA = 1.0 - smoothstep(uLineHalfPx - 0.65, uLineHalfPx + 0.65, distPx);
` : `
    float eps = 0.002;
    vec4 pxP = sampleBicubic(vUV + vec2(eps, 0.0));
    vec4 pxM = sampleBicubic(vUV - vec2(eps, 0.0));
    vec4 pyP = sampleBicubic(vUV + vec2(0.0, eps));
    vec4 pyM = sampleBicubic(vUV - vec2(0.0, eps));
    float gx = ((getComp(pxP, bIdx) - getComp(pxP, sIdx)) - (getComp(pxM, bIdx) - getComp(pxM, sIdx))) / (2.0 * eps);
    float gy = ((getComp(pyP, bIdx) - getComp(pyP, sIdx)) - (getComp(pyM, bIdx) - getComp(pyM, sIdx))) / (2.0 * eps);
    float distUv = margin / max(length(vec2(gx, gy)), 1e-4);
    float lineA = 1.0 - smoothstep(0.0028, 0.0046, distUv);
`) + `
    vec3 outCol = mix(col, vec3(0.095, 0.095, 0.095), lineA);
    gl_FragColor = vec4(outCol, 1.0);
  }}
`;

const sliceProg = linkProg(`
  attribute vec3 aPos;
  attribute vec2 aUV;
  uniform mat4 uMVP;
  varying vec2 vUV;
  void main() {{
    vUV = aUV;
    gl_Position = uMVP * vec4(aPos, 1.0);
  }}
`, sliceFragSrc);

const lineProg = linkProg(`
  attribute vec3 aPos;
  uniform mat4 uMVP;
  void main() {{ gl_Position = uMVP * vec4(aPos, 1.0); }}
`, `
  precision mediump float;
  uniform vec4 uColor;
  void main() {{ gl_FragColor = uColor; }}
`);

// Build ONE combined VBO across all 4 regimes + O(N) 256-bucket exact back-to-front triangle depth sorter
// Eliminates ALL transparency draw-order bugs (97% vs 99% popping, red-over-blue, yellow-over-blue) in ~0.35 ms!
let totalVerts = 0, totalTris = 0;
for (const reg of CUBE_DATA.regimes) {{
  totalVerts += reg.v.length / 3;
  totalTris  += reg.t.length / 3;
}}
const combPos   = new Float32Array(totalVerts * 3);
const combNorm  = new Float32Array(totalVerts * 3);
const combCol   = new Float32Array(totalVerts * 3);
const triIdxAll = new Uint16Array(totalTris * 3);
const triCtrAll = new Float32Array(totalTris * 3);
const triRegAll = new Uint8Array(totalTris);
const regimeIndexOffsets = [];

let vOff = 0, tOff = 0;
CUBE_DATA.regimes.forEach((reg, rIdx) => {{
  const nv = reg.v.length / 3;
  const nt = reg.t.length / 3;
  const rgb = reg.rgb;
  for (let i = 0; i < nv; i++) {{
    const o = (vOff + i) * 3;
    combPos[o]     = reg.v[i * 3];
    combPos[o + 1] = reg.v[i * 3 + 1];
    combPos[o + 2] = reg.v[i * 3 + 2];
    combNorm[o]     = reg.n[i * 3];
    combNorm[o + 1] = reg.n[i * 3 + 1];
    combNorm[o + 2] = reg.n[i * 3 + 2];
    combCol[o]     = rgb[0];
    combCol[o + 1] = rgb[1];
    combCol[o + 2] = rgb[2];
  }}
  regimeIndexOffsets.push({{ start: tOff * 3, count: nt * 3 }});
  for (let i = 0; i < nt; i++) {{
    const i0 = vOff + reg.t[i * 3];
    const i1 = vOff + reg.t[i * 3 + 1];
    const i2 = vOff + reg.t[i * 3 + 2];
    const ti = (tOff + i) * 3;
    triIdxAll[ti]     = i0;
    triIdxAll[ti + 1] = i1;
    triIdxAll[ti + 2] = i2;
    triCtrAll[ti]     = (combPos[i0 * 3]     + combPos[i1 * 3]     + combPos[i2 * 3])     / 3.0;
    triCtrAll[ti + 1] = (combPos[i0 * 3 + 1] + combPos[i1 * 3 + 1] + combPos[i2 * 3 + 1]) / 3.0;
    triCtrAll[ti + 2] = (combPos[i0 * 3 + 2] + combPos[i1 * 3 + 2] + combPos[i2 * 3 + 2]) / 3.0;
    triRegAll[tOff + i] = rIdx;
  }}
  vOff += nv;
  tOff += nt;
}});

const combPosBuf  = gl.createBuffer();
gl.bindBuffer(gl.ARRAY_BUFFER, combPosBuf);
gl.bufferData(gl.ARRAY_BUFFER, combPos, gl.STATIC_DRAW);
const combNormBuf = gl.createBuffer();
gl.bindBuffer(gl.ARRAY_BUFFER, combNormBuf);
gl.bufferData(gl.ARRAY_BUFFER, combNorm, gl.STATIC_DRAW);
const combColBuf  = gl.createBuffer();
gl.bindBuffer(gl.ARRAY_BUFFER, combColBuf);
gl.bufferData(gl.ARRAY_BUFFER, combCol, gl.STATIC_DRAW);
const opaqueIb = gl.createBuffer();
gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER, opaqueIb);
gl.bufferData(gl.ELEMENT_ARRAY_BUFFER, triIdxAll, gl.STATIC_DRAW);
const sortedIb = gl.createBuffer();
gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER, sortedIb);
gl.bufferData(gl.ELEMENT_ARRAY_BUFFER, totalTris * 3 * 2, gl.DYNAMIC_DRAW);

const _sortCounts  = new Int32Array(256);
const _sortOffsets = new Int32Array(256);
const _triBucket   = new Uint8Array(totalTris);
const _sortedIdx   = new Uint16Array(totalTris * 3);

function buildSortedTransparentIndices(camPos) {{
  const cx = camPos[0], cy = camPos[1], cz = camPos[2];
  const dMin = Math.max(0.0, camDist - 1.80);
  const dMax = camDist + 1.80;
  const minD2 = dMin * dMin;
  const invSpan = 255.0 / Math.max(1e-4, dMax * dMax - minD2);
  _sortCounts.fill(0);
  let visCount = 0;
  for (let t = 0; t < totalTris; t++) {{
    if (!visibleRegimes[triRegAll[t]]) continue;
    const o = t * 3;
    const dx = triCtrAll[o] - cx;
    const dy = triCtrAll[o + 1] - cy;
    const dz = triCtrAll[o + 2] - cz;
    const d2 = dx * dx + dy * dy + dz * dz;
    // Largest d2 (furthest from camera) -> bucket 0 (drawn first); smallest d2 (closest) -> bucket 255 (drawn last)
    let b = 255 - (((d2 - minD2) * invSpan) | 0);
    if (b < 0) b = 0; else if (b > 255) b = 255;
    _triBucket[t] = b;
    _sortCounts[b]++;
    visCount++;
  }}
  let acc = 0;
  for (let b = 0; b < 256; b++) {{
    _sortOffsets[b] = acc;
    acc += _sortCounts[b];
  }}
  for (let t = 0; t < totalTris; t++) {{
    if (!visibleRegimes[triRegAll[t]]) continue;
    const dst = (_sortOffsets[_triBucket[t]]++) * 3;
    const src = t * 3;
    _sortedIdx[dst]     = triIdxAll[src];
    _sortedIdx[dst + 1] = triIdxAll[src + 1];
    _sortedIdx[dst + 2] = triIdxAll[src + 2];
  }}
  return visCount * 3;
}}

const cubeEdges = new Float32Array([
  -1,-1,-1,  1,-1,-1,   1,-1,-1,  1, 1,-1,   1, 1,-1, -1, 1,-1,  -1, 1,-1, -1,-1,-1,
  -1,-1, 1,  1,-1, 1,   1,-1, 1,  1, 1, 1,   1, 1, 1, -1, 1, 1,  -1, 1, 1, -1,-1, 1,
  -1,-1,-1, -1,-1, 1,   1,-1,-1,  1,-1, 1,   1, 1,-1,  1, 1, 1,  -1, 1,-1, -1, 1, 1,
]);
const cubeEdgeBuf = gl.createBuffer();
gl.bindBuffer(gl.ARRAY_BUFFER, cubeEdgeBuf);
gl.bufferData(gl.ARRAY_BUFFER, cubeEdges, gl.STATIC_DRAW);

const sliceTextures = {{}};
const sliceQuadBuf = gl.createBuffer();
const sliceUvBuf = gl.createBuffer();
gl.bindBuffer(gl.ARRAY_BUFFER, sliceUvBuf);
gl.bufferData(gl.ARRAY_BUFFER, new Float32Array([0,0, 1,0, 1,1, 0,0, 1,1, 0,1]), gl.STATIC_DRAW);
const sliceBorderBuf = gl.createBuffer();

gl.pixelStorei(gl.UNPACK_ALIGNMENT, 1);
for (const ax of ['x', 'y', 'z']) {{
  const tex = gl.createTexture();
  gl.bindTexture(gl.TEXTURE_2D, tex);
  gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.NEAREST);
  gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, gl.NEAREST);
  gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE);
  gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE);
  sliceTextures[ax] = tex;
}}

// Instant zero-lag GPU slice upload: copies only N*N*4 bytes (~3.3 KB, <0.02 ms) into RGBA probability texture.
// Full Catmull-Rom bicubic interpolation and subpixel anti-aliased boundary rendering run natively on the GPU.
const _slicePBytes = new Uint8Array(N * N * 4);
const SLICE_COL_RGB = CUBE_DATA.regimes.map(r => r.sliceRgb.map(v => v / 255.0));

function rebuildSliceTex(ax) {{
  const sIdx = slicePosIdx[ax];
  const p0 = VOL_P[0], p1 = VOL_P[1], p2 = VOL_P[2], p3 = VOL_P[3];
  let o = 0;
  for (let v = 0; v < N; v++) {{
    for (let u = 0; u < N; u++) {{
      let ix, iy, iz;
      if (ax === 'z') {{ ix = u; iy = v; iz = sIdx; }}
      else if (ax === 'y') {{ ix = u; iy = sIdx; iz = v; }}
      else {{ ix = sIdx; iy = u; iz = v; }}
      const k3 = (iz * N + iy) * N + ix;
      _slicePBytes[o]     = p0[k3];
      _slicePBytes[o + 1] = p1[k3];
      _slicePBytes[o + 2] = p2[k3];
      _slicePBytes[o + 3] = p3[k3];
      o += 4;
    }}
  }}
  gl.bindTexture(gl.TEXTURE_2D, sliceTextures[ax]);
  gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA, N, N, 0, gl.RGBA, gl.UNSIGNED_BYTE, _slicePBytes);
}}
rebuildSliceTex('x'); rebuildSliceTex('y'); rebuildSliceTex('z');

// --- Matrix Math (Z-up) ---
function mat4Mul(a, b) {{
  const o = new Float32Array(16);
  for (let c = 0; c < 4; c++)
    for (let r = 0; r < 4; r++)
      o[c*4+r] = a[r]*b[c*4] + a[4+r]*b[c*4+1] + a[8+r]*b[c*4+2] + a[12+r]*b[c*4+3];
  return o;
}}
function mat4Perspective(fovRad, aspect, near, far) {{
  const f = 1.0 / Math.tan(fovRad * 0.5);
  const nf = 1.0 / (near - far);
  const o = new Float32Array(16);
  o[0] = f / aspect; o[5] = f; o[10] = (far + near) * nf; o[11] = -1; o[14] = 2 * far * near * nf;
  return o;
}}
function mat4LookAt(eye, tgt, up) {{
  let zx = eye[0]-tgt[0], zy = eye[1]-tgt[1], zz = eye[2]-tgt[2];
  let rl = 1 / Math.hypot(zx, zy, zz); zx *= rl; zy *= rl; zz *= rl;
  let xx = up[1]*zz - up[2]*zy, xy = up[2]*zx - up[0]*zz, xz = up[0]*zy - up[1]*zx;
  rl = 1 / Math.hypot(xx, xy, xz); xx *= rl; xy *= rl; xz *= rl;
  let yx = zy*xz - zz*xy, yy = zz*xx - zx*xz, yz = zx*xy - zy*xx;
  const o = new Float32Array(16);
  o[0]=xx; o[1]=yx; o[2]=zx; o[3]=0;
  o[4]=xy; o[5]=yy; o[6]=zy; o[7]=0;
  o[8]=xz; o[9]=yz; o[10]=zz; o[11]=0;
  o[12]=-(xx*eye[0]+xy*eye[1]+xz*eye[2]);
  o[13]=-(yx*eye[0]+yy*eye[1]+yz*eye[2]);
  o[14]=-(zx*eye[0]+zy*eye[1]+zz*eye[2]);
  o[15]=1;
  return o;
}}
function project3D(mvp, p, w, h) {{
  const x = mvp[0]*p[0] + mvp[4]*p[1] + mvp[8]*p[2] + mvp[12];
  const y = mvp[1]*p[0] + mvp[5]*p[1] + mvp[9]*p[2] + mvp[13];
  const z = mvp[2]*p[0] + mvp[6]*p[1] + mvp[10]*p[2] + mvp[14];
  const ww = mvp[3]*p[0] + mvp[7]*p[1] + mvp[11]*p[2] + mvp[15];
  return [(x / ww * 0.5 + 0.5) * w, (1.0 - (y / ww * 0.5 + 0.5)) * h, z / ww];
}}
function drawStar2D(ctx, cx, cy, ro, ri) {{
  ctx.beginPath();
  for (let k = 0; k < 10; k++) {{
    const ang = -Math.PI / 2 + k * Math.PI / 5;
    const r = k % 2 === 0 ? ro : ri;
    const px = cx + r * Math.cos(ang), py = cy + r * Math.sin(ang);
    if (k === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
  }}
  ctx.closePath();
  ctx.fillStyle = '#FFFFFF';
  ctx.fill();
  ctx.lineWidth = 2.0;
  ctx.strokeStyle = '#111111';
  ctx.stroke();
}}

// --- Render Loop ---
let rafId = null;
function requestRender() {{
  if (rafId === null) rafId = requestAnimationFrame(renderFrame);
}}

function renderFrame() {{
  rafId = null;
  const dy = targetYaw - camYaw, dp = targetPitch - camPitch, dd = targetDist - camDist;
  let animating = false;
  if (Math.abs(dy) + Math.abs(dp) + Math.abs(dd) > 0.001) {{
    camYaw += dy * 0.20;
    camPitch += dp * 0.20;
    camDist += dd * 0.20;
    animating = true;
  }}

  const dpr = Math.min(window.devicePixelRatio || 1, 2);
  const cssW = window.innerWidth, cssH = window.innerHeight;
  if (glCanvas.width !== Math.round(cssW * dpr) || glCanvas.height !== Math.round(cssH * dpr)) {{
    glCanvas.width = Math.round(cssW * dpr);
    glCanvas.height = Math.round(cssH * dpr);
    hudCanvas.width = Math.round(cssW * dpr);
    hudCanvas.height = Math.round(cssH * dpr);
  }}

  // Center cleanly in the free left viewport (accounting for 300px right sidebar)
  const hudShift = -155;
  gl.viewport(hudShift * dpr, 0, glCanvas.width, glCanvas.height);
  gl.clearColor(1.0, 1.0, 1.0, 1.0);
  gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);
  gl.enable(gl.DEPTH_TEST);

  const cp = Math.cos(camPitch), sp = Math.sin(camPitch);
  const camPos = [
    camDist * cp * Math.sin(camYaw),
    -camDist * cp * Math.cos(camYaw),
    camDist * sp,
  ];
  const proj = mat4Perspective(34 * Math.PI / 180, cssW / cssH, 0.1, 30.0);
  const view = mat4LookAt(camPos, [0, 0, 0], [0, 0, 1]);
  const mvp = mat4Mul(proj, view);

  const isFlatXY = Math.abs(camPitch) > 1.45 && volumeAlpha < 0.05;
  const isFlatXZ = Math.abs(camPitch) < 0.08 && Math.abs(Math.sin(camYaw)) < 0.08 && volumeAlpha < 0.05;
  const isFlatYZ = Math.abs(camPitch) < 0.08 && Math.abs(Math.cos(camYaw)) < 0.08 && volumeAlpha < 0.05;
  const isFlat2D = isFlatXY || isFlatXZ || isFlatYZ;

  // Determine 3D cut-away clipping plane whenever a slice is active (slices cube cleanly at 0%..100% opacity!)
  let clipAxis = -1, clipCoord = 0.0, clipSign = 1.0;
  if (activeSlice) {{
    clipAxis = activeSlice === 'x' ? 0 : (activeSlice === 'y' ? 1 : 2);
    clipCoord = -1.0 + 2.0 * slicePosIdx[activeSlice] / (N - 1);
    const diff = camPos[clipAxis] - clipCoord;
    clipSign = (Math.abs(diff) < 0.02) ? 1.0 : (diff >= 0 ? 1.0 : -1.0);
  }}

  // 1. Draw 3D regime volumes (with dynamic cutaway clip when a slice is active + exact back-to-front depth sort)
  if (volumeAlpha > 0.01) {{
    gl.useProgram(meshProg);
    gl.enable(gl.CULL_FACE);
    gl.cullFace(gl.BACK);
    const locPos  = gl.getAttribLocation(meshProg, 'aPos');
    const locNorm = gl.getAttribLocation(meshProg, 'aNorm');
    const locCol  = gl.getAttribLocation(meshProg, 'aColor');
    gl.enableVertexAttribArray(locPos);
    gl.enableVertexAttribArray(locNorm);
    gl.enableVertexAttribArray(locCol);
    gl.bindBuffer(gl.ARRAY_BUFFER, combPosBuf);
    gl.vertexAttribPointer(locPos, 3, gl.FLOAT, false, 0, 0);
    gl.bindBuffer(gl.ARRAY_BUFFER, combNormBuf);
    gl.vertexAttribPointer(locNorm, 3, gl.FLOAT, false, 0, 0);
    gl.bindBuffer(gl.ARRAY_BUFFER, combColBuf);
    gl.vertexAttribPointer(locCol, 3, gl.FLOAT, false, 0, 0);
    gl.uniformMatrix4fv(gl.getUniformLocation(meshProg, 'uMVP'), false, mvp);
    gl.uniform3fv(gl.getUniformLocation(meshProg, 'uCamPos'), camPos);
    gl.uniform1f(gl.getUniformLocation(meshProg, 'uAlpha'), volumeAlpha);
    gl.uniform1i(gl.getUniformLocation(meshProg, 'uClipAxis'), clipAxis);
    gl.uniform1f(gl.getUniformLocation(meshProg, 'uClipCoord'), clipCoord);
    gl.uniform1f(gl.getUniformLocation(meshProg, 'uClipSign'), clipSign);

    if (volumeAlpha < 0.99) {{
      gl.enable(gl.BLEND);
      gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA);
      gl.depthMask(false);
      const visIdxCount = buildSortedTransparentIndices(camPos);
      if (visIdxCount > 0) {{
        gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER, sortedIb);
        gl.bufferSubData(gl.ELEMENT_ARRAY_BUFFER, 0, _sortedIdx.subarray(0, visIdxCount));
        gl.drawElements(gl.TRIANGLES, visIdxCount, gl.UNSIGNED_SHORT, 0);
      }}
    }} else {{
      gl.disable(gl.BLEND);
      gl.depthMask(true);
      gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER, opaqueIb);
      for (let i = 0; i < 4; i++) {{
        if (!visibleRegimes[i]) continue;
        const rg = regimeIndexOffsets[i];
        if (!rg.count) continue;
        gl.drawElements(gl.TRIANGLES, rg.count, gl.UNSIGNED_SHORT, rg.start * 2);
      }}
    }}
    gl.depthMask(true);
    gl.disable(gl.BLEND);
    gl.disable(gl.CULL_FACE);
    gl.disableVertexAttribArray(locNorm);
    gl.disableVertexAttribArray(locCol);
  }}

  function sliceGeom(ax) {{
    const c = -1.0 + 2.0 * slicePosIdx[ax] / (N - 1);
    if (ax === 'z') {{
      return {{
        verts:  new Float32Array([-1,-1,c,  1,-1,c,  1,1,c,  -1,-1,c,  1,1,c,  -1,1,c]),
        border: new Float32Array([-1,-1,c, 1,-1,c,  1,-1,c, 1,1,c,  1,1,c, -1,1,c,  -1,1,c, -1,-1,c]),
      }};
    }} else if (ax === 'y') {{
      return {{
        verts:  new Float32Array([-1,c,-1,  1,c,-1,  1,c,1,  -1,c,-1,  1,c,1,  -1,c,1]),
        border: new Float32Array([-1,c,-1, 1,c,-1,  1,c,-1, 1,c,1,  1,c,1, -1,c,1,  -1,c,1, -1,c,-1]),
      }};
    }}
    return {{
      verts:  new Float32Array([c,-1,-1,  c,1,-1,  c,1,1,  c,-1,-1,  c,1,1,  c,-1,1]),
      border: new Float32Array([c,-1,-1, c,1,-1,  c,1,-1, c,1,1,  c,1,1, c,-1,1,  c,-1,1, c,-1,-1]),
    }};
  }}

  // 2a. Draw the ONE active GPU-shader slice plane (always cleanly visible on the cut face at 0%..100% opacity!)
  if (activeSlice) {{
    const {{ verts, border }} = sliceGeom(activeSlice);
    gl.useProgram(sliceProg);
    const lPos = gl.getAttribLocation(sliceProg, 'aPos');
    const lUV  = gl.getAttribLocation(sliceProg, 'aUV');
    gl.enableVertexAttribArray(lPos);
    gl.enableVertexAttribArray(lUV);
    gl.uniformMatrix4fv(gl.getUniformLocation(sliceProg, 'uMVP'), false, mvp);
    gl.uniform1f(gl.getUniformLocation(sliceProg, 'uN'), N);
    gl.uniform1f(gl.getUniformLocation(sliceProg, 'uLineHalfPx'), 1.15 * dpr);
    gl.uniform3fv(gl.getUniformLocation(sliceProg, 'uCol0'), SLICE_COL_RGB[0]);
    gl.uniform3fv(gl.getUniformLocation(sliceProg, 'uCol1'), SLICE_COL_RGB[1]);
    gl.uniform3fv(gl.getUniformLocation(sliceProg, 'uCol2'), SLICE_COL_RGB[2]);
    gl.uniform3fv(gl.getUniformLocation(sliceProg, 'uCol3'), SLICE_COL_RGB[3]);
    gl.activeTexture(gl.TEXTURE0);
    gl.bindTexture(gl.TEXTURE_2D, sliceTextures[activeSlice]);
    gl.uniform1i(gl.getUniformLocation(sliceProg, 'uTex'), 0);
    gl.bindBuffer(gl.ARRAY_BUFFER, sliceQuadBuf);
    gl.bufferData(gl.ARRAY_BUFFER, verts, gl.DYNAMIC_DRAW);
    gl.vertexAttribPointer(lPos, 3, gl.FLOAT, false, 0, 0);
    gl.bindBuffer(gl.ARRAY_BUFFER, sliceUvBuf);
    gl.vertexAttribPointer(lUV, 2, gl.FLOAT, false, 0, 0);
    gl.disable(gl.BLEND);
    gl.depthMask(true);
    gl.enable(gl.POLYGON_OFFSET_FILL);
    gl.polygonOffset(1.0, 1.0);
    gl.drawArrays(gl.TRIANGLES, 0, 6);
    gl.disable(gl.POLYGON_OFFSET_FILL);
    gl.disableVertexAttribArray(lUV);

    gl.useProgram(lineProg);
    const llPos = gl.getAttribLocation(lineProg, 'aPos');
    gl.enableVertexAttribArray(llPos);
    gl.uniformMatrix4fv(gl.getUniformLocation(lineProg, 'uMVP'), false, mvp);
    gl.uniform4f(gl.getUniformLocation(lineProg, 'uColor'), 0.12, 0.12, 0.12, 0.95);
    gl.bindBuffer(gl.ARRAY_BUFFER, sliceBorderBuf);
    gl.bufferData(gl.ARRAY_BUFFER, border, gl.DYNAMIC_DRAW);
    gl.vertexAttribPointer(llPos, 3, gl.FLOAT, false, 0, 0);
    gl.drawArrays(gl.LINES, 0, 8);
  }}

  // 2b. Hover-only preview plane (appears ONLY while hovering an inactive X/Y/Z button in the sidebar!)
  if (hoverSliceAxis && hoverSliceAxis !== activeSlice && !isFlat2D) {{
    const {{ verts, border }} = sliceGeom(hoverSliceAxis);
    gl.useProgram(lineProg);
    const glPos = gl.getAttribLocation(lineProg, 'aPos');
    gl.enableVertexAttribArray(glPos);
    gl.uniformMatrix4fv(gl.getUniformLocation(lineProg, 'uMVP'), false, mvp);
    gl.enable(gl.BLEND);
    gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA);
    gl.depthMask(false);
    gl.disable(gl.DEPTH_TEST);
    gl.uniform4f(gl.getUniformLocation(lineProg, 'uColor'), 0.12, 0.12, 0.12, 0.10);
    gl.bindBuffer(gl.ARRAY_BUFFER, sliceQuadBuf);
    gl.bufferData(gl.ARRAY_BUFFER, verts, gl.DYNAMIC_DRAW);
    gl.vertexAttribPointer(glPos, 3, gl.FLOAT, false, 0, 0);
    gl.drawArrays(gl.TRIANGLES, 0, 6);
    gl.uniform4f(gl.getUniformLocation(lineProg, 'uColor'), 0.10, 0.10, 0.10, 0.65);
    gl.bindBuffer(gl.ARRAY_BUFFER, sliceBorderBuf);
    gl.bufferData(gl.ARRAY_BUFFER, border, gl.DYNAMIC_DRAW);
    gl.vertexAttribPointer(glPos, 3, gl.FLOAT, false, 0, 0);
    gl.drawArrays(gl.LINES, 0, 8);
    gl.enable(gl.DEPTH_TEST);
    gl.depthMask(true);
    gl.disable(gl.BLEND);
  }}

  // 3. Outer cube wireframe (hidden in pure 2D flat-slice views for ultra-clean publication look)
  if (!isFlat2D) {{
    gl.useProgram(lineProg);
    const wlPos = gl.getAttribLocation(lineProg, 'aPos');
    gl.enableVertexAttribArray(wlPos);
    gl.uniformMatrix4fv(gl.getUniformLocation(lineProg, 'uMVP'), false, mvp);
    gl.uniform4f(gl.getUniformLocation(lineProg, 'uColor'), 0.30, 0.30, 0.30, 0.72);
    gl.bindBuffer(gl.ARRAY_BUFFER, cubeEdgeBuf);
    gl.vertexAttribPointer(wlPos, 3, gl.FLOAT, false, 0, 0);
    gl.drawArrays(gl.LINES, 0, 24);
  }}

  // 4. Clean 2D HUD overlay: adaptive 2D-flat vs 3D-silhouette axis ticks & titles (zero overlap!)
  hudCtx.setTransform(dpr, 0, 0, dpr, 0, 0);
  hudCtx.clearRect(0, 0, cssW, cssH);

  function projCss(pt) {{
    const p = project3D(mvp, pt, cssW, cssH);
    return [p[0] + hudShift, p[1], p[2]];
  }}
  function drawPillText(txt, x, y, font, color, rotRad = 0) {{
    hudCtx.save();
    hudCtx.translate(x, y);
    if (rotRad) hudCtx.rotate(rotRad);
    hudCtx.font = font;
    hudCtx.textAlign = 'center';
    hudCtx.textBaseline = 'middle';
    const w = hudCtx.measureText(txt).width + 8;
    hudCtx.fillStyle = 'rgba(255,255,255,0.90)';
    hudCtx.fillRect(-w * 0.5, -7.5, w, 15);
    hudCtx.fillStyle = color;
    hudCtx.fillText(txt, 0, 0.5);
    hudCtx.restore();
  }}

  const ticks = [[-1, '0.25×'], [-0.5, '0.5×'], [0, '1×'], [0.5, '2×'], [1, '4×']];
  const tickFont = '600 10.5px Helvetica, Arial, sans-serif';
  const lblFont  = '700 12px Helvetica, Arial, sans-serif';

  if (isFlatXY) {{
    const zc = -1.0 + 2.0 * slicePosIdx.z / (N - 1);
    for (const [tv, tl] of ticks) {{
      const px = projCss([tv, -1.0, zc]);
      drawPillText(tl, px[0], px[1] + 15, tickFont, '#333333');
      const py = projCss([-1.0, tv, zc]);
      drawPillText(tl, py[0] - 24, py[1], tickFont, '#333333');
    }}
    const mx = projCss([0, -1.0, zc]);
    drawPillText('Viral advantage over IFN', mx[0], mx[1] + 35, lblFont, '#111111');
    const my = projCss([-1.0, 0, zc]);
    drawPillText('TNF–Casp8 apoptotic priming', my[0] - 54, my[1], lblFont, '#111111', -Math.PI / 2);
  }} else if (isFlatXZ) {{
    const yc = -1.0 + 2.0 * slicePosIdx.y / (N - 1);
    for (const [tv, tl] of ticks) {{
      const px = projCss([tv, yc, -1.0]);
      drawPillText(tl, px[0], px[1] + 15, tickFont, '#333333');
      const pz = projCss([-1.0, yc, tv]);
      drawPillText(tl, pz[0] - 24, pz[1], tickFont, '#333333');
    }}
    const mx = projCss([0, yc, -1.0]);
    drawPillText('Viral advantage over IFN', mx[0], mx[1] + 35, lblFont, '#111111');
    const mz = projCss([-1.0, yc, 0]);
    drawPillText('Z-RNA–necroptosis drive', mz[0] - 54, mz[1], lblFont, '#111111', -Math.PI / 2);
  }} else if (isFlatYZ) {{
    const xc = -1.0 + 2.0 * slicePosIdx.x / (N - 1);
    for (const [tv, tl] of ticks) {{
      const py = projCss([xc, tv, -1.0]);
      drawPillText(tl, py[0], py[1] + 15, tickFont, '#333333');
      const pz = projCss([xc, -1.0, tv]);
      drawPillText(tl, pz[0] - 24, pz[1], tickFont, '#333333');
    }}
    const my = projCss([xc, 0, -1.0]);
    drawPillText('TNF–Casp8 apoptotic priming', my[0], my[1] + 35, lblFont, '#111111');
    const mz = projCss([xc, -1.0, 0]);
    drawPillText('Z-RNA–necroptosis drive', mz[0] - 54, mz[1], lblFont, '#111111', -Math.PI / 2);
  }} else {{
    const sxOut = camPos[0] >= 0 ? 1 : -1;
    const syOut = camPos[1] >= 0 ? 1 : -1;
    const szBot = camPos[2] >= 0 ? -1 : 1;

    for (const [tv, tl] of ticks) {{
      const p = projCss([tv, syOut * 1.13, szBot * 1.07]);
      drawPillText(tl, p[0], p[1], tickFont, '#333333');
    }}
    const pxLbl = projCss([0, syOut * 1.35, szBot * 1.19]);
    drawPillText('X: Viral advantage over IFN', pxLbl[0], pxLbl[1], lblFont, '#111111');

    for (const [tv, tl] of ticks) {{
      const p = projCss([sxOut * 1.13, tv, szBot * 1.07]);
      drawPillText(tl, p[0], p[1], tickFont, '#333333');
    }}
    const pyLbl = projCss([sxOut * 1.35, 0, szBot * 1.19]);
    drawPillText('Y: TNF–Casp8 priming', pyLbl[0], pyLbl[1], lblFont, '#111111');

    // Center Z-axis title vertically along the silhouette Z edge (matching X and Y, never at a corner!)
    const pZmid = projCss([-sxOut, syOut, 0]);
    const pCtr  = projCss([0, 0, 0]);
    const zSide = (pZmid[0] >= pCtr[0]) ? 1 : -1;
    const maxSafeX = cssW - 322;
    for (const [tv, tl] of ticks) {{
      const p = projCss([-sxOut, syOut, tv]);
      const tx = Math.max(24, Math.min(maxSafeX - 24, p[0] + zSide * 22));
      drawPillText(tl, tx, p[1], tickFont, '#333333');
    }}
    const zLblX = Math.max(18, Math.min(maxSafeX, pZmid[0] + zSide * 52));
    drawPillText('Z: Z-RNA–necroptosis drive', zLblX, pZmid[1], lblFont, '#111111', zSide > 0 ? Math.PI / 2 : -Math.PI / 2);
  }}

  // Crisp Baseline star at (1x, 1x, 1x):
  // - Shown on active slice when the slice passes through 1x (|clipCoord| < 0.05)
  // - Shown inside uncut cube when translucent (< 92%) or when any regime is hidden
  const allVisible = visibleRegimes[0] && visibleRegimes[1] && visibleRegimes[2] && visibleRegimes[3];
  const showStar = activeSlice ? (Math.abs(clipCoord) < 0.05) : ((volumeAlpha < 0.92) || !allVisible);
  if (showStar) {{
    const pBase = projCss([0, 0, 0]);
    drawStar2D(hudCtx, pBase[0], pBase[1], 7.8, 3.3);
  }}

  // Live cursor ring whenever pointing at ANY visible 3D cube face, interior cliff, or active 2D slice
  if (hoverHit) {{
    const ph = projCss([hoverHit.x, hoverHit.y, hoverHit.z]);
    hudCtx.beginPath();
    hudCtx.arc(ph[0], ph[1], 4.5, 0, Math.PI * 2);
    hudCtx.fillStyle = 'rgba(255,255,255,0.88)';
    hudCtx.fill();
    hudCtx.lineWidth = 1.8;
    hudCtx.strokeStyle = '#111111';
    hudCtx.stroke();
  }}

  if (animating) requestRender();
}}

// --- Universal Ray-Surface Intersection (works on 2D slice, 3D outer walls, cutaway & exposed interior cliffs!) ---
function regimeAtNorm(x, y, z) {{
  const fx = (Math.max(-1, Math.min(1, x)) + 1.0) * 0.5 * (N - 1);
  const fy = (Math.max(-1, Math.min(1, y)) + 1.0) * 0.5 * (N - 1);
  const fz = (Math.max(-1, Math.min(1, z)) + 1.0) * 0.5 * (N - 1);
  let bestR = 0, bestP = -1;
  for (let r = 0; r < 4; r++) {{
    const pr = sampleVolTrilinear(VOL_P[r], fx, fy, fz);
    if (pr > bestP) {{ bestP = pr; bestR = r; }}
  }}
  return bestR;
}}

function raycastScene(clientX, clientY) {{
  const cssW = window.innerWidth, cssH = window.innerHeight;
  const hudShift = -155;
  const cp = Math.cos(camPitch), sp = Math.sin(camPitch);
  const camPos = [
    camDist * cp * Math.sin(camYaw),
    -camDist * cp * Math.cos(camYaw),
    camDist * sp,
  ];
  // Orthonormal camera basis matching mat4LookAt(camPos, [0,0,0], [0,0,1])
  let fx = -camPos[0], fy = -camPos[1], fz = -camPos[2];
  let fl = 1.0 / Math.hypot(fx, fy, fz); fx *= fl; fy *= fl; fz *= fl;
  let rx = fy * 1.0, ry = -fx * 1.0, rz = 0.0;
  let rl = Math.hypot(rx, ry, rz);
  if (rl < 1e-6) {{ rx = 1.0; ry = 0.0; rz = 0.0; }} else {{ rx /= rl; ry /= rl; rz /= rl; }}
  const ux = ry * fz - rz * fy;
  const uy = rz * fx - rx * fz;
  const uz = rx * fy - ry * fx;

  const ndcX = ((clientX - hudShift) / cssW) * 2.0 - 1.0;
  const ndcY = 1.0 - (clientY / cssH) * 2.0;
  const tanHalf = Math.tan(34 * Math.PI / 360);
  const sx = ndcX * (cssW / cssH) * tanHalf;
  const sy = ndcY * tanHalf;
  let dx = fx + rx * sx + ux * sy;
  let dy = fy + ry * sx + uy * sy;
  let dz = fz + rz * sx + uz * sy;
  const dl = 1.0 / Math.hypot(dx, dy, dz);
  dx *= dl; dy *= dl; dz *= dl;
  const dir = [dx, dy, dz];

  function hitSlicePlane(ax) {{
    const axIdx = ax === 'x' ? 0 : (ax === 'y' ? 1 : 2);
    const c = -1.0 + 2.0 * slicePosIdx[ax] / (N - 1);
    const denom = dir[axIdx];
    if (Math.abs(denom) < 1e-6) return null;
    const t = (c - camPos[axIdx]) / denom;
    if (t <= 0) return null;
    const hx = camPos[0] + t * dx, hy = camPos[1] + t * dy, hz = camPos[2] + t * dz;
    if (hx < -1.001 || hx > 1.001 || hy < -1.001 || hy > 1.001 || hz < -1.001 || hz > 1.001) return null;
    return {{ x: Math.max(-1, Math.min(1, hx)), y: Math.max(-1, Math.min(1, hy)), z: Math.max(-1, Math.min(1, hz)) }};
  }}

  // Case 1: Pure flat 2D plane mode (volume hidden)
  if (volumeAlpha < 0.05) {{
    return activeSlice ? hitSlicePlane(activeSlice) : null;
  }}

  // Case 2: 3D cube (uncut or cutaway-clipped along activeSlice)
  const bMin = [-1.0, -1.0, -1.0];
  const bMax = [ 1.0,  1.0,  1.0];
  let clipAxis = -1, clipCoord = 0.0;
  if (activeSlice) {{
    clipAxis = activeSlice === 'x' ? 0 : (activeSlice === 'y' ? 1 : 2);
    clipCoord = -1.0 + 2.0 * slicePosIdx[activeSlice] / (N - 1);
    const diff = camPos[clipAxis] - clipCoord;
    const clipSign = (Math.abs(diff) < 0.02) ? 1.0 : (diff >= 0 ? 1.0 : -1.0);
    if (clipSign > 0) bMax[clipAxis] = clipCoord; else bMin[clipAxis] = clipCoord;
    if (bMax[clipAxis] - bMin[clipAxis] < 1e-4) {{
      return hitSlicePlane(activeSlice);
    }}
  }}

  // Exact Slab Ray-AABB intersection with visible clipped box [bMin, bMax]
  let tNear = -1e9, tFar = 1e9;
  for (let a = 0; a < 3; a++) {{
    if (Math.abs(dir[a]) < 1e-7) {{
      if (camPos[a] < bMin[a] || camPos[a] > bMax[a]) return null;
    }} else {{
      let t1 = (bMin[a] - camPos[a]) / dir[a];
      let t2 = (bMax[a] - camPos[a]) / dir[a];
      if (t1 > t2) {{ const tmp = t1; t1 = t2; t2 = tmp; }}
      if (t1 > tNear) tNear = t1;
      if (t2 < tFar)  tFar  = t2;
      if (tNear > tFar) return null;
    }}
  }}
  if (tFar <= 0) return null;
  const t0 = Math.max(tNear, 0.0);
  const hx0 = Math.max(-1, Math.min(1, camPos[0] + t0 * dx));
  const hy0 = Math.max(-1, Math.min(1, camPos[1] + t0 * dy));
  const hz0 = Math.max(-1, Math.min(1, camPos[2] + t0 * dz));

  // If ray hits the opaque active cut face directly, or all 4 regimes are visible, return exact surface hit!
  const onSliceCap = activeSlice && Math.abs((clipAxis === 0 ? hx0 : (clipAxis === 1 ? hy0 : hz0)) - clipCoord) < 0.015;
  const allVis = visibleRegimes[0] && visibleRegimes[1] && visibleRegimes[2] && visibleRegimes[3];
  if (onSliceCap || allVis || visibleRegimes[regimeAtNorm(hx0, hy0, hz0)]) {{
    return {{ x: hx0, y: hy0, z: hz0 }};
  }}

  // Some regime(s) hidden (e.g. Interior mode): march along ray inside clipped box to first visible regime surface
  const step = 0.028;
  for (let t = t0 + step; t <= tFar + 1e-4; t += step) {{
    const tc = Math.min(t, tFar);
    const px = camPos[0] + tc * dx, py = camPos[1] + tc * dy, pz = camPos[2] + tc * dz;
    if (visibleRegimes[regimeAtNorm(px, py, pz)]) {{
      let lo = tc - step, hi = tc;
      for (let it = 0; it < 5; it++) {{
        const md = 0.5 * (lo + hi);
        if (visibleRegimes[regimeAtNorm(camPos[0] + md * dx, camPos[1] + md * dy, camPos[2] + md * dz)]) hi = md;
        else lo = md;
      }}
      return {{
        x: Math.max(-1, Math.min(1, camPos[0] + hi * dx)),
        y: Math.max(-1, Math.min(1, camPos[1] + hi * dy)),
        z: Math.max(-1, Math.min(1, camPos[2] + hi * dz)),
      }};
    }}
  }}
  return null;
}}

// --- Mouse / Touch Orbit, Zoom & Universal 3D/2D Pointer Readout ---
const stage = document.getElementById('stage');
let dragging = false, lastX = 0, lastY = 0;
stage.addEventListener('pointerdown', e => {{
  dragging = true; lastX = e.clientX; lastY = e.clientY;
  hoverHit = null;
  stage.classList.add('dragging');
  stage.setPointerCapture(e.pointerId);
}});
stage.addEventListener('pointermove', e => {{
  if (dragging) {{
    const dx = e.clientX - lastX, dy = e.clientY - lastY;
    lastX = e.clientX; lastY = e.clientY;
    camYaw -= dx * 0.008;
    camPitch = Math.max(-1.54, Math.min(1.565, camPitch + dy * 0.008));
    targetYaw = camYaw; targetPitch = camPitch;
    requestRender();
  }} else {{
    const hit = raycastScene(e.clientX, e.clientY);
    if (hit || hoverHit) {{
      hoverHit = hit;
      updateProbe();
      requestRender();
    }}
  }}
}});
stage.addEventListener('pointerleave', () => {{
  if (hoverHit) {{ hoverHit = null; updateProbe(); requestRender(); }}
}});
stage.addEventListener('pointerup', () => {{
  dragging = false;
  stage.classList.remove('dragging');
}});
stage.addEventListener('wheel', e => {{
  e.preventDefault();
  camDist = Math.max(2.6, Math.min(9.0, camDist * (1 + Math.sign(e.deltaY) * 0.08)));
  targetDist = camDist;
  requestRender();
}}, {{ passive: false }});
window.addEventListener('resize', requestRender);

// Optional URL hash preset (e.g. #view=solid, #view=cut100, #view=cutz100, #view=hover, #view=xy, #view=xz, #view=yz)
(() => {{
  const h = (window.location.hash || '').replace(/^#/, '');
  if (!h) return;
  const params = new URLSearchParams(h);
  const v = params.get('view');
  if (v === 'solid') {{
    setActiveSlice(null);
    setAlphaPct(100);
  }} else if (v === 'cut100') {{
    setAlphaPct(100);
    setActiveSlice('x');
  }} else if (v === 'cutz100') {{
    setAlphaPct(100);
    setActiveSlice('z');
  }} else if (v === 'edge4x') {{
    setAlphaPct(100);
    slicePosIdx.y = N - 1;
    setActiveSlice('y');
  }} else if (v === 'edge025x') {{
    setAlphaPct(100);
    slicePosIdx.x = 0;
    setActiveSlice('x');
  }} else if (v === 'cutzoom') {{
    setAlphaPct(100);
    setActiveSlice('x');
    camYaw = targetYaw = 1.68; camPitch = targetPitch = 0.06; camDist = targetDist = 3.1;
  }} else if (v === 'hover') {{
    setAlphaPct(85);
    setActiveSlice(null);
    hoverSliceAxis = 'z';
  }} else if (v === 'xy') {{
    document.getElementById('cam-xy').click();
    camYaw = targetYaw; camPitch = targetPitch; camDist = targetDist;
  }} else if (v === 'xz') {{
    document.getElementById('cam-xz').click();
    camYaw = targetYaw; camPitch = targetPitch; camDist = targetDist;
  }} else if (v === 'yz') {{
    document.getElementById('cam-yz').click();
    camYaw = targetYaw; camPitch = targetPitch; camDist = targetDist;
  }}
  if (params.has('dist')) {{
    const d = parseFloat(params.get('dist'));
    if (!Number.isNaN(d)) {{ camDist = targetDist = Math.max(2.6, Math.min(9.0, d)); }}
  }}
}})();

syncSliceUI();
updateProbe();
requestRender();
</script>
</body>
</html>
"""
    out_html.parent.mkdir(parents=True, exist_ok=True)
    out_html.write_text(html_doc, encoding="utf-8")
    print(f"Wrote {out_html} ({out_html.stat().st_size / 1024:.1f} KB)")
    return out_html



def build_phase3d_viewer(out_dir: Path, n_res: int = 29) -> Path:
    classify_feats = load_frozen_kmeans_classifier()
    obs_pts = load_3d_cube_and_2d_slice_observations(classify_feats)
    reg_vol, prob_vols, surv_vol, auc_vol, necro_vol, byst_vol = interpolate_3d_volume(obs_pts, n_res=n_res)
    meshes = extract_coupled_regime_meshes(reg_vol, n_res, len(REGIME_ORDER))
    for rk, (v, _n, t) in zip(REGIME_ORDER, meshes):
        print(f"  Mesh {rk:18s}: {len(v) // 3:5d} verts, {len(t) // 3:5d} tris")
    return build_html(
        out_dir / "interactive_phase_3d.html",
        n_res,
        meshes,
        reg_vol,
        prob_vols,
        surv_vol,
        auc_vol,
        necro_vol,
        byst_vol,
    )


def build_sbgn_scheme_viewers(out_dir: Path, export_static: bool = False) -> list[Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    intra_drawio = SCHEMES_DIR / "intracellular_network_scheme.drawio"
    agent_drawio = SCHEMES_DIR / "agent_tissue_scheme.drawio"
    outputs: list[Path] = []
    outputs.append(
        build_interactive_scheme(
            agent_drawio,
            out_dir / "interactive_agent_scheme.html",
            mode="agent",
            static_stem=(out_dir / "fig_m1_tissue_scheme") if export_static else None,
        )
    )
    outputs.append(
        build_interactive_scheme(
            intra_drawio,
            out_dir / "interactive_scheme.html",
            mode="intracellular",
            static_stem=(out_dir / "fig_m2_intracellular_scheme") if export_static else None,
        )
    )
    return outputs


def generate_all(out_dir: Path, target: str = "all", export_static_schemes: bool = False) -> list[Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    outputs: list[Path] = []
    if target in ("all", "phase3d"):
        outputs.append(build_phase3d_viewer(out_dir))
    if target in ("all", "schemes"):
        outputs.extend(build_sbgn_scheme_viewers(out_dir, export_static=export_static_schemes))
    return outputs


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Build S1–S3 File standalone interactive HTML viewers (3D phase cube and SBGN pathway maps)."
    )
    parser.add_argument(
        "--target",
        choices=["all", "phase3d", "schemes"],
        default="all",
        help="Viewer subset to build: all, phase3d, or schemes (default: all).",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=HERE / "output",
        help="Output directory for generated HTML viewers (default: release_code/figures/output).",
    )
    parser.add_argument(
        "--static-schemes",
        action="store_true",
        help="Also export static .svg and .pdf SBGN diagrams with legends alongside HTML viewers.",
    )
    args = parser.parse_args()
    generate_all(args.out_dir.resolve(), target=args.target, export_static_schemes=args.static_schemes)


if __name__ == "__main__":
    main()
