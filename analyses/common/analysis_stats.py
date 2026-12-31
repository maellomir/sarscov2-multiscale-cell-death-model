#!/usr/bin/env python3
"""
Shared statistical postprocessing and CSV utilities for manuscript Results analyses.

Provides zero-dependency descriptive statistics (mean, sd, sem, median, q25, q75,
p05, p95), Benjamini-Hochberg false discovery rate (FDR) correction, Mann-Whitney U
testing and rank-biserial correlation (r_rb), Partial Rank Correlation Coefficient
(PRCC) calculation via Schur complement, 3D mucosal validation gate scoring, and
safe lowercase snake_case CSV readers and writers.
"""

from __future__ import annotations

import csv
import math
import re
from pathlib import Path
from typing import Iterable, Mapping, Sequence


def to_snake_case(name: str) -> str:
    """Normalize a column header to clean lowercase ASCII snake_case."""
    cleaned = re.sub(r"[^a-z0-9]+", "_", name.strip().lower())
    return cleaned.strip("_")


def sfloat(val: object, default: float = math.nan) -> float:
    """Parse a scalar value into float, returning `default` for missing/non-numeric strings."""
    if val is None:
        return default
    if isinstance(val, (int, float)):
        return float(val)
    s = str(val).strip()
    if not s or s in ("NaN", "nan", "NA", "nothing", "None"):
        return default
    if s in ("Inf", "+Inf", "inf", "+inf"):
        return math.inf
    if s in ("-Inf", "-inf"):
        return -math.inf
    try:
        return float(s)
    except ValueError:
        return default


def sint(val: object, default: int = 0) -> int:
    """Parse a scalar value into int, handling booleans and integer-valued float strings."""
    if val is None:
        return default
    s = str(val).strip()
    if not s or s in ("NaN", "nan", "NA", "nothing", "None"):
        return default
    if s.lower() == "true":
        return 1
    if s.lower() == "false":
        return 0
    try:
        return int(float(s))
    except ValueError:
        return default


def get_val(row: Mapping[str, object], key: str, default: object = "") -> object:
    """Retrieve `key` from `row` with automatic fallback to `to_snake_case(key)`."""
    if key in row:
        return row[key]
    sk = to_snake_case(key)
    if sk in row:
        return row[sk]
    for rk, rv in row.items():
        if to_snake_case(rk) == sk:
            return rv
    return default


def read_csv_rows(path: Path, normalize_keys: bool = False) -> list[dict[str, str]]:
    """Read a CSV file into a list of string dictionaries."""
    if not path.is_file() or path.stat().st_size == 0:
        return []
    with path.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        if not normalize_keys:
            return [{k.strip(): (v.strip() if isinstance(v, str) else "") for k, v in r.items() if k is not None} for r in reader]
        out: list[dict[str, str]] = []
        for r in reader:
            out.append(
                {
                    to_snake_case(k): (v.strip() if isinstance(v, str) else "")
                    for k, v in r.items()
                    if k is not None
                }
            )
        return out


def write_csv_rows(
    path: Path,
    fieldnames: Sequence[str],
    rows: Iterable[Mapping[str, object]],
    snake_case_headers: bool = True,
    float_fmt: str = ".7g",
) -> None:
    """Write rows to CSV with formatted floats and lowercase snake_case column headers."""
    path.parent.mkdir(parents=True, exist_ok=True)
    header_pairs = [
        (orig, to_snake_case(orig) if snake_case_headers else orig)
        for orig in fieldnames
    ]
    out_headers = [hp[1] for hp in header_pairs]
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=out_headers, extrasaction="ignore")
        writer.writeheader()
        for r in rows:
            out_row: dict[str, object] = {}
            for orig_k, norm_k in header_pairs:
                if orig_k in r:
                    v = r[orig_k]
                elif norm_k in r:
                    v = r[norm_k]
                else:
                    v = ""
                if isinstance(v, bool):
                    out_row[norm_k] = 1 if v else 0
                elif isinstance(v, float):
                    if math.isnan(v):
                        out_row[norm_k] = "NaN"
                    elif math.isinf(v):
                        out_row[norm_k] = "Inf" if v > 0 else "-Inf"
                    else:
                        out_row[norm_k] = format(v, float_fmt)
                else:
                    out_row[norm_k] = v
            writer.writerow(out_row)


def load_task_table(
    input_dir: Path,
    merged_filename: str,
    worker_suffix: str = "",
    allow_partial: bool = True,
    normalize_keys: bool = False,
) -> tuple[list[dict[str, str]], int, int]:
    """
    Load simulation CSV rows from either a flat file `input_dir / merged_filename`
    or numeric SLURM array subdirectories `input_dir / <task_id> / merged_filename`.
    Returns `(rows, n_merged_units, n_partial_units)`.
    """
    rows: list[dict[str, str]] = []
    if not input_dir.exists():
        return rows, 0, 0
    if input_dir.is_file():
        data = read_csv_rows(input_dir, normalize_keys=normalize_keys)
        return data, (1 if data else 0), 0

    direct_file = input_dir / merged_filename
    if direct_file.is_file() and direct_file.stat().st_size > 0:
        data = read_csv_rows(direct_file, normalize_keys=normalize_keys)
        if data:
            rows.extend(data)
            return rows, 1, 0

    n_merged = 0
    n_partial = 0
    task_dirs = sorted(
        (d for d in input_dir.iterdir() if d.is_dir() and d.name.isdigit()),
        key=lambda d: int(d.name),
    )
    for td in task_dirs:
        mp = td / merged_filename
        if mp.is_file() and mp.stat().st_size > 0:
            rows.extend(read_csv_rows(mp, normalize_keys=normalize_keys))
            n_merged += 1
        elif allow_partial and worker_suffix:
            wrk_files = sorted(
                td.glob(f"wrk_*_{worker_suffix}.csv"),
                key=lambda p: int(p.name.split("_")[1]) if len(p.name.split("_")) > 1 and p.name.split("_")[1].isdigit() else 0,
            )
            got_any = False
            for wp in wrk_files:
                part = read_csv_rows(wp, normalize_keys=normalize_keys)
                if part:
                    rows.extend(part)
                    got_any = True
            if got_any:
                n_partial += 1
    return rows, n_merged, n_partial


# Compatibility alias
load_cluster_table = load_task_table


# --- Descriptive & Nonparametric Statistics -----------------------------------

def finite_vals(xs: Iterable[float]) -> list[float]:
    """Filter an iterable of floats to finite values only."""
    return [float(x) for x in xs if math.isfinite(x)]


def quantile(sorted_xs: Sequence[float], q: float) -> float:
    """Linearly interpolated quantile (Type 7) on pre-sorted values."""
    n = len(sorted_xs)
    if n == 0:
        return math.nan
    if n == 1:
        return float(sorted_xs[0])
    pos = max(0.0, min(1.0, q)) * (n - 1)
    lo = int(math.floor(pos))
    hi = min(n - 1, lo + 1)
    frac = pos - lo
    return float(sorted_xs[lo]) * (1.0 - frac) + float(sorted_xs[hi]) * frac


def summary_stats(xs: Iterable[float]) -> dict[str, float]:
    """Compute n, mean, sd, sem, median, q25, q75, p05, and p95 over finite entries."""
    vals = sorted(finite_vals(xs))
    n = len(vals)
    if n == 0:
        return {
            "n": 0.0,
            "mean": math.nan,
            "sd": math.nan,
            "sem": math.nan,
            "p05": math.nan,
            "q25": math.nan,
            "median": math.nan,
            "q75": math.nan,
            "p95": math.nan,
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


def append_summary_metrics(
    row: dict[str, object],
    prefix: str,
    xs: Iterable[float],
    stat_keys: Sequence[str] = ("mean", "sd", "sem", "median", "q25", "q75", "p05", "p95"),
) -> dict[str, float]:
    """Populate `row[f'{prefix}_{k}']` with summary statistics of `xs`."""
    st = summary_stats(xs)
    base = to_snake_case(prefix)
    for k in stat_keys:
        row[f"{base}_{k}"] = st[k]
    return st


def average_ranks(xs: Sequence[float], center: bool = True) -> list[float]:
    """Compute 1-based tie-averaged mid-ranks, optionally centered to zero mean."""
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
    if not center:
        return ranks
    mean_r = 0.5 * (n + 1.0)
    return [r - mean_r for r in ranks]


def mann_whitney_u(group_pos: Sequence[float], group_neg: Sequence[float]) -> tuple[float, float, float]:
    """
    Two-sided Mann-Whitney U test with tie-corrected normal approximation and
    Kerby (2014) rank-biserial correlation `r_rb in [-1, 1]`.
    Returns `(u_stat, r_rb, p_value)`.
    """
    a = finite_vals(group_pos)
    b = finite_vals(group_neg)
    n1, n0 = len(a), len(b)
    if n1 == 0 or n0 == 0:
        return math.nan, math.nan, 1.0
    pooled = a + b
    n = n1 + n0
    order = sorted(range(n), key=lambda i: pooled[i])
    ranks = [0.0] * n
    tie_term = 0.0
    i = 0
    while i < n:
        j = i
        vi = pooled[order[i]]
        while j + 1 < n and pooled[order[j + 1]] == vi:
            j += 1
        t_len = j - i + 1
        if t_len > 1:
            tie_term += float(t_len * t_len * t_len - t_len)
        mid = 0.5 * (i + j) + 1.0
        for k in range(i, j + 1):
            ranks[order[k]] = mid
        i = j + 1

    r1 = sum(ranks[:n1])
    u1 = r1 - 0.5 * n1 * (n1 + 1.0)
    r_rb = (2.0 * u1) / (n1 * n0) - 1.0

    mu_u = 0.5 * n1 * n0
    var_u = (n1 * n0 / 12.0) * ((n + 1.0) - tie_term / max(1.0, float(n * (n - 1))))
    if var_u <= 1e-15:
        return u1, r_rb, 1.0
    z = (abs(u1 - mu_u) - 0.5) / math.sqrt(var_u)
    p_val = 1.0 if z <= 0.0 else max(1e-300, math.erfc(z / math.sqrt(2.0)))
    return u1, r_rb, p_val


def rank_biserial(group_pos: Sequence[float], group_neg: Sequence[float]) -> float:
    """Return Mann-Whitney rank-biserial correlation r_rb in [-1, +1]."""
    return mann_whitney_u(group_pos, group_neg)[1]


def approx_two_sided_t_pvalue(t_abs: float, df: int) -> float:
    """Wallace (1959) normal approximation for two-sided Student t-distribution p-values."""
    if not math.isfinite(t_abs) or df <= 0 or t_abs <= 0.0:
        return 1.0
    z = math.sqrt(df * math.log1p((t_abs * t_abs) / df)) * (1.0 - 0.25 / max(df, 1))
    return max(1e-300, math.erfc(z / math.sqrt(2.0)))


def benjamini_hochberg(pvals: Sequence[float]) -> list[float]:
    """Benjamini-Hochberg step-up false discovery rate (FDR) q-values."""
    m = len(pvals)
    if m == 0:
        return []
    clean_p = [p if (math.isfinite(p) and 0.0 <= p <= 1.0) else 1.0 for p in pvals]
    order = sorted(range(m), key=lambda i: clean_p[i])
    qvals = [1.0] * m
    running_min = 1.0
    for rank_rev in range(m - 1, -1, -1):
        idx = order[rank_rev]
        rank_1 = rank_rev + 1
        q = min(1.0, clean_p[idx] * m / rank_1)
        running_min = min(running_min, q)
        qvals[idx] = running_min
    return qvals


def invert_spd_matrix(mat: list[list[float]], ridge: float = 1e-8) -> list[list[float]]:
    """Gauss-Jordan matrix inversion with partial pivoting and small diagonal ridge."""
    p = len(mat)
    aug = [
        [mat[r][c] + (ridge if r == c else 0.0) for c in range(p)]
        + [1.0 if r == c else 0.0 for c in range(p)]
        for r in range(p)
    ]
    for col in range(p):
        piv = max(range(col, p), key=lambda r: abs(aug[r][col]))
        if abs(aug[piv][col]) < 1e-15:
            raise ValueError(f"Singular Gram matrix at column {col}")
        if piv != col:
            aug[col], aug[piv] = aug[piv], aug[col]
        div = aug[col][col]
        row_c = aug[col]
        for k in range(col, 2 * p):
            row_c[k] /= div
        for r in range(p):
            if r == col:
                continue
            fac = aug[r][col]
            if fac == 0.0:
                continue
            row_r = aug[r]
            for k in range(col, 2 * p):
                row_r[k] -= fac * row_c[k]
    return [row[p:] for row in aug]


class PrccEngine:
    """
    Precomputes centered rank matrix R_X (N x P) and Gram inverse A^{-1} = (R_X^T R_X)^{-1}
    to evaluate exact Partial Rank Correlation Coefficients (Marino et al., 2008) via Schur complement:
        beta = A^{-1} (R_X^T r_y),  RSS = r_y^T r_y - b^T beta,
        PRCC_j = beta_j / sqrt(A^{-1}_{jj} * RSS + beta_j^2).
    """

    def __init__(self, x_rows: Sequence[Sequence[float]]) -> None:
        self.n = len(x_rows)
        self.p = len(x_rows[0]) if self.n > 0 else 0
        cols_ranked = [
            average_ranks([x_rows[i][j] for i in range(self.n)], center=True)
            for j in range(self.p)
        ]
        self.rx_cols = cols_ranked
        for j in range(self.p):
            ss = sum(v * v for v in cols_ranked[j])
            sc = math.sqrt(ss) if ss > 0 else 1.0
            cols_ranked[j] = [v / sc for v in cols_ranked[j]]
        gram = [[0.0] * self.p for _ in range(self.p)]
        for j in range(self.p):
            cj = cols_ranked[j]
            for k in range(j, self.p):
                ck = cols_ranked[k]
                s = sum(cj[i] * ck[i] for i in range(self.n))
                gram[j][k] = s
                gram[k][j] = s
        self.ainv = invert_spd_matrix(gram, ridge=1e-8)
        self.diag_ainv = [self.ainv[j][j] for j in range(self.p)]

    def compute(self, y: Sequence[float]) -> tuple[list[float], list[float], list[float], list[float]]:
        """Return `(prcc, t_stat, p_val, fdr_q)` across all P parameters."""
        if len(y) != self.n or self.n < 5:
            nan_v = [math.nan] * self.p
            return nan_v, nan_v, [1.0] * self.p, [1.0] * self.p

        ry_raw = average_ranks(y, center=True)
        ss_y = sum(v * v for v in ry_raw)
        if ss_y <= 1e-15:
            z = [0.0] * self.p
            return z, z, [1.0] * self.p, [1.0] * self.p
        inv_sy = 1.0 / math.sqrt(ss_y)
        ry = [v * inv_sy for v in ry_raw]

        b = [sum(self.rx_cols[j][i] * ry[i] for i in range(self.n)) for j in range(self.p)]

        if self.n <= self.p + 2:
            df = max(1, self.n - 2)
            prcc = [max(-0.999999, min(0.999999, bj)) for bj in b]
            tstats = [r * math.sqrt(df / max(1e-12, 1.0 - r * r)) for r in prcc]
            pvals = [approx_two_sided_t_pvalue(abs(t), df) for t in tstats]
            return prcc, tstats, pvals, benjamini_hochberg(pvals)

        beta = [sum(self.ainv[j][k] * b[k] for k in range(self.p)) for j in range(self.p)]
        rss = max(1e-12, 1.0 - sum(b[j] * beta[j] for j in range(self.p)))
        df = self.n - self.p - 1

        prcc = []
        tstats = []
        pvals = []
        for j in range(self.p):
            denom = math.sqrt(max(1e-18, self.diag_ainv[j] * rss + beta[j] * beta[j]))
            r = max(-0.999999, min(0.999999, beta[j] / denom))
            t = r * math.sqrt(df / max(1e-12, 1.0 - r * r))
            p = approx_two_sided_t_pvalue(abs(t), df)
            prcc.append(r)
            tstats.append(t)
            pvals.append(p)
        return prcc, tstats, pvals, benjamini_hochberg(pvals)


# --- 3D Mucosal Validation Scenario V1 Ensemble Gate Scoring ------------------

T3D_ENSEMBLE_GATES: tuple[tuple[str, float, float], ...] = (
    ("peak_v_time", 72.0, 148.0),
    ("p_infected_given_necroptosis", 0.80, 1.00),
    ("p_infected_given_apoptosis", 0.00, 0.60),
    ("permissiveness_classes", 37.50, 96.00),
    ("damp_inflamed_tissue", 72.30, 417.80),
    ("ifn_ii_onset_mucosa", 2.79, 4.53),
    ("neutrophil_tissue_density", 18.50, 178.00),
    ("macrophage_onset_after_insult", 4.00, 120.00),
    ("macrophage_peak_time", 19.20, 120.00),
    ("nk_onset_after_insult", 48.00, 120.00),
    ("nk_peak_time", 72.00, 144.00),
    ("immune_arrival_order", 1.00, 1.00),
)


def gate_log_miss_py(val: float, lo: float, hi: float, penalty: float = 5.0) -> float:
    """Compute log-fold benchmark miss outside [lo, hi]."""
    if not math.isfinite(val):
        return penalty
    if val < lo:
        return math.log(lo / max(val, 1e-12))
    if val > hi:
        return math.log(val / max(hi, 1e-12))
    return 0.0


def eval_ensemble_t3d_gates(seed_rows: Sequence[Mapping[str, object]]) -> dict[str, object]:
    """Evaluate all 12 quantitative Scenario V1 3D mucosal benchmarks on a multi-seed ensemble."""
    if not seed_rows:
        return {
            "ens_gates_pass": 0,
            "ens_gates_fail": 12,
            "ens_max_miss": 5.0,
            "ens_sum_miss": 60.0,
            "ens_worst_gate": "NO_SEEDS",
            "gate_values": {},
        }

    def fmean(col: str, positive_only: bool = False) -> float:
        vs = []
        for r in seed_rows:
            v = sfloat(get_val(r, col))
            if math.isfinite(v) and (not positive_only or v > 0.0):
                vs.append(v)
        return sum(vs) / len(vs) if vs else math.nan

    ni = sum(sint(get_val(r, "n_necro_inf")) for r in seed_rows)
    nt = sum(sint(get_val(r, "n_necroptosis")) for r in seed_rows)
    ai = sum(sint(get_val(r, "n_apo_inf")) for r in seed_rows)
    at = sum(sint(get_val(r, "n_apoptosis")) for r in seed_rows)

    p_nec = (ni / nt) if nt > 0 else math.nan
    p_apo = (ai / at) if at > 0 else 0.0

    neu_on = fmean("neu_onset_h")
    mac_on = fmean("mac_onset_h")
    nk_on = fmean("nk_onset_h")
    order_ok = (
        1.0
        if (
            math.isfinite(neu_on)
            and math.isfinite(mac_on)
            and math.isfinite(nk_on)
            and neu_on < mac_on
            and neu_on < nk_on
        )
        else 0.0
    )

    gvals: dict[str, float] = {
        "peak_v_time": fmean("v_mean_peak_t"),
        "p_infected_given_necroptosis": p_nec,
        "p_infected_given_apoptosis": p_apo,
        "permissiveness_classes": fmean("perm_low"),
        "damp_inflamed_tissue": fmean("peak_damp"),
        "ifn_ii_onset_mucosa": fmean("ifng_onset_d"),
        "neutrophil_tissue_density": fmean("neu_na_96"),
        "macrophage_onset_after_insult": mac_on,
        "macrophage_peak_time": fmean("mac_peak_h", positive_only=True),
        "nk_onset_after_insult": nk_on,
        "nk_peak_time": fmean("nk_peak_h", positive_only=True),
        "immune_arrival_order": order_ok,
    }

    n_pass = 0
    max_m = 0.0
    sum_m = 0.0
    worst = "NONE"
    for gid, glo, ghi in T3D_ENSEMBLE_GATES:
        gv = gvals[gid]
        if gid == "immune_arrival_order":
            ok = gv == 1.0
            m = 0.0 if ok else 1.0
        else:
            ok = math.isfinite(gv) and (glo <= gv <= ghi)
            m = 0.0 if ok else gate_log_miss_py(gv, glo, ghi, penalty=5.0)
        if ok:
            n_pass += 1
        sum_m += m
        if m > max_m:
            max_m = m
            worst = gid

    return {
        "ens_gates_pass": n_pass,
        "ens_gates_fail": len(T3D_ENSEMBLE_GATES) - n_pass,
        "ens_max_miss": max_m,
        "ens_sum_miss": sum_m,
        "ens_worst_gate": worst,
        "gate_values": gvals,
    }
