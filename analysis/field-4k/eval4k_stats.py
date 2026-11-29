#!/usr/bin/env python3
"""eval4k_stats.py (public port): the thesis's 4K field-evaluation statistics (Section "Recognition over the Field
of View: the Labelled 4K Recordings") recomputed from the published tables of data/field-4k-2026-10.

This file is the validated primary implementation with ONLY its input layer, its provenance texts and the rater's
name in one report line changed (PORT-NOTES.md lists every changed region). It covers analysis-plan sections 2-4,
5 (per-track pose at closest approach, bins, plan-bin migration), 6 (legibility and system logistic fits, binned
points, field-of-view bins) and 7 (Wilson, clip and track bootstraps, two-level ICC with a simulation test of the
estimator, Kish DEFF, sensitivity analyses, blind-audit kappa). The "spec N" comments below refer to that plan.

Run from the repository root (about 1 min):
    python -I analysis/field-4k/eval4k_stats.py
Outputs go to analysis/field-4k/out/ (git-ignored); analysis/field-4k/reference-output/ holds the published run.

Rules kept: every input is hashed before and after the run and must not change; outputs go only to out/; fixed
seeds; assertions instead of fallbacks; every output is listed with its sha256, the inputs' sha256 and this code's
sha256 in PROVENANCE.json (JSON and Markdown outputs also embed them); figures and thesis-facing tables carry no
plate strings.
"""
from __future__ import annotations

import collections
import csv
import datetime as dt
import gzip
import hashlib
import json
import math
import os
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, special

# --------------------------------------------------------------------------------------------------------- paths
# PORT: repository-relative inputs (public tables, telemetry, lens calibration) instead of the private catalog
HERE = Path(__file__).resolve().parent
assert HERE.name == "field-4k" and HERE.parent.name == "analysis", f"run in place (analysis/field-4k), not {HERE}"
REPO = HERE.parent.parent
OUT = HERE / "out"
TABLES = OUT / "tables"
FIGS = OUT / "figures"
DATA = REPO / "data" / "field-4k-2026-10"
CAL = REPO / "calibration"
INP = {
    "cards_csv": DATA / "cards.csv",
    "labels_csv": DATA / "labels.csv",
    "blind_audit_csv": DATA / "blind_audit.csv",
    "tracks_csv": DATA / "tracks.csv",
    "candidates_csv": DATA / "candidates.csv",
    "sightings_csv": DATA / "sightings.csv",
    "clips_csv": DATA / "clips.csv",
    "provenance_json": DATA / "sightings_provenance.json",
    "telemetry_jsonl_gz": DATA / "telemetry" / "clip.jsonl.gz",
    "clip_tracks_json": DATA / "telemetry" / "clip_tracks.json",
    "run_json": DATA / "telemetry" / "run.json",
    "camera_model_py": CAL / "python" / "camera_model.py",
    "calib_json": CAL / "data" / "n4pro_scaramuzza_96img.json",
    "rp_common_py": HERE / "rp_common.py",
    "read_rules_py": REPO / "analysis" / "read_rules.py",
    "read_rules_yml": REPO / "analysis" / "config" / "read_rules.yml",
}
# sha256 of the validated private implementation that produced the thesis numbers (this file is its port)
PORT_OF_CODE_SHA256 = "d5057cb25fed816bacb57c4a34c878a582db55e66b9466dcd39c1736c88e5b9a"


def rel(p: Path) -> str:
    """Repository-relative POSIX path (provenance records no absolute local path)."""
    return Path(p).resolve().relative_to(REPO.resolve()).as_posix()

# ------------------------------------------------------------------------------------------------------ constants
SEED = 20261124
B_MAIN = 10_000          # spec 7: every bootstrap B = 10,000 unless stated
B_LOGIT = 2_000          # spec 6: logistic-fit bootstraps B = 2000
MIN_CLIPS = 10           # spec 7: a cell with < 10 clips gets Wilson only + flag few_clusters
MIN_TRACKS = 10          # thesis rule 4: cells with < 10 tracks: counts + Wilson, per-sighting rates not interpreted
GEOM_TOL = 1e-3          # spec 5: CSV vs recomputed geometry
ROUNDTRIP_TOL = 1e-6     # spec 5: raw px -> ray -> rectified -> ray -> raw px
PLATE_W = 0.3048
RANGE_EDGES = [(0, 5, "0-5"), (5, 10, "5-10"), (10, 15, "10-15"), (15, 20, "15-20"), (20, math.inf, "20+")]
THETA_EDGES = [(0, 10, "0-10"), (10, 20, "10-20"), (20, 30, "20-30"), (30, 40, "30-40"), (40, math.inf, "40+")]
WIDTH_EDGES = [(0, 40, "<40"), (40, 50, "40-50"), (50, 60, "50-60"), (60, 80, "60-80"), (80, 120, "80-120"),
               (120, math.inf, "120+")]
PLAN_BINS = ["0-5 m", "5-10 m", "10-15 m", "15-20 m", "20-30 m", ">=30 m"]
CATS = ["readable", "elsewhere", "partial", "cannot_read", "not_a_plate", "mixed"]
LEG_CATS = ("readable", "partial", "cannot_read")  # spec 6: legibility population
TIMELAPSE_NUMS = {"00021", "00022", "00026"}
CLIP_00022 = "20261011_142445_00022_T_A.MP4"
TRUTH_VERDICTS = ("top1_correct", "other_candidate", "typed_truth")
# look-alike character pairs (unordered) used to label substitutions in the error anatomy; documented in the report
LOOKALIKE = [("0", "D"), ("0", "O"), ("0", "Q"), ("0", "U"), ("D", "O"), ("8", "B"), ("1", "I"), ("1", "L"),
             ("1", "7"), ("1", "T"), ("7", "T"), ("5", "S"), ("2", "Z"), ("6", "G"), ("C", "G"), ("U", "V"),
             ("M", "N"), ("H", "N"), ("H", "M"), ("E", "F"), ("P", "R"), ("K", "X"), ("3", "8"), ("4", "A"),
             ("Y", "V"), ("W", "M"), ("B", "E"), ("6", "8"), ("9", "8"), ("0", "8")]
LOOKALIKE_SET = {frozenset(p) for p in LOOKALIKE}
# the five pairs the spec names (4.8); the extended list above is this script's own choice and is reported beside it
LOOKALIKE_CORE = [("0", "D"), ("8", "B"), ("1", "I"), ("5", "S"), ("2", "Z")]
LOOKALIKE_CORE_SET = {frozenset(p) for p in LOOKALIKE_CORE}
assert LOOKALIKE_CORE_SET <= LOOKALIKE_SET
MIN_TRACKS_AT_OR_ABOVE = 10  # a fitted width is converted to an on-axis range only with >= 10 tracks at or above it
# coverage simulation of the interval methods on the set's real cluster sizes (fix of review 2026-11-24)
COV_NSIM = 500
COV_B = 1000
LANDIS_KOCH = [(-math.inf, 0.0, "poor"), (0.0, 0.20, "slight"), (0.20, 0.40, "fair"), (0.40, 0.60, "moderate"),
               (0.60, 0.80, "substantial"), (0.80, math.inf, "almost perfect")]

AMBIGUITIES = [
    "headline.json must have exactly the spec-8 keys, yet every output must record input and code sha256: headline.json "
    "holds only the spec keys; PROVENANCE.json lists every output's sha256 with all input sha256 and the code sha256; "
    "stats_full.json, STATS-RESULTS.md and the PNG metadata embed them too; CSVs rely on PROVENANCE.json.",
    "Denominators of alert_hit, review_vote_rate and module_consensus_rate: all readable tracks (as cmd_stats; no "
    "accepted read = miss); the /K versions are in stats_full.json (alert_hit_over_K, module_consensus_over_K).",
    "module_consensus: correct only if the chosen card's thesis_outcome is 'read' AND thesis_consensus equals the truth "
    "(a 'partial' outcome is not a module read); card = member with most accepted reads (tie lowest V number) as the "
    "spec says, which differs from cmd_stats (best among members whose outcome is 'read'); the string-equal-any-outcome "
    "variant is in track_pose_extra.csv.",
    "Consensus ties (45 readable tracks) are failures per spec; in the error anatomy they are counted separately (no "
    "consensus string to dissect); a SUPPLEMENTARY A_trk with ties broken by summed score is reported, never headline.",
    "track_outcomes.consensus_correct is blank for readable tracks with no accepted read (not in K); endtoend_correct "
    "is 0 for them; truth-dependent columns are blank for non-readable tracks.",
    "width_bin uses the track's maximum box width over all its sightings (w_max_px, the regressor of spec 6), not the "
    "width at closest approach (w_close_px, in track_pose_extra.csv).",
    "el_close_deg is the camera-frame elevation el_deg_cam; the level-frame elevation is el_level_close_deg (extra file); "
    "X/Y/Z are the CSV's level-frame values.",
    "Closest approach uses the CSV's D_box_m (3 decimals); ties -> earliest frame, then uid; it is taken over all member "
    "cards' sightings of a merged track. It is the closest OBSERVED sighting; when it is the track's first or last "
    "frame (close_at_first_frame / close_at_last_frame in track_pose_extra.csv) the true closest approach was cut off.",
    "The 20+ m range bin and 40+ deg field-angle bin are open-ended; bins are half-open [lo, hi).",
    "ICC (a) clusters = the K readable tracks with >= 1 accepted sighting; ICC (b) consensus indicator over all readable "
    "tracks with no read = 0 (headline; the K-only version is in stats_full); readable-by-eye indicator over "
    "readable/partial/cannot_read tracks. deff/neff_track_in_clip use the headline consensus ICC with N = n_readable.",
    "Clip bootstrap resamples only the clips that hold the cell's denominator tracks; cells with < 10 such clips get "
    "null clip intervals + few_clusters (Wilson kept); the same rule is applied to per-sighting clip intervals; track "
    "bootstraps are always computed (>= 2 tracks) and flagged few_tracks below 10.",
    "Every interval starts a fresh numpy.random.default_rng(20261124) (reproducible regardless of order; intervals that "
    "resample the same clip set therefore share draws).",
    "Percentile intervals use numpy's default linear interpolation; logistic width intervals use the inverted-CDF order "
    "statistic so that +inf replicates (curve never reaching 50/90 %) are kept rather than dropped.",
    "Logistic populations: legibility = readable/partial/cannot_read tracks (y = readable); system = readable tracks "
    "(y = end-to-end consensus correct, no read = 0). Only the fits on log(w_max) are made (spec); versus D_close only "
    "binned points are given. Non-converged bootstrap fits would be counted and excluded (0 occurred).",
    "Blind audit categories: a blind string with '?' = partial, without = full; final = the card's own verdict (card "
    "level, not track level; mixed <-> two vehicles); no card has a truth only via truth_from. Kappa replicates with "
    "pe = 1 would be excluded and counted (0 occurred).",
    "human_readable_share = readable / (readable + partial + cannot_read) tracks of the cell.",
    "plan_bin = vehicles.range_bin of the member card with the smallest range_m (tie lowest V number).",
    "Sensitivity (iii) equals the full set: the geometry has no sighting beyond 59.47 deg. In each sensitivity subset "
    "the blind kappa uses the blind cards of the kept tracks.",
    "Field-of-view bins: raw 320x270 px cells (12x8 grid of the 3840x2160 frame, edge-based box centres); rectified "
    "400x400 px cells aligned on the distortion centre; population = accepted sightings of readable tracks; greyed if "
    "< 30 sightings or < 5 tracks.",
    "Error anatomy: Levenshtein alignment truth -> consensus with a fixed backtrace preference (diagonal, deletion, "
    "insertion); the look-alike pair list is this script's choice (listed in the report) and the pattern counts are "
    "also given with only the spec's five core pairs; the truth's rank among the distinct accepted reads is 1 + the "
    "number of reads with a strictly larger count (rank 1 occurs only in ties: truth tied for first, lost to the tie "
    "rule, reported separately from the non-tie vote losses).",
    "Intervals beyond the spec (review fix): Kish-adjusted Wilson on n_eff (plug-in ICC of the cell) for track "
    "proportions; a clip or track bootstrap of a cell with k = 0 or k = n is reported as degenerate (null) rather than "
    "as the collapsed point interval; cells with K < 10 report per-sighting rates and CER as counts only.",
    "Geometry check covers all 45,081 rows (not a sample), recomputed from the full-precision DB boxes with the "
    "provenance's k_w, k_h and per-date pitch; cx_px/cy_px are written with 2 decimals so they are checked to 0.0051 px.",
    "String comparisons are exact (no O->0 folding as in cmd_stats' secondary column); 2 readable truths contain the "
    "letter O, which LPRNet cannot output.",
]

LOG = []


def log(msg: str):
    LOG.append(msg)
    print(msg, flush=True)


# -------------------------------------------------------------------------------------------------------- helpers
def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def vnum(v: str) -> int:
    m = re.fullmatch(r"V(\d+)", v)
    assert m, v
    return int(m.group(1))


def lev(a: str, b: str) -> int:
    if a == b:
        return 0
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        cur = [i]
        for j, cb in enumerate(b, 1):
            cur.append(min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (ca != cb)))
        prev = cur
    return prev[-1]


def align_ops(truth: str, read: str) -> list[tuple]:
    """Levenshtein alignment truth -> read with a deterministic backtrace (diagonal first, then deletion, then
    insertion). Returns ops: ('M', t, r, i) match, ('S', t, r, i) substitution, ('D', t, None, i) truth char i
    missing from the read, ('I', None, r, i) extra read char before truth position i."""
    n, m = len(truth), len(read)
    D = np.zeros((n + 1, m + 1), dtype=int)
    D[:, 0] = np.arange(n + 1)
    D[0, :] = np.arange(m + 1)
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            D[i, j] = min(D[i - 1, j] + 1, D[i, j - 1] + 1, D[i - 1, j - 1] + (truth[i - 1] != read[j - 1]))
    i, j, ops = n, m, []
    while i > 0 or j > 0:
        if i > 0 and j > 0 and D[i, j] == D[i - 1, j - 1] + (truth[i - 1] != read[j - 1]):
            ops.append(("M" if truth[i - 1] == read[j - 1] else "S", truth[i - 1], read[j - 1], i - 1))
            i, j = i - 1, j - 1
        elif i > 0 and D[i, j] == D[i - 1, j] + 1:
            ops.append(("D", truth[i - 1], None, i - 1))
            i -= 1
        else:
            assert j > 0 and D[i, j] == D[i, j - 1] + 1
            ops.append(("I", None, read[j - 1], i))
            j -= 1
    ops.reverse()
    assert sum(o[0] != "M" for o in ops) == lev(truth, read)
    return ops


def wilson(k: int, n: int, z: float = 1.96):
    """Thesis Eq. model-wilson."""
    if n == 0:
        return None
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return [max(0.0, c - h), min(1.0, c + h)]


def frac(k, n):
    return (k / n) if n else None


def pct_interval(vals: np.ndarray):
    vals = np.asarray(vals, dtype=float)
    fin = vals[np.isfinite(vals)]
    assert fin.size > 0, "bootstrap produced no finite replicate"
    return [float(np.percentile(fin, 2.5)), float(np.percentile(fin, 97.5))], int(vals.size - fin.size)


def pct_interval_inf(vals: np.ndarray):
    """2.5/97.5 % order statistics (numpy 'inverted_cdf') of replicates that may be +inf (a width never reached);
    NaN (non-converged fits) are excluded and counted. Returns ([lo, hi], n_excluded); hi may be +inf."""
    vals = np.asarray(vals, dtype=float)
    keep = ~np.isnan(vals)
    v = vals[keep]
    assert v.size > 0
    lo, hi = np.percentile(v, [2.5, 97.5], method="inverted_cdf")
    return [float(lo), float(hi)], int((~keep).sum())


def cluster_boot_ratio(num: np.ndarray, den: np.ndarray, B: int = B_MAIN, seed: int = SEED):
    """Percentile bootstrap of sum(num)/sum(den) resampling clusters with replacement (all their units kept).
    Clusters are the entries of num/den; only clusters with den > 0 belong to the cell. Fresh rng(seed) per call."""
    num = np.asarray(num, dtype=float)
    den = np.asarray(den, dtype=float)
    keep = den > 0
    num, den = num[keep], den[keep]
    k = num.size
    assert k >= 1
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, k, size=(B, k))
    r = num[idx].sum(1) / den[idx].sum(1)
    ci, nnan = pct_interval(r)
    assert nnan == 0
    return ci, k


def kish_wilson(num: np.ndarray, den: np.ndarray, z: float = 1.96):
    """Kish-adjusted Wilson interval for a clustered proportion: the Wilson interval (thesis Eq. model-wilson) on the
    effective sample size n_eff = n / DEFF, DEFF = 1 + (m_w - 1) max(0, rho_hat), rho_hat = the one-way ANOVA ICC of
    the indicator over the clusters (num/den = successes/units per cluster). Returns (interval, details) or
    (None, reason) when it is undefined (< 2 clusters, k = 0 or k = n)."""
    num = np.asarray(num, float)
    den = np.asarray(den, float)
    keep = den > 0
    num, den = num[keep], den[keep]
    k_, n_ = float(num.sum()), float(den.sum())
    if num.size < 2 or n_ <= num.size:
        return None, "fewer than 2 clusters"
    if k_ == 0 or k_ == n_:
        return None, "k = 0 or k = n"
    rho, _ = icc_anova(den, num)
    rho = float(rho)
    assert np.isfinite(rho), "ICC undefined in kish_wilson"
    mw = float((den * den).sum() / n_)
    deff = 1 + (mw - 1) * max(0.0, rho)
    ne = n_ / deff
    p = k_ / n_
    dn = 1 + z * z / ne
    c = (p + z * z / (2 * ne)) / dn
    h = z * math.sqrt(p * (1 - p) / ne + z * z / (4 * ne * ne)) / dn
    return [max(0.0, c - h), min(1.0, c + h)], {"rho": rho, "deff": deff, "n_eff": ne}


def bin_of(x, edges):
    if x is None or not np.isfinite(x):
        return None
    for lo, hi, lab in edges:
        if lo <= x < hi:
            return lab
    raise AssertionError(f"value {x} outside bins")


def icc_anova(m: np.ndarray, y: np.ndarray):
    """One-way random-effects ANOVA ICC for binary data with unequal cluster sizes (Donner 1986; Ridout, Demetrio &
    Firth 1999). m: cluster sizes (..., k); y: successes per cluster (..., k). Vectorised over leading axes.
    n0 = (N - sum m_i^2 / N) / (k - 1); rho = (MSB - MSW) / (MSB + (n0 - 1) MSW)."""
    m = np.asarray(m, dtype=float)
    y = np.asarray(y, dtype=float)
    k = m.shape[-1]
    N = m.sum(-1)
    Y = y.sum(-1)
    ssb = (y * y / m).sum(-1) - Y * Y / N
    ssw = (y - y * y / m).sum(-1)
    msb = ssb / (k - 1)
    msw = ssw / (N - k)
    n0 = (N - (m * m).sum(-1) / N) / (k - 1)
    with np.errstate(invalid="ignore", divide="ignore"):
        rho = (msb - msw) / (msb + (n0 - 1) * msw)
    return rho, {"k": k, "N": N, "MSB": msb, "MSW": msw, "n0": n0}


def icc_with_boot(m, y, B: int = B_MAIN, seed: int = SEED):
    m = np.asarray(m, dtype=float)
    y = np.asarray(y, dtype=float)
    assert m.size == y.size and np.all(m >= 1) and np.all((y >= 0) & (y <= m))
    rho, parts = icc_anova(m, y)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, m.size, size=(B, m.size))
    rb, _ = icc_anova(m[idx], y[idx])
    ci, nnan = pct_interval(rb)
    mw = float((m * m).sum() / m.sum())
    deff = 1 + (mw - 1) * max(0.0, float(rho))
    # DEFF and n_eff implied by the ends of rho's bootstrap interval (rho truncated at 0): the point DEFF is only as
    # well determined as rho itself
    deff_rng = [1 + (mw - 1) * max(0.0, ci[0]), 1 + (mw - 1) * max(0.0, ci[1])]
    return {"rho": float(rho), "boot95": ci, "boot_nonfinite": nnan, "k_clusters": int(m.size),
            "N_units": int(m.sum()), "p": float(y.sum() / m.sum()), "MSB": float(parts["MSB"]),
            "MSW": float(parts["MSW"]), "n0": float(parts["n0"]), "m_w": mw, "deff_kish": deff,
            "rho_used_in_deff": max(0.0, float(rho)), "n_eff": float(m.sum() / deff),
            "rho_boot95_includes_0": bool(ci[0] <= 0.0 <= ci[1]),
            "deff_range_from_rho_boot95": deff_rng,
            "n_eff_range_from_rho_boot95": [float(m.sum() / deff_rng[1]), float(m.sum() / deff_rng[0])]}


def icc_simulation_test():
    """Unit test of icc_anova on beta-binomial clusters with known rho (spec 7), before it is used."""
    out = []
    rng = np.random.default_rng(SEED)
    configs = [("40 clusters, clip-like sizes 1-60", lambda r: r.integers(1, 61, size=40)),
               ("300 clusters, track-like sizes 1-200", lambda r: r.integers(1, 201, size=300))]
    for name, sizer in configs:
        for rho in (0.0, 0.05, 0.2):
            for p in (0.3, 0.7):
                est = []
                nsim = 2000
                for _ in range(nsim):
                    m = sizer(rng)
                    if rho == 0.0:
                        pi = np.full(m.size, p)
                    else:
                        a = p * (1 - rho) / rho
                        b = (1 - p) * (1 - rho) / rho
                        pi = rng.beta(a, b, size=m.size)
                    y = rng.binomial(m, pi)
                    r, _ = icc_anova(m, y)
                    est.append(float(r))
                est = np.array(est)
                assert np.all(np.isfinite(est))
                mean, se = float(est.mean()), float(est.std(ddof=1) / math.sqrt(nsim))
                bias = mean - rho
                # the ANOVA estimator is nearly unbiased; small-k bias is O(1/k): allow 0.02 absolute
                tol = 0.02 if "40 clusters" in name else 0.006
                ok = abs(bias) < tol
                out.append({"config": name, "rho_true": rho, "p": p, "n_sim": nsim, "mean_hat": mean,
                            "sd_hat": float(est.std(ddof=1)), "se_mean": se, "bias": bias, "tol": tol, "pass": ok})
                assert ok, f"ICC estimator test failed: {name} rho={rho} p={p}: mean {mean:.4f} (bias {bias:.4f})"
    return out


def interval_coverage_test(patterns: dict):
    """Coverage of the reported interval methods on the set's REAL cluster sizes (review fix 2026-11-24).
    patterns: name -> cluster sizes. For beta-binomial clusters with known rho and p: bias / median of the ANOVA rho
    estimator, coverage of p by the cluster (clip) percentile bootstrap, by Wilson over units (tracks treated as
    independent) and by the Kish-adjusted Wilson on n_eff (plug-in rho); coverage of rho by its cluster bootstrap;
    mean bootstrap variance of p-hat over its true (simulated) variance. COV_NSIM data sets x COV_B resamples per row;
    Monte Carlo SE of a coverage near 0.93 is about 0.011. Asserts the estimator's bias on these sizes and that the
    Kish-adjusted Wilson (promoted in the report) covers at least 0.90 in every row."""
    out = []
    rng = np.random.default_rng(SEED)
    for name, sizes in patterns.items():
        m = np.asarray(sizes, dtype=float)
        k = m.size
        N = float(m.sum())
        mw = float((m * m).sum() / N)
        for rho in (0.0, 0.03, 0.05, 0.2):
            for p in (0.5, 0.67):
                est, cov_boot, cov_wil, cov_kw, cov_icc, phat, bvar = [], 0, 0, 0, 0, [], []
                for _ in range(COV_NSIM):
                    if rho == 0.0:
                        pi = np.full(k, p)
                    else:
                        pi = rng.beta(p * (1 - rho) / rho, (1 - p) * (1 - rho) / rho, size=k)
                    y = rng.binomial(m.astype(np.int64), pi).astype(float)
                    r_, _ = icc_anova(m, y)
                    est.append(float(r_))
                    ph = y.sum() / N
                    phat.append(ph)
                    idx = rng.integers(0, k, size=(COV_B, k))
                    rb = y[idx].sum(1) / m[idx].sum(1)
                    bvar.append(float(rb.var(ddof=1)))
                    lo, hi = np.percentile(rb, [2.5, 97.5])
                    cov_boot += lo <= p <= hi
                    wl = wilson(y.sum(), N)
                    cov_wil += wl[0] <= p <= wl[1]
                    kw, _ = kish_wilson(y, m)
                    if kw is None:  # k = 0 or k = n in a simulated data set: count as covered only if p is in Wilson
                        kw = wl
                    cov_kw += kw[0] <= p <= kw[1]
                    ri, _ = icc_anova(m[idx], y[idx])
                    ri = ri[np.isfinite(ri)]
                    lo, hi = np.percentile(ri, [2.5, 97.5])
                    cov_icc += lo <= rho <= hi
                est = np.array(est)
                assert np.all(np.isfinite(est))
                true_var = float(np.var(phat, ddof=1))
                row = {"pattern": name, "k_clusters": k, "N_units": int(N), "max_size": int(m.max()), "m_w": mw,
                       "rho_true": rho, "p": p, "n_sim": COV_NSIM, "B": COV_B,
                       "mean_rho_hat": float(est.mean()), "median_rho_hat": float(np.median(est)),
                       "bias": float(est.mean() - rho), "sd_rho_hat": float(est.std(ddof=1)),
                       "cov_p_clipboot": cov_boot / COV_NSIM, "cov_p_wilson_indep": cov_wil / COV_NSIM,
                       "cov_p_kish_wilson": cov_kw / COV_NSIM, "cov_rho_clusterboot": cov_icc / COV_NSIM,
                       "boot_var_over_true_var": float(np.mean(bvar) / true_var) if true_var > 0 else None}
                # the estimator itself must be close to unbiased on the real sizes (MC SE of the mean <= 0.003 here)
                tol = 0.02 if k < 100 else 0.01
                row["bias_tol"] = tol
                row["bias_pass"] = abs(row["bias"]) < tol
                assert row["bias_pass"], f"ICC bias on real sizes: {name} rho={rho} p={p} bias {row['bias']:.4f}"
                if name.startswith("clips"):  # the Kish-adjusted Wilson is reported for clip-clustered proportions only
                    assert row["cov_p_kish_wilson"] >= 0.90, f"Kish-adjusted Wilson coverage {row}"
                out.append(row)
    return out


def kappa(a: np.ndarray, b: np.ndarray, ncat: int):
    """Cohen's kappa, vectorised over leading axes (codes 0..ncat-1)."""
    po = (a == b).mean(-1)
    pe = np.zeros_like(po, dtype=float)
    for c in range(ncat):
        pe = pe + (a == c).mean(-1) * (b == c).mean(-1)
    with np.errstate(invalid="ignore", divide="ignore"):
        return (po - pe) / (1 - pe), po, pe


def landis_koch(k: float) -> str:
    """Landis & Koch (1977): < 0 poor, 0-0.20 slight, 0.21-0.40 fair, 0.41-0.60 moderate, 0.61-0.80 substantial,
    0.81-1 almost perfect (upper bounds inclusive)."""
    assert np.isfinite(k)
    if k < 0:
        return "poor"
    for lo, hi, lab in LANDIS_KOCH[1:]:
        if k <= hi:
            return lab
    raise AssertionError(k)


# ---------------------------------------------------------------------------------------------- logistic (spec 6)
X_REF = math.log(60.0)


def _nll(beta, x, y):
    z = beta[0] + beta[1] * x
    f = float(np.sum(np.logaddexp(0.0, z) - y * z))
    p = special.expit(z)
    g = np.array([np.sum(p - y), np.sum((p - y) * x)])
    return f, g


def _hess(beta, x, y):
    p = special.expit(beta[0] + beta[1] * x)
    w = p * (1 - p)
    return np.array([[w.sum(), (w * x).sum()], [(w * x).sum(), (w * x * x).sum()]])


def fit_logistic(w: np.ndarray, y: np.ndarray):
    """ML logistic regression of y on log(w) (centred at log 60 px). Returns dict or None if it did not converge
    (e.g. complete separation in a bootstrap replicate: counted and reported, never silently replaced)."""
    x = np.log(np.asarray(w, dtype=float)) - X_REF
    y = np.asarray(y, dtype=float)
    if y.min() == y.max():
        return None
    pbar = min(max(y.mean(), 1e-3), 1 - 1e-3)
    res = optimize.minimize(_nll, x0=np.array([math.log(pbar / (1 - pbar)), 0.0]), args=(x, y), jac=True,
                            hess=_hess, method="trust-exact", options={"gtol": 1e-9, "maxiter": 200})
    g = _nll(res.x, x, y)[1]
    # convergence = the score (gradient) is zero to numerical precision; trust-exact may report "bad approximation"
    # once it is already there (gtol below round-off), so res.success alone is not the criterion
    if not np.all(np.isfinite(res.x)) or np.max(np.abs(g)) > 1e-6 * max(1.0, y.size) or abs(res.x[1]) > 40:
        return None
    b0, b1 = float(res.x[0]), float(res.x[1])
    out = {"b0_at_log60": b0, "b1_per_log_px": b1, "nll": float(res.fun), "n": int(y.size), "k": int(y.sum())}
    # widths at P = 0.5 / 0.9; +inf when the curve never reaches that level within float range (b1 <= 0 or a nearly
    # flat bootstrap replicate): kept as +inf (not dropped) so the percentile interval stays honest
    with np.errstate(over="ignore"):
        out["w50_px"] = float(np.exp(X_REF + (0.0 - b0) / b1)) if b1 > 0 else math.inf
        out["w90_px"] = float(np.exp(X_REF + (math.log(9.0) - b0) / b1)) if b1 > 0 else math.inf
    cov = np.linalg.inv(_hess(res.x, x, y))
    out["se_b0"], out["se_b1"] = float(math.sqrt(cov[0, 0])), float(math.sqrt(cov[1, 1]))
    return out


def logistic_with_clipboot(w, y, clip, B: int = B_LOGIT, seed: int = SEED):
    w, y, clip = np.asarray(w, float), np.asarray(y, float), np.asarray(clip)
    fit = fit_logistic(w, y)
    assert fit is not None, "full-sample logistic fit did not converge"
    clips = sorted(set(clip.tolist()))
    groups = [np.nonzero(clip == c)[0] for c in clips]
    rng = np.random.default_rng(seed)
    w50, w90, b1, fails = [], [], [], 0
    for _ in range(B):
        pick = rng.integers(0, len(groups), size=len(groups))
        ii = np.concatenate([groups[g] for g in pick])
        f = fit_logistic(w[ii], y[ii])
        if f is None:
            fails += 1
            w50.append(np.nan)
            w90.append(np.nan)
            b1.append(np.nan)
            continue
        w50.append(f["w50_px"])
        w90.append(f["w90_px"])
        b1.append(f["b1_per_log_px"])
    assert fails <= 0.01 * B, f"{fails} of {B} logistic bootstrap fits did not converge"
    fit["w50_clipboot95"], n1 = pct_interval_inf(np.array(w50))
    fit["w90_clipboot95"], n2 = pct_interval_inf(np.array(w90))
    fit["b1_clipboot95"], _ = pct_interval(np.array(b1))
    b1a = np.array(b1)
    fit["b1_boot_n_le0"] = int(np.sum(b1a[np.isfinite(b1a)] <= 0))
    fit["b1_clipboot95_includes_0"] = bool(fit["b1_clipboot95"][0] <= 0.0 <= fit["b1_clipboot95"][1])
    fit["boot_B"], fit["boot_nonconverged"] = B, fails
    fit["boot_n_inf_w50"] = int(np.sum(np.isinf(np.array(w50))))
    fit["boot_n_inf_w90"] = int(np.sum(np.isinf(np.array(w90))))
    fit["n_clips"] = len(clips)
    return fit


# ======================================================================================= public-table loader (PORT)
def load_public_tables():
    """PORT: rebuild from the published files the in-memory structures that the validated implementation read from
    the label database (tables vehicles, verdicts, candidates, sightings, clips, runs) and from the review page's
    embedded JSON (rbin, clip, plan per card). Public column names are mapped back to the database names, so that
    main() below runs the validated code unchanged. The full-precision boxes and reader scores of every sighting come
    from the module's telemetry (the label database holds the same values; sightings.csv rounds the boxes to
    0.01 px and the scores to 1e-4). Returns (V, verd, cand, S, clips_tab, runs, page_rows, telemetry_sha256)."""
    def table(name):
        with open(INP[name], encoding="utf-8", newline="") as fh:
            return list(csv.DictReader(fh))

    def none_if_empty(x):  # the database stores NULL where the CSV export wrote an empty field
        return x if x != "" else None

    prov_pub = json.loads(INP["provenance_json"].read_text(encoding="utf-8"))
    ct = json.loads(INP["clip_tracks_json"].read_text(encoding="utf-8"))
    run_pub = json.loads(INP["run_json"].read_text(encoding="utf-8"))

    # telemetry: one 'p' record per plate sighting; its decompressed sha256 is the one the geometry was built from
    tel, h = {}, hashlib.sha256()
    with gzip.open(INP["telemetry_jsonl_gz"], "rb") as fh:
        for line in fh:
            h.update(line)
            if line.startswith(b'{"t": "p"'):
                o = json.loads(line)
                k = (o["src"], o["uid"])
                assert k not in tel, f"duplicate telemetry sighting {k}"
                tel[k] = o
    tel_sha = h.hexdigest()
    assert tel_sha == prov_pub["telemetry_sha256"] == ct["telemetry_sha256"], "telemetry is not the one of the run"

    # clips (database table clips: the 40 clips with at least one card)
    clips_pub = table("clips_csv")
    assert len(clips_pub) == 41
    size = {c["file_name"]: (int(c["width"]), int(c["height"])) for c in clips_pub}
    clips_tab = {c["clip_id"]: {"clip_id": c["clip_id"], "src": c["file_name"]} for c in clips_pub
                 if c["in_label_set"] == "1"}

    # verdicts: labels.csv + the blind readings of blind_audit.csv
    labels = table("labels_csv")
    blind = {r["vehicle_id"]: r for r in table("blind_audit_csv")}
    verd = {}
    for r in labels:
        vid = r["vehicle_id"]
        verd[vid] = {"vehicle_id": vid, "verdict": r["verdict"], "truth": none_if_empty(r["truth"]),
                     "same_vehicle_as": none_if_empty(r["same_vehicle_as"]),
                     # not published: empty for every card of the label database (no truth is known only from
                     # another card, so the category 'elsewhere' cannot occur; tracks.csv is checked below)
                     "truth_from": None,
                     "blind_read": none_if_empty(blind[vid]["blind_read"]) if vid in blind else None}
    for vid, b in blind.items():  # blind_audit.csv repeats the review result: it must equal labels.csv
        assert b["review_verdict"] == verd[vid]["verdict"] and none_if_empty(b["review_truth"]) == verd[vid]["truth"]

    # vehicles: cards.csv (database names restored; see PORT-NOTES.md for the column map)
    V = {}
    for r in table("cards_csv"):
        vid = r["vehicle_id"]
        sw, sh = size[r["file_name"]]
        V[vid] = {"vehicle_id": vid, "clip_id": r["clip_id"], "src": r["file_name"],
                  # status is not published; every card with a label row is a review card of the database
                  "status": "review" if vid in verd else None,
                  "src_w": sw, "src_h": sh, "proc_w": int(run_pub["proc_w"]),
                  "n_accepted": int(r["n_accepted"]), "w_max": float(r["w_max_px"]),
                  "range_m": float(r["plan_range_m"]), "range_bin": r["plan_range_bin"],
                  "thesis_outcome": r["module_outcome"], "thesis_consensus": r["module_consensus"],
                  "pos_vote": r["position_vote"], "top1": r["top1_read"], "blind": int(r["blind_audit"])}
    assert set(blind) == {v for v in V if V[v]["blind"] == 1}, "blind_audit.csv != cards.csv blind_audit"
    # review page rows: only rbin, clip and plan[0] (the plan stratum) are read below
    page_rows = [{"id": r["vehicle_id"], "rbin": r["plan_range_bin"], "clip": r["file_name"],
                  "plan": [r["plan_stratum"]]} for r in table("cards_csv")]

    # candidates (only text and acc_rank_score are read below)
    cand = collections.defaultdict(list)
    for r in table("candidates_csv"):
        cand[r["vehicle_id"]].append({"vehicle_id": r["vehicle_id"], "rank": int(r["rank"]), "text": r["text"],
                                      "acc_rank_score": float(r["acc_rank_score"])})

    # sightings: keys and accepted flag from sightings.csv; box, read and score at full precision from the telemetry
    sys.path.insert(0, str(REPO / "analysis"))
    import read_rules  # noqa: E402  (the public read rule: used only to check the accepted flags)
    read_cfg = ct["config"]["read"]
    S = []
    for r in table("sightings_csv"):
        o = tel[(r["src"], int(r["uid"]))]
        assert o["frame"] == int(r["frame"]) and o["track"] == int(r["track"]) and o["lpr_ran"], r["uid"]
        assert abs(float(r["score"]) - o["lpr_all_score"]) <= 5e-5 + 1e-12, r["uid"]  # 4-decimal rounding
        acc = int(r["accepted"])
        assert acc == int(read_rules.accept_reading(o["lpr_all"], o["lpr_all_score"], o["lpr_char_conf"], read_cfg))
        x, y, w, hh = o["det_box"]
        S.append({"vehicle_id": r["vehicle_id"], "src": r["src"], "frame": int(r["frame"]), "track": int(r["track"]),
                  "uid": int(r["uid"]), "x": x, "y": y, "w": w, "h": hh, "text": o["lpr_all"],
                  "score": o["lpr_all_score"], "accepted": acc})
    assert len(S) == len(tel), "telemetry sightings without a sightings.csv row"

    # runs: the read and track rules of the run (clip_tracks.json of the telemetry)
    runs = [{"read_rule": json.dumps(ct["config"]["read"]), "track_rule": json.dumps(ct["config"]["track"])}]
    return V, verd, cand, S, clips_tab, runs, page_rows, tel_sha


# ================================================================================================== main pipeline
def main():
    t_start = dt.datetime.now().isoformat(timespec="seconds")
    for k, p in INP.items():
        assert p.exists(), f"missing input {k}: {p}"
    in_sha = {k: sha256_file(p) for k, p in INP.items()}
    code_sha = sha256_file(Path(__file__))
    log(f"inputs hashed; code sha256 {code_sha[:16]}")
    OUT.mkdir(exist_ok=True)  # PORT: out/ is git-ignored and may not exist yet
    TABLES.mkdir(exist_ok=True)
    FIGS.mkdir(exist_ok=True)

    # ---------------------------------------------------------------------------------------- lens + box chain
    # PORT: camera_model.py from calibration/python; rp_common.py is the excerpt in this folder (no folder creation)
    sys.path.insert(0, str(CAL / "python"))
    sys.path.insert(0, str(HERE))
    import camera_model  # noqa: E402
    import rp_common  # noqa: E402
    assert Path(camera_model.default_calib_path()).resolve() == INP["calib_json"].resolve(), "LPR_CALIB_JSON override?"
    cam = rp_common.model()
    a0 = float(cam.a[0])
    assert abs(a0 - 2059.17) < 0.01, a0
    A0W = a0 * PLATE_W
    assert abs(A0W - 627.6) < 0.1, A0W
    c0x, c0y = cam.center_px  # distortion centre, 0-based px

    prov = json.loads(INP["provenance_json"].read_text(encoding="utf-8"))
    assert prov["lens_calibration"]["sha256"] == in_sha["calib_json"], "geometry CSV used another lens calibration"
    assert prov["n_sightings"] == 45081 and prov["n_vehicles"] == 545
    kw = prov["box_calibration"]["used"]["2160p"]["k_w"]
    kh = prov["box_calibration"]["used"]["2160p"]["k_h"]
    # robust per-sighting SD of the box chain against the validated IPPE corner model (log scale): quoted from here,
    # never typed by hand
    box_sd = float(prov["box_calibration"]["used"]["2160p"]["box_log_sd_robust"])
    assert 0.0 < box_sd < 0.2, box_sd
    pitch_by_date = {}
    for d, v in prov["pitch_by_clip_date"].items():
        pitch_by_date[d] = float(str(v).replace("assumed ", ""))

    # ------------------------------------------------------------------------ label tables (PORT: public files)
    V, verd, cand, S, clips_tab, runs, page_rows, tel_sha = load_public_tables()
    log(f"public tables loaded; telemetry sha256 {tel_sha[:16]} (as in sightings_provenance.json)")
    assert len(V) == 545 and all(v["status"] == "review" for v in V.values()), "expected 545 review cards"
    assert set(verd) == set(V) and all(verd[v]["verdict"] for v in V), "every card must have a verdict"
    assert len(S) == 45081
    assert len(clips_tab) == 40 and {v["clip_id"] for v in V.values()} == set(clips_tab)
    assert len(runs) == 1
    run = runs[0]
    read_rule, track_rule = json.loads(run["read_rule"]), json.loads(run["track_rule"])
    assert read_rule == {"min_chars": 1, "max_chars": 8, "min_score": 0.5, "min_char_conf": 0.0}, read_rule
    assert track_rule["consensus"] == "position_vote", track_rule
    assert all(v["src_w"] == 3840 and v["src_h"] == 2160 and v["proc_w"] == 3840 for v in V.values())
    allowed_verdicts = {"top1_correct", "other_candidate", "typed_truth", "partial", "cannot_read", "not_a_plate",
                        "mixed"}
    assert {d["verdict"] for d in verd.values()} <= allowed_verdicts
    for vid, d in verd.items():
        if d["verdict"] in TRUTH_VERDICTS:
            assert d["truth"] and re.fullmatch(r"[A-Z0-9]{1,8}", d["truth"]), f"{vid}: verdict with no valid truth"
        else:
            assert not d["truth"], f"{vid}: truth on a non-truth verdict"

    # sightings per card; card summaries must match the DB's vehicle rows
    S_by_card = collections.defaultdict(list)
    for s in S:
        S_by_card[s["vehicle_id"]].append(s)
    assert set(S_by_card) == set(V), "a card without sightings"
    for vid, ss in S_by_card.items():
        assert sum(s["accepted"] for s in ss) == V[vid]["n_accepted"], vid
        assert abs(max(s["w"] for s in ss) - V[vid]["w_max"]) < 1e-9, vid
        for s in ss:
            if s["accepted"]:
                assert s["text"] and 1 <= len(s["text"]) <= 8 and s["score"] >= 0.5, (vid, s["uid"])

    # ---------------------------------------------------------------------------------- merge groups (spec 2)
    parent = {}

    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    cross_clip = []
    for vid, d in verd.items():
        o = d.get("same_vehicle_as")
        if o:
            assert o in V, f"{vid}: same_vehicle_as {o} unknown"
            if V[o]["clip_id"] != V[vid]["clip_id"]:
                cross_clip.append((vid, o))
                continue
            a, b = find(vid), find(o)
            if a != b:
                parent[max(a, b, key=vnum)] = min(a, b, key=vnum)
    assert not cross_clip, f"same_vehicle_as across clips (never merged; review them): {cross_clip}"
    groups = collections.defaultdict(list)
    for vid in V:
        groups[find(vid)].append(vid)
    for r in groups:
        groups[r].sort(key=vnum)
        assert r == groups[r][0]
    assert sum(len(m) for m in groups.values()) == 545

    # ---------------------------------------------------------------------------- categories (spec 3, cmd_stats)
    track_cat, track_truth = {}, {}
    for root, members in groups.items():
        cats = {m: (verd[m]["verdict"], verd[m]["truth"], bool(verd[m]["truth_from"])) for m in members}
        kinds = {c[0] for c in cats.values()}
        truths = {c[1] for c in cats.values() if c[1]}
        assert len(truths) <= 1, f"conflicting truths inside track {root}"  # hard error (spec 3)
        own = any(c[1] and not c[2] for c in cats.values())
        if "mixed" in kinds:
            track_cat[root] = "mixed"
        elif truths:
            track_cat[root] = "readable" if own else "elsewhere"
            track_truth[root] = next(iter(truths))
        elif "partial" in kinds:
            track_cat[root] = "partial"
        elif "cannot_read" in kinds:
            track_cat[root] = "cannot_read"
        elif "not_a_plate" in kinds:
            track_cat[root] = "not_a_plate"
        else:
            raise AssertionError(f"track {root}: no category from {kinds}")
    # PORT: the published tracks.csv must hold the same merge groups, categories and truths
    with open(INP["tracks_csv"], encoding="utf-8", newline="") as fh:
        tr_pub = {r["track_id"]: r for r in csv.DictReader(fh)}
    assert set(tr_pub) == set(groups), "tracks.csv track ids != merge groups"
    for root, members in groups.items():
        r = tr_pub[root]
        assert r["members"] == ";".join(members) and r["category"] == track_cat[root], root
        assert (r["truth"] or None) == track_truth.get(root), root

    # ------------------------------------------------------------------------------------- page data (plan)
    page = {"rows": page_rows}  # PORT: rebuilt from cards.csv (plan_range_bin, file_name, plan_stratum)
    prow = {r["id"]: r for r in page["rows"]}
    assert set(prow) == set(V)
    for vid, r in prow.items():
        assert r["rbin"] == V[vid]["range_bin"], f"{vid}: page rbin {r['rbin']} != DB {V[vid]['range_bin']}"
        assert r["clip"] == V[vid]["src"]

    # ------------------------------------------------------------------------------- geometry CSV (spec 5)
    # PORT: sightings.csv = the geometry CSV plus the 'read' column, without alias_of / label_vehicle_id /
    # wall_time_local (the export asserted alias_of empty and label_vehicle_id == vehicle_id on every row)
    G = pd.read_csv(INP["sightings_csv"], dtype={"vehicle_id": str, "src": str, "pitch_source": str},
                    keep_default_na=False, usecols=lambda c: c != "read")
    assert len(G) == 45081
    Rd = pd.read_csv(INP["sightings_csv"], dtype=str, keep_default_na=False)
    assert len(Rd) == 45081 and list(Rd.columns) == list(G.columns) + ["read"]
    s_key = {(s["vehicle_id"], int(s["uid"])): s for s in S}
    g_uid = G["uid"].astype("int64").to_numpy()
    g_vid = G["vehicle_id"].to_numpy()
    assert len(set(zip(g_vid, g_uid))) == 45081 and set(zip(g_vid, g_uid)) == set(s_key)
    srows = [s_key[(v, int(u))] for v, u in zip(g_vid, g_uid)]
    db_x = np.array([s["x"] for s in srows])
    db_y = np.array([s["y"] for s in srows])
    db_w = np.array([s["w"] for s in srows])
    db_h = np.array([s["h"] for s in srows])
    for col, arr in (("box_x", db_x), ("box_y", db_y), ("box_w", db_w), ("box_h", db_h)):
        assert np.max(np.abs(G[col].to_numpy() - arr)) <= 0.0051, col
    assert (G["frame"].to_numpy() == np.array([s["frame"] for s in srows])).all()
    assert (G["track"].to_numpy() == np.array([s["track"] for s in srows])).all()
    assert (G["accepted"].to_numpy() == np.array([s["accepted"] for s in srows])).all()
    assert (G["src"].to_numpy() == np.array([s["src"] for s in srows])).all()
    assert (Rd["uid"].astype("int64").to_numpy() == g_uid).all() and (Rd["vehicle_id"].to_numpy() == g_vid).all()
    assert all(r == (s["text"] or "") for r, s in zip(Rd["read"].tolist(), srows)), "reads CSV != sightings.text"

    # recompute every row from the DB boxes through rp_common (spec 5: assert agreement to 1e-3)
    x0, y0, x1, y1 = rp_common.box_to_calib([db_x, db_y, db_w, db_h], 3840, 2160)
    geo = rp_common.box_geometry(cam, x0, y0, x1, y1)
    dates = G["src"].str.slice(0, 8).to_numpy()
    pdeg = np.array([pitch_by_date[d] for d in dates])
    D_w = kw * rp_common.size_range(rp_common.PLATE_W, geo["alpha_w"])
    D_h = kh * rp_common.size_range(rp_common.PLATE_H, geo["alpha_h"]) * np.cos(np.radians(geo["el_deg"] + pdeg))
    D = np.minimum(D_w, D_h)
    pr = np.radians(pdeg)
    ray = geo["ray_c"]
    lvl = np.stack([ray[:, 0], np.cos(pr) * ray[:, 1] - np.sin(pr) * ray[:, 2],
                    np.sin(pr) * ray[:, 1] + np.cos(pr) * ray[:, 2]], axis=1)  # rot_x(p): axis -> (0,-sin p,cos p)
    P = D[:, None] * lvl
    el_lvl = np.degrees(np.arctan2(-lvl[:, 1], np.hypot(lvl[:, 0], lvl[:, 2])))
    checks = {"theta_deg": geo["theta_deg"], "az_deg": geo["az_deg"], "el_deg_cam": geo["el_deg"],
              "el_deg_level": el_lvl, "D_w_m": D_w, "D_h_m": D_h, "D_box_m": D, "X_right_m": P[:, 0],
              "Y_up_m": -P[:, 1], "Z_fwd_m": P[:, 2]}
    geom_check = {}
    for col, arr in checks.items():
        d = float(np.max(np.abs(G[col].to_numpy(dtype=float) - arr)))
        geom_check[col] = d
        assert d <= GEOM_TOL, f"geometry CSV column {col} differs from the recomputation by {d}"
    for col, arr in (("cx_px", db_x + db_w / 2), ("cy_px", db_y + db_h / 2)):  # written with 2 decimals
        d = float(np.max(np.abs(G[col].to_numpy(dtype=float) - arr)))
        geom_check[col] = d
        assert d <= 0.0051, f"geometry CSV column {col} differs from the box centre by {d}"
    assert (G["extrapolated"].to_numpy() == (geo["theta_deg"] > 59.47).astype(int)).all()
    log(f"geometry CSV recomputed for all {len(G)} rows; max |diff| {max(geom_check.values()):.2e}")

    # ------------------------------------------------------------- rectified (virtual pinhole) view, spec 5/6
    # 0-based calibration pixel of the box centre, from the full-precision DB box (= rp_common.box_to_calib centre;
    # the CSV's cx_px, cy_px are the same point, edge-based and rounded to 0.01 px)
    cxr = 0.5 * (x0 + x1)
    cyr = 0.5 * (y0 + y1)
    rays = cam.pixel_to_ray(cxr, cyr)
    assert np.max(np.abs(rays - geo["ray_c"])) < 1e-9
    u_rect = c0x + a0 * rays[:, 0] / rays[:, 2]
    v_rect = c0y + a0 * rays[:, 1] / rays[:, 2]
    back = np.stack([(u_rect - c0x) / a0, (v_rect - c0y) / a0, np.ones_like(u_rect)], axis=1)
    back /= np.linalg.norm(back, axis=1, keepdims=True)
    ub, vb = cam.ray_to_pixel(back)
    rt_err = float(np.max(np.hypot(ub - cxr, vb - cyr)))
    assert rt_err <= ROUNDTRIP_TOL, f"round trip raw->ray->rect->ray->raw error {rt_err} px"
    log(f"round trip raw -> rectified -> raw: max error {rt_err:.2e} px over {len(G)} points")
    G["u_rect"], G["v_rect"] = u_rect, v_rect
    G["text"] = [s["text"] or "" for s in srows]

    # ---------------------------------------------------------------------------------------- per track
    card2root = {m: r for r, ms in groups.items() for m in ms}
    G["track_id"] = [card2root[v] for v in g_vid]
    rows_by_track = {r: [] for r in groups}
    for i, t in enumerate(G["track_id"].tolist()):
        rows_by_track[t].append(i)
    Gd = {c: G[c].to_numpy() for c in G.columns}

    tracks = []
    sighting_out = []
    for root in sorted(groups, key=vnum):
        members = groups[root]
        ii = np.array(rows_by_track[root])
        clip_id = V[root]["clip_id"]
        assert all(V[m]["clip_id"] == clip_id for m in members)
        src = V[root]["src"]
        cat = track_cat[root]
        truth = track_truth.get(root)
        acc_i = ii[Gd["accepted"][ii] == 1]
        acc_reads = [Gd["text"][i] for i in acc_i]
        cnt = collections.Counter(acc_reads)
        consensus, tie = None, False
        if cnt:
            top = cnt.most_common()
            if len(top) > 1 and top[1][1] == top[0][1]:
                tie = True
            else:
                consensus = top[0][0]
        # supplementary only (not the thesis rule): a top-count tie broken by the larger summed score of the tied
        # strings (then the larger string), to show how much the tie rule costs
        tie_broken = None
        if cnt:
            topn = cnt.most_common(1)[0][1]
            tied = [r for r, n in cnt.items() if n == topn]
            ssum = collections.defaultdict(float)
            for i in acc_i.tolist():
                if Gd["text"][i] in tied:
                    ssum[Gd["text"][i]] += float(srows[i]["score"])
            tie_broken = max(tied, key=lambda r: (ssum[r], r))
        # closest approach (smallest D_box_m; ties: earliest frame, then uid)
        order = sorted(ii.tolist(), key=lambda i: (Gd["D_box_m"][i], Gd["frame"][i], Gd["uid"][i]))
        c = order[0]
        # module consensus: member with the most accepted reads (tie: lowest V number)
        mod_card = min(members, key=lambda m: (-V[m]["n_accepted"], vnum(m)))
        # review-tool vote
        acc_votes = collections.defaultdict(float)
        for m in members:
            for cc in cand[m]:
                if cc["acc_rank_score"] > 0:
                    acc_votes[cc["text"]] += cc["acc_rank_score"]
        sys_top = max(acc_votes, key=lambda t: (acc_votes[t], t)) if acc_votes else None
        plan_card = min(members, key=lambda m: (V[m]["range_m"], vnum(m)))
        rec = {
            "track_id": root, "members": ";".join(members), "n_members": len(members), "clip_id": clip_id,
            "src": src, "timelapse": int(any(f"_{n}_T_A" in src for n in TIMELAPSE_NUMS)), "category": cat,
            "readable": int(cat == "readable"), "has_accepted": int(len(acc_i) > 0), "n_accepted": int(len(acc_i)),
            "n_sightings": int(len(ii)), "consensus_tie": int(tie),
            "w_max_px": float(np.max(Gd["box_w"][ii])), "w_close_px": float(Gd["box_w"][c]),
            "D_close_m": float(Gd["D_box_m"][c]), "theta_close_deg": float(Gd["theta_deg"][c]),
            "az_close_deg": float(Gd["az_deg"][c]), "el_close_deg": float(Gd["el_deg_cam"][c]),
            "el_level_close_deg": float(Gd["el_deg_level"][c]), "X_close_m": float(Gd["X_right_m"][c]),
            "Y_close_m": float(Gd["Y_up_m"][c]), "Z_close_m": float(Gd["Z_fwd_m"][c]),
            "cx_close_px": float(Gd["cx_px"][c]), "cy_close_px": float(Gd["cy_px"][c]),
            "u_rect_close_px": float(Gd["u_rect"][c]), "v_rect_close_px": float(Gd["v_rect"][c]),
            "frame_close": int(Gd["frame"][c]), "card_close": str(Gd["vehicle_id"][c]),
            # the closest OBSERVED sighting is censored when it is the track's first or last frame: the vehicle may
            # have come closer before it entered or after it left the frame / the track
            "close_at_first_frame": int(Gd["frame"][c] == np.min(Gd["frame"][ii])),
            "close_at_last_frame": int(Gd["frame"][c] == np.max(Gd["frame"][ii])),
            "az_min_deg": float(np.min(Gd["az_deg"][ii])), "az_max_deg": float(np.max(Gd["az_deg"][ii])),
            "D_min_m": float(np.min(Gd["D_box_m"][ii])), "D_max_m": float(np.max(Gd["D_box_m"][ii])),
            "theta_max_deg": float(np.max(Gd["theta_deg"][ii])),
            "any_extrapolated": int(np.any(Gd["extrapolated"][ii] == 1)),
            "plan_bin": V[plan_card]["range_bin"], "plan_card": plan_card,
            "plan_range_m": float(V[plan_card]["range_m"]), "plan_stratum": prow[plan_card]["plan"][0],
            "module_card": mod_card, "module_outcome": V[mod_card]["thesis_outcome"],
        }
        rec["range_bin"] = bin_of(rec["D_close_m"], RANGE_EDGES)
        rec["theta_bin"] = bin_of(rec["theta_close_deg"], THETA_EDGES)
        rec["width_bin"] = bin_of(rec["w_max_px"], WIDTH_EDGES)
        assert rec["plan_bin"] in PLAN_BINS, rec["plan_bin"]
        if truth is not None:
            ed = [lev(r, truth) for r in acc_reads]
            n_ok = sum(r == truth for r in acc_reads)
            rec.update({
                "truth_len": len(truth),
                "consensus_correct": (int(consensus == truth) if len(acc_i) else None),
                "endtoend_correct": int(consensus == truth),
                "alert_hit": int(n_ok > 0),
                "review_vote_correct": int(sys_top == truth),
                "consensus_tiebreak_correct": (int(tie_broken == truth) if len(acc_i) else None),
                "review_vote_fold_o_correct": int((sys_top or "").replace("O", "0") == truth.replace("O", "0")),
                "module_consensus_correct": int(V[mod_card]["thesis_outcome"] == "read"
                                                and V[mod_card]["thesis_consensus"] == truth),
                "module_string_equal_any_outcome": int(V[mod_card]["thesis_consensus"] == truth),
                "pos_vote_correct": int(V[mod_card]["pos_vote"] == truth),
                "n_accepted_correct": int(n_ok), "edit_sum": int(sum(ed)),
                "truth_len_sum": int(len(truth) * len(acc_reads)),
            })
            # error anatomy inputs (kept in memory only; strings never written to thesis-facing outputs)
            rec["_truth"], rec["_consensus"], rec["_cnt"] = truth, consensus, cnt
            if cat == "readable":
                for i, r, e in zip(acc_i.tolist(), acc_reads, ed):
                    sighting_out.append({
                        "track_id": root, "vehicle_id": str(Gd["vehicle_id"][i]), "clip_id": clip_id,
                        "frame": int(Gd["frame"][i]), "cx_px": float(Gd["cx_px"][i]), "cy_px": float(Gd["cy_px"][i]),
                        "u_rect_px": float(Gd["u_rect"][i]), "v_rect_px": float(Gd["v_rect"][i]),
                        "theta_deg": float(Gd["theta_deg"][i]), "az_deg": float(Gd["az_deg"][i]),
                        "el_deg_cam": float(Gd["el_deg_cam"][i]), "D_box_m": float(Gd["D_box_m"][i]),
                        "correct": int(r == truth), "edit": int(e)})
        tracks.append(rec)
    T = tracks
    assert len(T) == len(groups)
    n_cards, n_tracks, n_clips = len(V), len(T), len({t["clip_id"] for t in T})
    log(f"{n_cards} cards -> {n_tracks} tracks in {n_clips} clips")

    # ---------------------------------------------------------------- metric engine (used for all subsets)
    def ratio_block(sel, num_key, den_filter, label):
        """Track-level proportion over tracks in sel passing den_filter: Wilson + clip-cluster bootstrap."""
        den_t = [t for t in sel if den_filter(t)]
        k = sum(int(t[num_key]) for t in den_t)
        n = len(den_t)
        clips_ = sorted({t["clip_id"] for t in den_t})
        out = {"k": k, "n": n, "p": frac(k, n), "wilson95": wilson(k, n), "n_clips": len(clips_),
               "few_clusters": len(clips_) < MIN_CLIPS, "few_tracks": n < MIN_TRACKS, "clipboot95": None,
               "clipboot_degenerate": False, "kish_wilson95": None, "kish": None}
        if n and len(clips_) >= MIN_CLIPS:
            num = np.array([sum(int(t[num_key]) for t in den_t if t["clip_id"] == c) for c in clips_])
            den = np.array([sum(1 for t in den_t if t["clip_id"] == c) for c in clips_])
            if k == 0 or k == n:
                # every resample has the same share: the percentile interval collapses to a point, which is not a
                # 95 % interval; report none (degenerate) and keep the Wilson interval
                out["clipboot_degenerate"] = True
            else:
                out["clipboot95"], _ = cluster_boot_ratio(num, den)
                out["kish_wilson95"], out["kish"] = kish_wilson(num, den)
        return out

    def sighting_block(sel, num_key, den_key):
        rd = [t for t in sel if t["category"] == "readable" and t["n_accepted"] > 0]
        num = np.array([t[num_key] for t in rd], float)
        den = np.array([t[den_key] for t in rd], float)
        out = {"num": float(num.sum()), "den": float(den.sum()), "n_tracks": len(rd),
               "value": (float(num.sum() / den.sum()) if den.sum() else None),
               "trackboot95": None, "clipboot95": None, "n_clips": len({t["clip_id"] for t in rd}),
               "few_tracks": len(rd) < MIN_TRACKS, "boot_degenerate": False}
        out["few_clusters"] = out["n_clips"] < MIN_CLIPS
        if len(rd) and (num.sum() == 0 or num.sum() == den.sum()):
            out["boot_degenerate"] = True
        elif len(rd) >= 2:
            out["trackboot95"], _ = cluster_boot_ratio(num, den)
        if out["n_clips"] >= MIN_CLIPS and not out["boot_degenerate"]:
            cl = sorted({t["clip_id"] for t in rd})
            cn = np.array([sum(t[num_key] for t in rd if t["clip_id"] == c) for c in cl], float)
            cd = np.array([sum(t[den_key] for t in rd if t["clip_id"] == c) for c in cl], float)
            out["clipboot95"], _ = cluster_boot_ratio(cn, cd)
        return out

    def cell_metrics(sel):
        cats = collections.Counter(t["category"] for t in sel)
        readable = lambda t: t["category"] == "readable"  # noqa: E731
        inK = lambda t: t["category"] == "readable" and t["n_accepted"] > 0  # noqa: E731
        leg = lambda t: t["category"] in LEG_CATS  # noqa: E731
        m = {"n_tracks": len(sel), "n_clips": len({t["clip_id"] for t in sel}),
             "n_by_category": {c: int(cats.get(c, 0)) for c in CATS},
             "n_readable": int(cats.get("readable", 0)),
             "K": sum(1 for t in sel if inK(t)),
             "A_trk": ratio_block(sel, "consensus_correct", inK, "A_trk"),
             "endtoend": ratio_block(sel, "endtoend_correct", readable, "endtoend"),
             "alert_hit": ratio_block(sel, "alert_hit", readable, "alert_hit"),
             "alert_hit_over_K": ratio_block(sel, "alert_hit", inK, "alert_hit_K"),
             "review_vote": ratio_block(sel, "review_vote_correct", readable, "review_vote"),
             "A_trk_ties_broken_by_score_SUPPLEMENTARY": ratio_block(sel, "consensus_tiebreak_correct", inK, "tb"),
             "module_consensus": ratio_block(sel, "module_consensus_correct", readable, "module"),
             "module_consensus_over_K": ratio_block(sel, "module_consensus_correct", inK, "module_K"),
             "human_readable_share": ratio_block(sel, "readable", leg, "legibility"),
             "per_sighting": sighting_block(sel, "n_accepted_correct", "n_accepted"),
             "cer": sighting_block(sel, "edit_sum", "truth_len_sum")}
        return m

    def tie_count(sel):
        return sum(1 for t in sel if t["category"] == "readable" and t["consensus_tie"])

    # ------------------------------------------------------------------------------------------- ICC (spec 7)
    log("ICC estimator: simulation test on beta-binomial clusters ...")
    icc_sim = icc_simulation_test()
    log("ICC estimator test passed")
    # the same estimator and the reported interval methods on the set's REAL cluster sizes (review fix)
    _cl = sorted({t["clip_id"] for t in T})
    real_patterns = {
        "clips: readable tracks per clip (consensus indicator)":
            [n for n in (sum(1 for t in T if t["clip_id"] == c and t["category"] == "readable") for c in _cl) if n],
        "clips: readable/partial/cannot tracks per clip (readable-by-eye indicator)":
            [n for n in (sum(1 for t in T if t["clip_id"] == c and t["category"] in LEG_CATS) for c in _cl) if n],
        "tracks: accepted sightings per K track (per-sighting indicator)":
            [t["n_accepted"] for t in T if t["category"] == "readable" and t["n_accepted"] > 0],
    }
    assert sum(real_patterns["clips: readable tracks per clip (consensus indicator)"]) == \
        sum(1 for t in T if t["category"] == "readable")
    log("interval coverage simulation on the real cluster sizes ...")
    cov_sim = interval_coverage_test(real_patterns)
    log("interval coverage simulation done (estimator bias within tolerance; Kish-adjusted Wilson >= 0.90)")

    def icc_block(sel):
        out = {}
        rd = [t for t in sel if t["category"] == "readable" and t["n_accepted"] > 0]
        out["sighting_in_track"] = icc_with_boot([t["n_accepted"] for t in rd],
                                                 [t["n_accepted_correct"] for t in rd])
        out["sighting_in_track"]["indicator"] = "accepted sighting read == truth (readable tracks, clusters = tracks)"

        def clip_level(units, key, desc):
            cl = sorted({t["clip_id"] for t in units})
            mm_ = [sum(1 for t in units if t["clip_id"] == c) for c in cl]
            yy = [sum(int(t[key]) for t in units if t["clip_id"] == c) for c in cl]
            r = icc_with_boot(mm_, yy)
            r["indicator"] = desc
            return r

        rdall = [t for t in sel if t["category"] == "readable"]
        out["track_in_clip_consensus"] = clip_level(
            rdall, "endtoend_correct", "consensus correct (readable tracks; no accepted read = 0), clusters = clips")
        out["track_in_clip_consensus_K"] = clip_level(
            rd, "consensus_correct", "consensus correct (K tracks with >= 1 accepted read), clusters = clips")
        out["track_in_clip_readable"] = clip_level(
            [t for t in sel if t["category"] in LEG_CATS], "readable",
            "readable by eye (readable/partial/cannot_read tracks), clusters = clips")
        return out

    # ---------------------------------------------------------------------------------- logistic fits (spec 6)
    def logistic_block(sel):
        leg = [t for t in sel if t["category"] in LEG_CATS]
        rd = [t for t in sel if t["category"] == "readable"]
        out = {
            "legibility_vs_wmax": logistic_with_clipboot([t["w_max_px"] for t in leg], [t["readable"] for t in leg],
                                                         [t["clip_id"] for t in leg]),
            "system_vs_wmax": logistic_with_clipboot([t["w_max_px"] for t in rd],
                                                     [t["endtoend_correct"] for t in rd],
                                                     [t["clip_id"] for t in rd]),
        }
        for k_ in out:
            f = out[k_]
            f["on_axis_range_at_w50_m"] = A0W / f["w50_px"]
            f["on_axis_range_at_w90_m"] = A0W / f["w90_px"]
        for k_, pop in (("legibility_vs_wmax", leg), ("system_vs_wmax", rd)):
            f = out[k_]
            wobs = [t["w_max_px"] for t in pop]
            f["w_max_observed_range_px"] = [float(min(wobs)), float(max(wobs))]
            f["w50_inside_observed_range"] = bool(min(wobs) <= f["w50_px"] <= max(wobs))
            f["w90_inside_observed_range"] = bool(min(wobs) <= f["w90_px"] <= max(wobs))
            f["n_tracks_w_ge_w50"] = int(sum(w_ >= f["w50_px"] for w_ in wobs))
            f["n_tracks_w_ge_w90"] = int(sum(w_ >= f["w90_px"] for w_ in wobs))
            for q in ("w50", "w90"):
                ci_ = f[f"{q}_clipboot95"]
                # a width is "supported" (and converted to an on-axis range) only if it lies inside the observed
                # w_max range, has >= MIN_TRACKS_AT_OR_ABOVE tracks at or above it and a finite bootstrap interval
                f[f"{q}_supported"] = bool(f[f"{q}_inside_observed_range"]
                                           and f[f"n_tracks_w_ge_{q}"] >= MIN_TRACKS_AT_OR_ABOVE
                                           and np.isfinite(ci_[1]))
        return out

    # ------------------------------------------------------------------------------------ blind audit (spec 7)
    BL_CATS = ["full", "partial", "cannot_read", "not_a_plate", "two_vehicles"]

    def blind_cat(b: str) -> str:
        if b == "cannot read":
            return "cannot_read"
        if b == "not a plate":
            return "not_a_plate"
        if b in ("two vehicles", "two vehicles (split)", "two_vehicles"):
            return "two_vehicles"
        assert re.fullmatch(r"[A-Z0-9?]{1,8}", b), f"unexpected blind reading format (card) {len(b)} chars"
        return "partial" if "?" in b else "full"

    def final_cat(d: dict) -> str:
        v = d["verdict"]
        if v in TRUTH_VERDICTS:
            # a card whose truth comes only via truth_from would count as its own verdict category: none exist
            assert not d["truth_from"]
            return "full"
        return {"partial": "partial", "cannot_read": "cannot_read", "not_a_plate": "not_a_plate",
                "mixed": "two_vehicles"}[v]

    def blind_block(card_ids):
        cards = sorted([v for v in card_ids if V[v]["blind"] == 1], key=vnum)
        assert all(verd[v]["blind_read"] for v in cards), "blind card without a blind reading"
        a = np.array([BL_CATS.index(blind_cat(verd[v]["blind_read"])) for v in cards])
        b = np.array([BL_CATS.index(final_cat(verd[v])) for v in cards])
        kap, po, pe = kappa(a, b, len(BL_CATS))
        rng = np.random.default_rng(SEED)
        idx = rng.integers(0, len(cards), size=(B_MAIN, len(cards)))
        kb, _, _ = kappa(a[idx], b[idx], len(BL_CATS))
        ci, nnan = pct_interval(kb)
        conf = [[int(np.sum((a == i) & (b == j))) for j in range(len(BL_CATS))] for i in range(len(BL_CATS))]
        both_full = [v for v, x, y in zip(cards, a, b) if x == 0 and y == 0]
        exact = sum(verd[v]["blind_read"] == verd[v]["truth"] for v in both_full)
        ed = sum(lev(verd[v]["blind_read"], verd[v]["truth"]) for v in both_full)
        L = sum(len(verd[v]["truth"]) for v in both_full)
        top1_eq_blind = sum(verd[v]["blind_read"] == V[v]["top1"] for v in cards)
        top1_eq_final = sum(bool(verd[v]["truth"]) and verd[v]["truth"] == V[v]["top1"] for v in cards)
        return {"n_blind": len(cards), "categories": BL_CATS, "confusion_blind_rows_final_cols": conf,
                "percent_agreement": float(po), "pe": float(pe), "kappa": float(kap), "kappa_boot95": ci,
                "kappa_boot_nonfinite": nnan, "landis_koch": landis_koch(float(kap)),
                "landis_koch_lo": landis_koch(ci[0]), "landis_koch_hi": landis_koch(ci[1]),
                "n_full_both": len(both_full), "exact_string_agreement": frac(exact, len(both_full)),
                "n_exact_string": int(exact),
                "exact_string_wilson95": wilson(exact, len(both_full)),
                "char_agreement_1_minus_cer": (1 - ed / L) if L else None, "edit_sum": int(ed), "truth_len_sum": L,
                "blind_equals_model_top1": int(top1_eq_blind), "final_truth_equals_model_top1": int(top1_eq_final),
                "note": "intra-rater (same rater, crops only vs crops + model candidates + more frames)"}

    # ------------------------------------------------------------------------------------- headline builder
    def build(sel, card_ids, with_logistic=True):
        m = cell_metrics(sel)
        ic = icc_block(sel)
        bl = blind_block(card_ids)
        lg = logistic_block(sel) if with_logistic else None
        bins = {}
        for name, key, edges in (("range", "range_bin", RANGE_EDGES), ("theta", "theta_bin", THETA_EDGES),
                                 ("width", "width_bin", WIDTH_EDGES)):
            bins[name] = {lab: cell_metrics([t for t in sel if t[key] == lab]) for _, _, lab in edges}
        bins["plan"] = {lab: cell_metrics([t for t in sel if t["plan_bin"] == lab]) for lab in PLAN_BINS
                        if any(t["plan_bin"] == lab for t in sel)}

        def short(cm):
            return {"n_tracks": cm["n_tracks"], "n_readable": cm["n_readable"], "K": cm["K"],
                    "A_trk": cm["A_trk"]["p"], "endtoend": cm["endtoend"]["p"], "alert_hit": cm["alert_hit"]["p"],
                    "human_readable_share": cm["human_readable_share"]["p"]}

        h = {
            "n_cards": len(card_ids), "n_tracks": m["n_tracks"], "n_clips": m["n_clips"],
            "n_tracks_by_category": m["n_by_category"], "n_readable": m["n_readable"], "K": m["K"],
            "A_trk": m["A_trk"]["p"], "A_trk_wilson": m["A_trk"]["wilson95"], "A_trk_clipboot": m["A_trk"]["clipboot95"],
            "endtoend": m["endtoend"]["p"], "endtoend_wilson": m["endtoend"]["wilson95"],
            "endtoend_clipboot": m["endtoend"]["clipboot95"],
            "alert_hit": m["alert_hit"]["p"], "alert_hit_wilson": m["alert_hit"]["wilson95"],
            "alert_hit_clipboot": m["alert_hit"]["clipboot95"],
            "review_vote_rate": m["review_vote"]["p"], "module_consensus_rate": m["module_consensus"]["p"],
            "per_sighting_rate": m["per_sighting"]["value"], "per_sighting_trackboot": m["per_sighting"]["trackboot95"],
            "per_sighting_clipboot": m["per_sighting"]["clipboot95"],
            "cer": m["cer"]["value"], "cer_trackboot": m["cer"]["trackboot95"],
            "icc_sighting_in_track": ic["sighting_in_track"]["rho"],
            "icc_track_in_clip_consensus": ic["track_in_clip_consensus"]["rho"],
            "icc_track_in_clip_consensus_boot": ic["track_in_clip_consensus"]["boot95"],
            "icc_track_in_clip_readable": ic["track_in_clip_readable"]["rho"],
            "deff_track_in_clip": ic["track_in_clip_consensus"]["deff_kish"],
            "neff_track_in_clip": ic["track_in_clip_consensus"]["n_eff"],
            "by_range_bin": {lab: short(bins["range"][lab]) for _, _, lab in RANGE_EDGES},
            "by_theta_bin": {lab: short(bins["theta"][lab]) for _, _, lab in THETA_EDGES},
            "kappa_blind": bl["kappa"], "kappa_blind_boot": bl["kappa_boot95"],
            "blind_agreement": bl["percent_agreement"],
            "legibility_w50_px": lg["legibility_vs_wmax"]["w50_px"] if lg else None,
            "legibility_w90_px": lg["legibility_vs_wmax"]["w90_px"] if lg else None,
            "system_w50_px": lg["system_vs_wmax"]["w50_px"] if lg else None,
            "system_w90_px": lg["system_vs_wmax"]["w90_px"] if lg else None,
        }
        return h, {"overall": m, "icc": ic, "blind": bl, "logistic": lg, "bins": bins, "n_ties": tie_count(sel)}

    HEADLINE_KEYS = ["n_cards", "n_tracks", "n_clips", "n_tracks_by_category", "n_readable", "K", "A_trk",
                     "A_trk_wilson", "A_trk_clipboot", "endtoend", "endtoend_wilson", "endtoend_clipboot", "alert_hit",
                     "alert_hit_wilson", "alert_hit_clipboot", "review_vote_rate", "module_consensus_rate",
                     "per_sighting_rate", "per_sighting_trackboot", "per_sighting_clipboot", "cer", "cer_trackboot",
                     "icc_sighting_in_track", "icc_track_in_clip_consensus", "icc_track_in_clip_consensus_boot",
                     "icc_track_in_clip_readable", "deff_track_in_clip", "neff_track_in_clip", "by_range_bin",
                     "by_theta_bin", "kappa_blind", "kappa_blind_boot", "blind_agreement", "legibility_w50_px",
                     "legibility_w90_px", "system_w50_px", "system_w90_px"]

    log("computing the full-set statistics ...")
    head, full = build(T, list(V))
    assert list(head) == HEADLINE_KEYS
    for k_, v_ in head.items():
        assert not isinstance(v_, str), k_

    # ----------------------------------------------------------------------------------- sensitivity (spec 7)
    sens = {"all": head}
    sens_full = {"all": full}
    subsets = {
        "excl_clip_00022": lambda t: t["src"] != CLIP_00022,
        "excl_timelapse": lambda t: not t["timelapse"],
        "excl_extrapolated_tracks": lambda t: not t["any_extrapolated"],
    }
    assert sum(1 for t in T if t["src"] == CLIP_00022) > 0
    assert len({t["src"] for t in T if t["timelapse"]}) == 3
    for name, f in subsets.items():
        sel = [t for t in T if f(t)]
        cards = [m for t in sel for m in t["members"].split(";")]
        log(f"sensitivity {name}: {len(sel)} tracks, {len(cards)} cards")
        sens[name], sens_full[name] = build(sel, cards)
    # per subset: the logistic widths with their interval, in-range and support flags, and the clustered intervals of
    # the headline track proportions (Kish-adjusted Wilson), so that no width or interval is read without them
    sens_detail = {}
    for name, fu in sens_full.items():
        d = {}
        for fk, pref in (("legibility_vs_wmax", "legibility"), ("system_vs_wmax", "system")):
            f = fu["logistic"][fk]
            for q in ("w50", "w90"):
                d[f"{pref}_{q}_px"] = f[f"{q}_px"]
                d[f"{pref}_{q}_clipboot95"] = f[f"{q}_clipboot95"]
                d[f"{pref}_{q}_inside_observed_range"] = f[f"{q}_inside_observed_range"]
                d[f"{pref}_{q}_supported"] = f[f"{q}_supported"]
                d[f"{pref}_{q}_n_tracks_at_or_above"] = f[f"n_tracks_w_ge_{q}"]
            d[f"{pref}_w_max_observed_range_px"] = f["w_max_observed_range_px"]
            d[f"{pref}_b1"] = f["b1_per_log_px"]
            d[f"{pref}_b1_clipboot95"] = f["b1_clipboot95"]
        for key in ("A_trk", "endtoend", "alert_hit", "human_readable_share"):
            d[f"{key}_kish_wilson95"] = fu["overall"][key]["kish_wilson95"]
        sens_detail[name] = d

    # ----------------------------------------------------------------------------------- error anatomy (4.8)
    anat_rows, sub_pairs, op_counts = [], collections.Counter(), collections.Counter()
    for t in T:
        if t["category"] != "readable" or t["n_accepted"] == 0 or t["consensus_correct"] == 1:
            continue
        truth, cons, cnt = t["_truth"], t["_consensus"], t["_cnt"]
        ranked = sorted(cnt.items(), key=lambda kv: (-kv[1], kv[0]))
        truth_rank = None
        if truth in cnt:
            truth_rank = 1 + sum(1 for _, c in cnt.items() if c > cnt[truth])
        row = {"track_id": t["track_id"], "clip_id": t["clip_id"], "range_bin": t["range_bin"],
               "theta_bin": t["theta_bin"], "w_max_px": t["w_max_px"], "D_close_m": t["D_close_m"],
               "n_accepted": t["n_accepted"], "n_distinct_reads": len(cnt), "tie": t["consensus_tie"],
               "truth_len": len(truth), "truth_among_accepted": int(truth in cnt),
               "truth_rank": truth_rank, "truth_share": (cnt[truth] / t["n_accepted"]) if truth in cnt else 0.0,
               "top_share": ranked[0][1] / t["n_accepted"],
               # a tie in which the truth holds the top count: lost to the tie rule, not to a vote
               "truth_tied_first": int(bool(t["consensus_tie"]) and truth_rank == 1)}
        assert not (truth_rank == 1 and not t["consensus_tie"]), "rank 1 without a tie would be a correct consensus"
        if cons is None:  # tie for the top count: no consensus; the anatomy of each tied read is not attributed
            row.update({"consensus_len": None, "edit": None, "n_sub": None, "n_del": None, "n_ins": None,
                        "n_lookalike_sub": None, "n_lookalike_sub_core": None, "dropped_first": None,
                        "dropped_last": None, "len_diff": None, "pattern": "tie", "pattern_core_pairs": "tie"})
        else:
            ops = align_ops(truth, cons)
            subs = [(o[1], o[2]) for o in ops if o[0] == "S"]
            for a_, b_ in subs:
                sub_pairs[(a_, b_)] += 1
            n_sub, n_del = len(subs), sum(o[0] == "D" for o in ops)
            n_ins = sum(o[0] == "I" for o in ops)
            op_counts.update({"substitution": n_sub, "deletion": n_del, "insertion": n_ins})
            n_look = sum(frozenset(p) in LOOKALIKE_SET for p in subs)
            n_look_core = sum(frozenset(p) in LOOKALIKE_CORE_SET for p in subs)
            dfirst = int(cons == truth[1:])
            dlast = int(cons == truth[:-1])

            def pattern(nl):
                if dfirst or dlast:
                    return "dropped first char" if dfirst else "dropped last char"
                if n_del == 0 and n_ins == 0 and n_sub == nl:
                    return "look-alike substitution(s) only"
                if n_del == 0 and n_ins == 0:
                    return "substitution(s), not all look-alike"
                if n_sub == 0 and n_ins == 0:
                    return "deletion(s) only"
                if n_sub == 0 and n_del == 0:
                    return "insertion(s) only"
                return "mixed edits"
            row.update({"consensus_len": len(cons), "edit": lev(cons, truth), "n_sub": n_sub, "n_del": n_del,
                        "n_ins": n_ins, "n_lookalike_sub": n_look, "n_lookalike_sub_core": n_look_core,
                        "dropped_first": dfirst, "dropped_last": dlast,
                        "len_diff": len(cons) - len(truth), "pattern": pattern(n_look),
                        "pattern_core_pairs": pattern(n_look_core)})
        anat_rows.append(row)
    wrong_nontie = [r for r in anat_rows if r["pattern"] != "tie"]
    anatomy = {
        "n_wrong_consensus_in_K": len(anat_rows), "n_ties": sum(r["pattern"] == "tie" for r in anat_rows),
        "edit_distance_hist": dict(sorted(collections.Counter(r["edit"] for r in wrong_nontie).items())),
        "pattern_counts": dict(collections.Counter(r["pattern"] for r in anat_rows).most_common()),
        "op_counts": dict(op_counts),
        "substitution_pairs_truth_to_read": [{"truth_char": a_, "read_char": b_, "n": n,
                                              "lookalike": frozenset((a_, b_)) in LOOKALIKE_SET,
                                              "lookalike_core": frozenset((a_, b_)) in LOOKALIKE_CORE_SET}
                                             for (a_, b_), n in sub_pairs.most_common()],
        "n_truth_among_accepted": sum(r["truth_among_accepted"] for r in anat_rows),
        "truth_rank_hist": dict(sorted(collections.Counter(r["truth_rank"] for r in anat_rows
                                                           if r["truth_rank"] is not None).items())),
        # split by failure mode (review fix): a non-tie track lost the vote; a tie lost to the tie rule
        "n_nontie": len(wrong_nontie),
        "n_nontie_truth_among_accepted": sum(r["truth_among_accepted"] for r in wrong_nontie),
        "truth_rank_hist_nontie": dict(sorted(collections.Counter(r["truth_rank"] for r in wrong_nontie
                                                                  if r["truth_rank"] is not None).items())),
        "n_tie_truth_among_accepted": sum(r["truth_among_accepted"] for r in anat_rows if r["pattern"] == "tie"),
        "n_tie_truth_tied_first": sum(r["truth_tied_first"] for r in anat_rows),
        "pattern_counts_core_pairs": dict(collections.Counter(r["pattern_core_pairs"] for r in anat_rows)
                                          .most_common()),
        "lookalike_core_pairs": [list(p) for p in LOOKALIKE_CORE],
        "n_dropped_first": sum(r["dropped_first"] or 0 for r in wrong_nontie),
        "n_dropped_last": sum(r["dropped_last"] or 0 for r in wrong_nontie),
        "lookalike_pairs_used": [list(p) for p in LOOKALIKE],
    }
    # O/0: LPRNet's US charset has no letter O
    n_truth_with_O = sum(1 for t in T if t["category"] == "readable" and "O" in t["_truth"])

    # ------------------------------------------------------------------------- 2-D field-of-view bins (spec 6)
    SO = pd.DataFrame(sighting_out)
    assert len(SO) == int(full["overall"]["per_sighting"]["den"])

    def fov_bins(xcol, ycol, xedges, yedges):
        rows = []
        xi = np.digitize(SO[xcol].to_numpy(), xedges) - 1
        yi = np.digitize(SO[ycol].to_numpy(), yedges) - 1
        assert xi.min() >= 0 and xi.max() < len(xedges) - 1 and yi.min() >= 0 and yi.max() < len(yedges) - 1
        corr = SO["correct"].to_numpy()
        tid = SO["track_id"].to_numpy()
        for a_ in range(len(xedges) - 1):
            for b_ in range(len(yedges) - 1):
                sel = (xi == a_) & (yi == b_)
                n = int(sel.sum())
                if n == 0:
                    continue
                nt = len(set(tid[sel].tolist()))
                rows.append({"x_lo": float(xedges[a_]), "x_hi": float(xedges[a_ + 1]), "y_lo": float(yedges[b_]),
                             "y_hi": float(yedges[b_ + 1]), "n_sightings": n, "n_tracks": nt,
                             "n_correct": int(corr[sel].sum()), "rate": float(corr[sel].mean()),
                             "greyed": bool(n < 30 or nt < 5)})
        return rows

    raw_xe = np.linspace(0, 3840, 13)
    raw_ye = np.linspace(0, 2160, 9)
    span_u = max(abs(SO["u_rect_px"].min() - c0x), abs(SO["u_rect_px"].max() - c0x))
    span_v = max(abs(SO["v_rect_px"].min() - c0y), abs(SO["v_rect_px"].max() - c0y))
    nu, nv = int(math.ceil(span_u / 400.0)), int(math.ceil(span_v / 400.0))
    rect_xe = c0x + 400.0 * np.arange(-nu, nu + 1)
    rect_ye = c0y + 400.0 * np.arange(-nv, nv + 1)
    fov = {"raw": {"cell_px": [320, 270], "bins": fov_bins("cx_px", "cy_px", raw_xe, raw_ye)},
           "rectified": {"cell_px": [400, 400], "principal_point_px": [c0x, c0y], "a0_px": a0,
                         "bins": fov_bins("u_rect_px", "v_rect_px", rect_xe, rect_ye)}}
    # raw-view bins use the edge-based box centre cx_px, cy_px (3840x2160 source px); the rectified view uses the
    # 0-based calibration pixel of that centre through pixel_to_ray (as rp_common.box_to_calib)

    # ----------------------------------------------------------------------- binned legibility/system points
    def binned_points(key, edges, pop, ykey):
        out = []
        for _, _, lab in edges:
            sel = [t for t in pop if t[key] == lab]
            k = sum(int(t[ykey]) for t in sel)
            n = len(sel)
            cl = sorted({t["clip_id"] for t in sel})
            ci = None
            dgn = bool(n and len(cl) >= MIN_CLIPS and (k == 0 or k == n))  # percentile interval collapses: none
            if n and len(cl) >= MIN_CLIPS and not dgn:
                ci, _ = cluster_boot_ratio(np.array([sum(int(t[ykey]) for t in sel if t["clip_id"] == c) for c in cl]),
                                           np.array([sum(1 for t in sel if t["clip_id"] == c) for c in cl]))
            med_w = float(np.median([t["w_max_px"] for t in sel])) if sel else None
            med_d = float(np.median([t["D_close_m"] for t in sel])) if sel else None
            out.append({"bin": lab, "k": k, "n": n, "p": frac(k, n), "wilson95": wilson(k, n), "n_clips": len(cl),
                        "few_clusters": len(cl) < MIN_CLIPS, "clipboot95": ci, "clipboot_degenerate": dgn,
                        "median_w_max_px": med_w, "median_D_close_m": med_d})
        return out

    legpop = [t for t in T if t["category"] in LEG_CATS]
    rdpop = [t for t in T if t["category"] == "readable"]
    binned = {"legibility_by_width": binned_points("width_bin", WIDTH_EDGES, legpop, "readable"),
              "legibility_by_range": binned_points("range_bin", RANGE_EDGES, legpop, "readable"),
              "system_by_width": binned_points("width_bin", WIDTH_EDGES, rdpop, "endtoend_correct"),
              "system_by_range": binned_points("range_bin", RANGE_EDGES, rdpop, "endtoend_correct")}

    # ------------------------------------------------------------------------------------ plan-bin migration
    migr = collections.Counter((t["plan_bin"], t["range_bin"]) for t in T)

    # --------------------------------------------------------------------------------------- by clip table
    by_clip = []
    for c in sorted({t["clip_id"] for t in T}, key=lambda c: clips_tab[c]["src"]):
        sel = [t for t in T if t["clip_id"] == c]
        cm = cell_metrics(sel)
        by_clip.append({"clip_id": c, "src": clips_tab[c]["src"], "timelapse": sel[0]["timelapse"],
                        "n_cards": sum(t["n_members"] for t in sel), "n_tracks": len(sel),
                        "n_readable": cm["n_readable"], "K": cm["K"], "n_consensus_correct": cm["A_trk"]["k"],
                        "n_alert_hit": cm["alert_hit"]["k"], "n_partial": cm["n_by_category"]["partial"],
                        "n_cannot_read": cm["n_by_category"]["cannot_read"],
                        "n_not_a_plate": cm["n_by_category"]["not_a_plate"], "n_mixed": cm["n_by_category"]["mixed"],
                        "n_accepted_sightings_readable": int(cm["per_sighting"]["den"])})

    # ------------------------------------------------- closest OBSERVED sighting: censored by the track ends?
    def cens(sel):
        n = len(sel)
        e = sum(1 for t in sel if t["close_at_first_frame"] or t["close_at_last_frame"])
        return {"n_tracks": n, "n_at_first_or_last_frame": e, "share": frac(e, n),
                "n_at_first_frame": sum(t["close_at_first_frame"] for t in sel),
                "n_at_last_frame": sum(t["close_at_last_frame"] for t in sel),
                "n_single_frame": sum(1 for t in sel if t["close_at_first_frame"] and t["close_at_last_frame"])}
    closest_censoring = {"all": cens(T), "by_theta_bin": {lab: cens([t for t in T if t["theta_bin"] == lab])
                                                         for _, _, lab in THETA_EDGES}}

    # ---------------------------------------------------------------------------------------- definitions
    definitions = {
        "track": "merge group of cards linked by verdicts.same_vehicle_as within one clip (union-find, root = lowest "
                 "V number); never across clips (none exist; asserted)",
        "category": "cmd_stats rule (plate_label_review.py 1.2.9 lines 2732-2757): mixed > readable/elsewhere > "
                    "partial > cannot_read > not_a_plate; conflicting truths = hard error",
        "consensus": "most frequent accepted read (sightings.accepted = 1) over all member sightings; a tie for the "
                     "top count = no consensus (failure)",
        "A_trk": "consensus == truth over K = readable tracks with >= 1 accepted read",
        "endtoend": "consensus == truth over all readable tracks (no accepted read = miss)",
        "alert_hit": "any accepted read == truth, over readable tracks (also over K in stats_full)",
        "review_vote_rate": "text with the largest summed candidates.acc_rank_score (> 0) over members (tie: larger "
                            "text in Python order), == truth, over readable tracks (cmd_stats 'exact match')",
        "module_consensus_rate": "member card with most accepted reads (tie lowest V number); correct iff its "
                                 "thesis_outcome == 'read' and thesis_consensus == truth; over readable tracks",
        "per_sighting_rate": "accepted sightings of readable tracks whose read == truth / accepted sightings of "
                             "readable tracks (Eq. accuracy / model-pooled)",
        "cer": "sum Levenshtein(read, truth) / sum len(truth) over accepted sightings of readable tracks (Eq. model-cer)",
        "human_readable_share": "readable / (readable + partial + cannot_read) tracks",
        "pose_at_closest_approach": "the closest OBSERVED sighting: the track's sighting with the smallest D_box_m "
                                    "from the geometry CSV (ties: earliest frame, then uid); when it is the track's "
                                    "first or last frame (stats_full closest_censoring) the true closest approach was "
                                    "not observed (frame or track end); el_close_deg is the camera-frame elevation "
                                    "(el_deg_cam); X, Y, Z are level-frame (pitch removed only)",
        "kish_wilson": "Wilson interval on n_eff = n / DEFF, DEFF = 1 + (m_w - 1) max(0, rho_hat) with the cell's own "
                       "one-way ANOVA ICC of the indicator over its clips (plug-in); the clustered track-level "
                       "interval with the best simulated coverage on this set's clip sizes (section 6)",
        "range_bin": "D_close_m (box chain) in [0,5), [5,10), [10,15), [15,20), [20, inf) m",
        "theta_bin": "field angle at closest approach in [0,10), ..., [40, inf) deg",
        "width_bin": "track maximum box width w_max_px (4K source px): <40, [40,50), [50,60), [60,80), [80,120), >=120",
        "plan_bin": "vehicles.range_bin (on-axis width model 627.6 m*px / w_max) of the member card with the smallest "
                    "range_m (tie lowest V number)",
        "wilson": "thesis Eq. model-wilson, z = 1.96, over tracks treated as independent (ignores clip clustering)",
        "clipboot": "percentile bootstrap (2.5/97.5, numpy linear), resampling the clips that hold the cell's "
                    "denominator tracks with replacement, all their tracks kept, ratio of sums; B = 10,000; "
                    "rng = numpy.random.default_rng(20261124) fresh for every interval; cells with < 10 clips get "
                    "null + few_clusters; cells with k = 0 or k = n get null + clipboot_degenerate (the percentile "
                    "interval collapses to a point); approximate: with these clip sizes it undercovers (section 6)",
        "trackboot": "thesis Algorithm model-bootstrap (tracks resampled, all sightings kept), B = 10,000, same rng rule",
        "icc": "one-way ANOVA estimator for unequal cluster sizes, binary outcome; reported as is (may be negative); "
               "truncated at 0 only inside DEFF; 95 % interval = cluster percentile bootstrap, B = 10,000",
        "deff_track_in_clip": "Kish 1 + (m_w - 1) max(0, rho) with m_w = sum m^2 / sum m over clips, rho = "
                              "icc_track_in_clip_consensus (readable tracks); neff = n_readable / DEFF",
        "logistic": "ML logistic regression of the indicator on log(w_max_px) (scipy.optimize trust-exact, analytic "
                    "gradient and Hessian, centred at log 60 px); w50/w90 = widths at P = 0.5/0.9; clip-cluster "
                    "bootstrap B = 2000 (seed 20261124); legibility population = readable/partial/cannot_read "
                    "tracks, system population = readable tracks with indicator endtoend_correct",
        "kappa": "Cohen's kappa over the 54 blind cards (card level, the card's own final verdict), 5 categories; "
                 "bootstrap resamples cards, B = 10,000; Landis & Koch (1977) bands",
    }

    # ----------------------------------------------------------------------------- inputs unchanged? (PORT)
    in_sha_after = {k: sha256_file(p) for k, p in INP.items()}
    assert in_sha_after == in_sha, "an input file changed during the run: results discarded"

    provenance = {"generated": dt.datetime.now().isoformat(timespec="seconds"), "started": t_start,
                  "code": rel(Path(__file__)), "code_sha256": code_sha,
                  "port_of_code_sha256": PORT_OF_CODE_SHA256,
                  "inputs": {k: {"path": rel(p), "sha256": in_sha[k]} for k, p in INP.items()},
                  "python": sys.version, "numpy": np.__version__, "pandas": pd.__version__,
                  "scipy": __import__("scipy").__version__, "seed": SEED, "B_main": B_MAIN, "B_logit": B_LOGIT,
                  "inputs_unchanged_after_run": True, "telemetry_decompressed_sha256": tel_sha}

    # ======================================================================================== write outputs
    def jdefault(o):
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, (np.floating,)):
            return float(o)
        if isinstance(o, (np.bool_,)):
            return bool(o)
        if isinstance(o, frozenset):
            return sorted(o)
        raise TypeError(type(o))

    def clean(o):
        """JSON-safe: NaN -> null, numpy -> python."""
        if isinstance(o, dict):
            return {str(k): clean(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [clean(v) for v in o]
        if isinstance(o, (float, np.floating)):
            return None if not np.isfinite(o) else float(o)
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, np.bool_):
            return bool(o)
        return o

    written = []

    def write_json(name, obj):
        p = OUT / name
        p.write_text(json.dumps(clean(obj), indent=1, default=jdefault), encoding="utf-8")
        written.append(p)

    def write_csv(path: Path, rows: list[dict], cols: list[str] | None = None):
        cols = cols or list(dict.fromkeys(k for r in rows for k in r))
        with open(path, "w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, extrasaction="raise")
            w.writeheader()
            for r in rows:
                w.writerow({c: ("" if r.get(c) is None else r.get(c)) for c in cols})
        written.append(path)

    write_json("headline.json", head)

    # track_outcomes.csv (no plate strings)
    TO_COLS = ["track_id", "members", "clip_id", "src", "timelapse", "category", "readable", "has_accepted",
               "consensus_correct", "endtoend_correct", "alert_hit", "review_vote_correct", "module_consensus_correct",
               "n_accepted", "n_accepted_correct", "edit_sum", "truth_len_sum", "truth_len", "w_max_px", "plan_bin",
               "D_close_m", "theta_close_deg", "az_close_deg", "el_close_deg", "X_close_m", "Y_close_m", "Z_close_m",
               "cx_close_px", "cy_close_px", "range_bin", "theta_bin", "width_bin", "any_extrapolated"]
    write_csv(OUT / "track_outcomes.csv", [{c: t.get(c) for c in TO_COLS} for t in T], TO_COLS)
    EXTRA_COLS = ["track_id", "n_members", "n_sightings", "consensus_tie", "outcome_class", "w_close_px",
                  "el_level_close_deg", "u_rect_close_px", "v_rect_close_px", "frame_close", "card_close",
                  "az_min_deg", "az_max_deg", "D_min_m", "D_max_m", "theta_max_deg", "plan_card", "plan_range_m",
                  "plan_stratum", "module_card", "module_outcome", "review_vote_fold_o_correct",
                  "module_string_equal_any_outcome", "pos_vote_correct", "close_at_first_frame",
                  "close_at_last_frame"]
    for t in T:
        if t["category"] == "readable":
            t["outcome_class"] = ("no accepted read" if not t["n_accepted"] else
                                  "consensus correct" if t["consensus_correct"] else "consensus wrong")
        elif t["category"] in ("mixed", "elsewhere"):
            t["outcome_class"] = "mixed / elsewhere"
        else:
            t["outcome_class"] = {"partial": "human partial", "cannot_read": "human cannot read",
                                  "not_a_plate": "not a plate"}[t["category"]]
    write_csv(OUT / "track_pose_extra.csv", [{c: t.get(c) for c in EXTRA_COLS} for t in T], EXTRA_COLS)
    SO_COLS = ["track_id", "vehicle_id", "frame", "cx_px", "cy_px", "theta_deg", "az_deg", "el_deg_cam", "D_box_m",
               "correct", "edit"]
    write_csv(OUT / "sighting_outcomes.csv", [{c: r[c] for c in SO_COLS} for r in sighting_out], SO_COLS)

    # tables
    def bin_table(binsd, order):
        rows = []
        for lab in order:
            if lab not in binsd:
                continue
            cm = binsd[lab]
            r = {"bin": lab, "n_tracks": cm["n_tracks"], "n_clips": cm["n_clips"]}
            r.update({f"n_{c}": cm["n_by_category"][c] for c in CATS})
            r["K"] = cm["K"]
            for key in ("A_trk", "endtoend", "alert_hit", "review_vote", "module_consensus", "human_readable_share"):
                b = cm[key]
                r[f"{key}_k"], r[f"{key}_n"], r[key] = b["k"], b["n"], b["p"]
                r[f"{key}_wilson_lo"], r[f"{key}_wilson_hi"] = (b["wilson95"] or [None, None])
                r[f"{key}_clipboot_lo"], r[f"{key}_clipboot_hi"] = (b["clipboot95"] or [None, None])
                r[f"{key}_few_clusters"] = int(b["few_clusters"])
                r[f"{key}_clipboot_degenerate"] = int(b["clipboot_degenerate"])
                r[f"{key}_kish_wilson_lo"], r[f"{key}_kish_wilson_hi"] = (b["kish_wilson95"] or [None, None])
            for key in ("per_sighting", "cer"):
                b = cm[key]
                r[f"{key}"], r[f"{key}_num"], r[f"{key}_den"] = b["value"], b["num"], b["den"]
                r[f"{key}_trackboot_lo"], r[f"{key}_trackboot_hi"] = (b["trackboot95"] or [None, None])
                r[f"{key}_clipboot_lo"], r[f"{key}_clipboot_hi"] = (b["clipboot95"] or [None, None])
                r[f"{key}_few_tracks"] = int(b["few_tracks"])
                r[f"{key}_boot_degenerate"] = int(b["boot_degenerate"])
            r["few_tracks_K"] = int(cm["K"] < MIN_TRACKS)
            rows.append(r)
        return rows

    write_csv(TABLES / "by_range_bin.csv", bin_table(full["bins"]["range"], [b[2] for b in RANGE_EDGES]))
    write_csv(TABLES / "by_theta_bin.csv", bin_table(full["bins"]["theta"], [b[2] for b in THETA_EDGES]))
    write_csv(TABLES / "by_width_bin.csv", bin_table(full["bins"]["width"], [b[2] for b in WIDTH_EDGES]))
    write_csv(TABLES / "by_plan_bin.csv", bin_table(full["bins"]["plan"], PLAN_BINS))
    write_csv(TABLES / "overall.csv", bin_table({"all": full["overall"]}, ["all"]))
    write_csv(TABLES / "plan_bin_migration.csv",
              [{"plan_bin": pb, **{f"box_{rb}": migr.get((pb, rb), 0) for _, _, rb in RANGE_EDGES},
                "total": sum(migr.get((pb, rb), 0) for _, _, rb in RANGE_EDGES)} for pb in PLAN_BINS
               if any(migr.get((pb, rb), 0) for _, _, rb in RANGE_EDGES)])
    write_csv(TABLES / "by_clip.csv", by_clip)
    icc_rows = []
    for lev_, d_ in full["icc"].items():
        icc_rows.append({"level": lev_, "indicator": d_["indicator"], "rho": d_["rho"], "boot_lo": d_["boot95"][0],
                         "boot_hi": d_["boot95"][1], "k_clusters": d_["k_clusters"], "N_units": d_["N_units"],
                         "p": d_["p"], "n0": d_["n0"], "m_w": d_["m_w"], "deff_kish": d_["deff_kish"],
                         "n_eff": d_["n_eff"], "boot_nonfinite": d_["boot_nonfinite"],
                         "rho_boot95_includes_0": int(d_["rho_boot95_includes_0"]),
                         "deff_lo": d_["deff_range_from_rho_boot95"][0], "deff_hi": d_["deff_range_from_rho_boot95"][1],
                         "n_eff_lo": d_["n_eff_range_from_rho_boot95"][0],
                         "n_eff_hi": d_["n_eff_range_from_rho_boot95"][1]})
    write_csv(TABLES / "clustering_icc.csv", icc_rows)
    write_csv(TABLES / "icc_simulation_test.csv", icc_sim)
    write_csv(TABLES / "interval_coverage_real_sizes.csv", cov_sim)
    write_csv(TABLES / "sensitivity_widths_and_intervals.csv",
              [{"metric": k_, **{nm: (json.dumps(clean(sens_detail[nm][k_])) if isinstance(sens_detail[nm][k_], list)
                                      else sens_detail[nm][k_]) for nm in sens_detail}}
               for k_ in sens_detail["all"]])
    sens_rows = []
    sens_keys = ["n_cards", "n_tracks", "n_clips", "n_readable", "K", "A_trk", "A_trk_wilson", "A_trk_clipboot",
                 "endtoend", "endtoend_wilson", "endtoend_clipboot", "alert_hit", "alert_hit_wilson",
                 "alert_hit_clipboot", "review_vote_rate", "module_consensus_rate", "per_sighting_rate",
                 "per_sighting_trackboot", "per_sighting_clipboot", "cer", "cer_trackboot", "icc_sighting_in_track",
                 "icc_track_in_clip_consensus", "icc_track_in_clip_consensus_boot", "icc_track_in_clip_readable",
                 "deff_track_in_clip", "neff_track_in_clip", "kappa_blind", "kappa_blind_boot", "blind_agreement",
                 "legibility_w50_px", "legibility_w90_px", "system_w50_px", "system_w90_px"]
    for k_ in sens_keys:
        r = {"metric": k_}
        for name in sens:
            v_ = sens[name][k_]
            r[name] = json.dumps(clean(v_)) if isinstance(v_, list) else v_
        sens_rows.append(r)
    write_csv(TABLES / "sensitivity.csv", sens_rows)
    bl = full["blind"]
    write_csv(TABLES / "blind_confusion.csv",
              [{"blind \\ final": BL_CATS[i], **{BL_CATS[j]: bl["confusion_blind_rows_final_cols"][i][j]
                                                 for j in range(len(BL_CATS))}} for i in range(len(BL_CATS))])
    ANAT_COLS = ["track_id", "clip_id", "range_bin", "theta_bin", "w_max_px", "D_close_m", "n_accepted",
                 "n_distinct_reads", "tie", "truth_len", "consensus_len", "len_diff", "edit", "n_sub", "n_del",
                 "n_ins", "n_lookalike_sub", "n_lookalike_sub_core", "dropped_first", "dropped_last", "pattern",
                 "pattern_core_pairs", "truth_among_accepted", "truth_rank", "truth_tied_first", "truth_share",
                 "top_share"]
    write_csv(TABLES / "error_anatomy_tracks.csv", anat_rows, ANAT_COLS)
    write_csv(TABLES / "error_substitution_pairs.csv", anatomy["substitution_pairs_truth_to_read"])
    for k_, rows in binned.items():
        write_csv(TABLES / f"binned_{k_}.csv",
                  [{**{kk: vv for kk, vv in r.items() if kk not in ("wilson95", "clipboot95")},
                    "wilson_lo": (r["wilson95"] or [None, None])[0], "wilson_hi": (r["wilson95"] or [None, None])[1],
                    "clipboot_lo": (r["clipboot95"] or [None, None])[0],
                    "clipboot_hi": (r["clipboot95"] or [None, None])[1]} for r in rows])
    lg = full["logistic"]
    write_csv(TABLES / "logistic_fits.csv",
              [{"fit": k_, **{kk: (json.dumps(clean(vv)) if isinstance(vv, list) else vv) for kk, vv in f.items()}}
               for k_, f in lg.items()])
    write_csv(TABLES / "fov_bins_raw.csv", fov["raw"]["bins"])
    write_csv(TABLES / "fov_bins_rectified.csv", fov["rectified"]["bins"])
    write_csv(TABLES / "categories.csv", [{"category": c, "n_tracks": full["overall"]["n_by_category"][c],
                                           "n_cards": sum(t["n_members"] for t in T if t["category"] == c)}
                                          for c in CATS])

    # ------------------------------------------------------------------------------------------- figures
    figs = make_figures(T, full, binned, fov, cam, a0, c0x, c0y, A0W, provenance)
    written.extend(figs)

    stats_full = {"provenance": provenance, "definitions": definitions, "ambiguities": AMBIGUITIES, "headline": head,
                  "overall": full["overall"], "n_consensus_ties_readable": full["n_ties"],
                  "n_readable_truth_containing_letter_O": n_truth_with_O,
                  "bins": full["bins"], "plan_bin_migration": {f"{a}|{b}": n for (a, b), n in sorted(migr.items())},
                  "icc": full["icc"], "icc_simulation_test": icc_sim, "logistic": full["logistic"],
                  "binned_points": binned, "fov_bins": fov, "blind_audit": full["blind"], "sensitivity": sens,
                  "error_anatomy": anatomy, "by_clip": by_clip, "sensitivity_detail": sens_detail,
                  "interval_coverage_real_sizes": cov_sim, "closest_censoring": closest_censoring,
                  "checks": {"geometry_max_abs_diff": geom_check, "roundtrip_max_px": rt_err,
                             "n_geometry_rows_checked": int(len(G)), "a0_px": a0, "a0_W_m_px": A0W,
                             "distortion_centre_px_0based": [c0x, c0y], "k_w": kw, "k_h": kh,
                             "pitch_by_date": pitch_by_date, "inputs_unchanged": True,  # PORT: was label_db_unchanged
                             "box_log_sd_robust_2160p": box_sd}}
    write_json("stats_full.json", stats_full)

    write_report(OUT / "STATS-RESULTS.md", head, full, sens, anatomy, binned, fov, migr, by_clip, icc_sim,
                 definitions, provenance, n_truth_with_O, geom_check, rt_err, sens_full, sens_detail, cov_sim,
                 closest_censoring, box_sd)
    written.append(OUT / "STATS-RESULTS.md")
    (OUT / "run_log.txt").write_text("\n".join(LOG) + "\n", encoding="utf-8")
    written.append(OUT / "run_log.txt")
    # no plate string may appear in any output (truths, blind readings and accepted reads of >= 5 characters)
    secret = {d["truth"] for d in verd.values() if d["truth"]}
    secret |= {d["blind_read"] for d in verd.values() if d["blind_read"] and "?" not in d["blind_read"]
               and " " not in d["blind_read"]}
    secret |= {s["text"] for s in S if s["accepted"]}
    secret = {x for x in secret if len(x) >= 5}
    pat = re.compile(r"(?<![A-Za-z0-9])(" + "|".join(sorted(map(re.escape, secret), key=len, reverse=True)) +
                     r")(?![A-Za-z0-9])")
    for p_ in written:
        if p_.suffix.lower() in (".png",):
            continue
        hit = pat.search(p_.read_text(encoding="utf-8"))
        assert hit is None, f"a plate string leaked into {p_.name} (at offset {hit.start()})"
    log(f"plate-string scan: none of {len(secret)} strings found in {len(written)} text outputs")
    (OUT / "run_log.txt").write_text("\n".join(LOG) + "\n", encoding="utf-8")
    manifest = {"provenance": provenance,
                "outputs": {str(p.relative_to(OUT)).replace("\\", "/"): sha256_file(p) for p in written}}
    (OUT / "PROVENANCE.json").write_text(json.dumps(manifest, indent=1), encoding="utf-8")
    print(json.dumps(clean(head), indent=1))


# ================================================================================================== figures
def make_figures(T, full, binned, fov, cam, a0, c0x, c0y, A0W, provenance):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import Normalize
    md = {"Description": f"eval4k_stats.py (public port) code sha256 {provenance['code_sha256']}; sightings.csv "
                         f"sha256 {provenance['inputs']['sightings_csv']['sha256']}", "Software": "matplotlib"}
    out = []
    # 1. legibility and system vs width (fit + binned points) and vs D_close (binned)
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.8))
    ax = axs[0]
    wgrid = np.exp(np.linspace(np.log(15), np.log(400), 300))
    for key, bkey, col, lab in (("legibility_vs_wmax", "legibility_by_width", "#1f77b4", "human: readable in full"),
                                ("system_vs_wmax", "system_by_width", "#d62728", "system: consensus correct")):
        f = full["logistic"][key]
        p = special.expit(f["b0_at_log60"] + f["b1_per_log_px"] * (np.log(wgrid) - X_REF))
        wl = "; ".join(f"{q} {f[f'{q}_px']:.0f} px" + ("" if f[f"{q}_supported"] else " (extrapolated/unbounded)")
                       for q in ("w50", "w90"))
        ax.plot(wgrid, p, color=col, label=f"{lab} (fit, slope [{f['b1_clipboot95'][0]:.2f}, "
                                           f"{f['b1_clipboot95'][1]:.2f}]; {wl})")
        mids = {"<40": 33, "40-50": 45, "50-60": 55, "60-80": 70, "80-120": 98, "120+": 160}
        for r in binned[bkey]:
            if not r["n"]:
                continue
            x = r["median_w_max_px"]
            lo, hi = r["wilson95"]
            ax.errorbar([x], [r["p"]], yerr=[[r["p"] - lo], [hi - r["p"]]], fmt="o", color=col, ms=4, capsize=3)
            ax.annotate(f"{r['n']}", (x, r["p"]), textcoords="offset points", xytext=(4, -10), fontsize=7, color=col)
        for q, ls in ((0.5, ":"), (0.9, "--")):
            ax.axhline(q, color="0.7", lw=0.6, ls=ls)
    ax.set_xscale("log")
    ax.set_xlabel("track maximum plate-box width (4K source px)")
    ax.set_ylabel("proportion of tracks")
    ax.set_ylim(-0.02, 1.02)
    ax.set_title("vs pixels (points: width bins, Wilson 95 %; n = tracks)", fontsize=9)
    ax.legend(fontsize=7, loc="lower right")
    from matplotlib.ticker import FixedLocator, NullLocator, FuncFormatter
    wt = [20, 30, 40, 50, 60, 80, 100, 150, 200, 300, 400]
    ax.xaxis.set_major_locator(FixedLocator(wt))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    sec = ax.secondary_xaxis("top", functions=(lambda w: A0W / np.maximum(w, 1e-9), lambda d: A0W / np.maximum(d, 1e-9)))
    dt_ = [2, 3, 4, 5, 6, 8, 10, 15, 20, 30]
    sec.xaxis.set_major_locator(FixedLocator(dt_))
    sec.xaxis.set_minor_locator(NullLocator())
    sec.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    sec.set_xlabel(f"on-axis range equivalent D = a0 W / w (m; {A0W:.1f} m px; labelled conversion only)", fontsize=8)
    ax = axs[1]
    for bkey, col, lab in (("legibility_by_range", "#1f77b4", "human: readable in full"),
                           ("system_by_range", "#d62728", "system: consensus correct")):
        xs, ys, lo_, hi_ = [], [], [], []
        for r in binned[bkey]:
            if not r["n"]:
                continue
            xs.append(r["median_D_close_m"])
            ys.append(r["p"])
            lo_.append(r["p"] - r["wilson95"][0])
            hi_.append(r["wilson95"][1] - r["p"])
            ax.annotate(f"{r['n']}", (r["median_D_close_m"], r["p"]), textcoords="offset points", xytext=(4, -10),
                        fontsize=7, color=col)
        ax.errorbar(xs, ys, yerr=[lo_, hi_], fmt="o-", color=col, ms=4, capsize=3, label=lab)
    for x in (5, 10, 15, 20):
        ax.axvline(x, color="0.85", lw=0.6)
    ax.set_xlabel("range at closest approach, box chain D_close (m; predicted)")
    ax.set_ylim(-0.02, 1.02)
    ax.set_title("vs range (points: 0-5/5-10/10-15/15-20/20+ m bins at median D)", fontsize=9)
    ax.legend(fontsize=7)
    fig.suptitle("4K review set: human legibility and system read rate per track", fontsize=10)
    fig.tight_layout()
    p = FIGS / "legibility_system_vs_width_range.png"
    fig.savefig(p, dpi=130, metadata=md)
    plt.close(fig)
    out.append(p)

    # 2. per-sighting exact-read rate over the field of view, raw and rectified
    fig, axs = plt.subplots(1, 2, figsize=(14, 4.6))
    norm = Normalize(0, 1)
    cmap = plt.get_cmap("viridis")
    for ax, key, title in ((axs[0], "raw", "raw (fisheye) view, 3840x2160 source px"),
                           (axs[1], "rectified", f"rectified view (virtual pinhole, f = a0 = {a0:.2f} px)")):
        for b in fov[key]["bins"]:
            fc = (0.8, 0.8, 0.8) if b["greyed"] else cmap(norm(b["rate"]))
            ax.add_patch(plt.Rectangle((b["x_lo"], b["y_lo"]), b["x_hi"] - b["x_lo"], b["y_hi"] - b["y_lo"],
                                       facecolor=fc, edgecolor="white", lw=0.5))
            ax.text(0.5 * (b["x_lo"] + b["x_hi"]), 0.5 * (b["y_lo"] + b["y_hi"]),
                    f"{b['n_sightings']}\n{b['n_tracks']}t", ha="center", va="center", fontsize=5,
                    color="k" if b["greyed"] or b["rate"] > 0.5 else "w")
        # frame border and iso-field-angle contours
        border = camera_border(cam)
        if key == "raw":
            ax.plot(border[:, 0] + 0.5, border[:, 1] + 0.5, color="k", lw=0.8)
            for th in range(10, 61, 10):
                phi = np.linspace(0, 2 * np.pi, 721)
                r_ = np.stack([np.sin(np.radians(th)) * np.cos(phi), np.sin(np.radians(th)) * np.sin(phi),
                               np.full_like(phi, np.cos(np.radians(th)))], axis=1)
                u, v = cam.ray_to_pixel(r_)
                ax.plot(u + 0.5, v + 0.5, color="0.4", lw=0.5, ls=":")
            ax.plot([c0x + 0.5], [c0y + 0.5], "k+")
            ax.set_xlim(-50, 3890)
            ax.set_ylim(2210, -50)
        else:
            rb = cam.pixel_to_ray(border[:, 0], border[:, 1])
            ok = rb[:, 2] > 0.05
            ax.plot(c0x + a0 * rb[ok, 0] / rb[ok, 2], c0y + a0 * rb[ok, 1] / rb[ok, 2], color="k", lw=0.8)
            for th in range(10, 61, 10):
                rr = a0 * math.tan(math.radians(th))
                ax.add_patch(plt.Circle((c0x, c0y), rr, fill=False, color="0.4", lw=0.5, ls=":"))
            ax.plot([c0x], [c0y], "k+")
            xe = [b["x_lo"] for b in fov[key]["bins"]] + [b["x_hi"] for b in fov[key]["bins"]]
            ye = [b["y_lo"] for b in fov[key]["bins"]] + [b["y_hi"] for b in fov[key]["bins"]]
            bu = c0x + a0 * rb[ok, 0] / rb[ok, 2]
            bv = c0y + a0 * rb[ok, 1] / rb[ok, 2]
            ax.set_xlim(min(min(xe), bu.min()) - 100, max(max(xe), bu.max()) + 100)
            ax.set_ylim(max(max(ye), bv.max()) + 100, min(min(ye), bv.min()) - 100)
        ax.set_aspect("equal")
        ax.set_title(title + "\ncell: sightings / tracks; grey = < 30 sightings or < 5 tracks; dotted: 10-60 deg",
                     fontsize=8)
        ax.tick_params(labelsize=7)
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    fig.colorbar(sm, ax=axs, shrink=0.8, label="per-sighting exact-read rate (accepted reads, readable tracks)")
    p = FIGS / "fov_per_sighting_rate_raw_rectified.png"
    fig.savefig(p, dpi=130, metadata=md)
    plt.close(fig)
    out.append(p)
    return out


def camera_border(cam):
    n = 400
    W, H = 3840, 2160
    top = np.stack([np.linspace(-0.5, W - 0.5, n), np.full(n, -0.5)], 1)
    right = np.stack([np.full(n, W - 0.5), np.linspace(-0.5, H - 0.5, n)], 1)
    bot = np.stack([np.linspace(W - 0.5, -0.5, n), np.full(n, H - 0.5)], 1)
    left = np.stack([np.full(n, -0.5), np.linspace(H - 0.5, -0.5, n)], 1)
    return np.concatenate([top, right, bot, left])


# =================================================================================================== report
def fmt_p(p, digits=1):
    return "-" if p is None else f"{100 * p:.{digits}f} %"


def fmt_ci(ci, digits=1):
    return "-" if not ci else f"[{100 * ci[0]:.{digits}f}, {100 * ci[1]:.{digits}f}]"


def fmt_n(x, d=3):
    if x is None:
        return "-"
    if isinstance(x, float) and not np.isfinite(x):
        return "nan"
    return f"{x:.{d}f}" if isinstance(x, float) else str(x)


def fmt_w(f, q, d=1):
    """A fitted width with its clip-bootstrap interval; a width outside the observed w_max range is not printed as a
    number (it is an extrapolation of a nearly flat fit, sometimes wider than the 3840-px frame)."""
    lo_, hi_ = f[f"{q}_clipboot95"]
    hi_s = "inf" if (hi_ is None or not np.isfinite(hi_)) else f"{hi_:.{d}f}"
    if not f[f"{q}_inside_observed_range"]:
        return (f"not reached in the observed range (> max w_max {f['w_max_observed_range_px'][1]:.0f} px) "
                f"[{lo_:.{d}f}, {hi_s}]")
    return f"{f[f'{q}_px']:.{d}f} [{lo_:.{d}f}, {hi_s}]"


def unsupported_reason(f, q):
    why = []
    if not np.isfinite(f[f"{q}_clipboot95"][1]):
        why.append("interval unbounded")
    if f[f"n_tracks_w_ge_{q}"] < MIN_TRACKS_AT_OR_ABOVE:
        why.append(f"extrapolated: {f[f'n_tracks_w_ge_{q}']} track(s) at or above")
    if not f[f"{q}_inside_observed_range"]:
        why.append("outside observed range")
    return "; ".join(why)


def write_report(path, head, full, sens, anatomy, binned, fov, migr, by_clip, icc_sim, definitions, prov,
                 n_truth_with_O, geom_check, rt_err, sens_full, sens_detail, cov_sim, closest_censoring, box_sd):
    o = full["overall"]
    o22 = sens_full["excl_clip_00022"]["overall"]
    L = []
    A = L.append
    A("# 4K review set: thesis statistics (PRIMARY implementation, eval4k_stats.py)")
    A("")
    # PORT: provenance sentence (public tables instead of the label database)
    A(f"Generated {prov['generated']} by the public port from the tables of `data/field-4k-2026-10`, exported from "
      f"the label database as saved at 15:44 on 2026-11-24 (`sightings.csv` sha256 "
      f"`{prov['inputs']['sightings_csv']['sha256'][:16]}...`; every input unchanged during the run). Code sha256 "
      f"`{prov['code_sha256'][:16]}...` (port of `{prov['port_of_code_sha256'][:16]}...`); every input's sha256 is in "
      "`stats_full.json -> provenance` and "
      f"`PROVENANCE.json`. Every number below is in `stats_full.json` (path given per section); proportions there are "
      "fractions, here percentages. No plate string appears in this report, the tables or the figures.")
    A("")
    A("Everything is per **track** (physical vehicle: cards merged by `same_vehicle_as` within a clip) unless it says "
      "sightings. Ranges and angles are the **PREDICTED** box chain (not rangefinder-validated; robust SD "
      f"{100 * box_sd:.1f} % per sighting against the validated IPPE corner model, `checks.box_log_sd_robust_2160p`, "
      "from the geometry provenance). 'Closest approach' is the closest OBSERVED sighting: for "
      f"{closest_censoring['all']['n_at_first_or_last_frame']} of {closest_censoring['all']['n_tracks']} tracks "
      f"({fmt_p(closest_censoring['all']['share'])}) it is the track's first or last frame, so the true closest "
      "approach was cut off by the frame or the track end (`stats_full.json -> closest_censoring`; by field angle: " +
      ", ".join(f"{lab} deg {fmt_p(c['share'], 0)}" for lab, c in closest_censoring["by_theta_bin"].items()) + ").")
    A("")
    A("## 1. Headline (`headline.json`, `stats_full.json -> overall`)")
    A("")
    A(f"- {head['n_cards']} cards -> {head['n_tracks']} tracks in {head['n_clips']} clips. Categories (tracks): " +
      ", ".join(f"{c} {n}" for c, n in head["n_tracks_by_category"].items()) + ".")
    A(f"- Readable by eye (full plate on the vehicle's own crops): {head['n_readable']} tracks; K = {head['K']} of "
      f"them have at least one accepted read; {full['n_ties']} readable tracks have a tie for the top accepted read "
      "(scored as failures).")
    A("")
    cvs = [r for r in cov_sim if r["pattern"].startswith("clips") and r["rho_true"] in (0.03, 0.05)]
    assert cvs
    rng_cov = lambda key: f"{min(r[key] for r in cvs):.3f}-{max(r[key] for r in cvs):.3f}"  # noqa: E731
    A("Intervals (review fix): the **clip bootstrap** is the spec's clustered interval but it is approximate: on this "
      "set's real clip sizes (39-40 clips, the largest holding about 30 % of the tracks) it covers only "
      f"{rng_cov('cov_p_clipboot')} at rho 0.03-0.05 (simulation, section 6). The **Kish-adjusted Wilson** (Wilson on "
      "n_eff = n / DEFF with the cell's own plug-in ICC) covers "
      f"{rng_cov('cov_p_kish_wilson')} there and is the better clustered interval for thesis-facing track proportions. "
      "The plain **Wilson** treats tracks as independent (the thesis Eq. model-wilson assumption) and covers only "
      f"{rng_cov('cov_p_wilson_indep')}; it is shown for continuity, not as a 95 % interval for these data. The last "
      "column repeats each estimate without clip 00022 (the 3x time-lapse clip that dominates the set).")
    A("")
    A("| metric | k / n | estimate | clip bootstrap 95 % (approx.) | Kish-adjusted Wilson 95 % (n_eff) | "
      "Wilson 95 % (tracks treated as independent) | track bootstrap 95 % | excl. clip 00022: estimate [clip boot] |")
    A("|---|---|---|---|---|---|---|---|")
    for lab, key in (("A_trk: consensus correct / K", "A_trk"), ("end-to-end: consensus correct / readable", "endtoend"),
                     ("alert hit (any accepted read = truth) / readable", "alert_hit"),
                     ("alert hit / K", "alert_hit_over_K"),
                     ("review-tool vote correct / readable", "review_vote"),
                     ("module consensus (thesis_outcome read and = truth) / readable", "module_consensus"),
                     ("module consensus / K", "module_consensus_over_K"),
                     ("human readable share (readable / readable+partial+cannot)", "human_readable_share"),
                     ("SUPPLEMENTARY: A_trk with top-count ties broken by summed score (not the thesis rule)",
                      "A_trk_ties_broken_by_score_SUPPLEMENTARY")):
        b = o[key]
        b2 = o22[key]
        ne = f" (n_eff {b['kish']['n_eff']:.0f})" if b["kish"] else ""
        A(f"| {lab} | {b['k']} / {b['n']} | {fmt_p(b['p'])} | {fmt_ci(b['clipboot95'])} | "
          f"{fmt_ci(b['kish_wilson95'])}{ne} | {fmt_ci(b['wilson95'])} | - | "
          f"{b2['k']}/{b2['n']} = {fmt_p(b2['p'])} {fmt_ci(b2['clipboot95'])} |")
    for lab, key in (("per-sighting exact-read rate (accepted sightings of readable tracks)", "per_sighting"),
                     ("CER (sum edit / sum truth length, accepted sightings)", "cer")):
        b = o[key]
        b2 = o22[key]
        A(f"| {lab} | {b['num']:.0f} / {b['den']:.0f} | {fmt_p(b['value'], 2)} | {fmt_ci(b['clipboot95'], 2)} | - | - | "
          f"{fmt_ci(b['trackboot95'], 2)} | {fmt_p(b2['value'], 2)} {fmt_ci(b2['clipboot95'], 2)} |")
    A("")
    A(f"Legibility and system 50 % / 90 % widths (logistic on log w_max, clip bootstrap B = 2000; "
      f"`stats_full.json -> logistic`):")
    A("")
    A("| fit | n tracks | slope per log px [clip boot 95 %]; replicates with slope <= 0 | w50 px [95 %] | "
      "w90 px [95 %] | on-axis range at w50 / w90 (m) | observed w_max range px; tracks at or above w50 / w90 |")
    A("|---|---|---|---|---|---|---|")

    def conv(f, q):
        if f[f"{q}_supported"]:
            return f"{f[f'on_axis_range_at_{q}_m']:.1f}"
        return "not given (" + unsupported_reason(f, q) + ")"
    for k_, lab in (("legibility_vs_wmax", "human legibility P(readable)"),
                    ("system_vs_wmax", "system P(consensus correct, given readable)")):
        f = full["logistic"][k_]
        A(f"| {lab} | {f['n']} ({f['k']} yes, {f['n_clips']} clips) | {f['b1_per_log_px']:.2f} "
          f"[{f['b1_clipboot95'][0]:.2f}, {f['b1_clipboot95'][1]:.2f}]; {f['b1_boot_n_le0']} of {f['boot_B']} "
          f"(non-converged: {f['boot_nonconverged']}) | {fmt_w(f, 'w50')} | {fmt_w(f, 'w90')} | "
          f"{conv(f, 'w50')} / {conv(f, 'w90')} | "
          f"{f['w_max_observed_range_px'][0]:.0f}-{f['w_max_observed_range_px'][1]:.0f}; "
          f"{f['n_tracks_w_ge_w50']} / {f['n_tracks_w_ge_w90']} |")
    A("")
    sy = full["logistic"]["system_vs_wmax"]
    lgf = full["logistic"]["legibility_vs_wmax"]
    A(f"- Human legibility rises steeply with width: slope {lgf['b1_per_log_px']:.2f} "
      f"[{lgf['b1_clipboot95'][0]:.2f}, {lgf['b1_clipboot95'][1]:.2f}] per log px, well away from 0; its w50 and w90 "
      "lie inside the data with hundreds of tracks on either side.")
    if sy["b1_clipboot95_includes_0"]:
        A(f"- **The system slope is not distinguishable from 0 at clip level**: {sy['b1_per_log_px']:.2f} with clip "
          f"bootstrap 95 % [{sy['b1_clipboot95'][0]:.2f}, {sy['b1_clipboot95'][1]:.2f}] ({sy['b1_boot_n_le0']} of "
          f"{sy['boot_B']} replicates have slope <= 0; the unclustered Wald interval "
          f"[{sy['b1_per_log_px'] - 1.96 * sy['se_b1']:.2f}, {sy['b1_per_log_px'] + 1.96 * sy['se_b1']:.2f}] "
          + ("excludes 0, so the clip clustering is what removes the significance" if
             sy['b1_per_log_px'] - 1.96 * sy['se_b1'] > 0 else "includes 0 as well") +
          "). The clip-level data therefore do not establish "
          "that system accuracy rises with plate width, and the system w50 / w90 are only weakly identified (upper "
          f"limits inf: {sy['boot_n_inf_w50']} / {sy['boot_n_inf_w90']} replicates never reach 50 / 90 %). The system "
          f"w90 ({sy['w90_px']:.0f} px) has {sy['n_tracks_w_ge_w90']} track(s) at or above it: it is the fitted shape "
          "extrapolated, not a measurement, and it is not converted to a range.")
    else:
        A(f"- System slope {sy['b1_per_log_px']:.2f} [{sy['b1_clipboot95'][0]:.2f}, {sy['b1_clipboot95'][1]:.2f}].")
    A("- Why many system failures occur at large widths (e.g. vote losses and tie-rule losses, section 9) is a "
      "hypothesis for the discussion; this fit does not test it.")
    A("")
    a0w = full["logistic"]["legibility_vs_wmax"]["w50_px"] * full["logistic"]["legibility_vs_wmax"]["on_axis_range_at_w50_m"]
    A(f"The on-axis range is only a labelled conversion D = a0 W / w (a0 W = {a0w:.1f} m px, W = 0.3048 m, "
      "3840-px frame), not a measured range, and it is given only for a width with a finite bootstrap interval, "
      f"inside the observed range and with >= {MIN_TRACKS_AT_OR_ABOVE} tracks at or above it.")
    A("")
    A("A width outside the observed w_max range is an extrapolation of the fitted curve and is printed as 'not "
      "reached in the observed range'; a bootstrap upper limit of inf means that in more than 2.5 % of the clip "
      "resamples the fitted curve never reaches that level (flat or falling replicate).")
    A("")
    A("Figures: `figures/legibility_system_vs_width_range.png`, `figures/fov_per_sighting_rate_raw_rectified.png`.")
    A("")

    def ps_cell(c):
        b = c["per_sighting"]
        if not b["den"]:
            return "-"
        if c["K"] < MIN_TRACKS:  # thesis rule 4: counts only, no interval, not interpreted
            return f"{b['num']:.0f}/{b['den']:.0f} sightings (K < 10: counts only, not interpreted)"
        if b["boot_degenerate"]:
            return f"{fmt_p(b['value'])} (degenerate, no interval)"
        return f"{fmt_p(b['value'])} {fmt_ci(b['trackboot95'])}"

    def cer_cell(c):
        b = c["cer"]
        if not b["den"]:
            return "-"
        if c["K"] < MIN_TRACKS:
            return f"{b['num']:.0f}/{b['den']:.0f} chars (K < 10)"
        return fmt_n(b["value"])

    def ci_or_dgn(b):
        return "degenerate (k = 0 or k = n)" if b.get("clipboot_degenerate") else fmt_ci(b["clipboot95"])

    def bin_md(title, key, order, src):
        A(f"## {title} (`tables/{src}`, `stats_full.json -> bins.{key}`)")
        A("")
        A("| bin | tracks | clips | readable | partial | cannot | not plate | mixed | human readable share | K | "
          "A_trk [Wilson, tracks indep.] [clip boot, approx.] | end-to-end [Wilson, tracks indep.] | "
          "alert hit / readable | per-sighting rate [track boot] | CER |")
        A("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for lab in order:
            if lab not in full["bins"][key]:
                continue
            c = full["bins"][key][lab]
            nb = c["n_by_category"]
            a = c["A_trk"]
            fl = " (few clips)" if a["few_clusters"] and a["n"] else ""
            ft = " (K < 10)" if c["K"] < MIN_TRACKS else ""
            A(f"| {lab} | {c['n_tracks']} | {c['n_clips']} | {nb['readable']} | {nb['partial']} | {nb['cannot_read']} | "
              f"{nb['not_a_plate']} | {nb['mixed']} | {fmt_p(c['human_readable_share']['p'])} "
              f"({c['human_readable_share']['k']}/{c['human_readable_share']['n']}) | {c['K']} | "
              f"{a['k']}/{a['n']} = {fmt_p(a['p'])} {fmt_ci(a['wilson95'])} {ci_or_dgn(a)}{fl}{ft} | "
              f"{c['endtoend']['k']}/{c['endtoend']['n']} = {fmt_p(c['endtoend']['p'])} {fmt_ci(c['endtoend']['wilson95'])} | "
              f"{c['alert_hit']['k']}/{c['alert_hit']['n']} = {fmt_p(c['alert_hit']['p'])} | "
              f"{ps_cell(c)} | {cer_cell(c)} |")
        A("")

    bin_md("2. By range at closest approach (box chain)", "range", [b[2] for b in RANGE_EDGES], "by_range_bin.csv")
    bin_md("3. By field angle at closest approach", "theta", [b[2] for b in THETA_EDGES], "by_theta_bin.csv")
    bin_md("4. By track maximum box width (4K px)", "width", [b[2] for b in WIDTH_EDGES], "by_width_bin.csv")
    bin_md("5. By the labelling plan's bin (on-axis width model)", "plan", PLAN_BINS, "by_plan_bin.csv")
    A("Plan bin (rows; `vehicles.range_bin` of the track's closest member) -> box-chain bin at closest approach "
      "(columns) (`tables/plan_bin_migration.csv`, `stats_full.json -> plan_bin_migration`):")
    A("")
    A("| plan bin | " + " | ".join(b[2] + " m" for b in RANGE_EDGES) + " | total |")
    A("|---|" + "---|" * (len(RANGE_EDGES) + 1))
    for pb in PLAN_BINS:
        cells = [migr.get((pb, b[2]), 0) for b in RANGE_EDGES]
        if sum(cells):
            A(f"| {pb} | " + " | ".join(str(c) for c in cells) + f" | {sum(cells)} |")
    A("")
    A("Binned points for the legibility and system curves (`tables/binned_*.csv`, "
      "`stats_full.json -> binned_points`):")
    A("")
    A("A clip bootstrap of a bin with k = 0 or k = n collapses to a point and is not an interval: it is marked "
      "'degenerate' and only the Wilson interval is given (in the figures: open marker).")
    A("")
    A("| curve | bin | k / n | p | Wilson 95 % (tracks indep.) | clip boot 95 % (approx.) | median w_max px | "
      "median D_close m |")
    A("|---|---|---|---|---|---|---|---|")
    for k_, rows in binned.items():
        for r in rows:
            A(f"| {k_} | {r['bin']} | {r['k']} / {r['n']} | {fmt_p(r['p'])} | {fmt_ci(r['wilson95'])} | "
              f"{ci_or_dgn(r)} | {fmt_n(r['median_w_max_px'], 1)} | {fmt_n(r['median_D_close_m'], 2)} |")
    A("")
    A("## 6. Clustering (`tables/clustering_icc.csv`, `stats_full.json -> icc`)")
    A("")
    A("| level | indicator | ICC rho | 95 % cluster bootstrap (approx.) | consistent with 0? | clusters | units | m_w | "
      "Kish DEFF at rho-hat [range over rho's interval] | n_eff at rho-hat [range] |")
    A("|---|---|---|---|---|---|---|---|---|---|")
    for lev_, d_ in full["icc"].items():
        dr, nr = d_["deff_range_from_rho_boot95"], d_["n_eff_range_from_rho_boot95"]
        A(f"| {lev_} | {d_['indicator']} | {d_['rho']:.4f} | [{d_['boot95'][0]:.4f}, {d_['boot95'][1]:.4f}] | "
          f"{'yes' if d_['rho_boot95_includes_0'] else 'no'} | {d_['k_clusters']} | {d_['N_units']} | {d_['m_w']:.1f} | "
          f"{d_['deff_kish']:.2f} [{dr[0]:.2f}, {dr[1]:.2f}] | {d_['n_eff']:.1f} [{nr[0]:.1f}, {nr[1]:.1f}] |")
    A("")
    tc = full["icc"]["track_in_clip_consensus"]
    tr = full["icc"]["track_in_clip_readable"]
    A(f"- **Tracks within clips:** the ICCs ({tc['rho']:.3f} consensus, {tr['rho']:.3f} readable-by-eye) are small and "
      "their cluster-bootstrap intervals include 0: the data are consistent with no clip effect at all. The point "
      f"DEFF ({tc['deff_kish']:.2f} and {tr['deff_kish']:.2f}) and n_eff ({tc['n_eff']:.1f}, {tr['n_eff']:.1f}) are "
      "therefore not properties of the data: over rho's interval DEFF ranges "
      f"{tc['deff_range_from_rho_boot95'][0]:.1f}-{tc['deff_range_from_rho_boot95'][1]:.1f} (consensus) and "
      f"{tr['deff_range_from_rho_boot95'][0]:.1f}-{tr['deff_range_from_rho_boot95'][1]:.1f} (readable). Because m_w is "
      "large (one clip holds about 30 % of the tracks), even a small rho gives a large DEFF; the variance inflation "
      "seen by the clip bootstrap itself (section 1: clip-bootstrap vs Wilson width) is smaller. Quote the ICC with "
      "its interval, not n_eff.")
    si = full["icc"]["sighting_in_track"]
    A(f"- **Sightings within tracks:** rho {si['rho']:.3f} [{si['boot95'][0]:.3f}, {si['boot95'][1]:.3f}] is clearly "
      "positive: the track, not the sighting, is the unit; per-sighting rates need the track bootstrap.")
    A("")
    A("Estimator: one-way random-effects ANOVA for unequal cluster sizes (Donner 1986; Ridout, Demetrio & Firth 1999), "
      "n0 = (N - sum m_i^2/N)/(k - 1), rho = (MSB - MSW)/(MSB + (n0 - 1) MSW); reported as is, truncated at 0 only "
      "inside DEFF = 1 + (m_w - 1) rho, m_w = sum m^2 / sum m, n_eff = N / DEFF. The headline "
      "`deff_track_in_clip`/`neff_track_in_clip` use the consensus indicator over readable tracks.")
    A("")
    A("Simulation test of the estimator (beta-binomial clusters with known rho, 2000 data sets per row; it must pass "
      "before the estimator is used; `tables/icc_simulation_test.csv`):")
    A("")
    A("| configuration | true rho | p | mean estimate | SD | bias | tolerance | pass |")
    A("|---|---|---|---|---|---|---|---|")
    for r in icc_sim:
        A(f"| {r['config']} | {r['rho_true']} | {r['p']} | {r['mean_hat']:.4f} | {r['sd_hat']:.4f} | "
          f"{r['bias']:+.4f} | {r['tol']} | {r['pass']} |")
    A("")
    A(f"The same estimator and every interval method reported here on the set's **real** cluster sizes "
      f"(`tables/interval_coverage_real_sizes.csv`, `stats_full.json -> interval_coverage_real_sizes`; "
      f"beta-binomial, {COV_NSIM} data sets x B = {COV_B} per row, seed 20261124; Monte Carlo SE of a coverage near "
      "0.93 about 0.011). Coverage = share of simulated data sets whose 95 % interval contains the true value; "
      "'boot var / true var' = mean bootstrap variance of p-hat over its simulated variance (below 1 = the bootstrap "
      "is too narrow). The estimator must stay unbiased on these sizes (asserted) and the Kish-adjusted Wilson must "
      "cover >= 0.90 for the clip patterns (asserted, since the report promotes it).")
    A("")
    A("| cluster sizes | k | max size | true rho | p | mean rho-hat | median rho-hat | SD | coverage of p: clip/track "
      "bootstrap | Wilson (indep.) | Kish-adjusted Wilson | coverage of rho: cluster bootstrap | boot var / true var |")
    A("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in cov_sim:
        bv = "-" if r["boot_var_over_true_var"] is None else f"{r['boot_var_over_true_var']:.2f}"
        A(f"| {r['pattern']} | {r['k_clusters']} | {r['max_size']} | {r['rho_true']} | {r['p']} | "
          f"{r['mean_rho_hat']:.4f} | {r['median_rho_hat']:.4f} | {r['sd_rho_hat']:.4f} | {r['cov_p_clipboot']:.3f} | "
          f"{r['cov_p_wilson_indep']:.3f} | {r['cov_p_kish_wilson']:.3f} | {r['cov_rho_clusterboot']:.3f} | {bv} |")
    A("")
    A("Reading: with one dominant clip the clip percentile bootstrap is too narrow (coverage about 0.91-0.93 and "
      "bootstrap variance below the true variance once rho > 0), the ICC's own bootstrap interval undercovers in the "
      "same way, and Wilson over tracks is far too narrow once rho > 0. All clip-level bootstrap intervals in this "
      "report are therefore labelled approximate; the Kish-adjusted Wilson is the clustered interval to quote for "
      "track proportions, with the excl.-00022 column as the sensitivity check.")
    A("")
    A("## 7. Sensitivity (`tables/sensitivity.csv`, `stats_full.json -> sensitivity`)")
    A("")
    names = list(sens)
    A("| metric | " + " | ".join(names) + " |")
    A("|---|" + "---|" * len(names))
    for k_ in ("n_cards", "n_tracks", "n_clips", "n_readable", "K", "A_trk", "A_trk_clipboot", "endtoend",
               "endtoend_clipboot", "alert_hit", "review_vote_rate", "module_consensus_rate", "per_sighting_rate",
               "per_sighting_trackboot", "cer", "icc_sighting_in_track", "icc_track_in_clip_consensus",
               "icc_track_in_clip_consensus_boot", "icc_track_in_clip_readable", "deff_track_in_clip", "kappa_blind",
               "blind_agreement"):
        cells = []
        for nm in names:
            v_ = sens[nm][k_]
            if isinstance(v_, list):
                cells.append(f"[{v_[0]:.3f}, {v_[1]:.3f}]")
            elif isinstance(v_, float):
                cells.append(f"{v_:.4f}")
            else:
                cells.append(str(v_))
        A(f"| {k_} | " + " | ".join(cells) + " |")
    for key in ("A_trk", "endtoend", "alert_hit", "human_readable_share"):
        A(f"| {key} Kish-adjusted Wilson | " + " | ".join(fmt_ci(sens_detail[nm][f'{key}_kish_wilson95'], 1)
                                                          for nm in names) + " |")
    for pref, fk in (("legibility", "legibility_vs_wmax"), ("system", "system_vs_wmax")):
        A(f"| {pref} slope [clip boot] | " + " | ".join(
            f"{sens_detail[nm][f'{pref}_b1']:.2f} [{sens_detail[nm][f'{pref}_b1_clipboot95'][0]:.2f}, "
            f"{sens_detail[nm][f'{pref}_b1_clipboot95'][1]:.2f}]" for nm in names) + " |")
        for q in ("w50", "w90"):
            A(f"| {pref}_{q}_px [clip boot] | " + " | ".join(
                fmt_w(sens_full[nm]["logistic"][fk], q) +
                ("" if sens_detail[nm][f"{pref}_{q}_supported"] else
                 f"; not supported ({unsupported_reason(sens_full[nm]['logistic'][fk], q)})")
                for nm in names) + " |")
    A("")
    A("A width outside the observed w_max range is shown as 'not reached in the observed range' (the fitted curve is "
      "nearly flat there; the numbers behind it, e.g. thousands of px, would be wider than the 3840-px frame and mean "
      "nothing physically); the raw values stay in `tables/sensitivity.csv` and every width's interval, in-range and "
      "support flags are in `tables/sensitivity_widths_and_intervals.csv`. 'Not supported' = interval unbounded, "
      f"outside the observed range or fewer than {MIN_TRACKS_AT_OR_ABOVE} tracks at or above.")
    A("")
    A("No sighting in the set is beyond the calibrated 59.47 deg (the geometry provenance reports 0 extrapolated rows), "
      "so the third column equals the full set.")
    A("")
    bl = full["blind"]
    A("## 8. Label reliability: blind audit (`tables/blind_confusion.csv`, `stats_full.json -> blind_audit`)")
    A("")
    # PORT: the rater is named by the pseudonym R1 of the public tables
    A(f"{bl['n_blind']} blind cards: the rater's (R1) blind reading (crops only, before any model read was shown) "
      "versus his final review of the same card. Intra-rater (the same rater twice, under different information), not "
      "inter-rater. Final category = the card's own verdict (top-1 / other candidate / typed truth = full; no card "
      "has a truth only via `truth_from`).")
    A("")
    A("| blind \\ final | " + " | ".join(bl["categories"]) + " |")
    A("|---|" + "---|" * len(bl["categories"]))
    for i, c in enumerate(bl["categories"]):
        A(f"| {c} | " + " | ".join(str(x) for x in bl["confusion_blind_rows_final_cols"][i]) + " |")
    A("")
    A(f"- Percent agreement {fmt_p(bl['percent_agreement'])}; Cohen's kappa {bl['kappa']:.3f}, card bootstrap 95 % "
      f"[{bl['kappa_boot95'][0]:.3f}, {bl['kappa_boot95'][1]:.3f}] (B = 10,000; {bl['kappa_boot_nonfinite']} "
      f"undefined replicates); Landis & Koch: {bl['landis_koch']} (interval spans {bl['landis_koch_lo']} to "
      f"{bl['landis_koch_hi']}).")
    A(f"- Cards full in both: {bl['n_full_both']}; exact string agreement {bl['n_exact_string']}/{bl['n_full_both']} = "
      f"{fmt_p(bl['exact_string_agreement'])} {fmt_ci(bl['exact_string_wilson95'])}; character agreement (1 - CER) "
      f"{fmt_p(bl['char_agreement_1_minus_cer'], 2)} ({bl['edit_sum']} edits over {bl['truth_len_sum']} characters).")
    A(f"- Anchoring check (as cmd_stats): blind reading = model top-1 on {bl['blind_equals_model_top1']} cards; final "
      f"truth = model top-1 on {bl['final_truth_equals_model_top1']} cards.")
    A("")
    A("## 9. Error anatomy of wrong consensus reads (`tables/error_anatomy_tracks.csv`, "
      "`tables/error_substitution_pairs.csv`, `stats_full.json -> error_anatomy`)")
    A("")
    A(f"- Readable tracks in K whose consensus is wrong: {anatomy['n_wrong_consensus_in_K']} (of which "
      f"{anatomy['n_ties']} are ties for the top count, which have no consensus string to dissect).")
    A(f"- Edit distance of the wrong consensus to the truth (non-tie): {anatomy['edit_distance_hist']}.")
    A(f"- Patterns (extended look-alike list, this script's 30 pairs): {anatomy['pattern_counts']}.")
    A(f"- Patterns with only the five look-alike pairs the spec names (0/D, 8/B, 1/I, 5/S, 2/Z): "
      f"{anatomy['pattern_counts_core_pairs']}. Thesis wording should quote the core-pair count "
      f"({anatomy['pattern_counts_core_pairs'].get('look-alike substitution(s) only', 0)} tracks) and give the "
      f"extended count ({anatomy['pattern_counts'].get('look-alike substitution(s) only', 0)}) only with the list as a "
      "footnote: the extended list includes loose pairs (e.g. 0/U, 0/8, 6/8, H/M, Y/V, 1/7, 7/T).")
    A(f"- Operations over all wrong consensus reads (alignment truth -> read; deletion = truth character missing): "
      f"{anatomy['op_counts']}; dropped first character {anatomy['n_dropped_first']}, dropped last "
      f"{anatomy['n_dropped_last']}.")
    A(f"- Two different failure modes (review fix): in {anatomy['n_nontie_truth_among_accepted']} of the "
      f"{anatomy['n_nontie']} non-tie wrong consensus reads the truth was among the track's accepted reads but **lost "
      f"the vote** (rank of the truth among the distinct accepted reads: {anatomy['truth_rank_hist_nontie']}); in "
      f"{anatomy['n_tie_truth_tied_first']} of the {anatomy['n_ties']} ties the truth was **tied for first and lost to "
      f"the tie rule** (a further {anatomy['n_tie_truth_among_accepted'] - anatomy['n_tie_truth_tied_first']} ties had "
      "the truth among the accepted reads below the tied top). Together "
      f"{anatomy['n_truth_among_accepted']} of {anatomy['n_wrong_consensus_in_K']} wrong tracks had the truth among "
      "their accepted reads. The supplementary tie-broken A_trk (section 1) shows what the tie rule alone costs.")
    A("")
    A("Substitutions (truth character -> read character), most frequent first:")
    A("")
    A("| truth | read | n | look-alike (extended list) | look-alike (spec core pairs) |")
    A("|---|---|---|---|---|")
    for r in anatomy["substitution_pairs_truth_to_read"][:25]:
        A(f"| {r['truth_char']} | {r['read_char']} | {r['n']} | {'yes' if r['lookalike'] else ''} | "
          f"{'yes' if r['lookalike_core'] else ''} |")
    A("")
    A("Look-alike pairs (unordered) used for the label: " +
      ", ".join(f"{a}/{b}" for a, b in anatomy["lookalike_pairs_used"]) + f". {n_truth_with_O} readable truth(s) "
      "contain the letter O, which LPRNet's US charset does not have.")
    A("")
    A("## 10. Per-sighting exact-read rate over the field of view (`tables/fov_bins_*.csv`, "
      "`stats_full.json -> fov_bins`)")
    A("")
    for key in ("raw", "rectified"):
        bins = fov[key]["bins"]
        ok = [b for b in bins if not b["greyed"]]
        A(f"- {key}: {len(bins)} occupied cells of {fov[key]['cell_px'][0]}x{fov[key]['cell_px'][1]} px, {len(ok)} with "
          f">= 30 sightings and >= 5 tracks; their rates range {min(b['rate'] for b in ok):.3f}-"
          f"{max(b['rate'] for b in ok):.3f}.")
    A("")
    A("## 11. By clip (`tables/by_clip.csv`, `stats_full.json -> by_clip`)")
    A("")
    A("| clip | time-lapse | cards | tracks | readable | K | consensus correct | alert hit | partial | cannot | not plate "
      "| mixed | accepted sightings (readable) |")
    A("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in by_clip:
        A(f"| {r['src']} | {r['timelapse']} | {r['n_cards']} | {r['n_tracks']} | {r['n_readable']} | {r['K']} | "
          f"{r['n_consensus_correct']} | {r['n_alert_hit']} | {r['n_partial']} | {r['n_cannot_read']} | "
          f"{r['n_not_a_plate']} | {r['n_mixed']} | {r['n_accepted_sightings_readable']} |")
    A("")
    A("## 12. What the database's module fields mean (read from the code before use)")
    A("")
    A("- **`vehicles.thesis_outcome` / `vehicles.thesis_consensus`** (set by `plate_label_review.py` "
      "`summarize_vehicle`, lines 686-697, from the run's `clip_tracks.csv`, which `read_rules.py evaluate_tracks` "
      "writes per plate track (src, NvDCF track id)). Per plate track, with the run's rules (`runs.read_rule`: "
      "score >= 0.5, 1-8 characters, no char-confidence floor; `runs.track_rule`: consensus = position_vote, "
      "min_share 0.5, min_position_agreement 1.0, max_gap_s 0.5, min_contiguous_s 0.5, min_cumulative_s 1.0, "
      "require any): the consensus string is a per-character vote weighted by each character's probability over the "
      "accepted readings of the modal length (length ties: larger summed score); share = the weakest position's "
      "winning vote fraction; supporting readings = accepted readings identical to the consensus; outcome 'read' if "
      "share >= 0.5, the supporting readings last >= 0.5 s contiguously (gaps <= 0.5 s) or >= 1.0 s cumulatively "
      "(video PTS), and no tie (in modal length or in any position's vote); 'partial' if accepted readings exist "
      "but that fails; 'no_read' if LPRNet ran but nothing was accepted. Per card: among the card's plate tracks the "
      "one with outcome 'read' and the most accepted readings (else the 'partial' one with the most), its full "
      "consensus string (not the '?'-masked partial string); 'n/a' if the card has no plate track in the file. So it "
      "is the module's own track output from ONE plate track of the card, not a vote over all the card's sightings.")
    A("- **`vehicles.pos_vote`** (`plate_label_review.py position_vote`, lines 602-620): the review tool's own "
      "position vote over the card's accepted reads (all reads if none accepted): modal length (ties: larger summed "
      "score, then the shorter length), then per position the character with the largest summed character "
      "probability (ties: the larger character). It is a display aid on the review page, not the module's output; it "
      "is not used in any metric here (`stats_full.json` has the card-level `pos_vote_correct` per track only in "
      "`track_pose_extra.csv`).")
    A("- The **review-tool vote** (`review_vote_rate`) is `cmd_stats`'s 'exact match': the candidate text with the "
      "largest summed `acc_rank_score` (sum of `lpr_all_score` of that text's accepted readings) over the track's "
      "cards. It differs from the consensus read (most frequent accepted read).")
    A("")
    A("## 13. Definitions and choices (`stats_full.json -> definitions`)")
    A("")
    for k_, v_ in definitions.items():
        A(f"- **{k_}**: {v_}")
    A("")
    A("## 14. Where the spec was ambiguous and what this implementation chose (`stats_full.json -> ambiguities`)")
    A("")
    for a_ in AMBIGUITIES:
        A(f"- {a_}")
    A("")
    A("## 15. Checks run")
    A("")
    # PORT: the first and third bullets name the public sources of the checked values
    A(f"- Geometry columns of `sightings.csv`: all 45,081 rows recomputed from the full-precision telemetry boxes "
      f"(`telemetry/clip.jsonl.gz`, the values the label database holds) through `rp_common.box_to_calib` + "
      f"`box_geometry` + the box-chain k (provenance) and pitch; max |difference| per column: " +
      ", ".join(f"{k} {v:.1e}" for k, v in geom_check.items()) + " (tolerance 1e-3).")
    A(f"- Raw px -> ray -> rectified -> ray -> raw px round trip: max error {rt_err:.1e} px over all sightings "
      "(tolerance 1e-6).")
    A("- Public tables: every input's sha256 identical before and after; telemetry sha256 equal to the geometry "
      "provenance; card read counts and maximum widths agree with the sightings; `sightings.csv` boxes, scores, reads "
      "and accepted flags agree with the telemetry and the run's read rule row by row; `tracks.csv` equals the merge "
      "groups and categories computed here.")
    A("- ICC estimator simulation test passed (section 6), also on the set's real cluster sizes, with the coverage "
      "of every interval method reported.")
    A("")
    path.write_text("\n".join(L) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
