"""Verifier: Monte Carlo precision of the intervals and SDs quoted in group "cal"'s patches.

Repeats the clustered correlated-draw propagation (Cholesky of the clustered correlation matrix,
8 parameters, S21 fixed) with 10 independent batches of 20,000 draws (200,000 in total) to give
the converged value and the batch-to-batch spread of: E(59.47 deg) - 1 [95 % CI], d(59.47 deg)
[95 % CI], and the SDs of HFOV, VFOV and DFOV (TL-BR).
Run (from calibration/python/checks): python -I -B v3_mc_precision.py
"""
import json
import os
from pathlib import Path

import numpy as np

d = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "data", "n4pro_scaramuzza_96img.json")))
a = np.array(d["MappingCoefficients"], float)
c = np.array(d["DistortionCenter"], float)
S = np.array(d["StretchMatrix"], float)
H, W = d["ImageSize"]
C = np.array(d["StandardErrors"]["Covariance"]["clustered"])[:8, :8]
sd = np.sqrt(np.diag(C))
R = C / np.outer(sd, sd)
L = np.linalg.cholesky(R)
beta0 = np.r_[a, c, S[0, 0], S[0, 1]]


def f(rho, A):
    return A[:, 0] + rho ** 2 * (A[:, 1] + rho * (A[:, 2] + rho * A[:, 3]))


def df(rho, A):
    return rho * (2 * A[:, 1] + rho * (3 * A[:, 2] + rho * 4 * A[:, 3]))


def rho_of_theta(th, A):
    lo = np.zeros(len(A))
    hi = np.full(len(A), 4000.0)
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        g = np.arctan2(mid, f(mid, A)) - th
        lo = np.where(g < 0, mid, lo)
        hi = np.where(g >= 0, mid, hi)
    return 0.5 * (lo + hi)


def E_d(th, A):
    rho = rho_of_theta(th, A)
    s, co = np.sin(th), np.cos(th)
    sr = (rho * s + f(rho, A) * co) / (co - df(rho, A) * s)
    E = sr * (rho / s) / A[:, 0] ** 2
    return 100 * (E - 1), rho - 2 * A[:, 0] * np.sin(th / 2)


def rays(px, py, B):
    A = B[:, :4]
    Sm = np.zeros((len(B), 2, 2))
    Sm[:, 0, 0], Sm[:, 0, 1], Sm[:, 1, 0], Sm[:, 1, 1] = B[:, 6], B[:, 7], S[1, 0], 1.0
    Si = np.linalg.inv(Sm)
    dx, dy = px - B[:, 4], py - B[:, 5]
    ux = Si[:, 0, 0] * dx + Si[:, 0, 1] * dy
    uy = Si[:, 1, 0] * dx + Si[:, 1, 1] * dy
    r = np.hypot(ux, uy)
    z = f(r, A)
    n = np.sqrt(r ** 2 + z ** 2)
    return np.stack([ux / n, uy / n, z / n], -1)


def ang(r1, r2):
    return np.degrees(np.arccos(np.clip(np.sum(r1 * r2, -1), -1, 1)))


rng = np.random.default_rng(20261121)
th = np.radians(59.47)
res = {k: [] for k in ["E_lo", "E_hi", "d_lo", "d_hi", "h", "v", "d1"]}
allE, alld = [], []
for b in range(10):
    B = beta0 + (rng.standard_normal((20000, 8)) @ L.T) * sd
    e, dd = E_d(th, B[:, :4])
    allE.append(e)
    alld.append(dd)
    lo, hi = np.percentile(e, [2.5, 97.5])
    res["E_lo"].append(lo)
    res["E_hi"].append(hi)
    lo, hi = np.percentile(dd, [2.5, 97.5])
    res["d_lo"].append(lo)
    res["d_hi"].append(hi)
    cx, cy = B[:, 4], B[:, 5]
    res["h"].append(np.std(ang(rays(0.5, cy, B), rays(W + 0.5, cy, B))))
    res["v"].append(np.std(ang(rays(cx, 0.5, B), rays(cx, H + 0.5, B))))
    res["d1"].append(np.std(ang(rays(0.5, 0.5, B), rays(W + 0.5, H + 0.5, B))))
lines = ["10 batches x 20,000 draws; value = pooled (200,000 draws); spread = SD between batches"]
allE, alld = np.concatenate(allE), np.concatenate(alld)
pE = np.percentile(allE, [2.5, 97.5])
pd_ = np.percentile(alld, [2.5, 97.5])
lines.append(f"E-1 at 59.47 deg: 95 % [{pE[0]:.3f}, {pE[1]:.3f}] %; batch SD of bounds {np.std(res['E_lo']):.3f} / {np.std(res['E_hi']):.3f}")
lines.append(f"d at 59.47 deg: 95 % [{pd_[0]:.2f}, {pd_[1]:.2f}] px (half-width {0.5 * (pd_[1] - pd_[0]):.2f}); batch SD {np.std(res['d_lo']):.3f} / {np.std(res['d_hi']):.3f}")
for k, nm in [("h", "HFOV"), ("v", "VFOV"), ("d1", "DFOV TL-BR")]:
    lines.append(f"SD {nm}: {np.mean(res[k]):.4f} deg (batch SD {np.std(res[k]):.4f})")
txt = "\n".join(lines)
print(txt)
Path(__file__).with_name("v3_mc_precision_output.txt").write_text(txt + "\n", encoding="utf-8")
