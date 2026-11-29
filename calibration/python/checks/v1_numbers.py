"""Independent re-derivation of the numbers in group "cal"'s patches (verifier, 2026-11-20).

Own implementation of the Scaramuzza model straight from the calibration JSON (camera_model.py is
used only as a cross-check of the inverse table). Correlated draws: Cholesky of the clustered
correlation matrix, scaled by the clustered SDs (8 parameters; S21 fixed), seed 20261121.
Run (from calibration/python/checks): python -I -B v1_numbers.py
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

VIZ = Path(__file__).resolve().parents[2]  # the calibration/ folder
OUT = Path(__file__).with_name("v1_numbers_output.txt")
lines = []


def out(*a):
    s = " ".join(str(x) for x in a)
    lines.append(s)
    print(s)


d = json.load(open(VIZ / "data" / "n4pro_scaramuzza_96img.json"))
a = np.array(d["MappingCoefficients"], float)
c = np.array(d["DistortionCenter"], float)
S = np.array(d["StretchMatrix"], float)
H, W = d["ImageSize"]
cov = d["StandardErrors"]["Covariance"]
C = np.array(cov["clustered"])[:8, :8]
sd = np.sqrt(np.diag(C))
R = C / np.outer(sd, sd)
beta0 = np.r_[a, c, S[0, 0], S[0, 1]]

out("== correlations (full precision) ==")
names = ["a0", "a2", "a3", "a4", "cx", "cy", "S11", "S12"]
for i, j in [(1, 2), (2, 3), (1, 3)]:
    out(f"corr {names[i]}-{names[j]} = {R[i, j]:.5f}")
out(f"rel SE a0 = {100 * sd[0] / a[0]:.4f} %")


def f(rho, a):
    return a[..., 0] + rho ** 2 * (a[..., 1] + rho * (a[..., 2] + rho * a[..., 3]))


def df(rho, a):
    return rho * (2 * a[..., 1] + rho * (3 * a[..., 2] + rho * 4 * a[..., 3]))


def theta_of_rho(rho, a):
    return np.arctan2(rho, f(rho, a))


def rho_of_theta(th, a, n_iter=60):
    """Own inversion: bisection on [0, rho_max] (rho_max = where theta stops increasing)."""
    th = np.asarray(th, float)
    a = np.asarray(a, float)
    lo = np.zeros(np.broadcast(th, a[..., 0]).shape)
    hi = np.full_like(lo, 4000.0)
    for _ in range(n_iter):
        mid = 0.5 * (lo + hi)
        g = theta_of_rho(mid, a) - th
        lo = np.where(g < 0, mid, lo)
        hi = np.where(g >= 0, mid, hi)
    return 0.5 * (lo + hi)


def sr(th, a):
    rho = rho_of_theta(th, a)
    s, co = np.sin(th), np.cos(th)
    return (rho * s + f(rho, a) * co) / (co - df(rho, a) * s)


def st(th, a):
    rho = rho_of_theta(th, a)
    return np.where(th > 0, rho / np.where(th > 0, np.sin(th), 1.0), a[..., 0])


def E(th, a):
    return sr(th, a) * st(th, a) / a[..., 0] ** 2


# monotonic range of theta(rho)
rho = np.linspace(0, 6000, 600001)
thr = theta_of_rho(rho, a)
k = np.argmax(np.diff(thr) <= 0)
out(f"\n== monotonic theta(rho) up to rho {rho[k]:.1f} px, theta {np.degrees(thr[k]):.2f} deg ==")
sys.path.insert(0, str(VIZ / "python"))
try:
    import camera_model as cm
    mdl = cm.build_models()["calibrated"]
    out(f"camera_model inverse-table theta_max {np.degrees(mdl.theta_max):.2f} deg")
except Exception as e:  # noqa: BLE001
    out("camera_model import failed:", e)
    mdl = None

# draws
rng = np.random.default_rng(20261121)
L = np.linalg.cholesky(R)
ND = 20000
Z = rng.standard_normal((ND, 8))
B = beta0 + (Z @ L.T) * sd
out(f"draw check corr(a3,a4) {np.corrcoef(B[:, 2], B[:, 3])[0, 1]:.4f}")
Ad = B[:, :4]

out("\n== C11 table: theta rho s_r s_t (px/deg 3840, 1920) E-1 [95%] eqs s_r/s_t; sd% of s_r, s_t ==")
for tdeg in [0, 10, 20, 30, 40, 50, 59.47, 59.5, 65.40]:
    th = np.radians(tdeg)
    if tdeg == 0:
        r0, srv, stv = 0.0, a[0], a[0]
        e_lo = e_hi = e = 0.0
        sdr = sdt = 100 * sd[0] / a[0]
    else:
        r0 = float(rho_of_theta(th, a))
        srv, stv = float(sr(th, a)), float(st(th, a))
        e = 100 * (srv * stv / a[0] ** 2 - 1)
        ed = 100 * (E(th, Ad) - 1)
        e_lo, e_hi = np.percentile(ed, [2.5, 97.5])
        sdr = 100 * np.std(sr(th, Ad)) / srv
        sdt = 100 * np.std(st(th, Ad)) / stv
    k = np.pi / 180
    out(f"{tdeg:6.2f} rho {r0:7.1f} s_r {srv * k:6.2f}/{srv * k / 2:6.2f} s_t {stv * k:6.2f}/{stv * k / 2:6.2f} "
        f"E-1 {e:6.3f} [{e_lo:6.2f},{e_hi:6.2f}] eqs {a[0] * np.cos(th / 2) * k:6.2f}/{a[0] / np.cos(th / 2) * k:6.2f} "
        f"sd s_r {sdr:.3f}% s_t {sdt:.3f}%  s_r/a0-1 {100 * (srv / a[0] - 1):+.2f}% s_t/a0-1 {100 * (stv / a[0] - 1):+.2f}%")
th = np.radians(59.5)
out(f"equidistant E-1 at 59.5: {100 * (th / np.sin(th) - 1):.2f} %; at 59.47: {100 * (np.radians(59.47) / np.sin(np.radians(59.47)) - 1):.2f} %")

# d = rho - 2 a0 sin(theta/2) at 59.47
for tdeg in [35, 59.47]:
    th = np.radians(tdeg)
    dd = rho_of_theta(th, Ad) - 2 * Ad[:, 0] * np.sin(th / 2)
    d0 = float(rho_of_theta(th, a) - 2 * a[0] * np.sin(th / 2))
    lo, hi = np.percentile(dd, [2.5, 97.5])
    out(f"d(theta={tdeg}) = {d0:.2f} px  95% [{lo:.2f}, {hi:.2f}]  half-width {0.5 * (hi - lo):.2f}")


# ---------- pixel -> ray, FOV
def rays(px, py, beta):
    beta = np.atleast_2d(beta)
    a_ = beta[:, :4]
    cx, cy = beta[:, 4], beta[:, 5]
    Sm = np.zeros((len(beta), 2, 2))
    Sm[:, 0, 0] = beta[:, 6]
    Sm[:, 0, 1] = beta[:, 7]
    Sm[:, 1, 0] = S[1, 0]
    Sm[:, 1, 1] = 1.0
    Si = np.linalg.inv(Sm)
    dx, dy = px - cx, py - cy
    ux = Si[:, 0, 0] * dx + Si[:, 0, 1] * dy
    uy = Si[:, 1, 0] * dx + Si[:, 1, 1] * dy
    r = np.hypot(ux, uy)
    z = f(r, a_)
    n = np.sqrt(r ** 2 + z ** 2)
    return np.stack([ux / n, uy / n, z / n], -1)


def ang(r1, r2):
    return np.degrees(np.arccos(np.clip(np.sum(r1 * r2, -1), -1, 1)))


def fov(beta):
    beta = np.atleast_2d(beta)
    cx, cy = beta[:, 4], beta[:, 5]
    l, r_, t, b = 0.5, W + 0.5, 0.5, H + 0.5
    Lr, Rr = rays(l, cy, beta), rays(r_, cy, beta)
    Tr, Br = rays(cx, t, beta), rays(cx, b, beta)
    TL, BR = rays(l, t, beta), rays(r_, b, beta)
    TR, BL = rays(r_, t, beta), rays(l, b, beta)
    return dict(h=ang(Lr, Rr), v=ang(Tr, Br), d1=ang(TL, BR), d2=ang(TR, BL),
                L=np.degrees(np.arccos(Lr[..., 2])), Rr=np.degrees(np.arccos(Rr[..., 2])),
                U=np.degrees(np.arccos(Tr[..., 2])), D=np.degrees(np.arccos(Br[..., 2])),
                Th=np.abs(Lr[..., 0] / Lr[..., 2]) + np.abs(Rr[..., 0] / Rr[..., 2]),
                Tv=np.abs(Tr[..., 1] / Tr[..., 2]) + np.abs(Br[..., 1] / Br[..., 2]),
                TLang=np.degrees(np.arccos(TL[..., 2])), TRang=np.degrees(np.arccos(TR[..., 2])),
                BLang=np.degrees(np.arccos(BL[..., 2])), BRang=np.degrees(np.arccos(BR[..., 2])),
                top_span=np.abs(TL[..., 0] / TL[..., 2]) + np.abs(TR[..., 0] / TR[..., 2]))


F0 = fov(beta0)
out("\n== FOV (nominal) ==")
for kk, v in F0.items():
    out(f"{kk}: {float(v[0]):.4f}")
Fd = fov(B[:4000])
for kk in ["h", "v", "d1", "d2", "Th"]:
    out(f"SD {kk}: {np.std(Fd[kk]):.4f}  (rel {100 * np.std(Fd[kk]) / np.mean(Fd[kk]):.3f} %)")
Th0 = float(F0["Th"][0])
sT = float(np.std(Fd["Th"]))
out(f"T_h {Th0:.5f}; sigma_T/T_h {100 * sT / Th0:.3f} %; width SD at 921.23 mm: {921.23 * sT:.2f} mm")

# top-row chord vs wall angle, columns
l, r_ = 0.5, W + 0.5
vs = np.linspace(0.5, H + 0.5, 2161)
chord_rows, wall_rows = [], []
for v in vs:
    rl, rr = rays(l, v, beta0)[0], rays(r_, v, beta0)[0]
    chord_rows.append(ang(rl, rr))
    wall_rows.append(np.degrees(np.arctan2(rr[0], rr[2]) - np.arctan2(rl[0], rl[2])))
chord_rows, wall_rows = np.array(chord_rows), np.array(wall_rows)
out(f"rows: chord {chord_rows.min():.2f}-{chord_rows.max():.2f}, wall {wall_rows.min():.2f}-{wall_rows.max():.2f}; "
    f"top row chord {chord_rows[0]:.2f} wall {wall_rows[0]:.2f}")
rc = rays(l, c[1], beta0)[0], rays(r_, c[1], beta0)[0]
out(f"centre row chord - wall: {ang(*rc) - np.degrees(np.arctan2(rc[1][0], rc[1][2]) - np.arctan2(rc[0][0], rc[0][2])):.2e} deg")
us = np.linspace(0.5, W + 0.5, 3841)
chord_c, wall_c = [], []
for u in us:
    rt, rb = rays(u, 0.5, beta0)[0], rays(u, H + 0.5, beta0)[0]
    chord_c.append(ang(rt, rb))
    wall_c.append(np.degrees(np.arctan2(-rt[1], rt[2]) - np.arctan2(-rb[1], rb[2])))
out(f"cols: chord {min(chord_c):.2f}-{max(chord_c):.2f}, wall {min(wall_c):.2f}-{max(wall_c):.2f}")

# ---------- wall test z statistic
Dm, Wm = 921.23, 2640.0
dbar, sdel = 5.0, 10 / np.sqrt(12)
pred = (Dm + dbar) * Th0
var = (Dm + dbar) ** 2 * sT ** 2 + Th0 ** 2 * (2.0 ** 2 + sdel ** 2) + 2 * 5.0 ** 2
out(f"\n== wall z ==  pred(delta=0) {Dm * Th0:.1f}; pred(dbar) {pred:.1f}; diff {Wm - pred:.1f}; sd {np.sqrt(var):.1f}; z {(Wm - pred) / np.sqrt(var):.2f}")
out(f"HFOV from tape: {np.degrees(2 * np.arctan(Wm / 2 / Dm)):.2f} (symmetric approx)")
out(f"pred at delta 6.0: {(Dm + 6.0) * Th0:.1f}; minus measured {(Dm + 6.0) * Th0 - Wm:.1f} ({100 * ((Dm + 6.0) * Th0 / Wm - 1):.2f} % of measured)")
out(f"D_eff = Wm/T_h = {Wm / Th0:.2f}")

# ---------- yaw: smallest predicted width over yaw
yaws = np.radians(np.linspace(-5, 5, 20001))
aL, aR = np.radians(F0["L"][0]), np.radians(F0["Rr"][0])
wid = Dm * (np.tan(aR + yaws) + np.tan(aL - yaws))
i = np.argmin(wid)
out(f"yaw: min width {wid[i]:.1f} at yaw {np.degrees(yaws[i]):+.2f} deg (shrink {Dm * Th0 - wid[i]:.2f} mm)")

# ---------- p(Z), Z_max
out("\n== p(Z) ==")
for s in [3840, 2560, 1920, 1280]:
    row = []
    for Wp in [0.3048, 0.1524]:
        for Zm in [5, 10, 20]:
            row.append(f"{a[0] * s / 3840 * Wp / Zm:.2f}")
    zm = [f"{a[0] * s / 3840 * 0.3048 / p:.2f}" for p in [18, 25, 60, 100]]
    out(s, "w/h:", row, "Zmax:", zm)

# ---------- board poses
ref = pd.read_csv(VIZ / "data" / "derived" / "board_poses_96.csv")
out(f"\n== board: n {len(ref)}, range {ref.range_centre_mm.min():.1f}-{ref.range_centre_mm.max():.1f} median {ref.range_centre_mm.median():.1f}; "
    f"tilt {ref.tilt_deg.min():.2f}-{ref.tilt_deg.max():.2f} median {ref.tilt_deg.median():.2f}; n_corners all 54: {(ref.n_corners == 54).all()}")
out(f"square angle at 0.7/0.9 m: {np.degrees(np.arctan(25.4 / 700)):.3f} / {np.degrees(np.arctan(25.4 / 900)):.3f} deg")
out(f"a0 * 2.0 um = {a[0] * 2.0e-3:.4f} mm")
out(f"board 7x10x25.4: {7 * 25.4} x {10 * 25.4} mm")

OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")
