"""Figures for thesis Section 3.3 (group "cal"). Vector PDF + PNG preview, sized for a 6.5 in text width.

Run:  python -I -B cal_figures.py

Figures (file stem = LaTeX label suffix):
  cal-rtheta       r(theta) of the classical projections (f = a0) vs the calibrated polynomial; d = r - 2 a0 sin(theta/2)
  cal-equal-area   pixel area per steradian relative to on-axis, E(theta) - 1; calibration-corner coverage
  cal-scale        radial and tangential sampling density (px/deg at 3840 wide) vs theta
  cal-fov          frame outline on a wall at 921.23 mm; chord vs wall angle per image row and column
  cal-sheet        short-wall sheet: measured local scale relative to the model vs theta

Data: calib/n4pro_scaramuzza_96img.json via camera_model.py; projection-model/empirical/rtheta_points_96.csv
(corner angles); short-wall-sheet/alias-fit/s3_scale_residual_vs_theta.csv (sheet residuals, main window).
Clustered bands: 2000 draws, Cholesky of the clustered correlation matrix scaled by the SEs, seed 20261121.
No clip frames or images are used.
"""
from __future__ import annotations

import copy
import csv
import os
import sys

sys.dont_write_bytecode = True
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

VIZ = os.path.dirname(os.path.abspath(__file__))  # camera_model.py sits next to this script
sys.path.insert(0, VIZ)
import camera_model as cm  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
PM = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "matlab", "projection-model")
SHEET = os.path.join(VIZ, "..", "validation", "short-wall-sheet", "alias-fit")
SEED = 20261121
TH_CAL = 59.47   # widest calibration corner (deg)
TH_CORNER = 65.40  # farthest frame corner (deg)
DEG = r"$^{\circ}$"  # the cmr10 text font has no degree glyph

# ---------------------------------------------------------------- style
INK, INK2, GRID = "#0b0b0b", "#52514e", "#d9d8d4"
C1, C2, C3, C4, C5, C7 = "#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#6250d6"
plt.rcParams.update({
    "font.family": "serif", "font.serif": ["cmr10", "DejaVu Serif"], "mathtext.fontset": "cm",
    "axes.formatter.use_mathtext": True, "font.size": 9, "axes.labelsize": 9, "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5, "legend.fontsize": 8.5, "axes.edgecolor": INK2, "axes.labelcolor": INK,
    "xtick.color": INK2, "ytick.color": INK2, "text.color": INK, "axes.linewidth": 0.6,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "grid.color": GRID, "grid.linewidth": 0.5,
    "axes.grid": True, "axes.axisbelow": True, "legend.frameon": False, "pdf.fonttype": 42,
    "savefig.dpi": 200, "lines.linewidth": 1.4, "axes.unicode_minus": False,
})

INTR = cm.Intrinsics.from_json(cm.default_calib_path())
MODEL = cm.ScaramuzzaModel(INTR)
a0 = float(INTR.coeffs[0])


def save(fig, stem):
    fig.savefig(os.path.join(HERE, stem + ".pdf"), bbox_inches="tight", pad_inches=0.02)
    fig.savefig(os.path.join(HERE, stem + ".png"), bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)
    print("wrote", stem)


def shade_extrap(ax, label=True, y=None):
    ax.axvspan(TH_CAL, TH_CORNER, color="#efeeea", zorder=0, lw=0)
    ax.axvline(TH_CAL, color=INK2, lw=0.6, ls=(0, (3, 2)), zorder=1)
    if label:
        ax.text(TH_CAL + 0.4, y if y is not None else 0.97, "extrapolated", transform=ax.get_xaxis_transform(),
                ha="left", va="top", fontsize=7.5, color=INK2, rotation=90)


# ---------------------------------------------------------------- clustered draws
RAW = __import__("json").load(open(cm.default_calib_path(), "r", encoding="utf-8"))
cov = np.asarray(RAW["StandardErrors"]["Covariance"]["clustered"], float)[:8, :8]
sd = np.sqrt(np.diag(cov))
corr = cov / np.outer(sd, sd)
rng = np.random.default_rng(SEED)
DRAWS = (np.linalg.cholesky(corr) @ rng.standard_normal((8, 2000))).T * sd


def model_from(dv):
    intr = copy.deepcopy(INTR)
    intr.coeffs = intr.coeffs + dv[:4]
    intr.distortion_center = intr.distortion_center + dv[4:6]
    st = intr.stretch.copy()
    st[0, 0] += dv[6]
    st[0, 1] += dv[7]
    intr.stretch = st
    return cm.ScaramuzzaModel(intr)


TH = np.unique(np.concatenate([np.linspace(0.0, TH_CORNER, 263), [TH_CAL]]))
THR = np.radians(TH)


def rho_E(m):
    rho = m.theta_to_rho(THR)
    sr = m.drho_dtheta(THR)
    with np.errstate(invalid="ignore", divide="ignore"):
        st = np.where(THR > 0, rho / np.sin(THR), m.a[0])
    return rho, sr, st, sr * st / m.a[0] ** 2


rho0, sr0, st0, E0 = rho_E(MODEL)
D_all = np.empty((DRAWS.shape[0], TH.size))
E_all = np.empty_like(D_all)
for k, dv in enumerate(DRAWS):
    m = model_from(dv)
    r_, _, _, e_ = rho_E(m)
    D_all[k] = r_ - 2 * m.a[0] * np.sin(THR / 2)
    E_all[k] = e_
d0 = rho0 - 2 * a0 * np.sin(THR / 2)
d_lo, d_hi = np.percentile(D_all, [2.5, 97.5], axis=0)
E_lo, E_hi = np.percentile(100 * (E_all - 1), [2.5, 97.5], axis=0)
i_cal = np.argmin(abs(TH - TH_CAL))
print(f"d at {TH[i_cal]:.2f} deg: {d0[i_cal]:.2f} px, 95 % [{d_lo[i_cal]:.2f}, {d_hi[i_cal]:.2f}]")
print(f"E-1 at {TH[i_cal]:.2f} deg: {100 * (E0[i_cal] - 1):.2f} %, 95 % [{E_lo[i_cal]:.2f}, {E_hi[i_cal]:.2f}]")

# ---------------------------------------------------------------- 1. r(theta)
fig, (ax, bx) = plt.subplots(1, 2, figsize=(6.5, 2.75), gridspec_kw=dict(wspace=0.32))
curves = [
    ("rectilinear", a0 * np.tan(THR), C7, (0, (1, 1.5))),
    ("stereographic", 2 * a0 * np.tan(THR / 2), C3, (0, (5, 2))),
    ("equidistant", a0 * THR, C2, (0, (3, 1.5, 1, 1.5))),
    ("equisolid", 2 * a0 * np.sin(THR / 2), C1, "-"),
    ("orthographic", a0 * np.sin(THR), C4, (0, (6, 2, 1, 2))),
]
for name, r, col, ls in curves:
    ax.plot(TH, r, color=col, ls=ls, lw=1.3, label=name)
ax.plot(TH, rho0, color=INK, lw=1.0, label="calibrated")
shade_extrap(ax)
ax.set_xlim(0, TH_CORNER)
ax.set_ylim(0, 3000)
ax.set_xlabel(r"Field angle $\theta$ (deg)")
ax.set_ylabel(r"Image radius $r$ (px, 3840 wide)")
ax.legend(loc="upper left", handlelength=2.6, borderaxespad=0.2, labelspacing=0.25)
ax.text(0.98, 0.04, "(a)", transform=ax.transAxes, ha="right", va="bottom")

bx.fill_between(TH, d_lo, d_hi, color=C1, alpha=0.18, lw=0, label="95 % band (clustered)")
bx.plot(TH, d0, color=INK, lw=1.0, label="calibrated")
bx.axhline(0, color=C1, lw=1.3, label="equisolid")
shade_extrap(bx)
bx.set_xlim(0, TH_CORNER)
bx.set_ylim(-6, 30)
bx.set_xlabel(r"Field angle $\theta$ (deg)")
bx.set_ylabel(r"$r - 2a_0\sin(\theta/2)$ (px)")
bx.legend(loc="upper left", borderaxespad=0.2, labelspacing=0.25)
bx.annotate(f"{d0[i_cal]:.1f} px at {TH_CAL}" + DEG, xy=(TH_CAL, d0[i_cal]), xytext=(34, 17),
            fontsize=8, color=INK2, arrowprops=dict(arrowstyle="-", color=INK2, lw=0.6))
bx.text(0.98, 0.04, "(b)", transform=bx.transAxes, ha="right", va="bottom")
save(fig, "cal-rtheta")

# ---------------------------------------------------------------- 2. equal-area index + coverage
emp = list(csv.DictReader(open(os.path.join(PM, "empirical", "rtheta_points_96.csv"), encoding="utf-8")))
th_corner = np.degrees(np.array([float(r["theta_poly_rad"]) for r in emp]))
fig, (ax, bx) = plt.subplots(2, 1, figsize=(6.5, 3.9), sharex=True,
                             gridspec_kw=dict(height_ratios=[2.2, 1], hspace=0.08))
eqd = np.where(THR > 0, THR / np.sin(np.where(THR > 0, THR, 1)), 1.0)
ax.plot(TH, 100 * (eqd - 1), color=C2, ls=(0, (3, 1.5, 1, 1.5)), lw=1.3, label=r"equidistant, $\theta/\sin\theta - 1$")
ax.fill_between(TH, E_lo, E_hi, color=INK, alpha=0.13, lw=0, label="calibrated, 95 % band (clustered)")
ax.plot(TH, 100 * (E0 - 1), color=INK, lw=1.0, label="calibrated")
ax.axhline(0, color=C1, lw=1.3, label="equisolid (equal-area)")
shade_extrap(ax)
ax.set_xlim(0, TH_CORNER)
ax.set_ylim(-1.5, 26)
ax.set_ylabel(r"$E(\theta)-1$ (%)")
ax.legend(loc="upper left", borderaxespad=0.2, labelspacing=0.25)
ax.annotate(f"{100 * (E0[i_cal] - 1):.1f} % [{E_lo[i_cal]:.1f}, {E_hi[i_cal]:.1f}]", xy=(TH_CAL, 100 * (E0[i_cal] - 1)),
            xytext=(37, 3.4), fontsize=8, color=INK2, arrowprops=dict(arrowstyle="-", color=INK2, lw=0.6))
ax.text(0.99, 0.5, "(a)", transform=ax.transAxes, ha="right", va="center")
bins = np.arange(0, 66.0, 1.0)
bx.hist(th_corner, bins=bins, color=INK2, edgecolor="white", linewidth=0.4)
shade_extrap(bx, label=False)
bx.set_yscale("log")
bx.set_ylim(0.8, 3000)
bx.set_yticks([1, 10, 100, 1000])
bx.set_xlabel(r"Field angle $\theta$ (deg)")
bx.set_ylabel("Corners per 1" + DEG)
n_gt = int((th_corner > np.degrees(1.0)).sum())
bx.text(0.99, 0.92, f"{th_corner.size} corners, 96 images; {n_gt} beyond 1 rad", transform=bx.transAxes,
        ha="right", va="top", fontsize=8, color=INK2)
bx.text(0.99, 0.08, "(b)", transform=bx.transAxes, ha="right", va="bottom")
save(fig, "cal-equal-area")

# ---------------------------------------------------------------- 3. sampling density (px/deg)
fig, ax = plt.subplots(figsize=(6.5, 2.7))
k = np.pi / 180
ax.plot(TH, st0 * k, color=C2, lw=1.4, label=r"tangential $s_t$, calibrated")
ax.plot(TH, a0 / np.cos(THR / 2) * k, color=C2, lw=1.1, ls=(0, (4, 2)), label=r"tangential, equisolid $f/\cos(\theta/2)$")
ax.plot(TH, np.where(THR > 0, a0 * THR / np.sin(np.where(THR > 0, THR, 1)), a0) * k, color=C2, lw=1.1, ls=(0, (1, 1.5)),
        label=r"tangential, equidistant $f\theta/\sin\theta$")
ax.plot(TH, sr0 * k, color=C1, lw=1.4, label=r"radial $s_r$, calibrated")
ax.plot(TH, a0 * np.cos(THR / 2) * k, color=C1, lw=1.1, ls=(0, (4, 2)), label=r"radial, equisolid $f\cos(\theta/2)$")
ax.plot(TH, np.full_like(TH, a0 * k), color=C1, lw=1.1, ls=(0, (1, 1.5)), label=r"radial, equidistant $f$")
shade_extrap(ax)
ax.set_xlim(0, TH_CORNER)
ax.set_ylim(29, 46)
ax.set_xlabel(r"Field angle $\theta$ (deg)")
ax.set_ylabel("Sampling density (px/deg, 3840 wide)")
ax.legend(loc="upper left", ncol=2, borderaxespad=0.2, labelspacing=0.25, columnspacing=1.2)
save(fig, "cal-scale")

# ---------------------------------------------------------------- 4. FOV definitions
D_WALL = 921.23  # mm
W, H = cm.CALIB_W, cm.CALIB_H
cu, cv = MODEL.center_px
border = cm.frame_border(W, H, 1500)
rb = MODEL.pixel_to_ray(border[:, 0], border[:, 1])
Xb, Yb = D_WALL * rb[:, 0] / rb[:, 2] / 1000, -D_WALL * rb[:, 1] / rb[:, 2] / 1000
us = np.linspace(-0.5, W - 0.5, 1500)
vs = np.linspace(-0.5, H - 0.5, 1500)
rrow = MODEL.pixel_to_ray(us, np.full_like(us, cv))
rcol = MODEL.pixel_to_ray(np.full_like(vs, cu), vs)
fig = plt.figure(figsize=(6.5, 5.0))
gs = fig.add_gridspec(2, 2, height_ratios=[1.25, 1], hspace=0.38, wspace=0.3)
ax = fig.add_subplot(gs[0, :])
ax.fill(Xb, Yb, color="#eef3fb", lw=0)
ax.plot(Xb, Yb, color=INK, lw=1.0)
ax.plot(D_WALL * rrow[:, 0] / rrow[:, 2] / 1000, -D_WALL * rrow[:, 1] / rrow[:, 2] / 1000, color=C1, lw=1.3)
ax.plot(D_WALL * rcol[:, 0] / rcol[:, 2] / 1000, -D_WALL * rcol[:, 1] / rcol[:, 2] / 1000, color=C2, lw=1.3)
xl, xr = D_WALL * rrow[0, 0] / rrow[0, 2] / 1000, D_WALL * rrow[-1, 0] / rrow[-1, 2] / 1000
yt, yb = -D_WALL * rcol[0, 1] / rcol[0, 2] / 1000, -D_WALL * rcol[-1, 1] / rcol[-1, 2] / 1000
ax.plot([xl, xr], [yt, yt], alpha=0)
ax.annotate("", xy=(xl, -0.08), xytext=(xr, -0.08), arrowprops=dict(arrowstyle="<->", color=C1, lw=0.8))
ax.text(0.0, -0.97, f"centre row: {1000 * (xr - xl):.0f} mm = 2.892 Z (HFOV 110.6" + DEG + ")", ha="center", va="top", fontsize=8, color=INK)
ax.text(0.06, 0.2, f"centre column: {1000 * (yt - yb):.0f} mm\n= 1.174 Z (VFOV 60.8" + DEG + ")", ha="left", va="bottom", fontsize=8, color=INK)
TLr, TRr = MODEL.pixel_to_ray(-0.5, -0.5), MODEL.pixel_to_ray(W - 0.5, -0.5)
xtl, ytl = D_WALL * TLr[0] / TLr[2] / 1000, -D_WALL * TLr[1] / TLr[2] / 1000
xtr, ytr = D_WALL * TRr[0] / TRr[2] / 1000, -D_WALL * TRr[1] / TRr[2] / 1000
ax.plot([xtl, xtr], [ytl, ytr], color=INK2, lw=0.7, ls=(0, (3, 2)))
ax.text(0.0, ytl + 0.03, f"top corners: {1000 * (xtr - xtl):.0f} mm = 3.643 Z", ha="center", va="bottom", fontsize=8, color=INK)
ax.plot([0], [0], marker="+", color=INK, ms=7, mew=0.9)
ax.set_aspect("equal")
ax.set_xlabel(r"Wall $X$ (m), wall at $Z = 0.921$ m")
ax.set_ylabel(r"Wall $Y$ (m)")
ax.set_ylim(-1.2, 1.25)
ax.text(0.01, 0.02, "(a)", transform=ax.transAxes, ha="left", va="bottom")
# (b) per row, (c) per column
nl = 541
vv = np.linspace(-0.5, H - 0.5, nl)
uu = np.linspace(-0.5, W - 0.5, nl)
rl = MODEL.pixel_to_ray(np.full_like(vv, -0.5), vv)
rr = MODEL.pixel_to_ray(np.full_like(vv, W - 0.5), vv)
chord_row = np.degrees(np.arccos(np.clip(np.sum(rl * rr, axis=1), -1, 1)))
wall_row = np.degrees(np.arctan2(rr[:, 0], rr[:, 2]) - np.arctan2(rl[:, 0], rl[:, 2]))
rt = MODEL.pixel_to_ray(uu, np.full_like(uu, -0.5))
rbm = MODEL.pixel_to_ray(uu, np.full_like(uu, H - 0.5))
chord_col = np.degrees(np.arccos(np.clip(np.sum(rt * rbm, axis=1), -1, 1)))
wall_col = np.degrees(np.arctan2(-rt[:, 1], rt[:, 2]) - np.arctan2(-rbm[:, 1], rbm[:, 2]))
bx = fig.add_subplot(gs[1, 0])
bx.plot(vv, wall_row, color=C2, lw=1.3, label="wall (tape) angle")
bx.plot(vv, chord_row, color=C1, lw=1.3, label="chord (true) angle")
bx.axvline(cv, color=INK2, lw=0.6, ls=(0, (3, 2)))
bx.set_xlim(0, H)
bx.set_xlabel(r"Image row $v$ (px)")
bx.set_ylabel("Left-to-right angle (deg)")
bx.legend(loc="upper center", borderaxespad=0.2, labelspacing=0.25)
bx.set_ylim(100, 126)
bx.text(0.97, 0.04, "(b)", transform=bx.transAxes, ha="right", va="bottom")
cx_ = fig.add_subplot(gs[1, 1])
cx_.plot(uu, wall_col, color=C2, lw=1.3, label="wall (tape) angle")
cx_.plot(uu, chord_col, color=C1, lw=1.3, label="chord (true) angle")
cx_.axvline(cu, color=INK2, lw=0.6, ls=(0, (3, 2)))
cx_.set_xlim(0, W)
cx_.set_xlabel(r"Image column $u$ (px)")
cx_.set_ylabel("Top-to-bottom angle (deg)")
cx_.set_ylim(48, 96)
cx_.text(0.97, 0.04, "(c)", transform=cx_.transAxes, ha="right", va="bottom")
print(f"rows: chord max {chord_row.max():.2f} min {chord_row.min():.2f}; wall min {wall_row.min():.2f} max {wall_row.max():.2f}")
print(f"cols: chord max {chord_col.max():.2f} min {chord_col.min():.2f}; wall min {wall_col.min():.2f} max {wall_col.max():.2f}")
save(fig, "cal-fov")

# ---------------------------------------------------------------- 5. short-wall sheet local scale
rows = list(csv.DictReader(open(os.path.join(SHEET, "s3_scale_residual_vs_theta.csv"), encoding="utf-8")))
fig, ax = plt.subplots(figsize=(6.5, 2.6))
for q, col, lab, off in (("dscale_rad_pct", C1, "radial", -0.35), ("dscale_tan_pct", C2, "tangential", 0.35)):
    sel = [r for r in rows if r["quantity"] == q and int(r["n"]) >= 20 and float(r["th_hi"]) <= 60.0]
    th = np.array([(float(r["th_lo"]) + float(r["th_hi"])) / 2 for r in sel]) + off
    med = np.array([float(r["median"]) for r in sel])
    lo = np.array([float(r["q25"]) for r in sel])
    hi = np.array([float(r["q75"]) for r in sel])
    ax.errorbar(th, med, yerr=[med - lo, hi - med], fmt="o", ms=3.2, color=col, ecolor=col, elinewidth=0.8,
                capsize=0, label=f"{lab} (median and interquartile range per 2.5" + DEG + " bin)")
ax.axhspan(-0.4, 0.4, color="#efeeea", zorder=0, lw=0)
ax.axhline(0, color=INK2, lw=0.6)
ax.axvline(TH_CAL, color=INK2, lw=0.6, ls=(0, (3, 2)))
ax.text(TH_CAL - 0.4, 0.97, "last calibration corner", transform=ax.get_xaxis_transform(), ha="right", va="top",
        fontsize=7.5, color=INK2)
ax.set_xlim(0, 61)
ax.set_ylim(-2.0, 1.2)
ax.set_xlabel(r"Field angle $\theta$ (deg)")
ax.set_ylabel("Measured / model scale $-$ 1 (%)")
ax.legend(loc="lower left", borderaxespad=0.2, labelspacing=0.25)
save(fig, "cal-sheet")
