"""Numbers for thesis Section 3.3 (group "cal"), computed from the 96-image calibration.

Run:  python -I -B cal_numbers.py
Writes cal_numbers.json and cal_numbers_output.txt next to this script.

Sources
* calib/n4pro_scaramuzza_96img.json (coefficients, clustered/jackknife/formal SEs, clustered covariance)
* camera_model.py (ScaramuzzaModel: theta_to_rho, drho_dtheta, fov_report)
* curve/rtheta_curve_96.csv (projection-model work, clustered 95 % band of the equal-area index) for a cross-check

Conventions: 3840x2160 calibration pixels; angles from the optical axis (theta) in degrees unless stated.
Clustered draws use the Cholesky factor of the CORRELATION matrix scaled by the SEs (short-wall-sheet/reconcile/
r0_common.py explains why: the variances span 25 orders of magnitude and SVD sampling loses the a3/a4 correlation).
Seed 20261121.
"""
from __future__ import annotations

import copy
import json
import os
import sys

sys.dont_write_bytecode = True
import numpy as np  # noqa: E402

VIZ = os.path.dirname(os.path.abspath(__file__))  # camera_model.py sits next to this script
sys.path.insert(0, VIZ)
import camera_model as cm  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
SEED = 20261121
N_DRAWS = 20000

INTR = cm.Intrinsics.from_json(cm.default_calib_path())
MODEL = cm.ScaramuzzaModel(INTR)
RAW = json.load(open(cm.default_calib_path(), "r", encoding="utf-8"))
a0, a2, a3, a4 = (float(x) for x in INTR.coeffs)
detS = float(np.linalg.det(INTR.stretch))

out_lines: list[str] = []


def p(*args):
    s = " ".join(str(a) for a in args)
    print(s)
    out_lines.append(s)


res: dict = {}

# ---------------------------------------------------------------- parameters and SEs (C4)
sets = RAW["StandardErrors"]["Sets"]
names = ["a0", "a2", "a3", "a4", "cx", "cy", "S11", "S12"]
vals = [a0, a2, a3, a4, float(INTR.distortion_center[0]), float(INTR.distortion_center[1]),
        float(INTR.stretch[0, 0]), float(INTR.stretch[0, 1])]


def se_vec(s):
    return [abs(x) for x in s["MappingCoefficients"]] + [abs(x) for x in s["DistortionCenter"]] + \
        [abs(s["StretchMatrix"]["S11"]), abs(s["StretchMatrix"]["S12"])]


se = {k: se_vec(sets[k]) for k in ("formal", "clustered", "jackknife")}
p("== C4: parameters and standard errors ==")
p(f"{'param':5s} {'value':>14s} {'formal':>11s} {'clustered':>11s} {'jackknife':>11s} {'cl/fo':>6s} {'jk/fo':>6s}")
tab = []
for i, n in enumerate(names):
    fo, cl, jk = se["formal"][i], se["clustered"][i], se["jackknife"][i]
    p(f"{n:5s} {vals[i]:14.6g} {fo:11.4g} {cl:11.4g} {jk:11.4g} {cl / fo:6.2f} {jk / fo:6.2f}")
    tab.append(dict(param=n, value=vals[i], se_formal=fo, se_clustered=cl, se_jackknife=jk, ratio_cl_fo=cl / fo, ratio_jk_fo=jk / fo))
res["param_table"] = tab
p("S21 (gauge, held fixed in clustered/jackknife):", float(INTR.stretch[1, 0]), "formal SE", sets["formal"]["StretchMatrix"]["S21"])
p("relative clustered SE of a0: %.3f %%" % (100 * se["clustered"][0] / a0))
p("det S = %.6f" % detS)

cov_full = np.asarray(RAW["StandardErrors"]["Covariance"]["clustered"], float)
cov = cov_full[:8, :8]
sd = np.sqrt(np.diag(cov))
corr = cov / np.outer(sd, sd)
p("clustered correlation matrix (a0 a2 a3 a4 cx cy S11 S12):")
for i, n in enumerate(names):
    p(f"  {n:4s} " + " ".join(f"{corr[i, j]:+.3f}" for j in range(8)))
res["corr_clustered"] = corr.tolist()
assert np.allclose(sd, se["clustered"], rtol=1e-9), "covariance diagonal must equal the clustered SEs"

# ---------------------------------------------------------------- clustered draws
rng = np.random.default_rng(SEED)
Lc = np.linalg.cholesky(corr)
draws = (Lc @ rng.standard_normal((8, N_DRAWS))).T * sd  # perturbations
emp_corr = np.corrcoef(draws.T)
p("check: empirical corr(a3,a4) of draws %.3f (target %.3f)" % (emp_corr[2, 3], corr[2, 3]))


def model_from(dv):
    intr = copy.deepcopy(INTR)
    intr.coeffs = intr.coeffs + dv[:4]
    intr.distortion_center = intr.distortion_center + dv[4:6]
    st = intr.stretch.copy()
    st[0, 0] += dv[6]
    st[0, 1] += dv[7]
    intr.stretch = st
    return cm.ScaramuzzaModel(intr)


# ---------------------------------------------------------------- local scale (C11)
def scales(model, th_deg):
    th = np.radians(np.asarray(th_deg, float))
    rho = model.theta_to_rho(th)
    sr = model.drho_dtheta(th)  # px/rad, radial (meridional)
    with np.errstate(invalid="ignore", divide="ignore"):
        st = np.where(th > 0, rho / np.sin(th), model.a[0])  # px/rad, tangential (sagittal)
    E = sr * st / model.a[0] ** 2
    return rho, sr, st, E


TH_TAB = np.array([0.0, 10.0, 20.0, 30.0, 40.0, 50.0, 59.47, 65.40])
rho, sr, st, E = scales(MODEL, TH_TAB)
# uncertainty of the relative quantities from clustered draws (a0 changes the reference too)
n_mc = 20000
SR = np.empty((n_mc, TH_TAB.size)); ST = np.empty_like(SR); EE = np.empty_like(SR); RR = np.empty_like(SR)
for k in range(n_mc):
    m = model_from(draws[k])
    r_, sr_, st_, E_ = scales(m, TH_TAB)
    SR[k], ST[k], EE[k], RR[k] = sr_, st_, E_, r_
p("\n== C11: local scale at selected field angles (4K; 1080p = half) ==")
p(f"{'theta':>6s} {'rho px':>8s} {'s_r px/rad':>10s} {'s_r px/deg 4K/1080':>18s} {'sd%':>5s} {'s_t px/rad':>10s} "
  f"{'s_t px/deg 4K/1080':>18s} {'sd%':>5s} {'E-1 %':>7s} {'95% band':>16s} {'eqs s_r':>8s} {'eqs s_t':>8s} {'eqd s_t':>8s}")
rows = []
for i, t in enumerate(TH_TAB):
    srd, std = sr[i] * np.pi / 180, st[i] * np.pi / 180
    sr_sd = 100 * SR[:, i].std() / sr[i]
    st_sd = 100 * ST[:, i].std() / st[i]
    lo, hi = np.percentile(100 * (EE[:, i] - 1), [2.5, 97.5])
    tr = np.radians(t)
    eqs_sr = a0 * np.cos(tr / 2) * np.pi / 180
    eqs_st = a0 / np.cos(tr / 2) * np.pi / 180
    eqd_st = (a0 * tr / np.sin(tr) if t > 0 else a0) * np.pi / 180
    p(f"{t:6.2f} {rho[i]:8.1f} {sr[i]:10.1f} {srd:9.2f}/{srd / 2:7.2f} {sr_sd:5.2f} {st[i]:10.1f} {std:9.2f}/{std / 2:7.2f} "
      f"{st_sd:5.2f} {100 * (E[i] - 1):7.3f} [{lo:6.2f},{hi:6.2f}] {eqs_sr:8.2f} {eqs_st:8.2f} {eqd_st:8.2f}")
    rows.append(dict(theta_deg=float(t), rho_px=float(rho[i]), sr_px_rad=float(sr[i]), sr_px_deg_4k=float(srd),
                     sr_px_deg_1080=float(srd / 2), sr_rel_sd_pct=float(sr_sd), st_px_rad=float(st[i]),
                     st_px_deg_4k=float(std), st_px_deg_1080=float(std / 2), st_rel_sd_pct=float(st_sd),
                     Em1_pct=float(100 * (E[i] - 1)), Em1_lo95=float(lo), Em1_hi95=float(hi),
                     sr_change_pct=float(100 * (sr[i] / a0 - 1)), st_change_pct=float(100 * (st[i] / a0 - 1)),
                     equisolid_sr_px_deg=float(eqs_sr), equisolid_st_px_deg=float(eqs_st),
                     equidistant_st_px_deg=float(eqd_st), equidistant_Em1_pct=float(100 * ((tr / np.sin(tr)) - 1) if t > 0 else 0.0)))
res["scale_table"] = rows
p("equidistant E-1 at 59.47 deg: %.2f %%" % (100 * (np.radians(59.47) / np.sin(np.radians(59.47)) - 1)))

# cross-check E against the projection-model work (curve/rtheta_curve_96.csv, J_poly)
PM = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "matlab", "projection-model")
import csv  # noqa: E402
cur = list(csv.DictReader(open(os.path.join(PM, "curve", "rtheta_curve_96.csv"), encoding="utf-8")))
th_c = np.array([float(r["theta_deg"]) for r in cur])
J_c = np.array([float(r["J_poly"]) for r in cur])
for t in (30.0, 50.0, 59.5):
    j = np.argmin(abs(th_c - t))
    p(f"cross-check E at {th_c[j]:.1f} deg: mine {100 * (scales(MODEL, [th_c[j]])[3][0] - 1):.3f} %, curve CSV {100 * (J_c[j] - 1):.3f} %")

# ---------------------------------------------------------------- FOV (C8) from camera_model.fov_report
rep = cm.fov_report(MODEL)
p("\n== C8: field of view (calibrated model) ==")
for line in cm.fov_lines(rep):
    p("  " + line)
p("  corner off-axis:", {k: round(v, 2) for k, v in rep["corner_off_axis"].items()})
res["fov"] = {k: v for k, v in rep.items() if k != "model"}
# HFOV / VFOV clustered SD
hf = np.empty(2000); vf = np.empty(2000); df = np.empty(2000)
for k in range(2000):
    r_ = cm.fov_report(model_from(draws[k]), n_lines=11)
    hf[k], vf[k], df[k] = r_["hfov_center_row_chord"], r_["vfov_center_col_chord"], r_["dfov_tl_br"]
p("  clustered SD: HFOV %.3f, VFOV %.3f, DFOV(TL-BR) %.3f deg (statistical only; DFOV model-form +-0.5 deg not included)"
  % (hf.std(), vf.std(), df.std()))
res["fov_sd"] = dict(hfov=float(hf.std()), vfov=float(vf.std()), dfov_tlbr=float(df.std()))

# wall-plane widths per unit distance (tan sums)
cu, cv = MODEL.center_px
L = MODEL.pixel_to_ray(-0.5, cv); R = MODEL.pixel_to_ray(cm.CALIB_W - 0.5, cv)
T = MODEL.pixel_to_ray(cu, -0.5); B = MODEL.pixel_to_ray(cu, cm.CALIB_H - 0.5)
TL = MODEL.pixel_to_ray(-0.5, -0.5); TR = MODEL.pixel_to_ray(cm.CALIB_W - 0.5, -0.5)
kx = R[0] / R[2] - L[0] / L[2]
ky = B[1] / B[2] - T[1] / T[2]
ktop = TR[0] / TR[2] - TL[0] / TL[2]
p("  wall factors: centre row %.5f Z, centre column %.5f Z, top corners %.4f Z" % (kx, ky, ktop))
res["wall_factors"] = dict(row=float(kx), col=float(ky), top_corners=float(ktop))
p("  921.23 mm wall: predicted centre-row width %.1f mm (measured 2640)" % (921.23 * kx))

# ---------------------------------------------------------------- p(Z) table (C10)
W_MM, H_MM = 304.8, 152.4  # 12 x 6 in nominal US plate (SAE J686 nominal size)
rel_sd = se["clustered"][0] / a0
p("\n== C10: on-axis plate size in pixels, p = a0 (s/3840) W/Z ==")
p("relative 1-SD from the a0 clustered SE: %.3f %%" % (100 * rel_sd))
pz = []
for s in (3840, 2560, 1920, 1280):
    rowp = dict(s=s)
    for Z in (5.0, 10.0, 20.0):
        w = a0 * s / 3840 * W_MM / 1000 / Z
        h = a0 * s / 3840 * H_MM / 1000 / Z
        # exact on-axis chord in the image: 2 rho(atan(W/2Z)) scaled
        wex = 2 * MODEL.theta_to_rho(np.arctan(W_MM / 2000 / Z)) * s / 3840
        rowp[f"w_{int(Z)}"] = w
        rowp[f"h_{int(Z)}"] = h
        rowp[f"w_exact_{int(Z)}"] = float(wex)
    pz.append(rowp)
    p(f"s={s}: " + "  ".join(f"Z={Z:.0f} m: w {rowp[f'w_{int(Z)}']:.1f} (exact {rowp[f'w_exact_{int(Z)}']:.1f}) h {rowp[f'h_{int(Z)}']:.1f}"
                              for Z in (5.0, 10.0, 20.0)))
res["pz"] = pz
p("Z_max = a0 (s/3840) W / p_min  [m]")
zmax = []
for s in (3840, 2560, 1920, 1280):
    r_ = dict(s=s)
    for pm in (18, 25, 60, 100):
        r_[f"pmin_{pm}"] = a0 * s / 3840 * W_MM / 1000 / pm
    zmax.append(r_)
    p(f"s={s}: " + "  ".join(f"p_min {pm}: {r_[f'pmin_{pm}']:.2f}" for pm in (18, 25, 60, 100)))
res["zmax"] = zmax
p("height-based Z_max (H = 152.4 mm) for p_h,min = 18 px: " + ", ".join(f"s={s}: {a0 * s / 3840 * H_MM / 1000 / 18:.2f} m" for s in (3840, 2560, 1920, 1280)))

# ---------------------------------------------------------------- corner coverage (C7)
emp = list(csv.DictReader(open(os.path.join(PM, "empirical", "rtheta_points_96.csv"), encoding="utf-8")))
th_corner = np.degrees(np.array([float(r["theta_poly_rad"]) for r in emp]))
p("\n== C7: corner coverage ==")
p("corners %d, max theta %.2f deg, beyond 57.30 deg: %d, beyond 50 deg: %d" % (th_corner.size, th_corner.max(),
  (th_corner > 57.2958).sum(), (th_corner > 50).sum()))
res["coverage"] = dict(n=int(th_corner.size), theta_max=float(th_corner.max()), n_gt_1rad=int((th_corner > 57.2958).sum()))

with open(os.path.join(HERE, "cal_numbers.json"), "w", encoding="utf-8") as f:
    json.dump(res, f, indent=1)
with open(os.path.join(HERE, "cal_numbers_output.txt"), "w", encoding="utf-8") as f:
    f.write("\n".join(out_lines) + "\n")

# ---------------------------------------------------------------- C1: board distances and tilts (board-experiment/ref_poses.csv)
REF = os.path.join(VIZ, "..", "data", "derived", "board_poses_96.csv")
rp = list(csv.DictReader(open(REF, encoding="utf-8")))
rng_c = np.array([float(r["range_centre_mm"]) for r in rp])
tilt = np.array([float(r["tilt_deg"]) for r in rp])
thc = np.array([float(r["theta_centre_deg"]) for r in rp])
p("\n== C1: board poses (96 images; range from projection centre to board centre; tilt = board normal vs line of sight) ==")
p("n %d; range %.0f-%.0f mm (median %.0f); tilt %.1f-%.1f deg (median %.1f); board-centre theta %.1f-%.1f deg"
  % (len(rp), rng_c.min(), rng_c.max(), np.median(rng_c), tilt.min(), tilt.max(), np.median(tilt), thc.min(), thc.max()))
with open(os.path.join(HERE, "cal_numbers_output.txt"), "a", encoding="utf-8") as f:
    f.write("\n".join(out_lines[-2:]) + "\n")
