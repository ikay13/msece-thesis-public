"""Predicted (modelled) numbers and figures for the thesis Results chapter and Appendix A.

VERIFIED COPY (verifier, 2026-11-20): identical to scripts/results_model.py except (1) the Monte Carlo uses
10000 draws per cell instead of 2000 (the 2000-draw P90 at 40 m was 9.8 %, 9.3 % in an independent
rerun: Monte Carlo noise), (2) figure fonts are 8.5-9 pt, (3) tables go to verify/out_v and the
figure next to this file (figures/). Run from any folder; seeds unchanged.

Group "results", thesis_edit_2026-11-20. Everything here is a MODEL PREDICTION from the calibrated
96-image Scaramuzza lens (viz/calib/n4pro_scaramuzza_96img.json) and the 12 x 6 in plate size
(304.8 x 152.4 mm, SAE J686 / AAMVA Ed. 3). Nothing here is a measured detection or range result.

Outputs (in ../out and ../figures):
  onaxis_width_table.csv      plate outline width/height (px) on the optical axis vs range, per processing width
  zmax_table.csv              predicted maximum range for candidate p_min and for the LPDNet 25 x 18 px size filter
  offaxis_10m_table.csv       predicted outline size at 10 m vs field angle (facing / frontal-plane plate)
  local_scale.csv             radial and tangential px/deg vs field angle
  mc_range_error.csv          Monte Carlo per-sighting range error (IPPE chain, corner noise + lens draws)
  lens_mc_derived.json        derived quantities with clustered-covariance uncertainty
  calib_se_table.csv, calib_corr_clustered.csv
  ../figures/results-predicted-width-error.{pdf,png}
  results_model_output.txt    (stdout copy)

Run: python -I -B results_model.py
Seed 20261121 (as in DISTANCE-MODEL-DETERMINATIONS.md).
"""
from __future__ import annotations

import csv
import json
import math
import os
import sys

import numpy as np

VIZ = os.path.dirname(os.path.abspath(__file__))  # camera_model.py sits next to this script
sys.path.insert(0, VIZ)
import camera_model as cm  # noqa: E402

import cv2  # noqa: E402
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
STAGE = os.path.dirname(HERE)
OUT = os.path.join(HERE, "out_results_model")
FIG = OUT
os.makedirs(OUT, exist_ok=True)
os.makedirs(FIG, exist_ok=True)

SEED = 20261121
W_PLATE, H_PLATE = 0.3048, 0.1524  # 12 x 6 in
CALIB_JSON = os.path.join(VIZ, "..", "data", "n4pro_scaramuzza_96img.json")

LOG = []


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    LOG.append(s)


intr = cm.Intrinsics.from_json(CALIB_JSON)
M = cm.ScaramuzzaModel(intr)
A0 = float(intr.coeffs[0])
log("calibration:", CALIB_JSON)
log("a0 =", A0, " c =", intr.distortion_center.tolist(), " S =", intr.stretch.tolist())


# ----------------------------------------------------------------------------------------------
# Geometry helpers
# ----------------------------------------------------------------------------------------------
def unit(v):
    v = np.asarray(v, float)
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def plate_corners(D, az_deg, el_deg=0.0, mode="facing", Wp=W_PLATE, Hp=H_PLATE):
    """3-D corners TL, TR, BR, BL (camera frame: x right, y down, z forward) of a plate whose centre
    is at range D in direction (azimuth, elevation). mode 'facing': plate normal along the line of
    sight. mode 'frontal': plate parallel to the image plane (normal along the optical axis), i.e. a
    rear plate of a car ahead when the camera looks along the road."""
    a, e = math.radians(az_deg), math.radians(el_deg)
    d = np.array([math.sin(a) * math.cos(e), -math.sin(e), math.cos(a) * math.cos(e)])
    C = D * d
    n = -d if mode == "facing" else np.array([0.0, 0.0, -1.0])
    ey = np.array([0.0, 1.0, 0.0])
    ew = unit(np.cross(n, ey))
    eh = unit(np.cross(ew, n))
    P = np.array([C - Wp / 2 * ew - Hp / 2 * eh, C + Wp / 2 * ew - Hp / 2 * eh,
                  C + Wp / 2 * ew + Hp / 2 * eh, C - Wp / 2 * ew + Hp / 2 * eh])
    return P, C


def project(P):
    u, v = M.ray_to_pixel(unit(P))
    return np.stack([u, v], -1)  # 0-based 3840 px


def outline_size(px):
    """Mean of top/bottom edge lengths (width) and of left/right edge lengths (height), in the input px."""
    tl, tr, br, bl = px
    w = 0.5 * (np.linalg.norm(tr - tl) + np.linalg.norm(br - bl))
    h = 0.5 * (np.linalg.norm(bl - tl) + np.linalg.norm(br - tr))
    return float(w), float(h)


OBJ = np.array([[-W_PLATE / 2, -H_PLATE / 2, 0.0], [W_PLATE / 2, -H_PLATE / 2, 0.0],
                [W_PLATE / 2, H_PLATE / 2, 0.0], [-W_PLATE / 2, H_PLATE / 2, 0.0]])


def ippe_range(rays):
    """Range of the plate centre from 4 corner rays (TL, TR, BR, BL): virtual pinhole aimed at the
    mean ray, IPPE (OpenCV), non-finite solutions dropped, lower reprojection error kept."""
    z = unit(rays.sum(0))
    ey = np.array([0.0, 1.0, 0.0])
    y = unit(ey - (ey @ z) * z)
    x = np.cross(y, z)
    Rcv = np.column_stack([x, y, z])
    rv = rays @ Rcv
    m = rv[:, :2] / rv[:, 2:3]
    n, rvecs, tvecs, errs = cv2.solvePnPGeneric(OBJ, m.reshape(-1, 1, 2), np.eye(3), None, flags=cv2.SOLVEPNP_IPPE)
    best = None
    for k in range(n):
        t = tvecs[k].ravel()
        if not np.all(np.isfinite(t)):
            continue
        e = float(np.ravel(errs)[k]) if errs is not None else 0.0
        if best is None or e < best[0]:
            best = (e, t)
    if best is None:
        return np.nan
    return float(np.linalg.norm(Rcv @ best[1]))


# ----------------------------------------------------------------------------------------------
# 1. Local scale (px/deg) vs field angle  (cross-check with DISTANCE-MODEL-DETERMINATIONS 4.2)
# ----------------------------------------------------------------------------------------------
rows = []
for th in [0.0, 10.0, 20.0, 30.0, 40.0, 50.0, 55.0, 59.5]:
    t = math.radians(max(th, 1e-6))
    sr = float(M.drho_dtheta(t)) * math.pi / 180.0
    st = float(M.theta_to_rho(t)) / math.sin(t) * math.pi / 180.0
    rows.append({"theta_deg": th, "s_r_px_per_deg": round(sr, 6), "s_t_px_per_deg": round(st, 6),
                 "s_r_rel": round(sr / (A0 * math.pi / 180), 6), "s_t_rel": round(st / (A0 * math.pi / 180), 6)})
with open(os.path.join(OUT, "local_scale.csv"), "w", newline="") as f:
    wr = csv.DictWriter(f, fieldnames=list(rows[0]))
    wr.writeheader()
    wr.writerows(rows)
log("\n[1] local scale (3840 px):")
for r in rows:
    log(f"  theta {r['theta_deg']:5.1f}: s_r {r['s_r_px_per_deg']:.2f} px/deg ({r['s_r_rel']:.4f}), "
        f"s_t {r['s_t_px_per_deg']:.2f} px/deg ({r['s_t_rel']:.4f})")

# ----------------------------------------------------------------------------------------------
# 2. On-axis width/height table (exact projection), per processing width
# ----------------------------------------------------------------------------------------------
WIDTHS = [1280, 1920, 2560, 3840]
DISTS = [2, 3, 4, 5, 6, 8, 10, 12, 15, 20, 25, 30, 40]
rows = []
for D in DISTS:
    P, _ = plate_corners(D, 0.0, 0.0, "facing")
    w4, h4 = outline_size(project(P))
    r = {"D_m": D, "w_3840": w4, "h_3840": h4}
    for s in WIDTHS:
        r[f"w_{s}"] = w4 * s / 3840.0
        r[f"h_{s}"] = h4 * s / 3840.0
    r["w_paraxial_1920"] = A0 * (1920 / 3840) * W_PLATE / D
    rows.append(r)
with open(os.path.join(OUT, "onaxis_width_table.csv"), "w", newline="") as f:
    keys = ["D_m"] + [f"w_{s}" for s in WIDTHS] + [f"h_{s}" for s in WIDTHS] + ["w_paraxial_1920"]
    wr = csv.DictWriter(f, fieldnames=keys)
    wr.writeheader()
    for r in rows:
        wr.writerow({k: (round(r[k], 6) if k != "D_m" else r[k]) for k in keys})
log("\n[2] on-axis plate outline width x height (px) at processing width s (exact projection):")
for r in rows:
    log(f"  D {r['D_m']:>3} m: " + "  ".join(f"{s}: {r[f'w_{s}']:.1f} x {r[f'h_{s}']:.1f}" for s in WIDTHS)
        + f"  (paraxial 1920 width {r['w_paraxial_1920']:.2f})")
ONAXIS = {r["D_m"]: r for r in rows}

# ----------------------------------------------------------------------------------------------
# 3. Z_max for candidate p_min and for the LPDNet size filter (on axis)
#    k = A0 * s/3840 * size  (px * m), exact to < 0.01 % on axis for these sizes (checked below)
# ----------------------------------------------------------------------------------------------
REL_SE_A0 = 6.311061776643724 / A0  # clustered SE of a0 (JSON), relative
KW = ONAXIS[10]["w_3840"] * 10.0  # px*m at 3840 (exact projection at 10 m)
KH = ONAXIS[10]["h_3840"] * 10.0
log(f"\n[3] k_w = {KW:.2f} px*m, k_h = {KH:.2f} px*m at 3840 (paraxial {A0 * W_PLATE:.2f}, {A0 * H_PLATE:.2f});"
    f" relative clustered SE of a0 = {100 * REL_SE_A0:.3f} %")
# box-to-outline ratios on the 4K clip (PLATE-CORNERS-E1-2026-11-18.md 5.2: boxes ~13 % taller, ~4 % wider)
BOX_W, BOX_H = 1.04, 1.13
zrows = []
for label, pmin, dim in [("p_min = 18 px (width; December table)", 18, "w"),
                         ("p_min = 25 px (width; LPDNet min_width)", 25, "w"),
                         ("p_min = 60 px (width)", 60, "w"),
                         ("p_min = 96 px (width; LPRNet input width)", 96, "w"),
                         ("p_min = 100 px (width; Chapter 1)", 100, "w")]:
    r = {"criterion": label}
    for s in WIDTHS:
        r[f"Z_{s}"] = KW * s / 3840 / pmin
    zrows.append(r)
# LPDNet selector: box >= 25 px wide AND >= 18 px tall (processing px). Outline-only and box-adjusted.
for label, kw, kh in [("LPDNet 25 x 18 px filter, outline size", 1.0, 1.0),
                      ("LPDNet 25 x 18 px filter, box = 1.04 w x 1.13 h of outline", BOX_W, BOX_H)]:
    r = {"criterion": label}
    for s in WIDTHS:
        zw = kw * KW * s / 3840 / 25.0
        zh = kh * KH * s / 3840 / 18.0
        r[f"Z_{s}"] = min(zw, zh)
        r[f"binding_{s}"] = "height" if zh < zw else "width"
        r[f"Zw_{s}"] = zw
        r[f"Zh_{s}"] = zh
    zrows.append(r)
with open(os.path.join(OUT, "zmax_table.csv"), "w", newline="") as f:
    keys = sorted({k for r in zrows for k in r}, key=lambda k: (k != "criterion", k))
    wr = csv.DictWriter(f, fieldnames=keys)
    wr.writeheader()
    for r in zrows:
        wr.writerow({k: (round(v, 6) if isinstance(v, float) else v) for k, v in r.items()})
log("  predicted Z_max (m), on axis, by processing width:")
for r in zrows:
    log(f"  {r['criterion']:<62}" + "  ".join(f"{s}: {r[f'Z_{s}']:.2f}" + (f" ({r[f'binding_{s}']})" if f"binding_{s}" in r else "")
                                             for s in WIDTHS))
    if "Zw_1920" in r:
        log("      width-only / height-only at 1920: %.2f / %.2f m; at 3840: %.2f / %.2f m"
            % (r["Zw_1920"], r["Zh_1920"], r["Zw_3840"], r["Zh_3840"]))

# ----------------------------------------------------------------------------------------------
# 4. Off-axis outline size at 10 m (1920 x 1080 processing)
# ----------------------------------------------------------------------------------------------
orows = []
for th in [0.0, 8.0, 20.0, 30.0, 40.0, 50.0]:
    Pf, _ = plate_corners(10.0, th, 0.0, "facing")
    wf, hf = outline_size(project(Pf))
    # frontal-plane plate at depth Z = 10 m: range = 10 / cos(theta)
    Dfr = 10.0 / math.cos(math.radians(th))
    Pp, _ = plate_corners(Dfr, th, 0.0, "frontal")
    wp, hp = outline_size(project(Pp))
    orows.append({"theta_deg": th, "facing_range10_w": wf / 2, "facing_range10_h": hf / 2,
                  "frontal_depth10_range_m": Dfr, "frontal_depth10_w": wp / 2, "frontal_depth10_h": hp / 2})
with open(os.path.join(OUT, "offaxis_10m_table.csv"), "w", newline="") as f:
    wr = csv.DictWriter(f, fieldnames=list(orows[0]))
    wr.writeheader()
    for r in orows:
        wr.writerow({k: round(v, 6) for k, v in r.items()})
w0, h0 = orows[0]["facing_range10_w"], orows[0]["facing_range10_h"]
log("\n[4] predicted outline size at 1920 x 1080, plate at 10 m, horizontal field angle theta:")
for r in orows:
    log(f"  theta {r['theta_deg']:4.0f}: facing, range 10 m: {r['facing_range10_w']:.1f} x {r['facing_range10_h']:.1f} px "
        f"({r['facing_range10_w'] / w0:.3f}, {r['facing_range10_h'] / h0:.3f});  frontal plane, depth 10 m "
        f"(range {r['frontal_depth10_range_m']:.2f} m): {r['frontal_depth10_w']:.1f} x {r['frontal_depth10_h']:.1f} px "
        f"({r['frontal_depth10_w'] / w0:.3f}, {r['frontal_depth10_h'] / h0:.3f})")
# scale-only explanations of 25 x 12 px
for name, val, ref in [("width 25 px", 25.0, w0), ("height 12 px", 12.0, h0)]:
    log(f"  {name}: ratio to on-axis {val / ref:.3f}; range giving it on axis {10 * ref / val:.2f} m "
        f"(offset {10 * ref / val - 10:.2f} m); yaw giving it (width only) "
        + (f"{math.degrees(math.acos(val / ref)):.1f} deg" if val < ref else "n/a"))
log(f"  on-axis at 10 m for 1280-wide processing: {ONAXIS[10]['w_1280']:.1f} x {ONAXIS[10]['h_1280']:.1f} px")
log(f"  outline equivalent of a 25 x 12 px LPDNet box (box 1.04 w, 1.13 h): {25 / BOX_W:.1f} x {12 / BOX_H:.1f} px "
    f"(ratios {25 / BOX_W / w0:.3f}, {12 / BOX_H / h0:.3f})")

# ----------------------------------------------------------------------------------------------
# 5. Clustered-covariance lens draws
# ----------------------------------------------------------------------------------------------
J = json.load(open(CALIB_JSON, encoding="utf-8"))
names_all = J["StandardErrors"]["Covariance"]["Parameters"]
Call = np.array(J["StandardErrors"]["Covariance"]["clustered"], float)
keep = [i for i, n in enumerate(names_all) if n != "S21"]
names = [names_all[i] for i in keep]
C = Call[np.ix_(keep, keep)]
C = 0.5 * (C + C.T)
sd = np.sqrt(np.diag(C))
Rcorr = C / np.outer(sd, sd)
ev = np.linalg.eigvalsh(Rcorr)
log("\n[5] clustered covariance: parameters", names)
log("  SDs:", ", ".join(f"{n} {s:.4g}" for n, s in zip(names, sd)))
log("  correlation eigenvalues min/max: %.3e / %.3e" % (ev.min(), ev.max()))
with open(os.path.join(OUT, "calib_corr_clustered.csv"), "w", newline="") as f:
    wr = csv.writer(f)
    wr.writerow([""] + names)
    for n, row in zip(names, Rcorr):
        wr.writerow([n] + [f"{x:.3f}" for x in row])
log("  correlation matrix (clustered):")
for n, row in zip(names, Rcorr):
    log("   %-4s " % n + " ".join(f"{x:+.2f}" for x in row))

mean = np.array([intr.coeffs[0], intr.coeffs[1], intr.coeffs[2], intr.coeffs[3],
                 intr.distortion_center[0], intr.distortion_center[1], intr.stretch[0, 0], intr.stretch[0, 1]])
S21 = float(intr.stretch[1, 0])
evals, evecs = np.linalg.eigh(Rcorr)
Lc = evecs @ np.diag(np.sqrt(np.clip(evals, 0, None)))


def lens_draws(n, rng):
    z = rng.standard_normal((n, len(names)))
    return mean + (z @ Lc.T) * sd


def draw_arrays(theta):
    """theta: (n, 8) -> cx, cy, sinv (n,2,2), a (n,4)"""
    n = theta.shape[0]
    a = np.stack([theta[:, 0], theta[:, 1], theta[:, 2], theta[:, 3]], -1)
    S = np.zeros((n, 2, 2))
    S[:, 0, 0], S[:, 0, 1], S[:, 1, 0], S[:, 1, 1] = theta[:, 6], theta[:, 7], S21, 1.0
    return theta[:, 4], theta[:, 5], np.linalg.inv(S), a


# self-check: covariance of the draws reproduces the JSON SEs
rng = np.random.default_rng(SEED)
chk = lens_draws(200000, rng)
log("  draw-check SD ratio (draws / JSON):", ", ".join(f"{n} {r:.3f}" for n, r in zip(names, chk.std(0) / sd)))

# derived quantities: HFOV, VFOV, DFOV, s_r and s_t at 30/50 deg
rng = np.random.default_rng(SEED + 1)
ND = 20000
th_draw = lens_draws(ND, rng)
cx, cy, sinv, a = draw_arrays(th_draw)


def rays_draw(pu_m, pv_m):
    return cm.scaramuzza_rays(pu_m, pv_m, cx, cy, sinv, a)


def ang(r1, r2):
    return np.degrees(np.arccos(np.clip(np.sum(r1 * r2, -1), -1, 1)))


hfov = ang(rays_draw(np.full(ND, 0.5), cy), rays_draw(np.full(ND, 3840.5), cy))
vfov = ang(rays_draw(cx, np.full(ND, 0.5)), rays_draw(cx, np.full(ND, 2160.5)))
dfov = ang(rays_draw(np.full(ND, 0.5), np.full(ND, 0.5)), rays_draw(np.full(ND, 3840.5), np.full(ND, 2160.5)))


def rho_of_theta(theta, a):
    rho = 2 * a[:, 0] * np.sin(theta / 2)
    for _ in range(30):
        f = a[:, 0] + rho ** 2 * (a[:, 1] + rho * (a[:, 2] + rho * a[:, 3]))
        df = rho * (2 * a[:, 1] + rho * (3 * a[:, 2] + rho * 4 * a[:, 3]))
        g = rho * np.cos(theta) - f * np.sin(theta)
        dg = np.cos(theta) - df * np.sin(theta)
        rho = rho - g / dg
    return rho


derived = {}
for lab, x, nominal in [("HFOV_deg", hfov, None), ("VFOV_deg", vfov, None), ("DFOV_TL_BR_deg", dfov, None)]:
    derived[lab] = {"mean": float(x.mean()), "sd": float(x.std(ddof=1)),
                    "p2.5": float(np.percentile(x, 2.5)), "p97.5": float(np.percentile(x, 97.5))}
rep = cm.fov_report(M)
derived["HFOV_deg"]["nominal"] = rep["hfov_center_row_chord"]
derived["VFOV_deg"]["nominal"] = rep["vfov_center_col_chord"]
derived["DFOV_TL_BR_deg"]["nominal"] = rep["dfov_tl_br"]
for thd in (30.0, 50.0):
    t = math.radians(thd)
    rho = rho_of_theta(np.full(ND, t), a)
    f = a[:, 0] + rho ** 2 * (a[:, 1] + rho * (a[:, 2] + rho * a[:, 3]))
    df = rho * (2 * a[:, 1] + rho * (3 * a[:, 2] + rho * 4 * a[:, 3]))
    sr = (rho * math.sin(t) + f * math.cos(t)) / (math.cos(t) - df * math.sin(t)) * math.pi / 180
    st = rho / math.sin(t) * math.pi / 180
    for lab, x, nom in [(f"s_r_{int(thd)}deg_px_per_deg", sr, float(M.drho_dtheta(t)) * math.pi / 180),
                        (f"s_t_{int(thd)}deg_px_per_deg", st, float(M.theta_to_rho(t)) / math.sin(t) * math.pi / 180)]:
        derived[lab] = {"nominal": nom, "mean": float(x.mean()), "sd": float(x.std(ddof=1)),
                        "p2.5": float(np.percentile(x, 2.5)), "p97.5": float(np.percentile(x, 97.5))}
derived["a0_px_per_deg"] = {"nominal": A0 * math.pi / 180, "sd": float(sd[0] * math.pi / 180)}
derived["_note"] = (f"{ND} draws from the clustered covariance (S21 fixed, as in the JSON); seed {SEED + 1}. "
                    "HFOV/VFOV along the row/column through each draw's distortion centre; DFOV corners are "
                    "extrapolated beyond the calibrated 59.47 deg.")
json.dump(derived, open(os.path.join(OUT, "lens_mc_derived.json"), "w"), indent=1)
log("\n[5b] derived quantities with clustered uncertainty:")
for k, v in derived.items():
    if k.startswith("_"):
        continue
    log(f"  {k:<26} nominal {v.get('nominal', float('nan')):.4f}  sd {v['sd']:.4f}" +
        (f"  95% [{v['p2.5']:.3f}, {v['p97.5']:.3f}]" if "p2.5" in v else ""))

# SE table
sets = J["StandardErrors"]["Sets"]
se_rows = []
pnames = ["a0", "a2", "a3", "a4", "cx", "cy", "S11", "S12", "S21"]
vals = [intr.coeffs[0], intr.coeffs[1], intr.coeffs[2], intr.coeffs[3], intr.distortion_center[0],
        intr.distortion_center[1], intr.stretch[0, 0], intr.stretch[0, 1], intr.stretch[1, 0]]


def se_of(setname, p):
    s = sets[setname]
    if p.startswith("a"):
        return abs(s["MappingCoefficients"][["a0", "a2", "a3", "a4"].index(p)])
    if p in ("cx", "cy"):
        return abs(s["DistortionCenter"][0 if p == "cx" else 1])
    return abs(s["StretchMatrix"][p])


for p, v in zip(pnames, vals):
    r = {"param": p, "value": v}
    for sname in ("formal", "clustered", "jackknife"):
        r[sname] = se_of(sname, p)
    r["clustered_over_formal"] = r["clustered"] / r["formal"] if r["formal"] else float("nan")
    se_rows.append(r)
with open(os.path.join(OUT, "calib_se_table.csv"), "w", newline="") as f:
    wr = csv.DictWriter(f, fieldnames=list(se_rows[0]))
    wr.writeheader()
    wr.writerows(se_rows)
log("\n[5c] SE table:")
for r in se_rows:
    log(f"  {r['param']:<4} {r['value']:+.6e}  formal {r['formal']:.3e}  clustered {r['clustered']:.3e}  "
        f"jackknife {r['jackknife']:.3e}  ratio {r['clustered_over_formal']:.2f}")

# ----------------------------------------------------------------------------------------------
# 6. Monte Carlo of the per-sighting range error (IPPE chain), labels sigma_c = 0.5 px per coordinate
#    in PROCESSING pixels, plus clustered lens draws. Plate faces the camera, horizontal field angle.
# ----------------------------------------------------------------------------------------------
SIG_C = 0.5
NMC = 10000
THETAS = [0.0, 30.0, 50.0]
RANGES = [3, 4, 5, 6, 8, 10, 12, 15, 20, 25, 30, 40]
rng = np.random.default_rng(SEED + 2)
mc_rows = []
for s in (1920, 3840):
    sig4k = SIG_C * 3840 / s
    for th in THETAS:
        for D in RANGES:
            P, Cc = plate_corners(float(D), th, 0.0, "facing")
            Dtrue = float(np.linalg.norm(Cc))
            pt = project(P)  # 0-based 3840 px
            w_proc = outline_size(pt)[0] * s / 3840
            thd = lens_draws(NMC, rng)
            dcx, dcy, dsinv, da = draw_arrays(thd)
            noise = rng.standard_normal((NMC, 4, 2)) * sig4k
            pn = pt[None] + noise
            rays = cm.scaramuzza_rays(pn[..., 0] + 1.0, pn[..., 1] + 1.0, dcx[:, None], dcy[:, None],
                                      dsinv[:, None], da[:, None])
            rays_nl = cm.scaramuzza_rays(pn[..., 0] + 1.0, pn[..., 1] + 1.0, M.c[0], M.c[1], M.Sinv, M.a)
            est = np.array([ippe_range(rays[k]) for k in range(NMC)])
            est_nl = np.array([ippe_range(rays_nl[k]) for k in range(NMC)])
            err = est / Dtrue - 1.0
            err_nl = est_nl / Dtrue - 1.0
            ok = np.isfinite(err)
            mc_rows.append({"proc_width": s, "theta_deg": th, "D_m": D, "w_proc_px": w_proc,
                            "n_ok": int(ok.sum()),
                            "p90_abs_pct": 100 * float(np.percentile(np.abs(err[ok]), 90)),
                            "median_pct": 100 * float(np.median(err[ok])),
                            "sd_robust_pct": 100 * float(1.4826 * np.median(np.abs(err[ok] - np.median(err[ok])))),
                            "p90_abs_pct_corners_only": 100 * float(np.nanpercentile(np.abs(err_nl), 90)),
                            "median_pct_corners_only": 100 * float(np.nanmedian(err_nl))})
with open(os.path.join(OUT, "mc_range_error.csv"), "w", newline="") as f:
    wr = csv.DictWriter(f, fieldnames=list(mc_rows[0]))
    wr.writeheader()
    for r in mc_rows:
        wr.writerow({k: (round(v, 6) if isinstance(v, float) else v) for k, v in r.items()})
log(f"\n[6] Monte Carlo per-sighting range error, sigma_c = {SIG_C} px per coordinate in processing px, "
    f"{NMC} draws per cell, seed {SEED + 2}:")
for r in mc_rows:
    log(f"  {r['proc_width']} theta {r['theta_deg']:4.0f} D {r['D_m']:>3} m: w {r['w_proc_px']:6.1f} px  "
        f"P90|err| {r['p90_abs_pct']:5.2f} %  median {r['median_pct']:+5.2f} %  robust SD {r['sd_robust_pct']:4.2f} %  "
        f"(corners only: P90 {r['p90_abs_pct_corners_only']:5.2f} %, median {r['median_pct_corners_only']:+5.2f} %)  ok {r['n_ok']}")

# ----------------------------------------------------------------------------------------------
# 7. Figure: predicted width vs range and predicted per-sighting range error vs range
# ----------------------------------------------------------------------------------------------
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "legend.fontsize": 8.5, "xtick.labelsize": 8.5,
                     "ytick.labelsize": 8.5, "font.family": "DejaVu Sans", "pdf.fonttype": 42})
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import NullFormatter  # noqa: E402

DD = np.geomspace(2, 40, 60)
colors = {0.0: "#1f4e79", 30.0: "#c55a11", 50.0: "#548235"}
fig, axs = plt.subplots(1, 2, figsize=(6.5, 3.0), constrained_layout=True)


def logaxes(ax, xt, yt):
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks(xt)
    ax.set_xticklabels([f"{x:g}" for x in xt])
    ax.set_yticks(yt)
    ax.set_yticklabels([f"{y:g}" for y in yt])
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.grid(True, which="major", lw=0.3, color="0.85")


ax = axs[0]
FIGW = {}
for th in THETAS:
    wf = np.array([outline_size(project(plate_corners(float(d), th, 0.0, "facing")[0]))[0] for d in DD]) / 2
    ax.plot(DD, wf, color=colors[th], lw=1.4, ls="-")
    FIGW[("facing", th)] = wf
    if th > 0:
        # frontal-plane plate: x axis is still the range D (depth = D cos(theta))
        wp = np.array([outline_size(project(plate_corners(float(d), th, 0.0, "frontal")[0]))[0] for d in DD]) / 2
        ax.plot(DD, wp, color=colors[th], lw=1.4, ls="--")
        FIGW[("frontal", th)] = wp
ax.axhline(25, color="0.3", lw=0.8, ls=":")
ax.text(2.1, 25 * 1.07, "LPDNet min. box width", fontsize=8, color="0.2", ha="left")
ax.axhline(96, color="0.3", lw=0.8, ls="-.")
ax.text(39, 96 * 1.07, "LPRNet input width", fontsize=8, color="0.2", ha="right")
logaxes(ax, [2, 3, 5, 10, 20, 40], [5, 10, 25, 50, 100, 200])
ax.set_xlim(2, 40)
ax.set_ylim(4, 260)
ax.set_xlabel("Range $D$ (m)")
ax.set_ylabel("Predicted plate width $w$ (px)")
ax.text(0.97, 0.97, "(a)", transform=ax.transAxes, ha="right", va="top", fontsize=9)
ax.legend([Line2D([], [], color="0.2", ls="-"), Line2D([], [], color="0.2", ls="--")],
          ["plate facing the camera", "plate parallel to image plane"], loc="lower left", frameon=False,
          fontsize=8.5, title="1920×1080 (×2 at 3840×2160)", title_fontsize=8.5)

ax = axs[1]
for s, ls in ((1920, "-"), (3840, "--")):
    for th in THETAS:
        rr = [r for r in mc_rows if r["proc_width"] == s and r["theta_deg"] == th]
        ax.plot([r["D_m"] for r in rr], [r["p90_abs_pct"] for r in rr], color=colors[th], lw=1.4, ls=ls,
                marker="o", ms=2.5)
logaxes(ax, [3, 5, 10, 20, 40], [0.5, 1, 2, 5, 10, 20])
ax.set_xlim(2.8, 42)
ax.set_ylim(0.5, 25)
ax.set_xlabel("Range $D$ (m)")
ax.set_ylabel("Predicted P90 of |range error| (%)")
ax.text(0.03, 0.97, "(b)", transform=ax.transAxes, ha="left", va="top", fontsize=9)
ax.legend([Line2D([], [], color="0.2", ls="-"), Line2D([], [], color="0.2", ls="--")],
          ["1920×1080", "3840×2160"], loc="lower right", frameon=False, fontsize=8.5)
fig.legend([Line2D([], [], color=colors[t], lw=1.6) for t in THETAS],
           [f"field angle θ = {t:.0f}°" for t in THETAS], loc="outside lower center", ncol=3, frameon=False,
           fontsize=8.5)
for th in THETAS:
    for geo in ("facing", "frontal"):
        if (geo, th) in FIGW:
            i10 = int(np.argmin(np.abs(DD - 10)))
            log(f"  fig (a) {geo} theta {th:.0f}: w at D={DD[i10]:.2f} m = {FIGW[(geo, th)][i10]:.2f} px")
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(FIG, f"results-predicted-width-error.{ext}"), dpi=200)
plt.close(fig)
log("\n[7] figure written:", os.path.join(FIG, "results-predicted-width-error.pdf"))

with open(os.path.join(OUT, "results_model_output.txt"), "w", encoding="utf-8") as f:
    f.write("\n".join(LOG) + "\n")
