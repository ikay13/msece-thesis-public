# Excerpt of the box-chain helpers of the validated range-prediction code, for eval4k_stats.py (public port).
# Kept: model, box_to_calib, ang, box_geometry, size_range and the plate size; every kept line is unchanged.
# Removed: the private folder constants, the import-time folder creation, the sys.path insertion (the caller puts
# calibration/python on sys.path) and the helpers that eval4k_stats.py does not call. See PORT-NOTES.md.
"""Shared helpers for the PREDICTED-range step (2026-11-21).

Everything here is geometry and bookkeeping. No plate string is ever written by this module.

Conventions (same as camera_model.py / plate_pose.py):
* Savant/DeepStream boxes are [x, y, w, h] in continuous frame coordinates of the processing frame (0 = frame edge).
* Calibration pixels are 0-based pixel centres of the 3840x2160 calibration image. A 1920x1080 or 2560x1440 stream
  is ASSUMED to be a full-field-of-view downscale of the 3840x2160 sensor image (scale s = 3840 / w); this is
  tested only indirectly (hood contour, r05_scene.py), never shown directly for these recordings.
* Camera frame: +x right, +y down, +z forward along the optical axis.
"""
from __future__ import annotations

import numpy as np

from camera_model import CALIB_H, CALIB_W, Intrinsics, ScaramuzzaModel, default_calib_path  # noqa: E402

# Plate size models (metres)
PLATE_W = 0.3048     # 12 in (SAE J686 / AAMVA): own edge
PLATE_H = 0.1524     # 6 in


def model() -> ScaramuzzaModel:
    return ScaramuzzaModel(Intrinsics.from_json(default_calib_path()))


def box_to_calib(box, w: int, h: int):
    """[x, y, w, h] edge-based stream box -> (x0, y0, x1, y1) 0-based 3840x2160 calibration pixel centres."""
    s = CALIB_W / float(w)
    if abs(s - CALIB_H / float(h)) > 1e-9:
        raise ValueError('not 16:9')
    x, y, bw, bh = (np.asarray(v, dtype=np.float64) for v in box)
    return x * s - 0.5, y * s - 0.5, (x + bw) * s - 0.5, (y + bh) * s - 0.5


def ang(r1, r2):
    """Angle between unit rays (..., 3), radians (atan2 form: accurate for small angles)."""
    c = np.cross(r1, r2)
    return np.arctan2(np.linalg.norm(c, axis=-1), np.sum(r1 * r2, axis=-1))


def box_geometry(cam: ScaramuzzaModel, x0, y0, x1, y1) -> dict:
    """Angular geometry of axis-aligned boxes (calibration px, arrays) through the calibrated lens model.

    A virtual pinhole is aimed at the box centre ray (rays -> virtual view). In that view:
      alpha_w = angle between the rays through the left and right edge midpoints,
      alpha_h = angle between the rays through the top and bottom edge midpoints,
    and the box outline's extent in the view (normalised coordinates) is also returned.
    Field angle, azimuth (+ right) and elevation (+ up) of the centre ray are in the camera frame."""
    xc, yc = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
    rc = cam.pixel_to_ray(xc, yc)
    rl, rr = cam.pixel_to_ray(x0, yc), cam.pixel_to_ray(x1, yc)
    rt, rb = cam.pixel_to_ray(xc, y0), cam.pixel_to_ray(xc, y1)
    aw, ah = ang(rl, rr), ang(rt, rb)
    th = np.degrees(np.arctan2(np.hypot(rc[..., 0], rc[..., 1]), rc[..., 2]))
    az = np.degrees(np.arctan2(rc[..., 0], rc[..., 2]))
    el = np.degrees(np.arctan2(-rc[..., 1], np.hypot(rc[..., 0], rc[..., 2])))
    # bottom-edge midpoint elevation (for ground-plane checks on vehicle boxes)
    el_b = np.degrees(np.arctan2(-rb[..., 1], np.hypot(rb[..., 0], rb[..., 2])))
    return {'alpha_w': aw, 'alpha_h': ah, 'theta_deg': th, 'az_deg': az, 'el_deg': el, 'el_bottom_deg': el_b,
            'ray_c': rc, 'ray_b': rb}


def size_range(size_m, alpha):
    """Exact chord form for a segment perpendicular to the bisecting ray: D = S / (2 tan(alpha/2))."""
    return size_m / (2.0 * np.tan(0.5 * np.asarray(alpha, dtype=np.float64)))
