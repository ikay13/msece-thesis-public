"""Camera projection models for the Vantrue N4 Pro front camera (calibrated at 3840x2160).

Models
------
* ``Calibrated (Scaramuzza, near-equisolid)``: MATLAB ``fisheyeIntrinsics`` from the 96-image ChArUco
  calibration. Forward model, used directly (no pinhole "undistort points" step):

      [u v]^T = S^-1 (p - c),   rho = ||[u v]||,   ray ~ [u, v, a0 + a2 rho^2 + a3 rho^3 + a4 rho^4]

  with p the pixel in MATLAB coordinates, c the distortion centre and S the stretch matrix.
* ``Ideal equidistant (r = f*theta)`` and ``Ideal equisolid (r = 2f*sin(theta/2))``: classical
  one-parameter projections. They share the calibration's distortion centre and stretch matrix and
  use the paraxial focal length f = a0, so they differ from the calibrated model only in the shape
  of r(theta). The camera's image projection is near-equisolid, not exactly equisolid.
* ``Legacy nominal equidistant (f = 2000 px, image centre)`` (optional): what the year-old
  visualizer called "Equidistant": f = 4.0 mm / 2.0 um = 2000 px, centre at the image centre, no
  stretch. (The year-old *logger* used the equisolid formula with the same nominal f.)

Conventions
-----------
* Pixel coordinates given to ``pixel_to_ray`` / returned by ``ray_to_pixel`` are 0-based pixel
  centres (OpenCV style): the top-left pixel's centre is (0, 0), the left frame edge is u = -0.5 and
  the right edge u = W - 0.5. MATLAB is 1-based (edges at 0.5 and W + 0.5), so u_matlab = u + 1.
* Camera frame: +x right, +y down, +z forward along the optical axis. The origin (Z = 0) is the
  model's projection centre, which physically sits near the lens's entrance pupil, a few mm inside
  the lens body (not the sensor, not the front glass).
* Stream resolution: the calibration is at 3840x2160. Pixels from a 2560x1440 or 1920x1080 stream
  are scaled by s = 3840 / w before use (see ``stream_to_calibration_pixels``). This assumes the
  stream is a downscale of the full sensor image, not a crop. For the 1080p telemetry in the
  snapshot there is direct evidence for a downscale (see telemetry_geometry.py); for other footage
  it remains an assumption.
* Calibrated range: the widest detected calibration corner is 59.47 deg off-axis
  (PROJECTION-MODEL.md, 3a). Rays beyond that, i.e. the frame corners out to 65.4 deg, are
  extrapolated; ``ray_to_pixel(..., return_in_range=True)`` flags them.
"""
from __future__ import annotations

import json
import os
from dataclasses import dataclass, field

import numpy as np

CALIB_W = 3840
CALIB_H = 2160
MATLAB_PIXEL_OFFSET = 1.0  # u_matlab = u_0based + 1
CALIBRATED_THETA_MAX_DEG = 59.47  # widest detected ChArUco corner, 96-image set

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_CALIB_JSON = os.path.join(HERE, "..", "data", "n4pro_scaramuzza_96img.json")

LABEL_CALIBRATED = "Calibrated (Scaramuzza, near-equisolid)"
LABEL_EQUIDISTANT = "Ideal equidistant (r = f·θ)"
LABEL_EQUISOLID = "Ideal equisolid (r = 2f·sin(θ/2))"
LABEL_LEGACY = "Legacy nominal equidistant (f = 2000 px, image centre)"


# --------------------------------------------------------------------------------------------
# Calibration file
# --------------------------------------------------------------------------------------------
@dataclass
class SESet:
    """One set of standard errors for the intrinsics.

    stretch maps 'S11', 'S12', 'S21' (S = [[S11, S12], [S21, 1]]) to an SE; 0 means not sampled.
    """

    name: str
    coeffs: np.ndarray  # a0, a2, a3, a4 (absolute values)
    center: np.ndarray  # cx, cy
    stretch: dict
    source: str = ""


@dataclass
class Intrinsics:
    """MATLAB fisheyeIntrinsics (Scaramuzza) plus optional sets of standard errors."""

    image_size_hw: tuple[int, int]
    distortion_center: np.ndarray  # (2,) MATLAB 1-based pixels
    stretch: np.ndarray  # (2, 2) [[S11, S12], [S21, 1]]
    coeffs: np.ndarray  # (4,) a0, a2, a3, a4
    se_sets: dict = field(default_factory=dict)  # name -> SESet
    default_se: str | None = None
    meta: dict = field(default_factory=dict)

    @classmethod
    def from_json(cls, path: str) -> "Intrinsics":
        with open(path, "r", encoding="utf-8") as f:
            d = json.load(f)
        se_sets, default = {}, None
        block = d.get("StandardErrors", {})
        if "Sets" in block:
            default = block.get("Default")
            for name, s in block["Sets"].items():
                se_sets[name] = SESet(name, np.abs(np.asarray(s["MappingCoefficients"], float)),
                                      np.abs(np.asarray(s["DistortionCenter"], float)),
                                      {k: abs(float(v)) for k, v in s["StretchMatrix"].items()}, s.get("Source", ""))
        elif "MappingCoefficientsError" in block:  # plain MATLAB export (formal SEs only)
            st = np.abs(np.asarray(block["StretchMatrixError"], float))
            # MATLAB stores StretchMatrixError as StretchMatrix(1:3) in column-major order: S11, S21, S12
            se_sets["formal"] = SESet("formal", np.abs(np.asarray(block["MappingCoefficientsError"], float)),
                                      np.abs(np.asarray(block["DistortionCenterError"], float)),
                                      {"S11": st[0], "S21": st[1], "S12": st[2]}, "MATLAB estimationErrors")
            default = "formal"
        return cls(
            image_size_hw=tuple(int(x) for x in d["ImageSize"]),
            distortion_center=np.asarray(d["DistortionCenter"], dtype=np.float64),
            stretch=np.asarray(d["StretchMatrix"], dtype=np.float64),
            coeffs=np.asarray(d["MappingCoefficients"], dtype=np.float64),
            se_sets=se_sets,
            default_se=default,
            meta={k: v for k, v in d.items() if k not in ("ImageSize", "DistortionCenter", "StretchMatrix", "MappingCoefficients")},
        )


def default_calib_path() -> str:
    return os.environ.get("LPR_CALIB_JSON", DEFAULT_CALIB_JSON)


# --------------------------------------------------------------------------------------------
# Resolution handling
# --------------------------------------------------------------------------------------------
def stream_to_calibration_pixels(u, v, stream_w: int, stream_h: int, edge_based: bool = True):
    """Map stream pixel coordinates to 0-based 3840x2160 calibration pixel centres.

    ``edge_based=True`` treats the input as continuous frame coordinates with 0 at the left/top frame
    edge (DeepStream/Savant bbox convention), so a 3840-wide stream maps as u - 0.5. With
    ``edge_based=False`` the input is taken as 0-based pixel centres.

    For 2560x1440, 1920x1080, ... the stream is taken to be a downscale of the full 3840x2160 sensor
    image (scale s = 3840 / w on both axes), not a crop.
    """
    s = CALIB_W / float(stream_w)
    s_v = CALIB_H / float(stream_h)
    if abs(s - s_v) > 1e-9:
        raise ValueError(f"stream {stream_w}x{stream_h} is not 16:9; cannot scale to {CALIB_W}x{CALIB_H}")
    u = np.asarray(u, dtype=np.float64)
    v = np.asarray(v, dtype=np.float64)
    if edge_based:
        return u * s - 0.5, v * s - 0.5
    return (u + 0.5) * s - 0.5, (v + 0.5) * s - 0.5


# --------------------------------------------------------------------------------------------
# Models
# --------------------------------------------------------------------------------------------
def scaramuzza_rays(px, py, cx, cy, sinv, a):
    """Vectorised Scaramuzza forward model with broadcasting over parameters.

    px, py: MATLAB pixel coordinates. cx, cy: distortion centre. sinv: (..., 2, 2) inverse stretch.
    a: (..., 4) = a0, a2, a3, a4. All broadcast together. Returns unit rays (..., 3).
    """
    dx = px - cx
    dy = py - cy
    ux = sinv[..., 0, 0] * dx + sinv[..., 0, 1] * dy
    uy = sinv[..., 1, 0] * dx + sinv[..., 1, 1] * dy
    r2 = ux * ux + uy * uy
    rho = np.sqrt(r2)
    z = a[..., 0] + r2 * (a[..., 1] + rho * (a[..., 2] + rho * a[..., 3]))
    n = np.sqrt(r2 + z * z)
    return np.stack([ux / n, uy / n, z / n], axis=-1)


def _theta_deg(rays):
    rays = np.asarray(rays, dtype=np.float64)
    return np.degrees(np.arctan2(np.hypot(rays[..., 0], rays[..., 1]), rays[..., 2]))


class CameraModel:
    key: str = ""
    label: str = ""
    width: int = CALIB_W
    height: int = CALIB_H

    def pixel_to_ray(self, u, v) -> np.ndarray:  # pragma: no cover - interface
        raise NotImplementedError

    def _ray_to_pixel(self, rays):  # pragma: no cover - interface
        raise NotImplementedError

    def ray_to_pixel(self, rays, return_in_range: bool = False):
        """Unit (or any-length) rays -> 0-based pixels. With ``return_in_range`` also returns a boolean
        array that is False for rays beyond the calibrated range (CALIBRATED_THETA_MAX_DEG off-axis)."""
        u, v = self._ray_to_pixel(rays)
        if return_in_range:
            return u, v, _theta_deg(rays) <= CALIBRATED_THETA_MAX_DEG
        return u, v

    # optical centre in 0-based pixels (row/column through it define HFOV/VFOV)
    @property
    def center_px(self) -> tuple[float, float]:
        c = self.c - MATLAB_PIXEL_OFFSET
        return float(c[0]), float(c[1])


class ScaramuzzaModel(CameraModel):
    key = "calibrated"
    label = LABEL_CALIBRATED

    def __init__(self, intr: Intrinsics):
        self.intr = intr
        self.height, self.width = intr.image_size_hw
        self.c = intr.distortion_center.astype(np.float64)
        self.S = intr.stretch.astype(np.float64)
        self.Sinv = np.linalg.inv(self.S)
        self.a = intr.coeffs.astype(np.float64)
        self._build_inverse_table()

    # r(theta) is inverted through a dense, monotonic table plus Newton refinement
    def _f(self, rho):
        a0, a2, a3, a4 = self.a
        return a0 + rho * rho * (a2 + rho * (a3 + rho * a4))

    def _df(self, rho):
        _, a2, a3, a4 = self.a
        return rho * (2 * a2 + rho * (3 * a3 + rho * 4 * a4))

    def _build_inverse_table(self):
        corners = np.array([[0.5, 0.5], [self.width + 0.5, 0.5], [0.5, self.height + 0.5], [self.width + 0.5, self.height + 0.5]])
        rho_corner = np.max(np.linalg.norm((self.Sinv @ (corners - self.c).T).T, axis=1))
        rho = np.linspace(0.0, 1.6 * rho_corner, 40001)
        theta = np.arctan2(rho, self._f(rho))
        dtheta = np.diff(theta)
        bad = np.nonzero(dtheta <= 0)[0]
        stop = bad[0] + 1 if bad.size else rho.size
        self._rho_tab = rho[:stop]
        self._theta_tab = theta[:stop]
        self.theta_max = float(self._theta_tab[-1])

    def pixel_to_ray(self, u, v) -> np.ndarray:
        u = np.asarray(u, dtype=np.float64) + MATLAB_PIXEL_OFFSET
        v = np.asarray(v, dtype=np.float64) + MATLAB_PIXEL_OFFSET
        return scaramuzza_rays(u, v, self.c[0], self.c[1], self.Sinv, self.a)

    def theta_to_rho(self, theta):
        theta = np.asarray(theta, dtype=np.float64)
        rho = np.interp(theta, self._theta_tab, self._rho_tab, right=np.nan)
        st, ct = np.sin(theta), np.cos(theta)
        for _ in range(2):  # Newton on g(rho) = rho*cos(theta) - f(rho)*sin(theta)
            g = rho * ct - self._f(rho) * st
            dg = ct - self._df(rho) * st
            rho = rho - g / dg
        return rho

    def drho_dtheta(self, theta):
        """Exact derivative of the image radius with respect to the off-axis angle (implicit function)."""
        theta = np.asarray(theta, dtype=np.float64)
        rho = self.theta_to_rho(theta)
        st, ct = np.sin(theta), np.cos(theta)
        # g(rho, theta) = rho cos(theta) - f(rho) sin(theta) = 0  ->  drho/dtheta = -g_theta / g_rho
        g_theta = -rho * st - self._f(rho) * ct
        g_rho = ct - self._df(rho) * st
        return -g_theta / g_rho

    def _ray_to_pixel(self, rays):
        rays = np.asarray(rays, dtype=np.float64)
        x, y, z = rays[..., 0], rays[..., 1], rays[..., 2]
        r_xy = np.hypot(x, y)
        theta = np.arctan2(r_xy, z)
        rho = self.theta_to_rho(theta)
        with np.errstate(invalid="ignore", divide="ignore"):
            cx = np.where(r_xy > 0, x / r_xy, 0.0)
            cy = np.where(r_xy > 0, y / r_xy, 0.0)
        ux, uy = rho * cx, rho * cy
        pu = self.S[0, 0] * ux + self.S[0, 1] * uy + self.c[0]
        pv = self.S[1, 0] * ux + self.S[1, 1] * uy + self.c[1]
        return pu - MATLAB_PIXEL_OFFSET, pv - MATLAB_PIXEL_OFFSET


class IdealModel(CameraModel):
    """Classical projection r(theta) with a given centre and stretch (f = a0 and the calibrated
    centre/stretch for the 'Ideal' models)."""

    def __init__(self, kind: str, f: float, center_matlab: np.ndarray, stretch: np.ndarray, size_hw=(CALIB_H, CALIB_W),
                 key: str | None = None, label: str | None = None):
        if kind not in ("equidistant", "equisolid"):
            raise ValueError(kind)
        self.kind = kind
        self.key = key or kind
        self.label = label or (LABEL_EQUIDISTANT if kind == "equidistant" else LABEL_EQUISOLID)
        self.f = float(f)
        self.c = np.asarray(center_matlab, dtype=np.float64)
        self.S = np.asarray(stretch, dtype=np.float64)
        self.Sinv = np.linalg.inv(self.S)
        self.height, self.width = size_hw

    def _theta(self, rho):
        if self.kind == "equidistant":
            return rho / self.f
        return 2.0 * np.arcsin(np.clip(rho / (2.0 * self.f), 0.0, 1.0))

    def _rho(self, theta):
        if self.kind == "equidistant":
            return self.f * theta
        return 2.0 * self.f * np.sin(theta / 2.0)

    def pixel_to_ray(self, u, v) -> np.ndarray:
        dx = np.asarray(u, dtype=np.float64) + MATLAB_PIXEL_OFFSET - self.c[0]
        dy = np.asarray(v, dtype=np.float64) + MATLAB_PIXEL_OFFSET - self.c[1]
        ux = self.Sinv[0, 0] * dx + self.Sinv[0, 1] * dy
        uy = self.Sinv[1, 0] * dx + self.Sinv[1, 1] * dy
        rho = np.hypot(ux, uy)
        th = self._theta(rho)
        with np.errstate(invalid="ignore", divide="ignore"):
            k = np.where(rho > 0, np.sin(th) / rho, 1.0 / self.f)
        return np.stack([ux * k, uy * k, np.cos(th)], axis=-1)

    def _ray_to_pixel(self, rays):
        rays = np.asarray(rays, dtype=np.float64)
        x, y, z = rays[..., 0], rays[..., 1], rays[..., 2]
        r_xy = np.hypot(x, y)
        rho = self._rho(np.arctan2(r_xy, z))
        with np.errstate(invalid="ignore", divide="ignore"):
            ux = np.where(r_xy > 0, rho * x / r_xy, 0.0)
            uy = np.where(r_xy > 0, rho * y / r_xy, 0.0)
        pu = self.S[0, 0] * ux + self.S[0, 1] * uy + self.c[0]
        pv = self.S[1, 0] * ux + self.S[1, 1] * uy + self.c[1]
        return pu - MATLAB_PIXEL_OFFSET, pv - MATLAB_PIXEL_OFFSET


def legacy_nominal_model(size_hw=(CALIB_H, CALIB_W)) -> IdealModel:
    """The year-old visualizer's 'Equidistant': f = 4.0 mm * 3840 px / 7.68 mm = 2000 px, centre at
    the image centre (MATLAB (1920.5, 1080.5)), no stretch. Resolution handling is the corrected one."""
    h, w = size_hw
    return IdealModel("equidistant", 4.0 * w / 7.68, np.array([w / 2 + 0.5, h / 2 + 0.5]), np.eye(2), size_hw,
                      key="legacy", label=LABEL_LEGACY)


def build_models(intr: Intrinsics | None = None, legacy: bool = False) -> dict[str, CameraModel]:
    """Models offered by the visualizer, keyed by 'equidistant', 'equisolid', 'calibrated' (+ 'legacy')."""
    intr = intr or Intrinsics.from_json(default_calib_path())
    cal = ScaramuzzaModel(intr)
    a0 = float(intr.coeffs[0])
    models = {
        "equidistant": IdealModel("equidistant", a0, intr.distortion_center, intr.stretch, intr.image_size_hw),
        "equisolid": IdealModel("equisolid", a0, intr.distortion_center, intr.stretch, intr.image_size_hw),
        "calibrated": cal,
    }
    if legacy:
        models["legacy"] = legacy_nominal_model(intr.image_size_hw)
    return models


# --------------------------------------------------------------------------------------------
# Field of view, computed from a model (never hard-coded)
# --------------------------------------------------------------------------------------------
def _deg_between(r1, r2):
    return np.degrees(np.arccos(np.clip(np.sum(r1 * r2, axis=-1), -1.0, 1.0)))


def _off_axis_deg(r):
    return float(np.degrees(np.arccos(np.clip(r[..., 2], -1.0, 1.0))))


def frame_border(width: int, height: int, n_per_edge: int = 4000) -> np.ndarray:
    """Frame border (pixel edges, 0-based coordinates) clockwise from the top-left corner, (4n, 2)."""
    l, r, t, b = -0.5, width - 0.5, -0.5, height - 0.5
    s = np.linspace(0.0, 1.0, n_per_edge, endpoint=False)
    top = np.stack([l + s * (r - l), np.full_like(s, t)], 1)
    right = np.stack([np.full_like(s, r), t + s * (b - t)], 1)
    bottom = np.stack([r - s * (r - l), np.full_like(s, b)], 1)
    left = np.stack([np.full_like(s, l), b - s * (b - t)], 1)
    return np.concatenate([top, right, bottom, left], 0)


def fov_report(model: CameraModel, n_lines: int = 2161) -> dict:
    """FOV numbers for a model at its native 3840x2160, with each definition named.

    * HFOV/VFOV: chord angle (true 3-D angle) between the rays at the two frame edges, along the image
      row / column through the optical centre (distortion centre). The left/right and up/down parts
      are the off-axis angles of the two edge rays.
    * DFOV: chord angle corner to corner (both diagonals).
    * Corner envelope, as in FOV-DEFINITIONS.md: the widest wall/tape angle of any image row
      (atan(X_R/D) + atan(X_L/D) = azimuth(right edge) - azimuth(left edge), maximised over rows) and
      of any image column (elevation difference, maximised over columns). Cross-checked against
      max - min of azimuth/elevation over the whole frame border; the two must agree.
    """
    W, H = model.width, model.height
    cu, cv = model.center_px
    l, r, t, b = -0.5, W - 0.5, -0.5, H - 0.5
    ray = lambda u, v: model.pixel_to_ray(np.float64(u), np.float64(v))  # noqa: E731
    L, R, T, B = ray(l, cv), ray(r, cv), ray(cu, t), ray(cu, b)
    TL, TR, BL, BR = ray(l, t), ray(r, t), ray(l, b), ray(r, b)

    az = lambda q: np.degrees(np.arctan2(q[..., 0], q[..., 2]))  # noqa: E731
    el = lambda q: np.degrees(np.arctan2(-q[..., 1], q[..., 2]))  # noqa: E731
    vs = np.unique(np.concatenate([np.linspace(t, b, n_lines), [cv]]))
    us = np.unique(np.concatenate([np.linspace(l, r, 2 * n_lines - 1), [cu]]))
    row_wall = az(model.pixel_to_ray(np.full_like(vs, r), vs)) - az(model.pixel_to_ray(np.full_like(vs, l), vs))
    col_wall = el(model.pixel_to_ray(us, np.full_like(us, t))) - el(model.pixel_to_ray(us, np.full_like(us, b)))
    env_h, env_v = float(row_wall.max()), float(col_wall.max())
    rb = model.pixel_to_ray(*frame_border(W, H).T)
    env_h_border = float(az(rb).max() - az(rb).min())
    env_v_border = float(el(rb).max() - el(rb).min())
    if abs(env_h - env_h_border) > 1e-6 or abs(env_v - env_v_border) > 1e-6:
        raise AssertionError(f"{model.label}: envelope per row/column ({env_h:.6f}, {env_v:.6f}) differs from the border "
                             f"max-min ({env_h_border:.6f}, {env_v_border:.6f})")
    return {
        "model": model.label,
        "resolution": f"{W}x{H}",
        "hfov_center_row_chord": float(_deg_between(L, R)),
        "hfov_left": _off_axis_deg(L),
        "hfov_right": _off_axis_deg(R),
        "vfov_center_col_chord": float(_deg_between(T, B)),
        "vfov_up": _off_axis_deg(T),
        "vfov_down": _off_axis_deg(B),
        "dfov_tl_br": float(_deg_between(TL, BR)),
        "dfov_tr_bl": float(_deg_between(TR, BL)),
        "envelope_h": env_h,
        "envelope_v": env_v,
        "envelope_h_row_v": float(vs[np.argmax(row_wall)]),
        "envelope_v_col_u": float(us[np.argmax(col_wall)]),
        "envelope_h_border": env_h_border,
        "envelope_v_border": env_v_border,
        "max_off_axis": float(np.degrees(np.arccos(np.clip(rb[:, 2], -1, 1))).max()),
        "corner_off_axis": {k: _off_axis_deg(x) for k, x in (("TL", TL), ("TR", TR), ("BL", BL), ("BR", BR))},
    }


def fov_lines(rep: dict) -> list[str]:
    return [
        f"HFOV {rep['hfov_center_row_chord']:.1f}° centre-row chord (L {rep['hfov_left']:.1f}° + R {rep['hfov_right']:.1f}°)",
        f"VFOV {rep['vfov_center_col_chord']:.1f}° centre-column chord (up {rep['vfov_up']:.1f}° + down {rep['vfov_down']:.1f}°)",
        f"DFOV {rep['dfov_tl_br']:.2f}° / {rep['dfov_tr_bl']:.2f}° corner-to-corner chord (TL-BR / TR-BL)",
        f"Corner envelope {rep['envelope_h']:.1f}° H x {rep['envelope_v']:.1f}° V (widest per-row / per-column wall angle)",
    ]


if __name__ == "__main__":
    for m in build_models(legacy=True).values():
        print(m.label)
        for line in fov_lines(fov_report(m)):
            print("   ", line)
