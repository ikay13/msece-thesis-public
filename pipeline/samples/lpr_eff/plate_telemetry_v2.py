"""Thesis telemetry for the VD -> LPD -> LPR cascade ("logger_12"), step 1, 2026-11-18 (CC-DESK 0eea5220).

Builds on plate_telemetry.py (CC-DESK e1aa642e), which stays unchanged for the matrix runs.
Measurement only: no range maths, no BOLO side effects, no frame copies. Geometry and read rules are
applied offline (savant-lpr/viz/plate_geometry.py, read_rules.py), so a calibration or rule change
never invalidates a run.

Output: ``<out_dir>/<source_id>.jsonl``, one JSON object per line, ``"t"`` gives the record type.
Schema ``lpr-thesis-telemetry/3``:
  run   once per source: schema, wall-clock start, processing size and scheduler settings, Savant /
        DeepStream / CUDA versions, model files with md5, the Jetson's clocks (CPU, GPU, NVDEC, VIC,
        NVJPG, OFA) and temperatures
  f     per processed frame: source file, frame index, PTS (ns), source size, vehicle/plate counts
  v     per vehicle (yolov8n): track, uid, confidence, det_box, trk_box, trk_off_frame, n_plates
  p     per plate (LPDNet): track, uid, confidence, det_box, trk_box, trk_off_frame; parent vehicle's
        track, uid, confidence, det_box and trk_box (when the tracker kept the link: veh_link = 'meta');
        LPRNet's gated ``lpr`` + score, the ungated ``lpr_all`` + score, per-character probabilities and
        the raw 24-step arg-max arrays at full precision
  eos   per source at end of stream, with clocks and temperatures again
Boxes are [left, top, width, height] in *source* pixels using Savant's continuous frame coordinates
(0 = left/top frame edge):
  det_box  the detector's own box (DeepStream detector_bbox_info): the measurement. None when the
           object exists only because the tracker carried it over a frame the detector skipped.
  trk_box  the NvDCF tracker's box (tracker_bbox_info): smoothed, and with enableBboxUnClipping it can
           extend past the frame edge (trk_off_frame = True). Secondary models (LPDNet on vehicles,
           LPRNet on plates) crop from this box.
"""
import glob
import hashlib
import json
import os
import time
from pathlib import Path
from typing import Dict, Optional, TextIO

from savant.deepstream.meta.frame import NvDsFrameMeta
from savant.deepstream.pyfunc import NvDsPyFuncPlugin
from savant.gstreamer import Gst

from samples.lpr_eff.frame_scheduler import PROCESSED_TAG, report_result

SCHEMA = 'lpr-thesis-telemetry/3'
MODEL_SUFFIXES = ('.onnx', '.etlt', '.engine', '.txt', '.yml', '.yaml', '.json')
HASH_SUFFIXES = ('.onnx', '.etlt', '.engine')
# Expected failures when reading sysfs on the Orin Nano: missing files (OSError) and some
# thermal_zone*/temp reads that raise TypeError inside the driver ("can't concat NoneType to bytes",
# zones 2-4, seen 2026-11-18). Anything else is a bug and must crash.
SYSFS_ERRORS = (OSError, TypeError)


def _scaled(coords, sx: float, sy: float):
    """DeepStream NvBbox_Coords (processing frame) -> [l, t, w, h] in source pixels, None if empty."""
    if coords.width <= 0 or coords.height <= 0:
        return None
    return [coords.left * sx, coords.top * sy, coords.width * sx, coords.height * sy]


def _boxes(obj, sx: float, sy: float, src_w: int, src_h: int) -> dict:
    ds = obj.object_meta_impl.ds_object_meta
    det = _scaled(ds.detector_bbox_info.org_bbox_coords, sx, sy)
    trk = _scaled(ds.tracker_bbox_info.org_bbox_coords, sx, sy)
    if det is None and trk is None:
        raise ValueError(f'object uid {obj.uid} ({obj.element_name}) has neither a detector nor a tracker box')
    off = None
    if trk is not None:
        off = trk[0] < 0 or trk[1] < 0 or trk[0] + trk[2] > src_w or trk[1] + trk[3] > src_h
    return {'det_box': det, 'trk_box': trk, 'trk_off_frame': off}


def _read(path: str) -> Optional[str]:
    try:
        with open(path, 'r') as fp:
            return fp.read().replace('\x00', '').strip()
    except SYSFS_ERRORS:
        return None


def _md5(path: str) -> str:
    h = hashlib.md5()
    with open(path, 'rb') as fp:
        for chunk in iter(lambda: fp.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def jetson_state() -> dict:
    """Clocks and temperatures from sysfs (privileged container). Unreadable entries are None."""
    state = {'t_wall': time.time(), 'cpu': {}, 'devfreq': {}, 'thermal': {}}
    for cpu in sorted(glob.glob('/sys/devices/system/cpu/cpu[0-9]*/cpufreq')):
        state['cpu'][cpu.split('/')[-2]] = {k: _read(f'{cpu}/{f}') for k, f in (
            ('cur_khz', 'scaling_cur_freq'), ('min_khz', 'scaling_min_freq'),
            ('max_khz', 'scaling_max_freq'), ('governor', 'scaling_governor'))}
    for dev in sorted(glob.glob('/sys/class/devfreq/*')):
        name = _read(f'{dev}/device/of_node/name') or os.path.basename(dev)
        if name in state['devfreq']:
            name = os.path.basename(dev)
        state['devfreq'][name] = {k: _read(f'{dev}/{f}') for k, f in (
            ('cur_hz', 'cur_freq'), ('min_hz', 'min_freq'), ('max_hz', 'max_freq'), ('governor', 'governor'))}
    for tz in sorted(glob.glob('/sys/class/thermal/thermal_zone*')):
        typ = _read(f'{tz}/type') or os.path.basename(tz)
        temp = _read(f'{tz}/temp')
        state['thermal'][typ] = int(temp) / 1000.0 if temp not in (None, '') else None
    return state


def software_versions() -> dict:
    import savant

    out = {}
    for line in (Path(savant.__file__).parent / 'VERSION').read_text().splitlines():
        if '=' in line:
            k, v = line.split('=', 1)
            out[k.strip().lower()] = v.strip()
    for k in ('DS_VERSION', 'DEEPSTREAM_VERSION', 'CUDA_VERSION', 'TRT_VERSION', 'TENSORRT_VERSION',
              'CUDNN_VERSION', 'NV_CUDNN_VERSION', 'L4T_VERSION'):
        if os.environ.get(k):
            out[k.lower()] = os.environ[k]
    tegra = _read('/etc/nv_tegra_release')
    if tegra:
        out['nv_tegra_release'] = tegra.splitlines()[0]
    return out


def model_files(model_dir: str) -> list:
    if not os.path.isdir(model_dir):
        raise FileNotFoundError(f'model_dir {model_dir!r} does not exist')
    files = []
    for root, _, names in os.walk(model_dir):
        for n in sorted(names):
            if not n.endswith(MODEL_SUFFIXES):
                continue
            p = os.path.join(root, n)
            st = os.stat(p)
            files.append({'path': os.path.relpath(p, model_dir), 'bytes': st.st_size, 'mtime': st.st_mtime,
                          'md5': _md5(p) if n.endswith(HASH_SUFFIXES) else None})
    if not files:
        raise FileNotFoundError(f'no model files under {model_dir!r}')
    return files


class PlateTelemetryV2(NvDsPyFuncPlugin):
    def __init__(
        self,
        out_dir: str,
        proc_width: int,
        proc_height: int,
        model_dir: str,
        module_name: str,
        vehicle_element: str = 'yolov8n',
        plate_element: str = 'LPDNet',
        ocr_element: str = 'LPRNet',
        **kwargs,
    ):
        super().__init__(**kwargs)
        self.out_dir = out_dir
        self.proc_w = int(proc_width)
        self.proc_h = int(proc_height)
        if self.proc_w <= 0 or self.proc_h <= 0:
            raise ValueError(f'processing size must be positive, got {self.proc_w}x{self.proc_h}')
        self.model_dir = model_dir
        self.module_name = module_name
        self.vehicle_element = vehicle_element
        self.plate_element = plate_element
        self.ocr_element = ocr_element
        self._files: Dict[str, TextIO] = {}
        self._provenance: Optional[dict] = None
        os.makedirs(self.out_dir, exist_ok=True)

    def _file(self, source_id: str) -> TextIO:
        fp = self._files.get(source_id)
        if fp is None:
            if self._provenance is None:
                self._provenance = {'software': software_versions(), 'models': model_files(self.model_dir)}
            path = os.path.join(self.out_dir, f'{source_id}.jsonl')
            fp = open(path, 'a', buffering=1 << 16)
            header = {
                't': 'run', 'schema': SCHEMA, 'source_id': source_id, 'wall_start': time.time(),
                'module': self.module_name, 'proc_w': self.proc_w, 'proc_h': self.proc_h,
                'env': {k: os.environ.get(k) for k in (
                    'SCHED_MODE', 'PLATE_GAP', 'VEHICLE_GAP', 'IDLE_MAX_GAP', 'BACKOFF_FACTOR',
                    'KEYFRAMES_ONLY', 'FRAME_WIDTH', 'FRAME_HEIGHT', 'RUN_TAG', 'TRACKER_CFG',
                    'SAVANT_NVBUF_MEMORY_TYPE')},
                **self._provenance,
                'jetson': jetson_state(),
            }
            fp.write(json.dumps(header) + '\n')
            self._files[source_id] = fp
        return fp

    def _ocr(self, plate) -> dict:
        rec = {}
        gated = plate.get_attr_meta(self.ocr_element, 'lpr')
        if gated is not None:
            rec['lpr'] = gated.value
            rec['lpr_score'] = float(gated.confidence)
        raw = {n: plate.get_attr_meta(self.ocr_element, n) for n in ('lpr_all', 'lpr_char_conf', 'lpr_steps', 'lpr_step_prob')}
        present = [n for n, a in raw.items() if a is not None]
        if present and len(present) != 4:
            raise ValueError(f'LPRNet attributes incomplete on plate uid {plate.uid}: {present}')
        rec['lpr_ran'] = bool(present)
        if present:
            rec['lpr_all'] = raw['lpr_all'].value
            rec['lpr_all_score'] = float(raw['lpr_all'].confidence)
            rec['lpr_char_conf'] = [float(x) for x in raw['lpr_char_conf'].value]
            rec['lpr_steps'] = [int(x) for x in raw['lpr_steps'].value]
            rec['lpr_step_prob'] = [float(x) for x in raw['lpr_step_prob'].value]
        return rec

    def process_frame(self, buffer: Gst.Buffer, frame_meta: NvDsFrameMeta):
        if not frame_meta.get_tag(PROCESSED_TAG):
            return
        sid = frame_meta.source_id
        vf = frame_meta.video_frame
        src_w, src_h = int(vf.width), int(vf.height)
        sx, sy = src_w / self.proc_w, src_h / self.proc_h

        vehicles, plates = [], []
        for obj in frame_meta.objects:
            if obj.element_name == self.vehicle_element:
                vehicles.append(obj)
            elif obj.element_name == self.plate_element:
                plates.append(obj)
        report_result(sid, frame_meta.frame_num, len(vehicles), len(plates))

        fp = self._file(sid)
        loc = frame_meta.get_tag('location')
        src = os.path.basename(loc) if isinstance(loc, str) else None
        frame, pts = frame_meta.frame_num, frame_meta.pts
        fp.write(json.dumps({'t': 'f', 'frame': frame, 'pts': pts, 'src': src,
                             'src_w': src_w, 'src_h': src_h, 'nv': len(vehicles), 'np': len(plates)}) + '\n')

        parents = []
        plates_per_vehicle: Dict[int, int] = {}
        for p in plates:
            try:  # Savant 0.5.15 raises AttributeError when the tracker dropped the parent's meta
                parent = p.parent
            except AttributeError:
                parent = None
            if parent is not None:
                if parent.element_name != self.vehicle_element:
                    raise ValueError(f'plate uid {p.uid} has parent from {parent.element_name!r}, '
                                     f'expected {self.vehicle_element!r}')
                plates_per_vehicle[parent.uid] = plates_per_vehicle.get(parent.uid, 0) + 1
            parents.append(parent)

        for v in vehicles:
            fp.write(json.dumps({
                't': 'v', 'src': src, 'frame': frame, 'pts': pts, 'track': v.track_id, 'uid': v.uid,
                'label': v.label, 'conf': float(v.confidence), **_boxes(v, sx, sy, src_w, src_h),
                'n_plates_meta': plates_per_vehicle.get(v.uid, 0),
            }) + '\n')

        for p, parent in zip(plates, parents):
            rec = {'t': 'p', 'src': src, 'frame': frame, 'pts': pts, 'track': p.track_id, 'uid': p.uid,
                   'conf': float(p.confidence), **_boxes(p, sx, sy, src_w, src_h),
                   'veh_link': 'meta' if parent is not None else None}
            if parent is not None:
                pb = _boxes(parent, sx, sy, src_w, src_h)
                rec.update({'veh_track': parent.track_id, 'veh_uid': parent.uid,
                            'veh_conf': float(parent.confidence),
                            'veh_det_box': pb['det_box'], 'veh_trk_box': pb['trk_box']})
            rec.update(self._ocr(p))
            fp.write(json.dumps(rec) + '\n')

    def _close(self, source_id: str):
        fp = self._files.pop(source_id, None)
        if fp is None:
            return
        try:
            fp.flush()  # the measurements are safe on disk before anything else can fail
            fp.write(json.dumps({'t': 'eos', 'source_id': source_id, 'wall_end': time.time(),
                                 'jetson': jetson_state()}) + '\n')
        finally:
            fp.close()

    def on_source_eos(self, source_id: str):
        self._close(source_id)

    def on_stop(self) -> bool:
        for sid in list(self._files):
            self._close(sid)
        return super().on_stop()
