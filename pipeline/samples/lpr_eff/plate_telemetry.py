"""Measurement-only telemetry for the LPR cascade (replaces logger_11 for thesis data).

Written and audited 2026-11-18 (CC-DESK e1aa642e) for Savant 0.5.15 / DeepStream 7.0.

What it records, per *processed* frame and per plate, as JSON lines in
``<out_dir>/<source_id>.jsonl``:
  - provenance: source file (frame tag ``location``), source_id, frame index, video PTS in ns
    (not wall-clock time), processing frame size and source frame size;
  - every plate box (LPDNet) in *source* pixels (scaled from the processing frame), its
    detector confidence and tracker id;
  - the parent vehicle (yolov8n) box, confidence and tracker id;
  - the LPRNet string and its converter score (a product over CTC steps, not a calibrated
    probability).

What it deliberately does NOT do (differences from logger_11):
  - no range/position maths in the pipeline. Distance is computed offline from these boxes
    with the calibrated equisolid model, so a calibration update never invalidates a run;
  - no hard-coded resolution (logger_11 assumed 3840x2160 for every input);
  - no network calls, BOLO side effects or frame copies to CPU on the pipeline thread.
"""

import json
import os
import time
from typing import Dict, Optional, TextIO

from savant.deepstream.meta.frame import NvDsFrameMeta
from savant.deepstream.pyfunc import NvDsPyFuncPlugin
from savant.gstreamer import Gst

from samples.lpr_eff.frame_scheduler import PROCESSED_TAG, report_result


def _box(bbox, sx: float, sy: float):
    """Axis-aligned box as [left, top, width, height] in source pixels."""
    return [
        round((bbox.xc - bbox.width / 2) * sx, 1),
        round((bbox.yc - bbox.height / 2) * sy, 1),
        round(bbox.width * sx, 1),
        round(bbox.height * sy, 1),
    ]


class PlateTelemetry(NvDsPyFuncPlugin):
    def __init__(
        self,
        out_dir: str = '/data/telemetry',
        vehicle_element: str = 'yolov8n',
        plate_element: str = 'LPDNet',
        ocr_element: str = 'LPRNet',
        ocr_attr: str = 'lpr',
        proc_width: int = 0,
        proc_height: int = 0,
        run_info: Optional[dict] = None,
        **kwargs,
    ):
        super().__init__(**kwargs)
        self.out_dir = out_dir
        self.vehicle_element = vehicle_element
        self.plate_element = plate_element
        self.ocr_element = ocr_element
        self.ocr_attr = ocr_attr
        self.proc_w = int(proc_width)
        self.proc_h = int(proc_height)
        self.run_info = dict(run_info or {})
        self._files: Dict[str, TextIO] = {}
        os.makedirs(self.out_dir, exist_ok=True)

    def _file(self, source_id: str) -> TextIO:
        fp = self._files.get(source_id)
        if fp is None:
            path = os.path.join(self.out_dir, f'{source_id}.jsonl')
            fp = open(path, 'a', buffering=1 << 16)
            header = {
                't': 'run', 'source_id': source_id, 'wall_start': time.time(),
                'proc_w': self.proc_w, 'proc_h': self.proc_h,
                'env': {k: os.environ.get(k) for k in (
                    'SCHED_MODE', 'PLATE_GAP', 'VEHICLE_GAP', 'IDLE_MAX_GAP', 'BACKOFF_FACTOR',
                    'KEYFRAMES_ONLY', 'FRAME_WIDTH', 'FRAME_HEIGHT', 'RUN_TAG')},
                **self.run_info,
            }
            fp.write(json.dumps(header) + '\n')
            self._files[source_id] = fp
        return fp

    def process_frame(self, buffer: Gst.Buffer, frame_meta: NvDsFrameMeta):
        if not frame_meta.get_tag(PROCESSED_TAG):
            return
        sid = frame_meta.source_id
        vf = frame_meta.video_frame
        src_w, src_h = int(vf.width), int(vf.height)
        proc_w = self.proc_w or src_w
        proc_h = self.proc_h or src_h
        sx, sy = src_w / proc_w, src_h / proc_h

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
        fp.write(json.dumps({
            't': 'f', 'frame': frame_meta.frame_num, 'pts': frame_meta.pts, 'src': src,
            'src_w': src_w, 'src_h': src_h, 'nv': len(vehicles), 'np': len(plates),
        }) + '\n')

        for p in plates:
            rec = {
                't': 'p', 'src': src, 'frame': frame_meta.frame_num, 'pts': frame_meta.pts,
                'track': p.track_id, 'conf': round(float(p.confidence), 4),
                'box': _box(p.bbox, sx, sy),
            }
            attr = p.get_attr_meta(self.ocr_element, self.ocr_attr)
            if attr is not None:
                rec['lpr'] = attr.value
                rec['lpr_score'] = round(float(attr.confidence), 4)
            try:  # Savant 0.5.15 raises AttributeError (no _parent) when the link was never set
                parent = p.parent
            except AttributeError:
                parent = None
            if parent is not None and parent.element_name == self.vehicle_element:
                rec['veh_track'] = parent.track_id
                rec['veh_conf'] = round(float(parent.confidence), 4)
                rec['veh_box'] = _box(parent.bbox, sx, sy)
            fp.write(json.dumps(rec) + '\n')

    def _close(self, source_id: str):
        fp = self._files.pop(source_id, None)
        if fp is not None:
            fp.write(json.dumps({'t': 'eos', 'source_id': source_id, 'wall_end': time.time()}) + '\n')
            fp.close()

    def on_source_eos(self, source_id: str):
        self._close(source_id)

    def on_stop(self) -> bool:
        for sid in list(self._files):
            self._close(sid)
        return super().on_stop()
