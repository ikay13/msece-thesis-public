"""Frame scheduling for the vehicle -> plate -> OCR cascade on Jetson Orin Nano.

Written and audited 2026-11-18 (CC-DESK e1aa642e) for Savant 0.5.15 / DeepStream 7.0.

Why: running all three networks on every decoded frame spends most of the Orin's time on
frames that add nothing (empty road, the same plate 30 times a second). The schedule below
trades frames, not resolution (YLLO, Pradeep et al. 2021, Fig. 19: ALPR accuracy collapses
when frames are downscaled, while frame cuts cost little).

Two independent mechanisms:

1. ``EnvIngressFilter`` (``pipeline.source.ingress_frame_filter``): with KEYFRAMES_ONLY=1 it
   drops every non-keyframe *before decode*. Vantrue N4 Pro / N5 files are HEVC with no
   B-frames and a keyframe every 0.5 s (GOP 15 at 30 fps), so this keeps 2 I-frames/s and
   skips decode, colour conversion and inference for 14 of every 15 frames. 2 fps is the
   rate PlatePatrol (CMU 2025, Eq. 1) derived for "see each legible vehicle at least twice".

2. ``DetectionScheduler`` (pyfunc placed before the first detector): decides per decoded
   frame whether the detector cascade runs. A skipped frame keeps flowing (the tracker still
   sees it) but its primary "frame" object is removed, so every ``nvinfer@detector`` /
   ``nvinfer@classifier`` element has nothing to infer on (Savant's conditional-processing
   pattern, samples/conditional_video_processing).
   Modes (SCHED_MODE):
     all      every frame (reference run)
     stride   every ``plate_gap``-th frame, evenly spaced (YLLO's equally-spaced drop rule)
     backoff  PlateGuard (Nutt et al. 2021) detect-then-track with exponential back-off:
              plate seen in the last processed frame  -> next gap = plate_gap
              vehicle but no plate                     -> next gap = vehicle_gap
              nothing                                  -> gap *= factor, capped at idle_max_gap
              PlateGuard used x3 with a 30-frame cap (5.8x faster at equal accuracy).
   The decision uses the result of the most recent processed frame, reported back by
   ``plate_telemetry.PlateTelemetry`` through ``report_result`` (same Python process).
"""

import os
import threading
from typing import Dict, Optional

from savant.base.frame_filter import BaseFrameFilter
from savant.deepstream.meta.frame import NvDsFrameMeta
from savant.deepstream.pyfunc import NvDsPyFuncPlugin
from savant.gstreamer import Gst

PROCESSED_TAG = 'lpr_processed'

# Feedback from the end of the pipeline: source_id -> (frame_num, n_vehicles, n_plates)
_RESULTS: Dict[str, tuple] = {}
_RESULTS_LOCK = threading.Lock()


def report_result(source_id: str, frame_num: int, n_vehicles: int, n_plates: int):
    """Called by PlateTelemetry for every processed frame."""
    with _RESULTS_LOCK:
        _RESULTS[source_id] = (frame_num, n_vehicles, n_plates)


def last_result(source_id: str) -> Optional[tuple]:
    with _RESULTS_LOCK:
        return _RESULTS.get(source_id)


class EnvIngressFilter(BaseFrameFilter):
    """Default Savant ingress behaviour, plus keyframe-only mode when KEYFRAMES_ONLY=1."""

    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self.keyframes_only = os.environ.get('KEYFRAMES_ONLY', '0').lower() in ('1', 'true', 'yes')

    def __call__(self, video_frame) -> bool:
        if video_frame.content.is_none():
            return False
        if self.keyframes_only:
            return bool(video_frame.keyframe)
        return True


class DetectionScheduler(NvDsPyFuncPlugin):
    """Decides which decoded frames run the detector cascade (see module docstring)."""

    def __init__(
        self,
        mode: str = 'all',
        plate_gap: int = 3,
        vehicle_gap: int = 6,
        idle_max_gap: int = 15,
        factor: int = 3,
        **kwargs,
    ):
        super().__init__(**kwargs)
        self.mode = str(mode).lower()
        if self.mode not in ('all', 'stride', 'backoff'):
            raise ValueError(f'SCHED_MODE must be all|stride|backoff, got {mode!r}')
        self.plate_gap = max(1, int(plate_gap))
        self.vehicle_gap = max(1, int(vehicle_gap))
        self.idle_max_gap = max(1, int(idle_max_gap))
        self.factor = max(1, int(factor))
        self._next: Dict[str, int] = {}
        self._gap: Dict[str, int] = {}
        self._seen = {}  # source_id -> [decoded frames, processed frames]

    def _next_gap(self, source_id: str) -> int:
        if self.mode == 'stride':
            return self.plate_gap
        res = last_result(source_id)
        gap = self._gap.get(source_id, self.plate_gap)
        if res is not None and res[2] > 0:
            gap = self.plate_gap
        elif res is not None and res[1] > 0:
            gap = self.vehicle_gap
        else:
            gap = min(max(gap, self.vehicle_gap) * self.factor, self.idle_max_gap)
        self._gap[source_id] = gap
        return gap

    def process_frame(self, buffer: Gst.Buffer, frame_meta: NvDsFrameMeta):
        sid = frame_meta.source_id
        n = frame_meta.frame_num
        counts = self._seen.setdefault(sid, [0, 0])
        counts[0] += 1

        if self.mode == 'all':
            run = True
        else:
            nxt = self._next.get(sid)
            run = nxt is None or n >= nxt
            if run:
                self._next[sid] = n + self._next_gap(sid)

        frame_meta.set_tag(PROCESSED_TAG, run)
        if run:
            counts[1] += 1
            return
        for obj_meta in frame_meta.objects:
            if obj_meta.is_primary:
                frame_meta.remove_obj_meta(obj_meta)
                break

    def on_source_eos(self, source_id: str):
        decoded, processed = self._seen.pop(source_id, [0, 0])
        self._next.pop(source_id, None)
        self._gap.pop(source_id, None)
        self.logger.info(
            'Scheduler[%s] source %s: %d decoded frames, %d ran the detector cascade',
            self.mode, source_id, decoded, processed,
        )
