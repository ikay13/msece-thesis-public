# Third-party notices

The files in this repository are by James Isaac Alois Kay and are licensed under the MIT License (code and
configuration, `LICENSE`) or CC BY 4.0 (data, `LICENSE-DATA`), except for the files and parts listed below,
which keep their own licenses. `REUSE.toml` records the license of every path; the license texts are in
`LICENSES/`. This notices file itself is documentation by James Isaac Alois Kay (MIT); the copyright lines quoted
in it belong to the files and parts it lists.

## Files included

| File | Origin | License | Changes |
|---|---|---|---|
| `pipeline/samples/lpr_eff/tracker_sparse.yml` | NVIDIA DeepStream NvDCF performance configuration `config_tracker_NvDCF_perf.yml`, as shipped in Savant v0.5.15 `samples/assets/tracker/` (MD5 `0768ac0d105eca02dce62fa716ddc447`). Copyright (c) 2021 NVIDIA CORPORATION. | MIT (NVIDIA's notice kept in the file header) | Modified in 2026 by James Isaac Alois Kay: `probationAge` 2 -> 0, `earlyTerminationAge` 1 -> 30, `maxShadowTrackingAge` 51 -> 60; each changed line is marked in the file. Nothing else differs. |
| `pipeline/samples/lpr_eff/lprnet_converter.py` | Savant `samples/license_plate_recognition/lprnet_converter.py` (https://github.com/insight-platform/Savant). Copyright 2022 BWSoft Management, LLC. | Apache-2.0 | Unchanged (byte-identical to Savant's file). |
| `pipeline/samples/lpr_eff/dict_us.txt` | Savant `samples/license_plate_recognition/dict_us.txt`. Copyright 2022 BWSoft Management, LLC. | Apache-2.0 | Unchanged (byte-identical to Savant's file). |
| `pipeline/samples/lpr_eff/lprnet_converter_v2.py` | Derived from Savant `samples/license_plate_recognition/lprnet_converter.py`. Copyright 2022 BWSoft Management, LLC. | Apache-2.0 | Modified in 2026 by James Isaac Alois Kay. The module docstring lists the changes: blank steps no longer enter the plate score; per-character probabilities and the raw 24-step arrays are attached as internal attributes; the output layers are validated on every call; the gated reading stays in attribute `lpr`. |
| `pipeline/samples/lpr_eff/module_thesis.yml`, `module_eff.yml`, `module_eff_allveh.yml` | Derived from Savant v0.5.15 `samples/license_plate_recognition/module.yml`, through the batch module deployed on the Jetson. Copyright 2022 BWSoft Management, LLC. | Apache-2.0 | Modified in 2026 by James Isaac Alois Kay. Change statement (Apache-2.0 section 4(b)), against Savant's `module.yml`: module name `license_plate_recognition` replaced by `lpr_eff`, `lpr_eff_allveh` and `lpr_thesis`; no `draw_func` and no `output_frame` (no annotated video); an explicit ZeroMQ source block (`zeromq_source_bin`, with Savant's default settings) with an ingress frame filter, and a detection-scheduling stage, both from `frame_scheduler.py`; the detection thresholds and minimum box sizes of the deployed batch module (vehicles: confidence 0.5 instead of 0.6, boxes at least 64x64 px instead of 30x40 px; plates: confidence 0.6 instead of 0.1); COCO truck and bus added as further vehicle classes, labelled `Car` like Savant's COCO car (`module_eff_allveh.yml`, `module_thesis.yml`; no motorcycles); `module_eff.yml` keeps Savant's car-only selection; tracker configuration `tracker_sparse.yml`, selectable through `TRACKER_CFG`; the LPRNet output converter loaded from `samples/lpr_eff/` (`lprnet_converter.py`; in `module_thesis.yml`, `lprnet_converter_v2.py` with its internal attributes); telemetry stage `plate_telemetry.py` (`module_eff.yml`, `module_eff_allveh.yml`) or `plate_telemetry_v2.py` (`module_thesis.yml`) added. Each file header lists its changes against the previous variant. The three files are kept byte for byte as run, and the thesis cites the MD5 of `module_thesis.yml` (by its first 8 hex digits), so their headers are not edited. |
| `pipeline/compose/lpr-eff.yml` | Follows the layout of Savant's `samples/license_plate_recognition/docker-compose.l4t.yml`. Copyright 2022 BWSoft Management, LLC. | Apache-2.0 (conservative marking) | Written in 2026 by James Isaac Alois Kay: image names set through variables (defaults: the Savant 0.5.15 images, L4T builds for the module and the GStreamer adapters); the demo video-loop source replaced by the media-files source on a local folder (`EOS_ON_FILE_END`); the module file chosen through a variable (default `module_eff.yml`); local samples, telemetry and hit folders mounted into the module; the frame size, scheduler and telemetry settings passed as environment variables; no restart policy; the always-on RTSP sink removed; a JSON metadata sink and a video-file sink added under the `baseline` profile. |
| `pipeline/samples/lpr_eff/lpr_ctc.py` (function `legacy_sample_decode` only) | Reproduces the decode arithmetic of Savant's `lprnet_converter.py` for comparison tests. Copyright 2022 BWSoft Management, LLC. | Apache-2.0 for that function; the rest of the file is MIT | The function is a re-implementation of the sample's loop, written in 2026 by James Isaac Alois Kay. |
| `pipeline/tests/test_lpr_ctc.py` (function `_nvidia_port` only) | Line-by-line Python port of the decode loop of `nvinfer_custom_lpr_parser.cpp` in NVIDIA-AI-IOT/deepstream_lpr_app (https://github.com/NVIDIA-AI-IOT/deepstream_lpr_app). Copyright (c) 2020 NVIDIA CORPORATION. | MIT (notice below) | Ported to Python in 2026 by James Isaac Alois Kay as a reference for the decoder tests. |

Savant is distributed under the Apache License, Version 2.0
(https://github.com/insight-platform/Savant/blob/develop/LICENSE; full text in `LICENSES/Apache-2.0.txt`).
The Savant repository has no NOTICE file at its root, so there is no NOTICE text to carry over.

### NVIDIA deepstream_lpr_app license (applies to `_nvidia_port` in `pipeline/tests/test_lpr_ctc.py`)

```
MIT License

Copyright (c) 2020 NVIDIA CORPORATION. All rights reserved.

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

## Not included (downloaded or installed separately)

| Component | Where it comes from | License or terms |
|---|---|---|
| Savant 0.5.15 L4T container images (`ghcr.io/insight-platform/savant-deepstream-l4t`, `savant-adapters-gstreamer-l4t`; digests in `pipeline/models/models.lock.yml`) | GitHub Container Registry | Savant: Apache-2.0. The images also contain NVIDIA DeepStream 7.0, which is under NVIDIA's own license terms. |
| YOLOv8n ONNX (`yolov8n.onnx`, Savant package `yolov8n_000bcd6`), fetched by the module from Savant's model bucket | Ultralytics YOLOv8, exported by the Savant project | Ultralytics: AGPL-3.0 (https://github.com/ultralytics/ultralytics/blob/main/LICENSE). Ultralytics states that its YOLO models are under AGPL-3.0 unless an Enterprise license applies (https://www.ultralytics.com/license). This repository holds no Ultralytics code or weights; `pipeline/models/models.lock.yml` records only the file's name, size and hashes. |
| LPDNet (`LPDNet_usa_pruned_tao5.onnx`, NGC `pruned_v2.2`) and LPRNet (`us_lprnet_baseline18_deployable.etlt`, NGC `deployable_v1.0`) | NVIDIA NGC (https://catalog.ngc.nvidia.com/orgs/nvidia/teams/tao/models/lpdnet, https://catalog.ngc.nvidia.com/orgs/nvidia/teams/tao/models/lprnet) | The NGC model cards list the NVIDIA AI Enterprise EULA (https://www.nvidia.com/en-us/data-center/products/nvidia-ai-enterprise/eula/); use only with TAO Toolkit, DeepStream SDK or TensorRT; not for Critical Applications. Not redistributed here. |
| ChArUco calibration board (7x10 squares of 25.4 mm, 19 mm `DICT_4X4` markers, first ID 1) | calib.io pattern generator (https://calib.io/pages/camera-calibration-pattern-generator) | calib.io's terms: the generator and its outputs "can be used for internal development or educational use only". The board PDF is therefore not included. |
| MATLAB R2026b with the Computer Vision, Image Processing, Optimization, Point Cloud, and Statistics and Machine Learning Toolboxes | MathWorks | Proprietary. `calibration/matlab/calibrate_96.m` was generated by MATLAB's Camera Calibrator app; no MathWorks example code is included. |
| Python packages (`calibration/requirements.txt`, `analysis/requirements.txt`) | PyPI | Each package's own license. |

## Trademarks

Trademarks and logos that appear in the images remain the property of their owners and are not licensed by
CC BY 4.0 (section 2(b)(2)): for example the camera maker's overlay logos (VANTRUE, N4 PRO, PLATE PIX) in the
calibration photographs and field crops, the "www.calib.io" caption printed on the calibration board, and
lettering and liveries on vehicles. Product names used in the text (Savant, NVIDIA, DeepStream, Jetson,
YOLOv8, MATLAB) belong to their owners.
