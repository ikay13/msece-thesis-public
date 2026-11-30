# Pipeline: Savant module, run scripts and run records

This folder holds the Savant module that produced the telemetry analyzed in the thesis (every read in
`data/field-4k-2026-10/` and the validation runs), the scripts that ran it on the
Jetson Orin Nano, and the records of those runs. It backs Appendix "Pipeline Configuration" (`app:pipeline`) and the
throughput, power and schedule figures listed under [Thesis items](#thesis-items). It holds no model weights and no
video recordings.

## Contents

| Path | Content |
|---|---|
| `samples/lpr_eff/` | the thesis module `module_thesis.yml`; its stages `frame_scheduler.py`, `lprnet_converter_v2.py`, `lpr_ctc.py`, `plate_telemetry_v2.py`; the NvDCF configuration `tracker_sparse.yml`; the dictionary `dict_us.txt`; the earlier variants of the efficiency matrix (`module_eff.yml`, `module_eff_allveh.yml`, `plate_telemetry.py`, `lprnet_converter.py`). 11 files. |
| `compose/lpr-eff.yml` | docker compose file: the module and Savant's media-file source adapter |
| `models/models.lock.yml` | name, size, MD5 and SHA-256 of the three model files, their download sources and terms |
| `scripts/run_thesis.sh` | runner of the native 3840x2160 runs of 2026-11-23 (MD5 `29df30e4...`) |
| `scripts/history/run_thesis_2026-11-18.sh` | runner of the validation runs of 2026-11-18 (MD5 `344e30d4...`). It lacks the `PROC_SIZE` option (with its checks and its entry in `env` of `provenance.json`), the `native_w`/`native_h` fields of `run.json` and an integer check of W and H; one log line differs. |
| `scripts/bench/` | efficiency matrix of 2026-11-18: `bench_matrix2.sh`, `run_one.sh`, `summarize.py`, `eval_tracks.py` |
| `runs-2026-11-18/thesis3-1080/`, `thesis3-2160/`, `thesis3-folder3/` | `run.json` and `provenance.json` of the three validation runs |
| `runs-2026-11-18/matrix/` | `summary.json` and `eval_tracks.json` of the efficiency matrix, and `run.json` of its two annotated-video runs (`1080-baseline`, `2160-baseline`) |
| `runs-2026-11-23/` | wrappers of the native 3840x2160 runs, `make_batches_1123.sh` with `batches_1123.tsv`, the merge and check scripts, and `provenance/` with the provenance of all 11 runs |
| `tests/test_lpr_ctc.py` | tests of the CTC decoder (9 tests) |
| `.gitignore` | keeps `cache/` (models, TensorRT engines) and new run outputs out of git |

## Hardware and software

- Jetson Orin Nano Engineering Reference Developer Kit Super, 8 GB. Ubuntu 22.04.5 LTS, JetPack 6.2.1, L4T R36.4.4.
  Every telemetry `run` record holds `software.nv_tegra_release` =
  `# R36 (release), REVISION: 4.4, GCID: 41062509, BOARD: generic, EABI: aarch64, DATE: Mon Jun 16 16:07:13 UTC 2025`
  (`data/field-4k-2026-10/telemetry/clip.jsonl.gz`).
- Power mode and clocks: `sudo nvpmodel -m 2` (MAXN_SUPER), then `sudo jetson_clocks`. Every provenance file records
  the state before and after its run: `nvpmodel=NV Power Mode: MAXN_SUPER 2`, all six CPU cores at
  cur = min = max = 1728000 kHz, and the GPU (`devfreq gpu`) at cur = min = max = 1020000000 Hz.
- Docker with the NVIDIA container runtime, docker compose v2. The runner also needs `ffprobe`, `file`, `tegrastats`,
  `nvpmodel`, `sha256sum` and Python 3 on the host.
- Savant 0.5.15 images for Jetson. Every provenance file records them (`images`):

| Role | Tag in `compose/lpr-eff.yml` | Repository digest | Image ID |
|---|---|---|---|
| module | `ghcr.io/insight-platform/savant-deepstream-l4t:0.5.15-7.0` | `sha256:a8541290e085782c94f6b83ae0f1f5b2709c6f6f6ffc459bbd256d553d3b6f77` | `sha256:32178dc12e9b237c71ad28fc760524f936a3f8977250b93f9f19aa196e80635f` |
| source adapter | `ghcr.io/insight-platform/savant-adapters-gstreamer-l4t:0.5.15` | `sha256:9e88140d4e89e4d68d8ed522a86bef0b52156de82fcdcd3483fa05c9ee7d6422` | `sha256:3ae4f748aedc9270d3f1d822e43e8be9699691c4f0de00c488aed566116179a8` |

The compose file pulls by tag. To get the recorded images, pull each by digest and tag it, for example
`docker pull ghcr.io/insight-platform/savant-deepstream-l4t@sha256:a8541290e085782c94f6b83ae0f1f5b2709c6f6f6ffc459bbd256d553d3b6f77`
and `docker tag` that reference as `ghcr.io/insight-platform/savant-deepstream-l4t:0.5.15-7.0`. The telemetry `run`
records report Savant 0.5.15, savant-rs 1.10.1, DeepStream 7.0.0, CUDA 12.2.12 and cuDNN 8.9.4.25 inside the module
image.

## Models

`models/models.lock.yml` lists the three model files as loaded on the Jetson (name, size, MD5, SHA-256), the Savant
package each came from and its upstream source. The weights are not in this repository.

- As in the runs: on its first start the module downloads the three packages from Savant's public model bucket
  (`s3://savant-data/models/...`, endpoint `eu-central-1.linodeobjects.com`), checks each against its `.md5` file
  (`checksum_url` in `module_thesis.yml`) and unpacks it under `$EFF_ROOT/cache/models/license_plate_recognition/`.
- Upstream: LPDNet `nvidia/tao/lpdnet:pruned_v2.2` and LPRNet `nvidia/tao/lprnet:deployable_v1.0` on NVIDIA NGC
  (guest download allowed); YOLOv8n from Ultralytics. The NGC file list of LPDNet `pruned_v2.2` gives the SHA-256 of
  the file used; `pruned_v2.2.1` and `pruned_v2.3.1` list the same file. NGC gives no SHA-256 for LPRNet
  `deployable_v1.0`; the file used matches its listed size, 57,687,957 B. A new ONNX export of YOLOv8n is not
  expected to be byte-identical to the file in the Savant package.
- Terms: the YOLOv8n weights are under AGPL-3.0 (Ultralytics). LPDNet and LPRNet are under NVIDIA's terms on their NGC
  model cards (licensing: NVIDIA AI Enterprise EULA; use only with TAO Toolkit or its predecessor TLT, DeepStream SDK
  or TensorRT).
- Check after the first start:
  `md5sum $EFF_ROOT/cache/models/license_plate_recognition/{yolov8n/yolov8n.onnx,LPDNet/LPDNet_usa_pruned_tao5.onnx,LPRNet/us_lprnet_baseline18_deployable.etlt}`
  gives the MD5 values of `models.lock.yml`. Each telemetry `run` record lists the same values under `models`.
- The module builds the TensorRT engines (`*.engine`) on the device at its first start. They are not portable.

## Set-up on the Jetson

The scripts expect the layout of the runs: `EFF_ROOT=$HOME/lpr-efficient` holds the content of this folder, and the
clips sit under `VIDEO_ROOT`. The wrappers in `runs-2026-11-23/` and `bench_matrix2.sh` call
`$HOME/lpr-efficient/scripts/...` by that path. From the root of a clone:

```sh
cp -a pipeline ~/lpr-efficient                                  # ~/lpr-efficient must not exist yet
cp ~/lpr-efficient/scripts/bench/* ~/lpr-efficient/scripts/     # only for the efficiency matrix
chmod +x ~/lpr-efficient/scripts/*.sh ~/lpr-efficient/scripts/*/*.sh ~/lpr-efficient/runs-2026-11-23/*.sh
```

The commands below and the wrappers call the scripts by their path, so the scripts must be executable; the `chmod`
line restores the execute bits when a copy has lost them (for example a copy from a zip archive).

`run_thesis.sh` records the MD5 of `samples/lpr_eff/*.py`, `*.yml` and `*.txt`, of itself and of
`compose/lpr-eff.yml` (`code_md5`, 13 lines). From this copy it records the same 13 values as the runs of
2026-11-23. With `scripts/history/run_thesis_2026-11-18.sh` copied over `scripts/run_thesis.sh`, it records the same
13 values as the runs of 2026-11-18. In both cases the order of `module_eff.yml` and `module_eff_allveh.yml` depends
on the locale (see [Hash-locked files](#hash-locked-files)).

## Thesis items

Checked on 2026-11-29 against the thesis text of that date, and again on 2026-11-30 against the print copy of that
date.

| Thesis item | File or command | Expected output | Checked how |
|---|---|---|---|
| Module and tracker MD5 in Appendix `app:pipeline` and Table "Stages and key parameters of the thesis pipeline" (`tab:results-app-pipeline`), which the thesis cites by their first 8 hex digits (`1b11af26...`, `5dea252c...`) | `md5sum pipeline/samples/lpr_eff/module_thesis.yml pipeline/samples/lpr_eff/tracker_sparse.yml` | `1b11af2643a4923d7cef0f2c97849801`, `5dea252cfb2c4a7b8e626c4c79ba46a3` | run on this folder; the same full values are in `code_md5` of all 14 provenance files here |
| Tracker changes in `tab:results-app-pipeline`: probationAge 0 (was 2), earlyTerminationAge 30 (was 1), maxShadowTrackingAge 60 (was 51) | `diff <Savant v0.5.15>/samples/assets/tracker/config_tracker_NvDCF_perf.yml pipeline/samples/lpr_eff/tracker_sparse.yml` | exactly these 3 lines differ | run against the v0.5.15 file (MD5 `0768ac0d105eca02dce62fa716ddc447`) |
| Greedy CTC decode and read score, Eq. `eq:sys-lprscore` | `python -m pytest pipeline/tests` from the repository root (numpy, pytest) | `9 passed` | run with Python 3.14.10, numpy 2.5.5, pytest 9.2.0; no Jetson needed |
| Validation runs, Table "Validation runs of the thesis pipeline" (`tab:results-app-runs`), and the metadata-only rows of Table "Measured throughput and module power" (`tab:intro-orin-runs`) | `runs-2026-11-18/thesis3-1080/run.json`, `thesis3-2160/run.json` | 1800 frames, 13.32 s, 135.2 fps, 16.97 W, 226.0 J, GPU 62.5 %, RAM 5515 MB; 9000 frames, 124.68 s, 72.2 fps, 16.79 W, 2093.2 J, GPU 59.4 %, RAM 5708 MB | compared field by field with both tables |
| Throughput and power rows of Table "Hardware and software configuration of the thesis runs" (`tab:sys-config`): 135 / 126 / 72 fps, 17.0 / 18.8 / 16.8 W | `run.json` of the three validation runs | 135.2, 126.3 and 72.2 fps; 16.97, 18.78 and 16.79 W | as above |
| Note of `tab:results-app-runs`: MAXN_SUPER, CPU at 1728 MHz, GPU at 1020 MHz, 3402 and 3449 MB in use before the two runs | `state_before` in `runs-2026-11-18/thesis3-1080/provenance.json` and `thesis3-2160/provenance.json` | `nvpmodel=NV Power Mode: MAXN_SUPER 2`; `cpu0` to `cpu5` at `cur=1728000`; `devfreq gpu cur=1020000000`; `free Mem: 7619 3402` and `7619 3449` | read |
| Clip SHA-256 `c36cc20a` and `5d28a6d5` in `tab:results-app-runs` | `inputs[0].sha256` in the same two files | `c36cc20a3b3959619a53bcec0c585457f7dbdbf691a1bc184023654e34031619`, `5d28a6d5ec217b82895730d5daea5dd9851d4a91436f255b8d9597308ab69393` | read |
| Annotated-video rows of `tab:intro-orin-runs`: 46.6 s, 38.7 fps, 1.29x, 14.0 W, 654 J, 363 mJ/frame; 539 s, 16.7 fps, 0.56x, 14.5 W, 7802 J, 867 mJ/frame | `runs-2026-11-18/matrix/1080-baseline/run.json`, `2160-baseline/run.json`, `summary.json` | `processing_s` 46.56, `mean_power_W` 14.05, `energy_J` 654.1; 539.35, 14.47, 7801.9 | recomputed, see note 1 |
| Sparse schedules in Section "Pipeline Synchronization & Latency" (`sec:sync`): "kept all, or all but one, of the long, close plate tracks but lost 40--80% of all plate tracks" | `runs-2026-11-18/matrix/eval_tracks.json` | rows `1440` and `2160`, variants `eff-stride3`, `eff-stride6`, `eff-backoff`, `eff-keyframes`: `track_recall_all` 0.60, 0.44, 0.25, 0.25 and 0.53, 0.33, 0.21, 0.20 (40 % to 80 % lost); `track_recall_solid` 1.0 except 0.94 (16 of 17) for `2160` `eff-keyframes` | recomputed, see note 2 |
| One module and one pair of images for every run with provenance | `images` and `code_md5` of the 14 provenance files | 1 set of 2 image digests; 1 set of 12 MD5 values besides the runner, which is `344e30d4...` (2026-11-18) or `29df30e4...` (2026-11-23) | compared across the 14 files |
| Native 3840x2160 processing at 73.9 to 82.2 fps (2.5 to 2.7 times real time) in the seven runs, of at most eight recordings each, that together processed the 41 field recordings (Introduction, `ch:intro`, and Section "Problem Statement & Objectives", `sec:problem`) | `data/field-4k-2026-10/telemetry/run_eval4k-native-1123-{b1,b2,b3,b4,last2,v1,v2}.json` | `fps` 78.1, 73.9, 76.4, 76.2, 79.9, 82.2, 76.0 (`clips` 8, 8, 8, 5, 2, 3, 7: 41 in all); `fps` / 30 = 2.46 to 2.74 | read |
| 41 clips, 153,675 frames, 20,667,432,960 B, and the batches of the native 3840x2160 runs | `runs-2026-11-23/batches_1123.tsv` | 88 rows: 41 in `4k_testing`; 2, 8, 8, 8, 5, 4, 3, 7, 1 and 1 in the ten batch folders | built from the 11 provenance files; 0 differences against the run folders on the Jetson (size, mtime, hard-link inode, link count), their checksum list and `data/field-4k-2026-10/videos.sha256` |
| Final telemetry of the native 3840x2160 runs and its checks (`data/field-4k-2026-10/telemetry/MERGE.json`, `CHECKS_clips_1-10.json`, `CHECKS_clips_2-3_alone.json`) | `runs-2026-11-23/merge_runs_v2.py`, `verify_clips_1_10.py`, `verify_clips_2_3_alone.py` | SHA-256 of each script = its `script_sha256` | hashed; the scripts were not re-run |

Note 1. The two annotated-video runs record no frame count. Their clips are the clips of `thesis3-1080` and
`thesis3-2160`, with 1800 and 9000 frames (`inputs[0].nb_frames`). From the records: 1800 / 46.56 s = 38.66 fps
(`summary.json` `src_fps` 38.7); 60 s / 46.56 s = 1.29; 654.1 J / 46.56 s = 14.05 W; 654.1 J / 1800 = 363 mJ;
9000 / 539.35 s = 16.69 fps; 300 s / 539.35 s = 0.56; 7801.9 J / 539.35 s = 14.47 W; 7801.9 J / 9000 = 867 mJ.
The thesis prints these values rounded, among them 38.7 fps and 7802 J (the `energy_J` 7801.9 J that `run_one.sh`
records, the unrounded mean power multiplied by the processing time). The `J` column of `summary.json` gives 7804 J
for the 3840x2160 run instead, because `summarize.py` computes it from the mean power rounded to 14.47 W
(14.47 W x 539.35 s = 7804.4 J).
These two runs used the deployed batch module, which is not in this repository
(see [Not reproducible from this repository](#not-reproducible-from-this-repository)).

Note 2. `eval_tracks.py` links each plate track of a sparse run to a track of the every-frame run (`eff-all`) by box
overlap (IoU >= 0.3). A track of the every-frame run is solid if it has at least 15 sightings and its largest
plate box is at least 20 px tall. The matrix also ran a 1920x1080 clip with 2 plate tracks; every schedule kept both
(`track_recall_all` 1.0).

## Run records

- `runs-2026-11-18/<label>/`: `run.json` and `provenance.json`, written by `scripts/history/run_thesis_2026-11-18.sh`.
- `runs-2026-11-18/matrix/`: `<res>-baseline/run.json` written by `scripts/bench/run_one.sh`, `summary.json` by
  `summarize.py` (it includes the consensus read strings of every run) and `eval_tracks.json` by `eval_tracks.py`.
  The consensus strings in `summary.json` are kept as recorded; those of the 3840x2160 runs include the plates of the
  three staged test vehicles of the hotlist test (vehicles lent by their owners), which the thesis prints in full.
- `runs-2026-11-23/provenance/provenance_<run>.json`: written by `scripts/run_thesis.sh`, one per run (11).
  `provenance_eval4k-native-1123.json` is also the `provenance.json` of the final set.

The files are copies with these changes, made by a script and checked afterwards:

- `state_before` and `state_after`: the process list (`ps ...`), the container list (`container ...`) and
  `uptime=...` are removed. Date, power mode, CPU and devfreq clocks, thermal zones and `free -m` (RAM, swap) stay.
- Paths in the home folder of the Jetson start with `$HOME` instead of the folder itself (in `args`, `video_root`,
  `run_dir` and `code_md5`).
- Paths through the camera folders, whose names derive from the cameras' Wi-Fi network names, are cut to the clip file
  name: `input`, `inputs[].path` and `status.per_clip[].clip` of `thesis3-1080` and `thesis3-2160`; `input` of the
  matrix records (21 in `summary.json`, 1 in each baseline `run.json`).
- Nothing else changes. Each file was parsed and written again with `json.dump(..., indent=1)`, which gives back the
  original bytes of every file when nothing is removed. `eval_tracks.json` and `thesis3-folder3/run.json` needed no
  change and are byte-identical to the originals.
- Apart from the path edits above, `inputs` (clip name, frames, size, mtime, SHA-256), `env`, `status`, `images`
  and the hashes in `code_md5` are as recorded.
  `merge_runs_v2.py` and the check scripts read `inputs` from `provenance.json`.

The L4T release is not part of `provenance.json`; the telemetry `run` records carry it (see
[Hardware and software](#hardware-and-software)).

## Re-running

The recordings are not in this repository. The 41 field recordings are listed in `data/field-4k-2026-10/videos.sha256`
and `runs-2026-11-23/batches_1123.tsv`; the validation and matrix clips in `inputs[].sha256` of the provenance files.
The commands assume the [set-up](#set-up-on-the-jetson) above. `run_thesis.sh` never overwrites a run folder.

### Validation runs of 2026-11-18

```sh
cp ~/lpr-efficient/scripts/history/run_thesis_2026-11-18.sh ~/lpr-efficient/scripts/run_thesis.sh
chmod +x ~/lpr-efficient/scripts/run_thesis.sh
md5sum ~/lpr-efficient/scripts/run_thesis.sh      # 344e30d44fe90c15b8c4300417001c9f, the 2026-11-18 runner
R=~/lpr-efficient/scripts/run_thesis.sh
$R thesis3-1080    20251103_152221_00611_N_A.MP4 1920 1080 VIDEO_ROOT=<folder with the clip>
$R thesis3-2160    20241125_113610_3097_N_A.MP4  3840 2160 VIDEO_ROOT=<folder with the clip>
$R thesis3-folder3 thesis-folder                 1920 1080 VIDEO_ROOT=<parent of thesis-folder>
```

The first line replaces the 2026-11-23 runner in `~/lpr-efficient/scripts/`; the block of the native runs below puts
it back first. `thesis-folder` holds clips 00611, 00612 and 00613 (SHA-256 `c36cc20a...`, `f58fd8f9...`,
`04645f5c...`). The run processed them in mtime order, 00613, 00612, 00611; set the recorded mtimes first
(`touch -m -d @<mtime>`, values in `inputs[].mtime` of `thesis3-folder3/provenance.json`). The results go to
`~/lpr-efficient/results/<label>/`.

### Native 3840x2160 runs of 2026-11-23

```sh
cp pipeline/scripts/run_thesis.sh ~/lpr-efficient/scripts/run_thesis.sh   # from the root of the clone
chmod +x ~/lpr-efficient/scripts/run_thesis.sh
md5sum ~/lpr-efficient/scripts/run_thesis.sh      # 29df30e4bd24cc5d5f9b7bc16c4917ef, the 2026-11-23 runner
ROOT=$HOME/thesis-videos-1123                 # default THESIS_RUN_ROOT of the wrappers
mkdir -p "$ROOT/inputs/4k_testing" "$ROOT/logs"
# copy or hard-link the 41 recordings into $ROOT/inputs/4k_testing/ as regular files, then
~/lpr-efficient/runs-2026-11-23/make_batches_1123.sh "$ROOT"
R=~/lpr-efficient/scripts/run_thesis.sh
A="VIDEO_ROOT=$ROOT/inputs RESULTS_ROOT=$ROOT/results"
$R eval4k-native-1123       4k_testing       3840 2160 $A
$R eval4k-native-1123-last2 4k_testing_last2 3840 2160 $A
THESIS_RUN_ROOT=$ROOT ~/lpr-efficient/runs-2026-11-23/run_batches_1123.sh   # b1 to b4
$R eval4k-native-1123-check 4k_testing_check 3840 2160 $A
THESIS_RUN_ROOT=$ROOT ~/lpr-efficient/runs-2026-11-23/run_verify_1123.sh    # v1, v2
THESIS_RUN_ROOT=$ROOT ~/lpr-efficient/runs-2026-11-23/run_verify2_1123.sh   # v3, v4
```

- The first three lines put the 2026-11-23 runner back in place, in case the validation runs above replaced it; the
  wrappers call it by its path.
- The order of the run commands is the order in which the runs started (`date_utc` in `state_before`). The main run,
  `last2` and `check` had no wrapper; their arguments are those recorded in `args` of their provenance.
- `make_batches_1123.sh` checks the size and SHA-256 of the 41 recordings (`CHECK_SHA256=0` skips hashing the
  20.7 GB), sets their mtimes from `batches_1123.tsv`, and hard-links them into `4k_testing_last2`, `_b1` to `_b4`,
  `_check`, `_v1` and `_v2`. It then checks that every folder holds exactly its clips in the recorded order. It never
  deletes, moves or overwrites a file. `run_verify2_1123.sh` makes `4k_testing_v3` and `_v4` itself and skips a batch
  whose folder exists.
- The mtimes fix the order: Savant's media-file source (`SORT_BY_TIME=True` in `compose/lpr-eff.yml`) and
  `run_thesis.sh` process the clips of a folder in mtime order, and `merge_runs_v2.py` takes clips 1 to 12 of the
  main run in that order.
- `batches_1123.tsv` columns: `batch` (input folder under `inputs/`), `run` (run label), `order` (position in the
  run, from `inputs` of its provenance), `clip`, `bytes`, `mtime` (Unix seconds), `sha256`.
- The last line of `run_batches_1123.sh` writes to `~/thesis-videos-1123/logs/` for any `THESIS_RUN_ROOT`; keep the
  default root or create that folder.
- The three wrappers are edited copies of the scripts that ran: the run root is
  `${THESIS_RUN_ROOT:-$HOME/thesis-videos-1123}` instead of a fixed home path, and two comments are shortened. The
  commands they run are unchanged.

Merge and checks (Python 3, standard library only): copy the 11 result folders to one parent folder, set `BASE` to
that folder in copies of `merge_runs_v2.py` and `verify_clips_1_10.py` (the copy of `verify_clips_2_3_alone.py`
imports `BASE` from the copy of `verify_clips_1_10.py`), then run `merge_runs_v2.py`, `verify_clips_1_10.py` and
`verify_clips_2_3_alone.py`. The scripts compare detections, not bytes: per frame the vehicle and plate counts, every
vehicle box with its confidence, and every plate box with its confidence, read and score. They stop on any
difference. A new run writes new wall-clock times into the telemetry, so the merged `clip.jsonl` will not have the
recorded SHA-256 `655d88eb477618e5abb9189591524922088c8213ac80fc9b41b6531b3f7a15fa`.

Limits:

- From clip 14 (00345) on, the main run lost vehicle detections, and from clip 16 (00347) on plate detections, while
  its log showed no error until clip 40; only its clips 1 to 12 enter the final set (`merge_runs_v2.py`; its
  docstring gives the onset as clip 13, which `data/field-4k-2026-10/telemetry/MERGE_NOTE.md` corrects). The merge
  stops if clip 11 (00342) or 12 (00343) of a new main run differs from the fresh runs `b4` and `b1`.
- `data/field-4k-2026-10/telemetry/CHECKS.json` came from a call of `merge_runs_v2.signature()` that was not saved as
  a script.
- Identical detections were shown on the same device with the same images and models (`CHECKS*.json`). TensorRT
  engines built on another device can give other detections.

### Efficiency matrix of 2026-11-18

```sh
export CAM_N4=<folder of the N4 Pro clips under the video root> CAM_N5=<folder of the N5 clips>
~/lpr-efficient/scripts/bench_matrix2.sh                         # writes ~/lpr-efficient/results2/
python3 ~/lpr-efficient/scripts/eval_tracks.py ~/lpr-efficient/results2
```

- The video root is fixed in the script: `$HOME/Savant/data/downloads_for_lpr/videos`. Clips:
  `$CAM_N4/Front-Forward/1920x1080p/0-1min/20251103_152221_00611_N_A.MP4`,
  `$CAM_N5/Front-Forward/2560x1440p/0-1min/20250624_183554_00871_P_A.MP4`, and the 3840x2160 clip with the most plate
  records in a keyframe scan of `$CAM_N4/Front-Forward/3840x2160p/*/*.MP4`. In the recorded matrix that clip was
  `20241125_113610_3097_N_A.MP4`, the clip of `thesis3-2160`.
- The `baseline` variant needs the deployed batch module (`license_plate_recognition/module_batch_1080p.yml`), which
  is not published.
- Changes from the scripts that ran. `bench_matrix2.sh`: lines 3 and 4 (comment) and 6 and 7 (checks that `CAM_N4`
  and `CAM_N5` are set) are new; in lines 13, 20 and 21 the two camera folder names, which derive from the cameras'
  Wi-Fi network names, are replaced by `$CAM_N4` and `$CAM_N5`. Without the four new lines and with the recorded
  names put back, the file equals the script that ran, byte for byte (checked). `run_one.sh`, `summarize.py` and
  `eval_tracks.py` are unchanged (MD5 `4a1576562ab2653d2bc35a3a8ebb6336`, `05e911deb7d250c38431195b9fd159ae`,
  `0faaa8e62ae203a1b3529676b11cd505`).
- Versions. File times on the Jetson place the matrix on 2026-11-18 between the first scan run (its `run.json` was
  written at 13:37 UTC) and `summary.json` (14:13 UTC). `bench_matrix2.sh`, `module_eff.yml`, `tracker_sparse.yml`,
  `frame_scheduler.py`, `lprnet_converter.py`, `dict_us.txt` and `compose/lpr-eff.yml` were last changed at or before
  13:24 UTC. `summarize.py` (14:09 UTC) and `eval_tracks.py` (14:14 UTC) were last changed before they wrote their
  outputs (14:13 and 14:14 UTC). `plate_telemetry.py` (14:23 UTC), `run_one.sh` (14:29 UTC) and
  `module_eff_allveh.yml` (14:47 UTC) were changed after the matrix; the versions that ran were not kept, and
  `run_one.sh` records no code hashes. A new matrix run uses the later versions of these three files.

## Hash-locked files

The files below are byte-identical to the files that ran, because their hashes are recorded in the thesis (by the
first 8 hex digits), in `code_md5` of the provenance files, or in the merge and check records. Editing any byte would
break that record, so their comments stay as written, including text that the new documents of this repository leave
out:

- internal development tags in the headers of `compose/lpr-eff.yml`, of eight of the eleven files in
  `samples/lpr_eff/` (all but `tracker_sparse.yml`, `lprnet_converter.py` and `dict_us.txt`), of
  `scripts/run_thesis.sh`, of `scripts/history/run_thesis_2026-11-18.sh` (lines 2 and 3, the same tags as in
  `scripts/run_thesis.sh`) and of `runs-2026-11-23/merge_runs_v2.py`;
- an internal review id in the docstring of `runs-2026-11-23/verify_clips_2_3_alone.py` (line 2);
- decision notes with a first name in `module_eff_allveh.yml`, `module_thesis.yml` and `verify_clips_1_10.py`;
- in `module_thesis.yml` (copied from `module_eff_allveh.yml`), a header line that calls the models, thresholds and
  tracker identical to the deployed batch module; it predates `tracker_sparse.yml`. The tracker configuration does
  differ (`THIRD-PARTY-NOTICES.md`; Appendix `app:pipeline`), and the module uses `tracker_sparse.yml` by default;
- names of files of the deployed system and of earlier scripts that are not published;
- in `merge_runs_v2.py` (line 25) and `verify_clips_1_10.py` (line 26), `BASE` set to the absolute path of the
  results folder on the analysis computer; `verify_clips_2_3_alone.py` imports it. To re-run them, edit `BASE` in a
  copy; the copy then no longer has the recorded hash.

| File | Hash | Recorded in |
|---|---|---|
| `samples/lpr_eff/module_thesis.yml` | MD5 `1b11af2643a4923d7cef0f2c97849801` | thesis, Appendix `app:pipeline` (first 8 hex digits); `code_md5` of all 14 provenance files |
| `samples/lpr_eff/tracker_sparse.yml` | MD5 `5dea252cfb2c4a7b8e626c4c79ba46a3` | thesis, `tab:results-app-pipeline` (first 8 hex digits); `code_md5` |
| `samples/lpr_eff/frame_scheduler.py` | MD5 `639d1a1f807000921ebf2d71cfc96ae7` | `code_md5` |
| `samples/lpr_eff/lpr_ctc.py` | MD5 `c9d019d6d1bc29ec2e0c0765b21246df` | `code_md5` |
| `samples/lpr_eff/lprnet_converter_v2.py` | MD5 `21987b7f005f8b964d61168e661b8f96` | `code_md5` |
| `samples/lpr_eff/plate_telemetry.py` | MD5 `e7a917fdbb339609674517587d0d6fb1` | `code_md5` |
| `samples/lpr_eff/plate_telemetry_v2.py` | MD5 `c5803496f5ced9a3a5c9f2ac9d9579e7` | `code_md5` |
| `samples/lpr_eff/module_eff.yml` | MD5 `bd51cbc4e9363ac9111ce7bf17fe9e07` | `code_md5` |
| `samples/lpr_eff/module_eff_allveh.yml` | MD5 `08007fe34ca75407fb82e819fb4b5b09` | `code_md5` |
| `samples/lpr_eff/lprnet_converter.py`, `dict_us.txt` (Savant v0.5.15, unchanged) | MD5 `3303a70c817ac58df644934f9e24f3b6`, `6116fbeafc6e0935d348d1683a9117ed` | `code_md5` |
| `compose/lpr-eff.yml` | MD5 `91e26a29caec58eae5fa4135b00575ac` | `code_md5` |
| `scripts/run_thesis.sh` | MD5 `29df30e4bd24cc5d5f9b7bc16c4917ef` | `code_md5` of the 11 runs of 2026-11-23 |
| `scripts/history/run_thesis_2026-11-18.sh` | MD5 `344e30d44fe90c15b8c4300417001c9f` | `code_md5` of the 3 runs of 2026-11-18 |
| `runs-2026-11-23/merge_runs_v2.py` | SHA-256 `02f3d8710ffaf694a7ad459c6ab8b512f6bba60a9c2712daf6f259e728c089ac` | `script_sha256` in `data/field-4k-2026-10/telemetry/MERGE.json` |
| `runs-2026-11-23/verify_clips_1_10.py` | SHA-256 `fe63d62471660f2ebb3df5940ef7ff581e5fded2a7e7d3bd0a946aa34f412b62` | `script_sha256` in `CHECKS_clips_1-10.json` |
| `runs-2026-11-23/verify_clips_2_3_alone.py` | SHA-256 `e0f391b136b458d6ede23e8a1228f3a62648396e8aec9404807c74fef392024f` | `script_sha256` in `CHECKS_clips_2-3_alone.json` |

Check: `cd pipeline/samples/lpr_eff && md5sum ./*.py ./*.yml ./*.txt` prints the same 11 hashes as the first 11
lines of `code_md5`. The shell sorts each pattern by the locale: `code_md5` lists `module_eff_allveh.yml` before
`module_eff.yml`, the order of a locale such as en_US.UTF-8, while the C locale and the Bash of Git for Windows put
`module_eff.yml` first. The `md5sum` of Git for Windows also writes ` *` (binary mode) instead of two spaces before
each file name.

## Not reproducible from this repository

- Algorithm "Hotlist matching in the deployed PyFunc" (`alg:sys-hotlist`): its code is not published.
- Algorithm "On-demand retrieval and hand-off of recordings in DashStar's in-car mode" (`alg:sys-retrieval`) and all
  DashStar timings, among them the downloads of 178.8 to 182.1 s and the processing runs of 157.8 to 161.1 s in the
  live test of 2026-11-27: the DashStar code is not published.
- The deployed batch module, which ran the annotated-video rows of `tab:intro-orin-runs` (the `baseline` variant of
  the matrix): cited by MD5 only, `module_batch_1080p.yml` MD5 `bbffb6decb8e3cf9d7a3f443d3f0980d` (9030 B).
- Throughputs logged before the thesis module existed, quoted in Sections `sec:software` and `sec:res-latency`
  (among them the batch median of 28.9 fps, 15.2 to 17.0 fps in a simulated on-demand run and about 14 to 15 fps over
  an RTSP relay): their configuration was not recorded with them (Appendix `app:pipeline`), and neither their logs
  nor the earlier batch, live and demonstration configurations are published.
- The `tegrastats` logs of the 2026-11-23 runs. The mean CPU load of 28 to 31 % and the 2890 to 3168 MB of RAM
  already in use at the start (Section `sec:res-robustness`) rest on them and cannot be checked here. The other
  3840x2160 run values can: the thesis ranges 73.9 to 82.2 fps (72.2 to 82.2 fps where the 72.2 fps of the
  validation run `thesis3-2160`, Table `tab:intro-orin-runs`, is included),
  GPU 45.7 to 56.7 % and peak RAM 4650 to 5045 MB (Sections `sec:metrics`, `sec:res-simulated`,
  `sec:res-robustness` and `sec:limitations`) are those of the seven runs b1-b4, last2, v1 and v2, whose records
  are `data/field-4k-2026-10/telemetry/run_eval4k-native-1123-*.json`; the re-checks `check`, `v3` and `v4`
  (77.1, 80.0 and 82.6 fps) are not part of them.
- The recordings: they are identified by SHA-256 only.

## Licenses

- Scripts, configuration and this README: MIT (`LICENSE`). Apache-2.0 applies to the files taken from or derived
  from Savant (`compose/lpr-eff.yml`, `module_thesis.yml`, `module_eff.yml`, `module_eff_allveh.yml`,
  `lprnet_converter.py`, `lprnet_converter_v2.py`, `dict_us.txt`) and to the function `legacy_sample_decode` in
  `lpr_ctc.py`. `tracker_sparse.yml` keeps NVIDIA's MIT notice, and the function `_nvidia_port` in
  `tests/test_lpr_ctc.py`, a port of NVIDIA's decode loop, comes under NVIDIA's MIT notice. See
  `THIRD-PARTY-NOTICES.md` and `REUSE.toml`.
- Run records (`runs-2026-11-18/**`, `runs-2026-11-23/provenance/**`, `runs-2026-11-23/batches_1123.tsv`): CC BY 4.0
  (`LICENSE-DATA`). The scripts next to them in `runs-2026-11-23/` are MIT.
- Model weights: not included; terms under [Models](#models).
