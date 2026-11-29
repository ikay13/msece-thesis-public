# Labelled 4K field recordings (2026-10-11 and 2026-10-13)

Data behind Section "Recognition over the Field of View: the Labelled 4K Recordings" of the MSECE thesis
(title and citation: `../../README.md`, `../../CITATION.cff`).
41 native 3840x2160 dashcam clips (Vantrue N4 Pro, front channel, HEVC, 30 fps) were processed frame by frame on a
Jetson Orin Nano with the thesis module (Appendix "Pipeline Configuration"; `../../pipeline/`). Every detection card
the module produced (545 cards in the 40 clips with a detected vehicle) was labelled by one human rater from the
plate crops.

## License and rights

- License: CC BY 4.0 (`../../LICENSE-DATA`, `../../LICENSES/CC-BY-4.0.txt`). Copyright 2026 James Isaac Alois Kay;
  the clips were recorded on 2026-10-11 and 2026-10-13 and labelled on 2026-11-24.
- License plates and plate strings are shown and listed as recorded (not blurred, not masked).
- CC BY 4.0 Section 2(b)(1): publicity, privacy and similar personality rights are not licensed.
- CC BY 4.0 Section 2(b)(2): trademark rights are not licensed. The camera maker's overlay logo, which appears in
  context crops such as V0389's, and lettering, logos and liveries on vehicles remain the marks of their owners.

## What is here and what is not

| Path | Rows | Bytes | What |
|---|---:|---:|---|
| `clips.csv` | 41 | 9,479 | one row per clip: file name, hash, frames, time base, light class |
| `videos.sha256` | 41 | 3,936 | `sha256sum` manifest of the 41 source videos (not included) |
| `cards.csv` | 545 | 246,505 | one row per card (one vehicle in one clip): module summary, plan stratum |
| `labels.csv` | 545 | 35,938 | the hand-decided verdict and transcription of every card |
| `tracks.csv` | 540 | 40,893 | cards merged by hand into tracks (the unit of every per-vehicle result) |
| `blind_audit.csv` | 54 | 2,739 | first readings of the blind-audit cards (saved before any model output was shown; see below) |
| `sightings.csv` | 45,081 | 11,866,034 | every plate sighting the module logged: box, read, score, PREDICTED geometry |
| `sightings_provenance.json` | | 15,539 | provenance of the PREDICTED geometry in `sightings.csv` (see below) |
| `candidates.csv` | 16,259 | 3,267,133 | the distinct reads of each card, as ranked for the rater |
| `plate_tracks.csv` | 3,177 | 226,635 | the module's plate tracks per card with the offline consensus |
| `merge_proposals.csv` | 138 | 9,058 | same-vehicle proposals the review tool showed the rater |
| `label_log.csv` | 4,090 | 359,069 | every label change, in order, with its time |
| `crops_manifest.csv` | 7,009 | 1,219,497 | every crop image shown to the rater, with frame, box, size and sha256 |
| `crops/best_native/V####.png` | 545 files | 7,483,059 | the best plate crop of each card at native pixels |
| `telemetry/clip.jsonl.gz` | 359,266 lines | 17,133,885 | the module's per-frame log (gzip of `clip.jsonl`, 123,941,443 bytes) |
| `telemetry/clip_tracks.csv` | 3,178 | 407,530 | per plate track outcome of the offline track rule |
| `telemetry/clip_tracks.json` | | 648 | configuration and summary of that track rule run (one value replaced and a final line end added; see below) |
| `telemetry/run.json` | | 2,085 | the merged run: which source run each clip comes from |
| `telemetry/MERGE.json`, `telemetry/MERGE_NOTE.md` | | 6,787 + 2,662 | merge record (input and output hashes) and its correction note (two identifiers replaced by generic wording; see below) |
| `telemetry/CHECKS.json`, `CHECKS_clips_1-10.json`, `CHECKS_clips_2-3_alone.json` | | 1,528 + 5,116 + 1,760 | determinism checks: clips re-run fresh and compared frame by frame |
| `telemetry/run_eval4k-native-1123*.json` | 11 files | 3,504 | timing and power of each source run (main, b1-b4, last2) and of the check runs (check, v1-v4) |
| `SHA256SUMS` | 579 lines | 54,369 | `sha256sum` manifest of every other file in this folder |
| `README.md` | | | this file |

Row counts exclude the CSV header. Byte counts are of the files as stored (every file is stored byte for byte;
`../../.gitattributes`). Seven telemetry files (`CHECKS*.json`, `MERGE.json`, `run.json`, `clip_tracks.csv`,
`clip_tracks.json`) have CRLF line endings, as written on the Windows analysis computer, where the merge, check and
track-rule scripts ran (the same scripts write LF line endings on Linux); `SHA256SUMS` hashes them as stored. All
other text files have LF line endings; the eleven `run_eval4k-native-1123*.json` records were written on the Jetson.

Check from this folder: `sha256sum -c SHA256SUMS` (Git Bash on Windows, or Linux).

Not here:
- the 41 videos (20,667,432,960 bytes; 153,675 frames). They are referenced by `videos.sha256` and `clips.csv`.
  Every frame carries the camera's burned-in band (date, time, GPS position, speed), and the 38 normal-mode clips
  (`mode` N) carry an audio track (AAC, mono, 16 kHz; the three time-lapse clips have none; read from the videos with
  ffprobe, not a column of `clips.csv`); the videos are therefore not published.
- the full crop set: 7,009 PNG files, 908,699,953 bytes, including the 545 `best_native` crops above. It is
  published as the GitHub release asset and Zenodo file `crops-field-4k-2026-10.zip` (909,564,989 bytes, sha256
  `0c43475fe215c843abf0004034985653d091ca4e26fa392836fd349a49be8b61`; files stored uncompressed, in manifest order),
  which holds exactly the files of `crops_manifest.csv` at the paths in its `file` column (`crops/V####/<name>.png`; names per kind in the `file` column; for example
  `crops/V0001/best_native.png`). Unpacked in this folder, it adds the `crops/V####/` folders next to
  `crops/best_native/`; each file can be checked against the `bytes` and `sha256` columns of the manifest. The 545
  files of `crops/best_native/` are byte-identical to the manifest's `best_native` rows.

## Keys

- `vehicle_id` (`V0001`..`V0545`) is the card id. A card is one vehicle track of the module in one clip, holding one
  or more plate tracks. `tracks.track_id` is the lowest card id of a merged group.
- `clip_id` is the first 16 hex digits of the clip's sha256; `file_name` is the camera's file name
  (`YYYYMMDD_HHMMSS_SEQ_M_C.MP4`: camera-clock start, sequence number, mode N normal / T time-lapse, channel A front).
- Frames are 0-based; `t_video_s = frame / 30`. Boxes are `[x, y, w, h]` in source pixels of the 3840x2160 frame, with the origin at the top-left
  corner of the frame.

## Tables

### clips.csv
`clip_id, file_name, date` (camera-clock date of the start), `seq, mode, channel, capture_speedup` (3 for the three
`_T_` time-lapse clips of 2026-10-11: 10 fps capture played at 30 fps; else 1), `width, height, fps, nb_frames,
video_span_s, real_span_s, codec, video_bitrate_mbps, bytes, sha256, light_mid_clip` (from the solar elevation at
mid-clip, with the thresholds of the thesis: `day` above 6 deg, 29 clips; `twilight` from -6 to 6 deg, 12 clips;
night, below -6 deg, holds no clip at mid-clip; the GPS fixes the elevation was computed from are not published; by
the same thresholds the end of time-lapse clip 00026 falls in night, which the mid-clip class does not show),
`source_run` (which fresh module run the clip's telemetry comes from; see `telemetry/MERGE_NOTE.md`), `n_cards,
n_plate_sightings, in_label_set` (0 for clip 00346, which has no detected vehicle).

### cards.csv
Module summary of each card: `vehicle_id, clip_id, file_name` (keys), `dom_veh_track` (the dominant vehicle track;
empty for the 45 cards whose sightings have no vehicle link), `plate_tracks, veh_tracks` (JSON), `n_sightings` (plate
sightings), `n_ran` (sightings the reader ran on), `n_accepted` (reads passing the read rule: score >= 0.5 and 1-8
characters), `n_empty` (sightings the reader ran on whose read is empty), `first_frame, last_frame,
t_first_video_s, t_last_video_s` (first and last plate sighting), `veh_t_first_video_s, veh_t_last_video_s` (first
and last frame of the card's vehicle tracks, in seconds of video; empty for the same 45 cards), `capture_speedup` (as
in `clips.csv`), `t_first_real_s, t_last_real_s` (the same in real time: `capture_speedup` x the video time),
`w_min_px, w_max_px, w_best_px` (plate box width), `plate_conf_mean, veh_conf_mean`,
`plan_range_m, plan_range_bin` (on-axis width model, used only to order the labelling), `plan_stratum` (far >= 10 m,
near < 5 m, mid 5-10 m), `plan_mid_rank` (the fixed random order of the mid stratum: sort by sha256 of
`plan-20261124:<vehicle_id>`), `top1_read, top1_accepted_read, position_vote, pos_shares, pos_n`, `module_outcome,
module_consensus` (offline track rule on the telemetry), `D_box_*_m, az_deg_*` (PREDICTED box-chain range and azimuth
span), `tool_flags` (hints of the review tool, which is not published), `blind_audit` (1 = card in the blind audit),
`best_frame`.

### labels.csv (ground truth)
`verdict`: `top1_correct` (the model's top read, confirmed character by character), `other_candidate`
(`candidate_no` = rank in `candidates.csv`), `typed_truth` (string typed by the rater), `partial` (some characters
unreadable), `cannot_read`, `not_a_plate` (the box is not on a plate), `mixed` (two vehicles in one card).
`truth`: the full plate string decided by hand (set for the first three verdicts only). `typed_string`: what the
rater typed (full string for `typed_truth`, `?` for each unreadable character for `partial`; on one `top1_correct`
card, V0208, it equals the truth). `same_vehicle_as`: card merged with another card of the same clip. `plate_state`
(two-letter issuing state; `other`, an issuer outside the review tool's list of US states, DC and PR, on 2 cards;
`cannot tell`; or empty, on 49 cards: the 40 `not_a_plate`, the 5 `mixed` and 4 others), `frame_class` (framed /
unframed / cannot tell, or empty, on 53 cards: the 40 `not_a_plate`, the 5 `mixed` and 8 others), `notes` (free
text), `rater` (`R1`: a single rater, on all 545 rows), `review_date`, `top1_at_review` (the model's top read when
the verdict was given).

### tracks.csv
`track_id, members, n_cards, clip_id, file_name, category, truth`. Category, from the members' verdicts: `mixed` if
any member is mixed, else `readable` if a member has a truth, else `partial`, `cannot_read`, `not_a_plate`.
540 tracks: readable 334, cannot_read 100, partial 61, not_a_plate 40, mixed 5.

### blind_audit.csv
54 cards read first from the crops alone, with no model output shown:
`blind_read` (a string, `?` per unreadable character, or `cannot read` / `not a plate` / `two vehicles`),
`blind_date, rater`, and the later review result `review_verdict, review_truth, review_typed_string`.

The 54 cards were drawn when the label database was built, before any card was labelled, with the blind rate 0.1 and
the seed 20261120 recorded in that database (which is not published). Of the 417 cards in priority tiers 1 and 2 of
the review tool (tier 1: `n_accepted` >= 5, `n_sightings` >= 10 and `w_max_px` >= 40; tier 2, of the rest:
`n_accepted` >= 1, or `n_sightings` >= 5 and `w_max_px` >= 30; the other 128 cards are tier 3), the draw takes the
54 (0.1 x 545 = 54.5, rounded half to even) with the lowest sha256 (hex) of
`20261120|eval4k-native-1123|<file_name>|v<dom_veh_track>`, where `p<lowest entry of plate_tracks>` replaces
`v<dom_veh_track>` when `dom_veh_track` is empty. Applied to `cards.csv`, this rule gives exactly the 54 cards with
`blind_audit` = 1.

`rater` is `R1` on all 54 rows. The label database recorded a blind-reviewer entry for 34 of the 54 blind readings
(`label_log.csv`: 34 `blind_reviewer` rows); the other 20 (12 of the 46 readings saved at 01:28:43 and all 8 saved
at 01:36:52 on 2026-11-24) carry no such entry. One rater made every reading, so the export writes `R1` for all 54.

`label_log.csv` documents the order: all 54 blind readings were saved on 2026-11-24 between 01:28:43 and 01:36:52,
before the first review entry of any card (02:03:24). For every blind-audit card, the blind reading precedes all
review entries of that card (verdict, truth, `top1_at_review`) by 2,081 s to 50,249 s, and no blind reading was
changed afterwards (each `blind_read` field has exactly one `set` entry and no `changed` or `cleared` entry).

### label_log.csv
`id` (order), `vehicle_id, field, old, new, action` (`set`, `changed`, `cleared`), `save_batch` (one page save of the
review tool; 1,064 batches), `at` (local clock time of the labelling computer, 2026-11-24 01:28:43 to 15:44:28; no
UTC offset is recorded). The `field` names are those of the label database: `true_plate` is `labels.csv`
`typed_string`, `reviewer` is `labels.csv` `rater`, and `blind_reviewer` is `blind_audit.csv` `rater`; the other
names equal the column names of `labels.csv` and `blind_audit.csv`, and `verdict` values use the `labels.csv` names.
For every card and field in the log, the last `new` value equals the published value. The `reviewer` and
`blind_reviewer` fields hold the pseudonym `R1`. The timestamps are kept because they document the order of the blind
readings and the review (see `blind_audit.csv` above).

### sightings.csv
One row per plate sighting (45,081 = the `p` records of the telemetry): `vehicle_id, src, frame, t_video_s,
capture_speedup, t_real_s, track, uid, box_x, box_y, box_w, box_h, cx_px, cy_px`, PREDICTED geometry through the
96-image lens calibration (`theta_deg` field angle, `az_deg` +right, `el_deg_cam`, `el_deg_level`, `D_w_m, D_h_m,
D_box_m` range, `box_side`, `X_right_m, Y_up_m, Z_fwd_m, Zh_m, Y_up_sd_pitch_m, extrapolated, pitch_deg,
pitch_sd_deg, pitch_source`), `score` (reader score), `weakest_char` (lowest character probability), `accepted`,
`read`. Positions are predicted from the box width/height, not measured; the 2026-10-11 rows use the 2026-10-13 pitch.

### sightings_provenance.json
Inputs and settings of the PREDICTED geometry in `sightings.csv`: the run and the sha256 of the decompressed
telemetry; counts (45,081 sightings, 545 cards, 14,201 rows with an assumed pitch); the box-size factors of the box
chain (`box_calibration.used`, `k_w` 1.0498 and `k_h` 1.0750 at 3840x2160, with intervals); the camera pitch per
recording date (`pitch_by_clip_date`: 3.1696 deg for 2026-10-13, assumed for 2026-10-11 with a fallback SD of
1.2 deg); the plate size (0.3048 x 0.1524 m); the lens calibration (`lens_calibration.sha256` equals the sha256 of
`../../calibration/data/n4pro_scaramuzza_96img.json`); for each of the 40 clips with a detected vehicle (all but
00346) the sha256, fps, frame count, real and video span, speed-up and the camera-clock start and end times; and the
sha256 of the four generator scripts. Of these scripts, `camera_model.py` is in this repository
(`../../calibration/python/`); the published copy differs from the hashed file only in the default path of the
calibration JSON. An excerpt of `rp_common.py` (the helpers the statistics use) is in
`../../analysis/field-4k/rp_common.py` (see `../../analysis/field-4k/PORT-NOTES.md`); it is not the hashed file.
`plate_reads_table.py` and `rp_scene.py` are not published. `box_calibration.json` and `scene_params.csv` are not
in this repository; their sha256 values identify them. Five absolute paths of the original file were reduced to file
names (`_public_copy` gives the original's sha256).

### candidates.csv
Per card and rank: `text, n` (sightings with this read), `share, mean_score, max_score, mean_min_cc, n_accepted,
rank_score, rank_share, acc_rank_score, best_frame, best_track, best_score, best_min_cc, best_w`.

### plate_tracks.csv, telemetry/clip_tracks.csv
Module plate tracks with the offline consensus (`module_consensus, module_outcome`: read / partial / no_read).
`clip_tracks.csv` has 3,178 tracks; `plate_tracks.csv` has 3,177 rows because plate track 1875 of clip 00022
(3 sightings) spans three vehicle tracks and its sightings belong to cards V0094, V0096 and V0098.
`clip_tracks.json` holds the rule settings (read: 1-8 characters, score >= 0.5; track: position vote, share >= 0.5,
gaps <= 0.5 s, contiguous >= 0.5 s or cumulative >= 1.0 s) and the summary (read 133, partial 1,298, no_read 1,747
of 3,178 tracks). In the file as written, its `telemetry` value was the absolute path of `clip.jsonl` on the
analysis computer; the published copy replaces it with the file name (`clip.jsonl (gzip: clip.jsonl.gz)`) and adds
a final line end. Everything else is as written, and `clip_tracks.csv` is unchanged.

### crops_manifest.csv
`vehicle_id, kind, index, file, frame, plate_track, read, score, box_xywh_src_px, scale, width, height, bytes,
sha256`. Kinds: `best_native` (native pixels, 20 % margin), `best_x4`, `strip_part` (up to 5 crops spread over the
sighting), `candidate` (best frame of candidate ranks 1-3), `read` (up to 5 high-confidence reads at least 1 s
apart): x4 bicubic of the native crop; `context` (vehicle box +10 %, plate box drawn in green, scaled to at most
520 px wide), `strip` and `vehicle_strip` (montages). The burned-in camera band (date, time, GPS, speed) at the
bottom of the frame is in no crop: the lowest crop edge is at y = 1909 px, the band's text spans about
y = 2064-2120 px.

### telemetry/clip.jsonl.gz
Schema `lpr-thesis-telemetry/3`, one JSON object per line: `run` (per clip: software versions, model files and
md5, Jetson clocks), `f` (per frame: vehicle and plate counts), `v` (vehicle detection: box, track, confidence),
`p` (plate detection with its vehicle link and the reader output: string, score, per-character confidences),
`eos`. Record counts: 41 `run`, 153,675 `f`, 160,428 `v`, 45,081 `p`, 41 `eos`. Decompressed sha256
655d88eb477618e5abb9189591524922088c8213ac80fc9b41b6531b3f7a15fa.

### telemetry run and check records
`run.json` lists, for each of the six source runs, the clips the final set takes from it. `MERGE.json` records the
merge: the source run and frame count of each clip, the records written per source run, the sha256 of the inputs,
of the output (the decompressed `clip.jsonl`) and of the merge script, and the first determinism check;
`MERGE_NOTE.md` corrects its statement about where the main run's silent failure began (vehicle detections from clip
14 and plate detections from clip 16, not from clip 13) and supersedes that sentence. `MERGE_NOTE.md` is published as
written, except that two internal review identifiers were replaced by generic wording: the title now ends "after an independent
verification" and the addition of 23:02 cites "an independent review". `CHECKS*.json` record the fresh re-runs that reproduce
clips frame by frame: every clip the final set takes from the main run (clips 1-12) and the last clip of each batch
run b1-b4; the two clips of `last2` were not re-run. The merge script and the two clip-check scripts are
in `../../pipeline/runs-2026-11-23/` (`merge_runs_v2.py`, `verify_clips_1_10.py`, `verify_clips_2_3_alone.py`);
their sha256 equal the `script_sha256` values in `MERGE.json`, `CHECKS_clips_1-10.json` and
`CHECKS_clips_2-3_alone.json`. `run_eval4k-native-1123*.json` give, per source
run and per check run (`check`, `v1`-`v4`; files copied from the run folders as `run.json` was written), the clip count, processing time, frames, frame rate, mean power, energy, mean GPU load and peak RAM. The main
run's record has `"ok": false`, and `run.json` notes that its timing and power values are invalid because of the
silent failure.

## Time

- `t_video_s` is the position in the file. For the three time-lapse clips `t_real_s = 3 t_video_s`; for the other
  clips `t_real_s = t_video_s`.
- The time in the file name, the `date` column of `clips.csv`, and `start_local` and `creation_time` per clip in
  `sightings_provenance.json` are the camera clock as set in the camera; they are not UTC. `start_local` equals the
  time in the file name. `creation_time` is the camera-clock end of the recording, `start_local` plus the
  whole-second `real_span_s` of the same entry (which differs from `clips.csv` `real_span_s` by at most 1.0 s); its
  `Z` suffix comes from the video container's metadata field and does not make it UTC.
- No other recording time is published. The `wall_start`, `wall_end` and `t_wall` fields of the telemetry are Unix
  times of the processing on the Jetson (2026-11-23 23:36 to 2026-11-24 00:40 UTC), the `mtime` fields of its
  model list are file times on the Jetson, the `written` fields of
  `telemetry/CHECKS*.json` and `sightings_provenance.json` and the times in `MERGE_NOTE.md` are when those records
  were made (2026-11-23), and `label_log.csv` `at` is when a label was saved (2026-11-24).

## Checks done when this export was built

Built from the label database (sha256 d17003035103b523..., not published) that the thesis statistics read. The 540
tracks and their categories equal the statistics' `track_outcomes.csv`
(`../../analysis/field-4k/reference-output/track_outcomes.csv`). The verdicts, transcriptions, merges, plate states,
frame classes, notes and blind readings equal a CSV export of the label entries saved at the end of labelling on
2026-11-24 (verdict names mapped one to one); the only difference is `candidate_no` on V0003 and V0111, which that
export gives as `1` and the database (and `labels.csv`) leaves empty; both are `top1_correct` cards. All 7,009 crop
files referenced by the database exist, and every crop PNG holds only image data (no text or time chunks).
