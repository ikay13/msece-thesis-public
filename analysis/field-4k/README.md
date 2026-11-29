# 4K field-evaluation statistics

`eval4k_stats.py` recomputes the statistics of the thesis section "Recognition over the Field of View: the
Labelled 4K Recordings" (`sec:res-4k`) from the published tables in `data/field-4k-2026-10`. It is the validated
primary implementation of that analysis with only its input layer, its provenance texts and the rater's name in one
report line changed; `PORT-NOTES.md` lists every changed region and the column map from the label database to the
public files.

Its outputs equal those of the run behind the thesis (2026-11-24): every CSV file and `headline.json` byte for
byte, `stats_full.json` value for value apart from its provenance block and one renamed check, `STATS-RESULTS.md`
line for line apart from its provenance sentence, two check bullets and the name of the rater in section 8 (now
"the rater's (R1)", the pseudonym of the public tables), and the two diagnostic PNG figures pixel for pixel.

## Files

| File | What it is |
|---|---|
| `eval4k_stats.py` | the statistics (sections below); writes `out/` |
| `rp_common.py` | excerpt of the box-chain helpers (lens rays, box angles, chord range) that `eval4k_stats.py` imports |
| `compare_reference.py` | compares `out/` with `reference-output/` |
| `reference-output/` | the published run (2026-11-29) of the files that back thesis numbers |
| `PORT-NOTES.md` | what changed from the validated implementation, and why |
| `out/` | a local re-run (git-ignored) |

## Run

From the repository root, with Python 3.14 and the packages of `analysis/requirements.txt`:

```
python -I analysis/field-4k/eval4k_stats.py
python -I analysis/field-4k/compare_reference.py
```

`-I` (isolated mode) keeps environment variables and the user site-packages out of the run; add `-B` to write no
`__pycache__` folders. Measured on 2026-11-29 (CPython 3.14.10, 64-bit Windows, desktop CPU): `eval4k_stats.py`
59-75 s wall time in five timed runs; `compare_reference.py` under 3 s. Every run gave identical CSV files and
`headline.json`. `compare_reference.py` exits with status 0 when the re-run agrees with `reference-output/`. The
reference files were written on Windows: the JSON and Markdown files have CRLF line ends, which a run on Linux or
macOS writes as LF, so for them the comparison falls back to values and lines (the CSV files have CRLF on every
platform). With other library versions or CPUs the last digits of some floating-point results may differ;
`--rtol 1e-9` compares numbers to that relative tolerance.

## Inputs

All under `data/field-4k-2026-10/` unless stated: `cards.csv`, `labels.csv`, `blind_audit.csv`, `tracks.csv`,
`candidates.csv`, `sightings.csv`, `clips.csv`, `sightings_provenance.json`, `telemetry/clip.jsonl.gz` (full-precision
boxes and reader scores of the 45,081 sightings), `telemetry/clip_tracks.json` (the run's read and track rules),
`telemetry/run.json`; `calibration/python/camera_model.py` and `calibration/data/n4pro_scaramuzza_96img.json` (the
96-image lens calibration); `analysis/read_rules.py` and `analysis/config/read_rules.yml`;
`analysis/field-4k/rp_common.py` (box-chain helpers). Every one of these 16 inputs is hashed before and after the
run; the hashes are in `PROVENANCE.json` and `stats_full.json -> provenance`.

## What `eval4k_stats.py` computes

- **Checks before any statistic.** Every geometry column of `sightings.csv` recomputed from the telemetry boxes
  through the lens model (largest difference 5.0e-4 in the angles and ranges, 5.0e-3 px in the box centers, which
  are written with 2 decimals); raw pixel -> ray -> rectified pixel -> ray -> raw pixel round trip (9.4e-13 px);
  the accepted flag of every sighting against the run's read rule; the published tracks against the merge rule.
- **Tracks and categories.** Cards with `same_vehicle_as` in one clip are merged (545 cards -> 540 tracks in
  40 clips); each track gets one category (readable, partial, cannot read, not a plate, two vehicles).
- **Recognition metrics per track.** Alert hit (any accepted read equals the truth), `A_trk` (the most frequent
  accepted read equals the truth, over the K = 310 readable tracks with a read; a tie fails), end-to-end rate
  (the same over all 334 readable tracks), review-tool vote, track-rule consensus (the run's track rule on the
  telemetry), share readable by eye; per sighting: exact-read rate and CER.
- **Intervals.** Wilson over tracks, Kish-adjusted Wilson on n_eff with the cell's own ICC, clip-cluster percentile
  bootstrap and track bootstrap (B = 10,000, `numpy.random.default_rng(20261124)` fresh per interval).
- **Clustering.** One-way ANOVA ICC of sightings within tracks and of tracks within clips, with cluster-bootstrap
  intervals, Kish design effect and n_eff; a simulation test of the estimator (2,000 data sets per setting) and a
  coverage simulation of every interval method on the set's real cluster sizes (500 data sets x 1,000 resamples).
- **Logistic fits.** Readable by eye (495 judged tracks) and consensus correct (334 readable tracks) on
  ln(w_max), with clip-bootstrap intervals (B = 2,000) of the slope and of the widths w50 and w90.
- **Breakdowns.** By PREDICTED box-chain range and field angle at the closest observed sighting, by w_max, by the
  labelling plan's bin, by clip; plan-bin migration; per-sighting rate over the raw and rectified field of view.
- **Blind audit.** Cohen's kappa of the 54 blind readings against the final verdicts (card bootstrap,
  B = 10,000), exact-string and character agreement.
- **Error anatomy** of the 149 wrong consensus reads: ties, rank of the truth, edit distance, edit operations,
  substitution pairs, dropped first or last character.
- **Sensitivity.** Every headline number without clip 00022 and without the three time-lapse clips.
- **Censoring** of the closest observed sighting at the first or last frame of a track.

## Outputs and the thesis items they back

| Output (in `reference-output/`) | Thesis item | Numbers there, for example |
|---|---|---|
| `tables/categories.csv`; `headline.json` `n_tracks_by_category` | `tab:res4k-categories` | 334 readable, 61 partial, 100 cannot read, 40 not a plate, 5 two vehicles |
| `tables/blind_confusion.csv`; `stats_full.json -> blind_audit` | `tab:res4k-blind`, `sec:res4k-gt` | 96.3 % agreement; kappa 0.919 [0.778, 1.000]; 31 of 38 strings, 81.6 % [66.6, 90.8]; 96.67 % characters (8 edits in 240); 19 and 21 cards equal to the model's top read |
| `stats_full.json -> closest_censoring`, `checks`; `tables/by_theta_bin.csv`, `tables/by_range_bin.csv` | `sec:res4k-pose` | 378 of 540 tracks (70.0 %) closest at an end, 112 single-sighting; 30 % within 10 deg, 74-85 % beyond 20 deg; 47 / 332 / 195 tracks within 10 / beyond 30 / beyond 40 deg; 382 within 10 m; round trip within 1e-12 px |
| `tables/plan_bin_migration.csv` | `tab:res4k-migration` | 136 tracks to a nearer bin, 7 to a farther bin; 83 of 311 planned at 5-10 m within 5 m |
| `tables/logistic_fits.csv`; `tables/binned_legibility_by_width.csv`, `tables/binned_legibility_by_range.csv` | `sec:res4k-legibility`; the 57.4 px and 77.7 px quoted in the abstract, `ch:intro`, `tab:cal-zmax`, `sec:keyfindings`, `sec:limitations` and `app:calibration`; the 3840x2160 row of `tab:res4k-lowres` | slope 7.27 [5.61, 9.13]; w50 57.4 px [54.6, 59.4], w90 77.7 px [70.9, 86.0]; 342 and 245 tracks at or above; on-axis 10.9 m and 8.1 m (`on_axis_range_at_w50_m` = 627.6 m px / w50; the interval [10.6, 11.5] m is 627.6 m px divided by the ends of the w50 interval); 0 of 51 below 40 px; 187 of 194 at 80-120 px; 98.2 / 82.7 / 32.7 % readable at 0-5 / 5-10 / 10-15 m, 0 of 45 [0.0, 7.9] at 15-20 m |
| `tables/overall.csv`; `stats_full.json -> overall`; `STATS-RESULTS.md` section 1 (last column: without clip 00022) | `tab:res4k-overall`, `sec:res4k-accuracy` | alert hit 225/334 = 67.4 % [61.4, 72.8]; `A_trk` 161/310 = 51.9 % [43.4, 60.4]; end-to-end 48.2 % [40.4, 56.1]; track-rule consensus 77/334 = 23.1 % [11.9, 39.8] (plug-in ICC 0.235, DEFF 10.2); per sighting 14,028/21,609 = 64.9 % [54.5, 72.9]; CER 8.33 % [6.23, 11.15]; tie-broken `A_trk` 171/310 |
| `tables/by_range_bin.csv`, `tables/by_theta_bin.csv` (columns `*_kish_wilson_lo/hi`); `stats_full.json -> bins` | `tab:res4k-bins`, `fig:res4k-accuracy` (data) | every cell of the table; the cell ICCs (10 of 32 at or below 0) are `bins.<range or theta>.<bin>.<metric>.kish.rho` |
| `tables/binned_system_by_width.csv`, `tables/logistic_fits.csv` (`system_vs_wmax`); `STATS-RESULTS.md` section 1 | `sec:res4k-accuracy` ("Against pixels"), `fig:res4k-legibility` (data) | 12.5 % (1 of 8) at 40-50 px, 30.3 % at 60-80 px, 69.0 % at 120 px or more; slope 1.35 [-0.12, 3.09], 79 of 2,000 replicates at or below 0; Wald [0.60, 2.10]; w50 92.7 px without upper limit; w90 473 px with 1 track at or above |
| `tables/fov_bins_raw.csv`, `tables/fov_bins_rectified.csv` | `sec:res4k-accuracy` ("Over the image"), `fig:res4k-fov-rate` (data) | 28 occupied cells per view; 20 and 18 with at least 30 sightings from at least 5 tracks; 13.4-97.3 % and 39.8-97.5 % |
| `tables/clustering_icc.csv` | `tab:res4k-icc` | 0.391 [0.298, 0.465], m_w 643.4, DEFF 252, n_eff 85.7; 0.031 [-0.045, 0.136], DEFF 2.22; 0.054 [-0.005, 0.150], DEFF 4.20 |
| `tables/interval_coverage_real_sizes.csv`, `tables/icc_simulation_test.csv` | `tab:res4k-coverage`, `sec:res4k-cluster` | coverage 0.654-0.822 (Wilson), 0.908-0.936 (clip bootstrap), 0.916-0.940 (Kish-adjusted Wilson) at rho 0.03-0.05 on the clip patterns; largest bias 0.009 |
| `tables/sensitivity.csv`, `tables/sensitivity_widths_and_intervals.csv` | `tab:res4k-sensitivity` | every cell |
| `tables/error_anatomy_tracks.csv`, `tables/error_substitution_pairs.csv`; `stats_full.json -> error_anatomy` | `sec:res4k-errors` | 149 wrong, 45 ties (16 with the truth tied first), 104 wrong strings (47 with the truth among the reads, 26 ranked second), 64 of 149 read the truth; 65 one edit, 29 two; 96 substitutions, 59 deletions, 2 insertions; 8 -> B and 0 -> D 7 times each; 10 core-pair and 26 extended-list tracks; last character dropped 16, first 8 |
| `tables/by_clip.csv` | `sec:res4k-data`, `sec:res4k-cluster` | 259 of 545 cards in the time-lapse clips; clip 00022: 160 cards, 159 tracks, 99 readable |
| `track_outcomes.csv` | `sec:res4k-discussion`, `sec:res4k-pose` (counts over tracks) | median closest range 11.4 m within 10 deg and 5.4 m beyond 40 deg (`D_close_m` by `theta_bin`); 3 and 94 of the 133 tracks within 5 m closest within 10 deg and at 30 deg or more; 20/38, 12/46, 4/26 readable at 10-15 m; 14/18, 41/100, 39/73 end-to-end correct at 5-10 m; 178 tracks with abs(`az_close_deg`) >= 40; Y_close from -1.15 m to 0.51 m (median -0.59 m) |
| `track_pose_extra.csv`, `sighting_outcomes.csv` | inputs of the thesis figures of `sec:res-4k` and `app:trajectories` (next section) | more per-track pose at the closest observed sighting (rectified pixel, box width, censoring flags); every accepted sighting of a readable track with its position and outcome |

`STATS-RESULTS.md` is the readable report of all of the above, with the definitions and the analysis choices
(sections 13 and 14). Its texts name the label database's tables and columns; `PORT-NOTES.md` maps them to the
public columns. Some of them also cite the review tool used for the labelling, which is not published
(`PORT-NOTES.md`, "Text inside the outputs"). `PROVENANCE.json` lists the sha256 of every output of the run,
including `run_log.txt` and the two diagnostic figures `out/figures/legibility_system_vs_width_range.png` and
`out/figures/fov_per_sighting_rate_raw_rectified.png`, which are not thesis figures and are not in
`reference-output/`.

## What cannot be recomputed here

- **The predicted entries of `tab:detection-distance`** (Section `sec:res-detection`; rows 2, 5, 8 and 10 m for
  1920x1080: track and frame counts, recognition accuracy and median LPDNet confidence) come from the separate prediction script that is not in this repository; its inputs are the
  readable tracks and the sightings at PREDICTED range 2Z +- 1 m of `sightings.csv`.
- **The offline false-alert control on the 45,081 reads** (a dummy hotlist string matched against every logged
  read): the matcher code and the dummy string are not published.
- **The thesis figures** `fig:res4k-lens-views`, `fig:res4k-birdseye`, `fig:res4k-legibility`,
  `fig:res4k-accuracy`, `fig:res4k-fov-rate`, `fig:res4k-lowres` and `fig:res4k-trajectories` were drawn by
  separate figure scripts that are not in this repository, from `stats_full.json`, the three outcome CSV files and
  the per-sighting geometry of `sightings.csv`. `fig:app-samples` (the sample output frames of Appendix
  `app:samples`) needs the source videos, which are not published, and a drawing script that is not in the
  repository.
- **The lower-resolution rows of `tab:res4k-lowres`** (2560x1440, 1920x1080, 1280x720) and `fig:res4k-lowres`
  come from a separate prediction script, not in this repository. Its inputs are `track_outcomes.csv`
  (`D_close_m` scaled by s/3840) and the logistic widths in `stats_full.json`.
- **The agreement of three independent implementations** stated at the start of `sec:res-4k`: the two replicate
  implementations are not published; only the primary implementation is.
- **The second coverage simulation** at the clip sizes of the range and field-angle bins (coverage 0.93-0.95 in
  the caption of `tab:res4k-bins` and in `sec:res4k-cluster`) was a separate check, not part of this script.
- **Statements of `sec:res4k-pose` that come from other computations:** the at most 0.42 % effect on `D_h` of
  applying the pitch to the camera elevation; the 189 of 196 cards closest beyond 40 deg whose range comes from the
  plate height (card level, from `box_side` in `sightings.csv`); the geometry of the rectified view (edge bows,
  HFOV, scale factors), which comes from the lens model in `calibration/`.
- **Counts of `sec:res4k-data` over the clip table:** the 12 twilight clips holding 95 tracks, 1.42 h of video and
  2.92 h of driving (sums of `video_span_s` and `real_span_s` over the 41 clips). They follow from `clips.csv` and
  `tracks.csv` (checked on 2026-11-29) but are not computed by this script; the GPS fixes behind the
  `light_mid_clip` class are not published.
- **The box-to-outline ratios and the box-chain SD:** k_w = 1.050 [1.027, 1.056], k_h = 1.075 [1.057, 1.104] and
  the robust SD of 6.8 % per sighting of the box chain against the four-corner model (`sec:res4k-pose`) are read
  from `sightings_provenance.json` (`box_calibration`); `eval4k_stats.py` only copies the SD into
  `stats_full.json -> checks.box_log_sd_robust_2160p` and `STATS-RESULTS.md`. They were computed with the corner
  data of the sightings with located plate corners (the ratios from 16 sightings in 5 tracks), which are not
  published, so neither the fit nor the SD is recomputed in this folder.
- **Detection recall:** a plate that the detector never boxed has no card, so the data set holds no ground truth
  for it.
