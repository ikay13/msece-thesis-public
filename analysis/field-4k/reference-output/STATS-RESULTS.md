# 4K review set: thesis statistics (PRIMARY implementation, eval4k_stats.py)

Generated 2026-11-29T13:58:30 by the public port from the tables of `data/field-4k-2026-10`, exported from the label database as saved at 15:44 on 2026-11-24 (`sightings.csv` sha256 `64c7e6ddf46b6072...`; every input unchanged during the run). Code sha256 `384c2571a91ebdc2...` (port of `d5057cb25fed816b...`); every input's sha256 is in `stats_full.json -> provenance` and `PROVENANCE.json`. Every number below is in `stats_full.json` (path given per section); proportions there are fractions, here percentages. No plate string appears in this report, the tables or the figures.

Everything is per **track** (physical vehicle: cards merged by `same_vehicle_as` within a clip) unless it says sightings. Ranges and angles are the **PREDICTED** box chain (not rangefinder-validated; robust SD 6.8 % per sighting against the validated IPPE corner model, `checks.box_log_sd_robust_2160p`, from the geometry provenance). 'Closest approach' is the closest OBSERVED sighting: for 378 of 540 tracks (70.0 %) it is the track's first or last frame, so the true closest approach was cut off by the frame or the track end (`stats_full.json -> closest_censoring`; by field angle: 0-10 deg 30 %, 10-20 deg 46 %, 20-30 deg 85 %, 30-40 deg 80 %, 40+ deg 74 %).

## 1. Headline (`headline.json`, `stats_full.json -> overall`)

- 545 cards -> 540 tracks in 40 clips. Categories (tracks): readable 334, elsewhere 0, partial 61, cannot_read 100, not_a_plate 40, mixed 5.
- Readable by eye (full plate on the vehicle's own crops): 334 tracks; K = 310 of them have at least one accepted read; 45 readable tracks have a tie for the top accepted read (scored as failures).

Intervals (review fix): the **clip bootstrap** is the spec's clustered interval but it is approximate: on this set's real clip sizes (39-40 clips, the largest holding about 30 % of the tracks) it covers only 0.908-0.936 at rho 0.03-0.05 (simulation, section 6). The **Kish-adjusted Wilson** (Wilson on n_eff = n / DEFF with the cell's own plug-in ICC) covers 0.916-0.940 there and is the better clustered interval for thesis-facing track proportions. The plain **Wilson** treats tracks as independent (the thesis Eq. model-wilson assumption) and covers only 0.654-0.822; it is shown for continuity, not as a 95 % interval for these data. The last column repeats each estimate without clip 00022 (the 3x time-lapse clip that dominates the set).

| metric | k / n | estimate | clip bootstrap 95 % (approx.) | Kish-adjusted Wilson 95 % (n_eff) | Wilson 95 % (tracks treated as independent) | track bootstrap 95 % | excl. clip 00022: estimate [clip boot] |
|---|---|---|---|---|---|---|---|
| A_trk: consensus correct / K | 161 / 310 | 51.9 % | [45.8, 58.4] | [43.4, 60.4] (n_eff 128) | [46.4, 57.4] | - | 117/226 = 51.8 % [44.1, 59.9] |
| end-to-end: consensus correct / readable | 161 / 334 | 48.2 % | [43.4, 55.7] | [40.4, 56.1] (n_eff 151) | [42.9, 53.6] | - | 117/235 = 49.8 % [42.7, 57.5] |
| alert hit (any accepted read = truth) / readable | 225 / 334 | 67.4 % | [62.2, 75.2] | [61.4, 72.8] (n_eff 254) | [62.2, 72.2] | - | 166/235 = 70.6 % [63.9, 76.7] |
| alert hit / K | 225 / 310 | 72.6 % | [67.2, 78.4] | [66.1, 78.2] (n_eff 205) | [67.4, 77.2] | - | 166/226 = 73.5 % [66.2, 79.8] |
| review-tool vote correct / readable | 170 / 334 | 50.9 % | [45.3, 57.4] | [42.7, 59.0] (n_eff 142) | [45.6, 56.2] | - | 121/235 = 51.5 % [43.8, 59.0] |
| module consensus (thesis_outcome read and = truth) / readable | 77 / 334 | 23.1 % | [15.9, 37.2] | [11.9, 39.8] (n_eff 33) | [18.9, 27.9] | - | 63/235 = 26.8 % [16.5, 40.8] |
| module consensus / K | 77 / 310 | 24.8 % | [17.3, 38.3] | [13.8, 40.5] (n_eff 38) | [20.4, 29.9] | - | 63/226 = 27.9 % [17.5, 42.0] |
| human readable share (readable / readable+partial+cannot) | 334 / 495 | 67.5 % | [62.3, 73.1] | [58.6, 75.3] (n_eff 118) | [63.2, 71.5] | - | 235/345 = 68.1 % [61.2, 74.5] |
| SUPPLEMENTARY: A_trk with top-count ties broken by summed score (not the thesis rule) | 171 / 310 | 55.2 % | [48.0, 60.9] | [46.2, 63.8] (n_eff 120) | [49.6, 60.6] | - | 122/226 = 54.0 % [45.9, 61.7] |
| per-sighting exact-read rate (accepted sightings of readable tracks) | 14028 / 21609 | 64.92 % | [50.97, 73.41] | - | - | [54.53, 72.88] | 61.28 % [47.39, 72.71] |
| CER (sum edit / sum truth length, accepted sightings) | 11276 / 135380 | 8.33 % | [6.16, 12.41] | - | - | [6.23, 11.15] | 9.65 % [6.70, 13.38] |

Legibility and system 50 % / 90 % widths (logistic on log w_max, clip bootstrap B = 2000; `stats_full.json -> logistic`):

| fit | n tracks | slope per log px [clip boot 95 %]; replicates with slope <= 0 | w50 px [95 %] | w90 px [95 %] | on-axis range at w50 / w90 (m) | observed w_max range px; tracks at or above w50 / w90 |
|---|---|---|---|---|---|---|
| human legibility P(readable) | 495 (334 yes, 40 clips) | 7.27 [5.61, 9.13]; 0 of 2000 (non-converged: 0) | 57.4 [54.6, 59.4] | 77.7 [70.9, 86.0] | 10.9 / 8.1 | 30-502; 342 / 245 |
| system P(consensus correct, given readable) | 334 (161 yes, 39 clips) | 1.35 [-0.12, 3.09]; 79 of 2000 (non-converged: 0) | 92.7 [62.9, inf] | 472.7 [179.4, inf] | not given (interval unbounded) / not given (interval unbounded; extrapolated: 1 track(s) at or above) | 40-502; 123 / 1 |

- Human legibility rises steeply with width: slope 7.27 [5.61, 9.13] per log px, well away from 0; its w50 and w90 lie inside the data with hundreds of tracks on either side.
- **The system slope is not distinguishable from 0 at clip level**: 1.35 with clip bootstrap 95 % [-0.12, 3.09] (79 of 2000 replicates have slope <= 0; the unclustered Wald interval [0.60, 2.10] excludes 0, so the clip clustering is what removes the significance). The clip-level data therefore do not establish that system accuracy rises with plate width, and the system w50 / w90 are only weakly identified (upper limits inf: 79 / 82 replicates never reach 50 / 90 %). The system w90 (473 px) has 1 track(s) at or above it: it is the fitted shape extrapolated, not a measurement, and it is not converted to a range.
- Why many system failures occur at large widths (e.g. vote losses and tie-rule losses, section 9) is a hypothesis for the discussion; this fit does not test it.

The on-axis range is only a labelled conversion D = a0 W / w (a0 W = 627.6 m px, W = 0.3048 m, 3840-px frame), not a measured range, and it is given only for a width with a finite bootstrap interval, inside the observed range and with >= 10 tracks at or above it.

A width outside the observed w_max range is an extrapolation of the fitted curve and is printed as 'not reached in the observed range'; a bootstrap upper limit of inf means that in more than 2.5 % of the clip resamples the fitted curve never reaches that level (flat or falling replicate).

Figures: `figures/legibility_system_vs_width_range.png`, `figures/fov_per_sighting_rate_raw_rectified.png`.

## 2. By range at closest approach (box chain) (`tables/by_range_bin.csv`, `stats_full.json -> bins.range`)

| bin | tracks | clips | readable | partial | cannot | not plate | mixed | human readable share | K | A_trk [Wilson, tracks indep.] [clip boot, approx.] | end-to-end [Wilson, tracks indep.] | alert hit / readable | per-sighting rate [track boot] | CER |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0-5 | 133 | 31 | 107 | 1 | 1 | 24 | 0 | 98.2 % (107/109) | 106 | 59/106 = 55.7 % [46.2, 64.8] [42.9, 66.0] | 59/107 = 55.1 % [45.7, 64.2] | 86/107 = 80.4 % | 74.5 % [62.3, 82.2] | 0.054 |
| 5-10 | 249 | 34 | 191 | 31 | 9 | 13 | 5 | 82.7 % (191/231) | 177 | 94/177 = 53.1 % [45.8, 60.3] [44.9, 61.0] | 94/191 = 49.2 % [42.2, 56.3] | 126/191 = 66.0 % | 49.9 % [38.1, 60.9] | 0.131 |
| 10-15 | 112 | 28 | 36 | 25 | 49 | 2 | 0 | 32.7 % (36/110) | 27 | 8/27 = 29.6 % [15.9, 48.5] [13.0, 52.2] | 8/36 = 22.2 % [11.7, 38.1] | 13/36 = 36.1 % | 33.7 % [22.0, 43.5] | 0.179 |
| 15-20 | 46 | 17 | 0 | 4 | 41 | 1 | 0 | 0.0 % (0/45) | 0 | 0/0 = - - - (K < 10) | 0/0 = - - | 0/0 = - | - | - |
| 20+ | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - (0/0) | 0 | 0/0 = - - - (K < 10) | 0/0 = - - | 0/0 = - | - | - |

## 3. By field angle at closest approach (`tables/by_theta_bin.csv`, `stats_full.json -> bins.theta`)

| bin | tracks | clips | readable | partial | cannot | not plate | mixed | human readable share | K | A_trk [Wilson, tracks indep.] [clip boot, approx.] | end-to-end [Wilson, tracks indep.] | alert hit / readable | per-sighting rate [track boot] | CER |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0-10 | 47 | 26 | 21 | 6 | 14 | 6 | 0 | 51.2 % (21/41) | 21 | 16/21 = 76.2 % [54.9, 89.4] [57.1, 91.7] | 16/21 = 76.2 % [54.9, 89.4] | 19/21 = 90.5 % | 61.3 % [35.9, 77.4] | 0.101 |
| 10-20 | 69 | 22 | 39 | 12 | 8 | 10 | 0 | 66.1 % (39/59) | 35 | 22/35 = 62.9 % [46.3, 76.8] [37.0, 82.0] | 22/39 = 56.4 % [41.0, 70.7] | 28/39 = 71.8 % | 76.6 % [53.9, 89.6] | 0.053 |
| 20-30 | 92 | 23 | 41 | 16 | 22 | 11 | 2 | 51.9 % (41/79) | 35 | 12/35 = 34.3 % [20.8, 50.8] [7.1, 44.9] | 12/41 = 29.3 % [17.6, 44.5] | 19/41 = 46.3 % | 27.0 % [10.0, 40.0] | 0.197 |
| 30-40 | 137 | 30 | 85 | 7 | 34 | 9 | 2 | 67.5 % (85/126) | 79 | 36/79 = 45.6 % [35.0, 56.5] [35.7, 54.3] | 36/85 = 42.4 % [32.4, 53.0] | 50/85 = 58.8 % | 67.6 % [45.5, 81.4] | 0.074 |
| 40+ | 195 | 32 | 148 | 20 | 22 | 4 | 1 | 77.9 % (148/190) | 140 | 75/140 = 53.6 % [45.3, 61.6] [43.7, 60.8] | 75/148 = 50.7 % [42.7, 58.6] | 109/148 = 73.6 % | 56.4 % [45.3, 65.7] | 0.102 |

## 4. By track maximum box width (4K px) (`tables/by_width_bin.csv`, `stats_full.json -> bins.width`)

| bin | tracks | clips | readable | partial | cannot | not plate | mixed | human readable share | K | A_trk [Wilson, tracks indep.] [clip boot, approx.] | end-to-end [Wilson, tracks indep.] | alert hit / readable | per-sighting rate [track boot] | CER |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| <40 | 52 | 18 | 0 | 3 | 48 | 1 | 0 | 0.0 % (0/51) | 0 | 0/0 = - - - (K < 10) | 0/0 = - - | 0/0 = - | - | - |
| 40-50 | 71 | 23 | 8 | 21 | 41 | 0 | 1 | 11.4 % (8/70) | 4 | 1/4 = 25.0 % [4.6, 69.9] - (few clips) (K < 10) | 1/8 = 12.5 % [2.2, 47.1] | 2/8 = 25.0 % | 52/134 sightings (K < 10: counts only, not interpreted) | 174/804 chars (K < 10) |
| 50-60 | 43 | 18 | 21 | 13 | 8 | 1 | 0 | 50.0 % (21/42) | 19 | 6/19 = 31.6 % [15.4, 54.0] [9.5, 61.1] | 6/21 = 28.6 % [13.8, 50.0] | 8/21 = 38.1 % | 38.2 % [29.1, 44.6] | 0.161 |
| 60-80 | 115 | 26 | 89 | 18 | 1 | 3 | 4 | 82.4 % (89/108) | 75 | 27/75 = 36.0 % [26.1, 47.3] [26.1, 48.7] | 27/89 = 30.3 % [21.8, 40.5] | 44/89 = 49.4 % | 37.2 % [23.6, 51.0] | 0.171 |
| 80-120 | 205 | 33 | 187 | 6 | 1 | 11 | 0 | 96.4 % (187/194) | 183 | 107/183 = 58.5 % [51.2, 65.4] [48.7, 64.1] | 107/187 = 57.2 % [50.1, 64.1] | 146/187 = 78.1 % | 56.4 % [45.8, 65.5] | 0.104 |
| 120+ | 54 | 22 | 29 | 0 | 1 | 24 | 0 | 96.7 % (29/30) | 29 | 20/29 = 69.0 % [50.8, 82.7] [35.3, 88.1] | 20/29 = 69.0 % [50.8, 82.7] | 25/29 = 86.2 % | 82.7 % [68.2, 91.0] | 0.034 |

## 5. By the labelling plan's bin (on-axis width model) (`tables/by_plan_bin.csv`, `stats_full.json -> bins.plan`)

| bin | tracks | clips | readable | partial | cannot | not plate | mixed | human readable share | K | A_trk [Wilson, tracks indep.] [clip boot, approx.] | end-to-end [Wilson, tracks indep.] | alert hit / readable | per-sighting rate [track boot] | CER |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0-5 m | 51 | 22 | 28 | 0 | 1 | 22 | 0 | 96.6 % (28/29) | 28 | 19/28 = 67.9 % [49.3, 82.1] [35.3, 87.2] | 19/28 = 67.9 % [49.3, 82.1] | 24/28 = 85.7 % | 82.7 % [67.8, 90.9] | 0.034 |
| 5-10 m | 311 | 36 | 270 | 22 | 2 | 13 | 4 | 91.8 % (270/294) | 254 | 133/254 = 52.4 % [46.2, 58.4] [45.8, 57.3] | 133/270 = 49.3 % [43.3, 55.2] | 188/270 = 69.6 % | 52.7 % [43.3, 61.2] | 0.117 |
| 10-15 m | 108 | 27 | 35 | 34 | 34 | 4 | 1 | 34.0 % (35/103) | 28 | 9/28 = 32.1 % [17.9, 50.7] [13.8, 57.7] | 9/35 = 25.7 % [14.2, 42.1] | 13/35 = 37.1 % | 38.6 % [29.3, 46.5] | 0.167 |
| 15-20 m | 66 | 22 | 1 | 4 | 60 | 1 | 0 | 1.5 % (1/65) | 0 | 0/0 = - - - (K < 10) | 0/1 = 0.0 % [0.0, 79.3] | 0/1 = 0.0 % | - | - |
| 20-30 m | 4 | 3 | 0 | 1 | 3 | 0 | 0 | 0.0 % (0/4) | 0 | 0/0 = - - - (K < 10) | 0/0 = - - | 0/0 = - | - | - |

Plan bin (rows; `vehicles.range_bin` of the track's closest member) -> box-chain bin at closest approach (columns) (`tables/plan_bin_migration.csv`, `stats_full.json -> plan_bin_migration`):

| plan bin | 0-5 m | 5-10 m | 10-15 m | 15-20 m | 20+ m | total |
|---|---|---|---|---|---|---|
| 0-5 m | 50 | 1 | 0 | 0 | 0 | 51 |
| 5-10 m | 83 | 224 | 4 | 0 | 0 | 311 |
| 10-15 m | 0 | 23 | 83 | 2 | 0 | 108 |
| 15-20 m | 0 | 1 | 25 | 40 | 0 | 66 |
| 20-30 m | 0 | 0 | 0 | 4 | 0 | 4 |

Binned points for the legibility and system curves (`tables/binned_*.csv`, `stats_full.json -> binned_points`):

A clip bootstrap of a bin with k = 0 or k = n collapses to a point and is not an interval: it is marked 'degenerate' and only the Wilson interval is given (in the figures: open marker).

| curve | bin | k / n | p | Wilson 95 % (tracks indep.) | clip boot 95 % (approx.) | median w_max px | median D_close m |
|---|---|---|---|---|---|---|---|
| legibility_by_width | <40 | 0 / 51 | 0.0 % | [0.0, 7.0] | degenerate (k = 0 or k = n) | 36.5 | 16.70 |
| legibility_by_width | 40-50 | 8 / 70 | 11.4 % | [5.9, 21.0] | [5.3, 21.1] | 43.8 | 12.57 |
| legibility_by_width | 50-60 | 21 / 42 | 50.0 % | [35.5, 64.5] | [38.3, 71.0] | 55.2 | 10.89 |
| legibility_by_width | 60-80 | 89 / 108 | 82.4 % | [74.2, 88.4] | [75.3, 89.3] | 72.5 | 8.07 |
| legibility_by_width | 80-120 | 187 / 194 | 96.4 % | [92.7, 98.2] | [92.7, 99.1] | 92.3 | 5.24 |
| legibility_by_width | 120+ | 29 / 30 | 96.7 % | [83.3, 99.4] | [86.4, 100.0] | 169.4 | 3.64 |
| legibility_by_range | 0-5 | 107 / 109 | 98.2 % | [93.6, 99.5] | [95.1, 100.0] | 101.3 | 4.42 |
| legibility_by_range | 5-10 | 191 / 231 | 82.7 % | [77.3, 87.0] | [72.3, 87.9] | 80.1 | 6.71 |
| legibility_by_range | 10-15 | 36 / 110 | 32.7 % | [24.7, 41.9] | [27.3, 43.4] | 46.2 | 11.74 |
| legibility_by_range | 15-20 | 0 / 45 | 0.0 % | [0.0, 7.9] | degenerate (k = 0 or k = n) | 35.7 | 17.13 |
| legibility_by_range | 20+ | 0 / 0 | - | - | - | - | - |
| system_by_width | <40 | 0 / 0 | - | - | - | - | - |
| system_by_width | 40-50 | 1 / 8 | 12.5 % | [2.2, 47.1] | - | 45.2 | 12.66 |
| system_by_width | 50-60 | 6 / 21 | 28.6 % | [13.8, 50.0] | [8.3, 58.8] | 55.5 | 10.82 |
| system_by_width | 60-80 | 27 / 89 | 30.3 % | [21.8, 40.5] | [19.5, 47.1] | 73.3 | 7.97 |
| system_by_width | 80-120 | 107 / 187 | 57.2 % | [50.1, 64.1] | [48.0, 63.0] | 92.8 | 5.18 |
| system_by_width | 120+ | 20 / 29 | 69.0 % | [50.8, 82.7] | [35.3, 88.1] | 168.4 | 3.64 |
| system_by_range | 0-5 | 59 / 107 | 55.1 % | [45.7, 64.2] | [42.5, 65.2] | 101.2 | 4.42 |
| system_by_range | 5-10 | 94 / 191 | 49.2 % | [42.2, 56.3] | [42.6, 58.4] | 82.3 | 6.46 |
| system_by_range | 10-15 | 8 / 36 | 22.2 % | [11.7, 38.1] | [8.7, 46.2] | 55.7 | 10.93 |
| system_by_range | 15-20 | 0 / 0 | - | - | - | - | - |
| system_by_range | 20+ | 0 / 0 | - | - | - | - | - |

## 6. Clustering (`tables/clustering_icc.csv`, `stats_full.json -> icc`)

| level | indicator | ICC rho | 95 % cluster bootstrap (approx.) | consistent with 0? | clusters | units | m_w | Kish DEFF at rho-hat [range over rho's interval] | n_eff at rho-hat [range] |
|---|---|---|---|---|---|---|---|---|---|
| sighting_in_track | accepted sighting read == truth (readable tracks, clusters = tracks) | 0.3909 | [0.2981, 0.4653] | no | 310 | 21609 | 643.4 | 252.09 [192.51, 299.93] | 85.7 [72.0, 112.2] |
| track_in_clip_consensus | consensus correct (readable tracks; no accepted read = 0), clusters = clips | 0.0311 | [-0.0449, 0.1362] | yes | 39 | 334 | 40.1 | 2.22 [1.00, 6.33] | 150.8 [52.8, 334.0] |
| track_in_clip_consensus_K | consensus correct (K tracks with >= 1 accepted read), clusters = clips | 0.0443 | [-0.0408, 0.1753] | yes | 39 | 310 | 33.1 | 2.42 [1.00, 6.62] | 128.1 [46.8, 310.0] |
| track_in_clip_readable | readable by eye (readable/partial/cannot_read tracks), clusters = clips | 0.0539 | [-0.0048, 0.1495] | yes | 40 | 495 | 60.5 | 4.20 [1.00, 9.89] | 117.8 [50.0, 495.0] |

- **Tracks within clips:** the ICCs (0.031 consensus, 0.054 readable-by-eye) are small and their cluster-bootstrap intervals include 0: the data are consistent with no clip effect at all. The point DEFF (2.22 and 4.20) and n_eff (150.8, 117.8) are therefore not properties of the data: over rho's interval DEFF ranges 1.0-6.3 (consensus) and 1.0-9.9 (readable). Because m_w is large (one clip holds about 30 % of the tracks), even a small rho gives a large DEFF; the variance inflation seen by the clip bootstrap itself (section 1: clip-bootstrap vs Wilson width) is smaller. Quote the ICC with its interval, not n_eff.
- **Sightings within tracks:** rho 0.391 [0.298, 0.465] is clearly positive: the track, not the sighting, is the unit; per-sighting rates need the track bootstrap.

Estimator: one-way random-effects ANOVA for unequal cluster sizes (Donner 1986; Ridout, Demetrio & Firth 1999), n0 = (N - sum m_i^2/N)/(k - 1), rho = (MSB - MSW)/(MSB + (n0 - 1) MSW); reported as is, truncated at 0 only inside DEFF = 1 + (m_w - 1) rho, m_w = sum m^2 / sum m, n_eff = N / DEFF. The headline `deff_track_in_clip`/`neff_track_in_clip` use the consensus indicator over readable tracks.

Simulation test of the estimator (beta-binomial clusters with known rho, 2000 data sets per row; it must pass before the estimator is used; `tables/icc_simulation_test.csv`):

| configuration | true rho | p | mean estimate | SD | bias | tolerance | pass |
|---|---|---|---|---|---|---|---|
| 40 clusters, clip-like sizes 1-60 | 0.0 | 0.3 | -0.0001 | 0.0075 | -0.0001 | 0.02 | True |
| 40 clusters, clip-like sizes 1-60 | 0.0 | 0.7 | 0.0001 | 0.0074 | +0.0001 | 0.02 | True |
| 40 clusters, clip-like sizes 1-60 | 0.05 | 0.3 | 0.0497 | 0.0188 | -0.0003 | 0.02 | True |
| 40 clusters, clip-like sizes 1-60 | 0.05 | 0.7 | 0.0497 | 0.0191 | -0.0003 | 0.02 | True |
| 40 clusters, clip-like sizes 1-60 | 0.2 | 0.3 | 0.1975 | 0.0482 | -0.0025 | 0.02 | True |
| 40 clusters, clip-like sizes 1-60 | 0.2 | 0.7 | 0.1993 | 0.0476 | -0.0007 | 0.02 | True |
| 300 clusters, track-like sizes 1-200 | 0.0 | 0.3 | -0.0000 | 0.0008 | -0.0000 | 0.006 | True |
| 300 clusters, track-like sizes 1-200 | 0.0 | 0.7 | -0.0000 | 0.0008 | -0.0000 | 0.006 | True |
| 300 clusters, track-like sizes 1-200 | 0.05 | 0.3 | 0.0501 | 0.0052 | +0.0001 | 0.006 | True |
| 300 clusters, track-like sizes 1-200 | 0.05 | 0.7 | 0.0500 | 0.0053 | -0.0000 | 0.006 | True |
| 300 clusters, track-like sizes 1-200 | 0.2 | 0.3 | 0.1998 | 0.0157 | -0.0002 | 0.006 | True |
| 300 clusters, track-like sizes 1-200 | 0.2 | 0.7 | 0.2001 | 0.0165 | +0.0001 | 0.006 | True |

The same estimator and every interval method reported here on the set's **real** cluster sizes (`tables/interval_coverage_real_sizes.csv`, `stats_full.json -> interval_coverage_real_sizes`; beta-binomial, 500 data sets x B = 1000 per row, seed 20261124; Monte Carlo SE of a coverage near 0.93 about 0.011). Coverage = share of simulated data sets whose 95 % interval contains the true value; 'boot var / true var' = mean bootstrap variance of p-hat over its simulated variance (below 1 = the bootstrap is too narrow). The estimator must stay unbiased on these sizes (asserted) and the Kish-adjusted Wilson must cover >= 0.90 for the clip patterns (asserted, since the report promotes it).

| cluster sizes | k | max size | true rho | p | mean rho-hat | median rho-hat | SD | coverage of p: clip/track bootstrap | Wilson (indep.) | Kish-adjusted Wilson | coverage of rho: cluster bootstrap | boot var / true var |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| clips: readable tracks per clip (consensus indicator) | 39 | 99 | 0.0 | 0.5 | 0.0005 | -0.0007 | 0.0267 | 0.946 | 0.942 | 0.960 | 0.926 | 1.08 |
| clips: readable tracks per clip (consensus indicator) | 39 | 99 | 0.0 | 0.67 | -0.0018 | -0.0033 | 0.0275 | 0.924 | 0.938 | 0.946 | 0.916 | 0.95 |
| clips: readable tracks per clip (consensus indicator) | 39 | 99 | 0.03 | 0.5 | 0.0282 | 0.0249 | 0.0354 | 0.922 | 0.808 | 0.932 | 0.908 | 0.83 |
| clips: readable tracks per clip (consensus indicator) | 39 | 99 | 0.03 | 0.67 | 0.0304 | 0.0291 | 0.0371 | 0.914 | 0.822 | 0.928 | 0.916 | 0.87 |
| clips: readable tracks per clip (consensus indicator) | 39 | 99 | 0.05 | 0.5 | 0.0507 | 0.0452 | 0.0417 | 0.908 | 0.710 | 0.932 | 0.916 | 0.74 |
| clips: readable tracks per clip (consensus indicator) | 39 | 99 | 0.05 | 0.67 | 0.0480 | 0.0434 | 0.0424 | 0.908 | 0.742 | 0.932 | 0.906 | 0.75 |
| clips: readable tracks per clip (consensus indicator) | 39 | 99 | 0.2 | 0.5 | 0.2081 | 0.1964 | 0.0866 | 0.892 | 0.448 | 0.944 | 0.920 | 0.66 |
| clips: readable tracks per clip (consensus indicator) | 39 | 99 | 0.2 | 0.67 | 0.1915 | 0.1779 | 0.0885 | 0.926 | 0.472 | 0.966 | 0.872 | 0.71 |
| clips: readable/partial/cannot tracks per clip (readable-by-eye indicator) | 40 | 150 | 0.0 | 0.5 | -0.0001 | -0.0013 | 0.0185 | 0.926 | 0.948 | 0.958 | 0.918 | 1.04 |
| clips: readable/partial/cannot tracks per clip (readable-by-eye indicator) | 40 | 150 | 0.0 | 0.67 | 0.0017 | 0.0008 | 0.0191 | 0.944 | 0.962 | 0.976 | 0.936 | 1.20 |
| clips: readable/partial/cannot tracks per clip (readable-by-eye indicator) | 40 | 150 | 0.03 | 0.5 | 0.0305 | 0.0261 | 0.0298 | 0.936 | 0.796 | 0.932 | 0.902 | 0.88 |
| clips: readable/partial/cannot tracks per clip (readable-by-eye indicator) | 40 | 150 | 0.03 | 0.67 | 0.0295 | 0.0265 | 0.0283 | 0.910 | 0.746 | 0.916 | 0.882 | 0.74 |
| clips: readable/partial/cannot tracks per clip (readable-by-eye indicator) | 40 | 150 | 0.05 | 0.5 | 0.0520 | 0.0479 | 0.0400 | 0.912 | 0.654 | 0.940 | 0.872 | 0.75 |
| clips: readable/partial/cannot tracks per clip (readable-by-eye indicator) | 40 | 150 | 0.05 | 0.67 | 0.0496 | 0.0470 | 0.0348 | 0.936 | 0.674 | 0.932 | 0.886 | 0.76 |
| clips: readable/partial/cannot tracks per clip (readable-by-eye indicator) | 40 | 150 | 0.2 | 0.5 | 0.1984 | 0.1861 | 0.0834 | 0.916 | 0.394 | 0.966 | 0.900 | 0.62 |
| clips: readable/partial/cannot tracks per clip (readable-by-eye indicator) | 40 | 150 | 0.2 | 0.67 | 0.1949 | 0.1847 | 0.0810 | 0.898 | 0.378 | 0.948 | 0.880 | 0.65 |
| tracks: accepted sightings per K track (per-sighting indicator) | 310 | 2243 | 0.0 | 0.5 | 0.0001 | 0.0000 | 0.0011 | 0.932 | 0.932 | 0.946 | 0.948 | 0.92 |
| tracks: accepted sightings per K track (per-sighting indicator) | 310 | 2243 | 0.0 | 0.67 | 0.0000 | -0.0000 | 0.0011 | 0.958 | 0.962 | 0.970 | 0.964 | 1.07 |
| tracks: accepted sightings per K track (per-sighting indicator) | 310 | 2243 | 0.03 | 0.5 | 0.0303 | 0.0291 | 0.0073 | 0.924 | 0.332 | 0.944 | 0.906 | 0.81 |
| tracks: accepted sightings per K track (per-sighting indicator) | 310 | 2243 | 0.03 | 0.67 | 0.0299 | 0.0293 | 0.0073 | 0.936 | 0.346 | 0.958 | 0.902 | 0.94 |
| tracks: accepted sightings per K track (per-sighting indicator) | 310 | 2243 | 0.05 | 0.5 | 0.0495 | 0.0481 | 0.0118 | 0.904 | 0.318 | 0.952 | 0.886 | 0.90 |
| tracks: accepted sightings per K track (per-sighting indicator) | 310 | 2243 | 0.05 | 0.67 | 0.0499 | 0.0487 | 0.0120 | 0.918 | 0.292 | 0.942 | 0.854 | 0.81 |
| tracks: accepted sightings per K track (per-sighting indicator) | 310 | 2243 | 0.2 | 0.5 | 0.1992 | 0.1958 | 0.0367 | 0.942 | 0.146 | 0.960 | 0.912 | 0.91 |
| tracks: accepted sightings per K track (per-sighting indicator) | 310 | 2243 | 0.2 | 0.67 | 0.1986 | 0.1947 | 0.0400 | 0.918 | 0.118 | 0.956 | 0.890 | 0.90 |

Reading: with one dominant clip the clip percentile bootstrap is too narrow (coverage about 0.91-0.93 and bootstrap variance below the true variance once rho > 0), the ICC's own bootstrap interval undercovers in the same way, and Wilson over tracks is far too narrow once rho > 0. All clip-level bootstrap intervals in this report are therefore labelled approximate; the Kish-adjusted Wilson is the clustered interval to quote for track proportions, with the excl.-00022 column as the sensitivity check.

## 7. Sensitivity (`tables/sensitivity.csv`, `stats_full.json -> sensitivity`)

| metric | all | excl_clip_00022 | excl_timelapse | excl_extrapolated_tracks |
|---|---|---|---|---|
| n_cards | 545 | 385 | 286 | 545 |
| n_tracks | 540 | 381 | 282 | 540 |
| n_clips | 40 | 39 | 37 | 40 |
| n_readable | 334 | 235 | 165 | 334 |
| K | 310 | 226 | 161 | 310 |
| A_trk | 0.5194 | 0.5177 | 0.5155 | 0.5194 |
| A_trk_clipboot | [0.458, 0.584] | [0.441, 0.599] | [0.419, 0.622] | [0.458, 0.584] |
| endtoend | 0.4820 | 0.4979 | 0.5030 | 0.4820 |
| endtoend_clipboot | [0.434, 0.557] | [0.427, 0.575] | [0.409, 0.604] | [0.434, 0.557] |
| alert_hit | 0.6737 | 0.7064 | 0.7030 | 0.6737 |
| review_vote_rate | 0.5090 | 0.5149 | 0.5091 | 0.5090 |
| module_consensus_rate | 0.2305 | 0.2681 | 0.3636 | 0.2305 |
| per_sighting_rate | 0.6492 | 0.6128 | 0.6298 | 0.6492 |
| per_sighting_trackboot | [0.545, 0.729] | [0.504, 0.697] | [0.511, 0.719] | [0.545, 0.729] |
| cer | 0.0833 | 0.0965 | 0.0945 | 0.0833 |
| icc_sighting_in_track | 0.3909 | 0.3870 | 0.4148 | 0.3909 |
| icc_track_in_clip_consensus | 0.0311 | 0.0443 | 0.0788 | 0.0311 |
| icc_track_in_clip_consensus_boot | [-0.045, 0.136] | [-0.057, 0.167] | [-0.074, 0.221] | [-0.045, 0.136] |
| icc_track_in_clip_readable | 0.0539 | 0.0798 | 0.1137 | 0.0539 |
| deff_track_in_clip | 2.2152 | 1.6336 | 1.4662 | 2.2152 |
| kappa_blind | 0.9187 | 0.8946 | 0.8830 | 0.9187 |
| blind_agreement | 0.9630 | 0.9487 | 0.9394 | 0.9630 |
| A_trk Kish-adjusted Wilson | [43.4, 60.4] | [43.0, 60.5] | [41.9, 61.1] | [43.4, 60.4] |
| endtoend Kish-adjusted Wilson | [40.4, 56.1] | [41.7, 57.9] | [41.2, 59.4] | [40.4, 56.1] |
| alert_hit Kish-adjusted Wilson | [61.4, 72.8] | [64.2, 76.4] | [62.4, 77.1] | [61.4, 72.8] |
| human_readable_share Kish-adjusted Wilson | [58.6, 75.3] | [59.7, 75.5] | [57.9, 74.6] | [58.6, 75.3] |
| legibility slope [clip boot] | 7.27 [5.61, 9.13] | 6.53 [5.35, 8.74] | 7.16 [5.57, 9.57] | 7.27 [5.61, 9.13] |
| legibility_w50_px [clip boot] | 57.4 [54.6, 59.4] | 57.6 [54.0, 60.1] | 56.1 [52.6, 59.4] | 57.4 [54.6, 59.4] |
| legibility_w90_px [clip boot] | 77.7 [70.9, 86.0] | 80.6 [71.0, 87.7] | 76.3 [68.0, 85.0] | 77.7 [70.9, 86.0] |
| system slope [clip boot] | 1.35 [-0.12, 3.09] | 0.65 [-0.34, 2.01] | 0.45 [-0.67, 2.15] | 1.35 [-0.12, 3.09] |
| system_w50_px [clip boot] | 92.7 [62.9, inf]; not supported (interval unbounded) | 90.1 [53.3, inf]; not supported (interval unbounded) | 87.5 [28.1, inf]; not supported (interval unbounded) | 92.7 [62.9, inf]; not supported (interval unbounded) |
| system_w90_px [clip boot] | 472.7 [179.4, inf]; not supported (interval unbounded; extrapolated: 1 track(s) at or above) | not reached in the observed range (> max w_max 502 px) [244.4, inf]; not supported (interval unbounded; extrapolated: 0 track(s) at or above; outside observed range) | not reached in the observed range (> max w_max 502 px) [218.9, inf]; not supported (interval unbounded; extrapolated: 0 track(s) at or above; outside observed range) | 472.7 [179.4, inf]; not supported (interval unbounded; extrapolated: 1 track(s) at or above) |

A width outside the observed w_max range is shown as 'not reached in the observed range' (the fitted curve is nearly flat there; the numbers behind it, e.g. thousands of px, would be wider than the 3840-px frame and mean nothing physically); the raw values stay in `tables/sensitivity.csv` and every width's interval, in-range and support flags are in `tables/sensitivity_widths_and_intervals.csv`. 'Not supported' = interval unbounded, outside the observed range or fewer than 10 tracks at or above.

No sighting in the set is beyond the calibrated 59.47 deg (the geometry provenance reports 0 extrapolated rows), so the third column equals the full set.

## 8. Label reliability: blind audit (`tables/blind_confusion.csv`, `stats_full.json -> blind_audit`)

54 blind cards: the rater's (R1) blind reading (crops only, before any model read was shown) versus his final review of the same card. Intra-rater (the same rater twice, under different information), not inter-rater. Final category = the card's own verdict (top-1 / other candidate / typed truth = full; no card has a truth only via `truth_from`).

| blind \ final | full | partial | cannot_read | not_a_plate | two_vehicles |
|---|---|---|---|---|---|
| full | 38 | 0 | 0 | 0 | 0 |
| partial | 2 | 4 | 0 | 0 | 0 |
| cannot_read | 0 | 0 | 2 | 0 | 0 |
| not_a_plate | 0 | 0 | 0 | 6 | 0 |
| two_vehicles | 0 | 0 | 0 | 0 | 2 |

- Percent agreement 96.3 %; Cohen's kappa 0.919, card bootstrap 95 % [0.778, 1.000] (B = 10,000; 0 undefined replicates); Landis & Koch: almost perfect (interval spans substantial to almost perfect).
- Cards full in both: 38; exact string agreement 31/38 = 81.6 % [66.6, 90.8]; character agreement (1 - CER) 96.67 % (8 edits over 240 characters).
- Anchoring check (as cmd_stats): blind reading = model top-1 on 19 cards; final truth = model top-1 on 21 cards.

## 9. Error anatomy of wrong consensus reads (`tables/error_anatomy_tracks.csv`, `tables/error_substitution_pairs.csv`, `stats_full.json -> error_anatomy`)

- Readable tracks in K whose consensus is wrong: 149 (of which 45 are ties for the top count, which have no consensus string to dissect).
- Edit distance of the wrong consensus to the truth (non-tie): {1: 65, 2: 29, 3: 7, 4: 2, 5: 1}.
- Patterns (extended look-alike list, this script's 30 pairs): {'tie': 45, 'substitution(s), not all look-alike': 27, 'look-alike substitution(s) only': 26, 'mixed edits': 19, 'dropped last char': 16, 'deletion(s) only': 8, 'dropped first char': 8}.
- Patterns with only the five look-alike pairs the spec names (0/D, 8/B, 1/I, 5/S, 2/Z): {'tie': 45, 'substitution(s), not all look-alike': 43, 'mixed edits': 19, 'dropped last char': 16, 'look-alike substitution(s) only': 10, 'deletion(s) only': 8, 'dropped first char': 8}. Thesis wording should quote the core-pair count (10 tracks) and give the extended count (26) only with the list as a footnote: the extended list includes loose pairs (e.g. 0/U, 0/8, 6/8, H/M, Y/V, 1/7, 7/T).
- Operations over all wrong consensus reads (alignment truth -> read; deletion = truth character missing): {'substitution': 96, 'deletion': 59, 'insertion': 2}; dropped first character 8, dropped last 16.
- Two different failure modes (review fix): in 47 of the 104 non-tie wrong consensus reads the truth was among the track's accepted reads but **lost the vote** (rank of the truth among the distinct accepted reads: {2: 26, 3: 9, 4: 4, 5: 4, 7: 1, 9: 1, 12: 2}); in 16 of the 45 ties the truth was **tied for first and lost to the tie rule** (a further 1 ties had the truth among the accepted reads below the tied top). Together 64 of 149 wrong tracks had the truth among their accepted reads. The supplementary tie-broken A_trk (section 1) shows what the tie rule alone costs.

Substitutions (truth character -> read character), most frequent first:

| truth | read | n | look-alike (extended list) | look-alike (spec core pairs) |
|---|---|---|---|---|
| 8 | B | 7 | yes | yes |
| 0 | D | 7 | yes | yes |
| V | Y | 4 | yes |  |
| 6 | 8 | 3 | yes |  |
| M | H | 2 | yes |  |
| N | W | 2 |  |  |
| X | K | 2 | yes |  |
| 7 | T | 2 | yes |  |
| S | 5 | 2 | yes | yes |
| I | 1 | 2 | yes | yes |
| 0 | 4 | 2 |  |  |
| T | 7 | 2 | yes |  |
| 1 | 7 | 2 | yes |  |
| 1 | T | 2 | yes |  |
| A | 2 | 2 |  |  |
| B | 8 | 2 | yes | yes |
| I | T | 2 |  |  |
| U | 0 | 2 | yes |  |
| 6 | G | 2 | yes |  |
| 6 | 5 | 2 |  |  |
| 5 | 6 | 1 |  |  |
| W | V | 1 |  |  |
| V | 7 | 1 |  |  |
| H | B | 1 |  |  |
| B | 3 | 1 |  |  |

Look-alike pairs (unordered) used for the label: 0/D, 0/O, 0/Q, 0/U, D/O, 8/B, 1/I, 1/L, 1/7, 1/T, 7/T, 5/S, 2/Z, 6/G, C/G, U/V, M/N, H/N, H/M, E/F, P/R, K/X, 3/8, 4/A, Y/V, W/M, B/E, 6/8, 9/8, 0/8. 2 readable truth(s) contain the letter O, which LPRNet's US charset does not have.

## 10. Per-sighting exact-read rate over the field of view (`tables/fov_bins_*.csv`, `stats_full.json -> fov_bins`)

- raw: 28 occupied cells of 320x270 px, 20 with >= 30 sightings and >= 5 tracks; their rates range 0.134-0.973.
- rectified: 28 occupied cells of 400x400 px, 18 with >= 30 sightings and >= 5 tracks; their rates range 0.398-0.975.

## 11. By clip (`tables/by_clip.csv`, `stats_full.json -> by_clip`)

| clip | time-lapse | cards | tracks | readable | K | consensus correct | alert hit | partial | cannot | not plate | mixed | accepted sightings (readable) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 20261011_133945_00021_T_A.MP4 | 1 | 53 | 53 | 37 | 33 | 19 | 27 | 7 | 8 | 1 | 0 | 488 |
| 20261011_142445_00022_T_A.MP4 | 1 | 160 | 159 | 99 | 84 | 44 | 59 | 13 | 38 | 6 | 3 | 5396 |
| 20261011_172445_00026_T_A.MP4 | 1 | 46 | 46 | 33 | 32 | 15 | 23 | 8 | 5 | 0 | 0 | 1437 |
| 20261013_130520_00115_N_A.MP4 | 0 | 23 | 19 | 13 | 12 | 12 | 12 | 0 | 1 | 5 | 0 | 2391 |
| 20261013_171724_00336_N_A.MP4 | 0 | 12 | 12 | 4 | 4 | 1 | 3 | 3 | 4 | 1 | 0 | 165 |
| 20261013_171824_00337_N_A.MP4 | 0 | 17 | 17 | 11 | 10 | 2 | 3 | 1 | 4 | 1 | 0 | 129 |
| 20261013_171924_00338_N_A.MP4 | 0 | 13 | 13 | 10 | 10 | 7 | 9 | 0 | 3 | 0 | 0 | 1170 |
| 20261013_172024_00339_N_A.MP4 | 0 | 7 | 7 | 4 | 4 | 1 | 2 | 2 | 1 | 0 | 0 | 224 |
| 20261013_172124_00340_N_A.MP4 | 0 | 9 | 9 | 7 | 7 | 3 | 6 | 0 | 0 | 2 | 0 | 731 |
| 20261013_172224_00341_N_A.MP4 | 0 | 10 | 10 | 6 | 6 | 2 | 5 | 3 | 0 | 1 | 0 | 447 |
| 20261013_172324_00342_N_A.MP4 | 0 | 6 | 6 | 4 | 4 | 2 | 2 | 2 | 0 | 0 | 0 | 341 |
| 20261013_172424_00343_N_A.MP4 | 0 | 6 | 6 | 5 | 5 | 3 | 3 | 0 | 0 | 1 | 0 | 254 |
| 20261013_172645_00344_N_A.MP4 | 0 | 4 | 4 | 0 | 0 | 0 | 0 | 0 | 1 | 3 | 0 | 0 |
| 20261013_172745_00345_N_A.MP4 | 0 | 4 | 4 | 4 | 3 | 3 | 3 | 0 | 0 | 0 | 0 | 43 |
| 20261013_173018_00347_N_A.MP4 | 0 | 3 | 3 | 2 | 2 | 2 | 2 | 0 | 1 | 0 | 0 | 146 |
| 20261013_173213_00349_N_A.MP4 | 0 | 8 | 8 | 6 | 6 | 2 | 4 | 0 | 1 | 1 | 0 | 78 |
| 20261013_173313_00350_N_A.MP4 | 0 | 3 | 3 | 1 | 1 | 1 | 1 | 0 | 2 | 0 | 0 | 40 |
| 20261013_173413_00351_N_A.MP4 | 0 | 4 | 4 | 2 | 2 | 0 | 0 | 0 | 1 | 1 | 0 | 13 |
| 20261013_173513_00352_N_A.MP4 | 0 | 8 | 8 | 4 | 3 | 1 | 2 | 0 | 1 | 2 | 1 | 246 |
| 20261013_173613_00353_N_A.MP4 | 0 | 3 | 3 | 2 | 2 | 1 | 2 | 0 | 1 | 0 | 0 | 155 |
| 20261013_173713_00354_N_A.MP4 | 0 | 10 | 10 | 3 | 3 | 0 | 2 | 2 | 4 | 1 | 0 | 425 |
| 20261013_173813_00355_N_A.MP4 | 0 | 18 | 18 | 10 | 10 | 4 | 6 | 2 | 5 | 1 | 0 | 187 |
| 20261013_173913_00356_N_A.MP4 | 0 | 26 | 26 | 12 | 12 | 6 | 7 | 5 | 7 | 2 | 0 | 1011 |
| 20261013_174013_00357_N_A.MP4 | 0 | 10 | 10 | 2 | 2 | 1 | 1 | 5 | 3 | 0 | 0 | 603 |
| 20261013_174113_00358_N_A.MP4 | 0 | 5 | 5 | 4 | 4 | 2 | 3 | 1 | 0 | 0 | 0 | 393 |
| 20261013_174213_00359_N_A.MP4 | 0 | 7 | 7 | 6 | 6 | 2 | 4 | 0 | 1 | 0 | 0 | 328 |
| 20261013_174313_00360_N_A.MP4 | 0 | 9 | 9 | 4 | 4 | 4 | 4 | 1 | 1 | 3 | 0 | 415 |
| 20261013_174413_00361_N_A.MP4 | 0 | 4 | 4 | 3 | 3 | 2 | 3 | 0 | 1 | 0 | 0 | 163 |
| 20261013_174643_00364_N_A.MP4 | 0 | 8 | 8 | 4 | 4 | 1 | 2 | 0 | 2 | 2 | 0 | 245 |
| 20261013_183918_00410_N_A.MP4 | 0 | 5 | 5 | 3 | 3 | 1 | 1 | 2 | 0 | 0 | 0 | 83 |
| 20261013_184018_00411_N_A.MP4 | 0 | 12 | 12 | 4 | 4 | 2 | 3 | 3 | 4 | 0 | 1 | 253 |
| 20261013_184218_00413_N_A.MP4 | 0 | 6 | 6 | 4 | 4 | 3 | 4 | 0 | 0 | 2 | 0 | 366 |
| 20261013_184418_00415_N_A.MP4 | 0 | 14 | 14 | 10 | 10 | 5 | 8 | 0 | 0 | 4 | 0 | 862 |
| 20261013_185516_00420_N_A.MP4 | 0 | 1 | 1 | 1 | 1 | 1 | 1 | 0 | 0 | 0 | 0 | 348 |
| 20261013_185616_00421_N_A.MP4 | 0 | 2 | 2 | 2 | 2 | 2 | 2 | 0 | 0 | 0 | 0 | 295 |
| 20261013_190159_00422_N_A.MP4 | 0 | 3 | 3 | 3 | 3 | 2 | 2 | 0 | 0 | 0 | 0 | 1390 |
| 20261013_190259_00423_N_A.MP4 | 0 | 1 | 1 | 1 | 1 | 1 | 1 | 0 | 0 | 0 | 0 | 125 |
| 20261013_190359_00424_N_A.MP4 | 0 | 1 | 1 | 1 | 1 | 1 | 1 | 0 | 0 | 0 | 0 | 96 |
| 20261013_190834_00430_N_A.MP4 | 0 | 2 | 2 | 2 | 2 | 0 | 1 | 0 | 0 | 0 | 0 | 13 |
| 20261013_190934_00431_N_A.MP4 | 0 | 2 | 2 | 1 | 1 | 0 | 1 | 1 | 0 | 0 | 0 | 114 |

## 12. What the database's module fields mean (read from the code before use)

- **`vehicles.thesis_outcome` / `vehicles.thesis_consensus`** (set by `plate_label_review.py` `summarize_vehicle`, lines 686-697, from the run's `clip_tracks.csv`, which `read_rules.py evaluate_tracks` writes per plate track (src, NvDCF track id)). Per plate track, with the run's rules (`runs.read_rule`: score >= 0.5, 1-8 characters, no char-confidence floor; `runs.track_rule`: consensus = position_vote, min_share 0.5, min_position_agreement 1.0, max_gap_s 0.5, min_contiguous_s 0.5, min_cumulative_s 1.0, require any): the consensus string is a per-character vote weighted by each character's probability over the accepted readings of the modal length (length ties: larger summed score); share = the weakest position's winning vote fraction; supporting readings = accepted readings identical to the consensus; outcome 'read' if share >= 0.5, the supporting readings last >= 0.5 s contiguously (gaps <= 0.5 s) or >= 1.0 s cumulatively (video PTS), and no tie (in modal length or in any position's vote); 'partial' if accepted readings exist but that fails; 'no_read' if LPRNet ran but nothing was accepted. Per card: among the card's plate tracks the one with outcome 'read' and the most accepted readings (else the 'partial' one with the most), its full consensus string (not the '?'-masked partial string); 'n/a' if the card has no plate track in the file. So it is the module's own track output from ONE plate track of the card, not a vote over all the card's sightings.
- **`vehicles.pos_vote`** (`plate_label_review.py position_vote`, lines 602-620): the review tool's own position vote over the card's accepted reads (all reads if none accepted): modal length (ties: larger summed score, then the shorter length), then per position the character with the largest summed character probability (ties: the larger character). It is a display aid on the review page, not the module's output; it is not used in any metric here (`stats_full.json` has the card-level `pos_vote_correct` per track only in `track_pose_extra.csv`).
- The **review-tool vote** (`review_vote_rate`) is `cmd_stats`'s 'exact match': the candidate text with the largest summed `acc_rank_score` (sum of `lpr_all_score` of that text's accepted readings) over the track's cards. It differs from the consensus read (most frequent accepted read).

## 13. Definitions and choices (`stats_full.json -> definitions`)

- **track**: merge group of cards linked by verdicts.same_vehicle_as within one clip (union-find, root = lowest V number); never across clips (none exist; asserted)
- **category**: cmd_stats rule (plate_label_review.py 1.2.9 lines 2732-2757): mixed > readable/elsewhere > partial > cannot_read > not_a_plate; conflicting truths = hard error
- **consensus**: most frequent accepted read (sightings.accepted = 1) over all member sightings; a tie for the top count = no consensus (failure)
- **A_trk**: consensus == truth over K = readable tracks with >= 1 accepted read
- **endtoend**: consensus == truth over all readable tracks (no accepted read = miss)
- **alert_hit**: any accepted read == truth, over readable tracks (also over K in stats_full)
- **review_vote_rate**: text with the largest summed candidates.acc_rank_score (> 0) over members (tie: larger text in Python order), == truth, over readable tracks (cmd_stats 'exact match')
- **module_consensus_rate**: member card with most accepted reads (tie lowest V number); correct iff its thesis_outcome == 'read' and thesis_consensus == truth; over readable tracks
- **per_sighting_rate**: accepted sightings of readable tracks whose read == truth / accepted sightings of readable tracks (Eq. accuracy / model-pooled)
- **cer**: sum Levenshtein(read, truth) / sum len(truth) over accepted sightings of readable tracks (Eq. model-cer)
- **human_readable_share**: readable / (readable + partial + cannot_read) tracks
- **pose_at_closest_approach**: the closest OBSERVED sighting: the track's sighting with the smallest D_box_m from the geometry CSV (ties: earliest frame, then uid); when it is the track's first or last frame (stats_full closest_censoring) the true closest approach was not observed (frame or track end); el_close_deg is the camera-frame elevation (el_deg_cam); X, Y, Z are level-frame (pitch removed only)
- **kish_wilson**: Wilson interval on n_eff = n / DEFF, DEFF = 1 + (m_w - 1) max(0, rho_hat) with the cell's own one-way ANOVA ICC of the indicator over its clips (plug-in); the clustered track-level interval with the best simulated coverage on this set's clip sizes (section 6)
- **range_bin**: D_close_m (box chain) in [0,5), [5,10), [10,15), [15,20), [20, inf) m
- **theta_bin**: field angle at closest approach in [0,10), ..., [40, inf) deg
- **width_bin**: track maximum box width w_max_px (4K source px): <40, [40,50), [50,60), [60,80), [80,120), >=120
- **plan_bin**: vehicles.range_bin (on-axis width model 627.6 m*px / w_max) of the member card with the smallest range_m (tie lowest V number)
- **wilson**: thesis Eq. model-wilson, z = 1.96, over tracks treated as independent (ignores clip clustering)
- **clipboot**: percentile bootstrap (2.5/97.5, numpy linear), resampling the clips that hold the cell's denominator tracks with replacement, all their tracks kept, ratio of sums; B = 10,000; rng = numpy.random.default_rng(20261124) fresh for every interval; cells with < 10 clips get null + few_clusters; cells with k = 0 or k = n get null + clipboot_degenerate (the percentile interval collapses to a point); approximate: with these clip sizes it undercovers (section 6)
- **trackboot**: thesis Algorithm model-bootstrap (tracks resampled, all sightings kept), B = 10,000, same rng rule
- **icc**: one-way ANOVA estimator for unequal cluster sizes, binary outcome; reported as is (may be negative); truncated at 0 only inside DEFF; 95 % interval = cluster percentile bootstrap, B = 10,000
- **deff_track_in_clip**: Kish 1 + (m_w - 1) max(0, rho) with m_w = sum m^2 / sum m over clips, rho = icc_track_in_clip_consensus (readable tracks); neff = n_readable / DEFF
- **logistic**: ML logistic regression of the indicator on log(w_max_px) (scipy.optimize trust-exact, analytic gradient and Hessian, centred at log 60 px); w50/w90 = widths at P = 0.5/0.9; clip-cluster bootstrap B = 2000 (seed 20261124); legibility population = readable/partial/cannot_read tracks, system population = readable tracks with indicator endtoend_correct
- **kappa**: Cohen's kappa over the 54 blind cards (card level, the card's own final verdict), 5 categories; bootstrap resamples cards, B = 10,000; Landis & Koch (1977) bands

## 14. Where the spec was ambiguous and what this implementation chose (`stats_full.json -> ambiguities`)

- headline.json must have exactly the spec-8 keys, yet every output must record input and code sha256: headline.json holds only the spec keys; PROVENANCE.json lists every output's sha256 with all input sha256 and the code sha256; stats_full.json, STATS-RESULTS.md and the PNG metadata embed them too; CSVs rely on PROVENANCE.json.
- Denominators of alert_hit, review_vote_rate and module_consensus_rate: all readable tracks (as cmd_stats; no accepted read = miss); the /K versions are in stats_full.json (alert_hit_over_K, module_consensus_over_K).
- module_consensus: correct only if the chosen card's thesis_outcome is 'read' AND thesis_consensus equals the truth (a 'partial' outcome is not a module read); card = member with most accepted reads (tie lowest V number) as the spec says, which differs from cmd_stats (best among members whose outcome is 'read'); the string-equal-any-outcome variant is in track_pose_extra.csv.
- Consensus ties (45 readable tracks) are failures per spec; in the error anatomy they are counted separately (no consensus string to dissect); a SUPPLEMENTARY A_trk with ties broken by summed score is reported, never headline.
- track_outcomes.consensus_correct is blank for readable tracks with no accepted read (not in K); endtoend_correct is 0 for them; truth-dependent columns are blank for non-readable tracks.
- width_bin uses the track's maximum box width over all its sightings (w_max_px, the regressor of spec 6), not the width at closest approach (w_close_px, in track_pose_extra.csv).
- el_close_deg is the camera-frame elevation el_deg_cam; the level-frame elevation is el_level_close_deg (extra file); X/Y/Z are the CSV's level-frame values.
- Closest approach uses the CSV's D_box_m (3 decimals); ties -> earliest frame, then uid; it is taken over all member cards' sightings of a merged track. It is the closest OBSERVED sighting; when it is the track's first or last frame (close_at_first_frame / close_at_last_frame in track_pose_extra.csv) the true closest approach was cut off.
- The 20+ m range bin and 40+ deg field-angle bin are open-ended; bins are half-open [lo, hi).
- ICC (a) clusters = the K readable tracks with >= 1 accepted sighting; ICC (b) consensus indicator over all readable tracks with no read = 0 (headline; the K-only version is in stats_full); readable-by-eye indicator over readable/partial/cannot_read tracks. deff/neff_track_in_clip use the headline consensus ICC with N = n_readable.
- Clip bootstrap resamples only the clips that hold the cell's denominator tracks; cells with < 10 such clips get null clip intervals + few_clusters (Wilson kept); the same rule is applied to per-sighting clip intervals; track bootstraps are always computed (>= 2 tracks) and flagged few_tracks below 10.
- Every interval starts a fresh numpy.random.default_rng(20261124) (reproducible regardless of order; intervals that resample the same clip set therefore share draws).
- Percentile intervals use numpy's default linear interpolation; logistic width intervals use the inverted-CDF order statistic so that +inf replicates (curve never reaching 50/90 %) are kept rather than dropped.
- Logistic populations: legibility = readable/partial/cannot_read tracks (y = readable); system = readable tracks (y = end-to-end consensus correct, no read = 0). Only the fits on log(w_max) are made (spec); versus D_close only binned points are given. Non-converged bootstrap fits would be counted and excluded (0 occurred).
- Blind audit categories: a blind string with '?' = partial, without = full; final = the card's own verdict (card level, not track level; mixed <-> two vehicles); no card has a truth only via truth_from. Kappa replicates with pe = 1 would be excluded and counted (0 occurred).
- human_readable_share = readable / (readable + partial + cannot_read) tracks of the cell.
- plan_bin = vehicles.range_bin of the member card with the smallest range_m (tie lowest V number).
- Sensitivity (iii) equals the full set: the geometry has no sighting beyond 59.47 deg. In each sensitivity subset the blind kappa uses the blind cards of the kept tracks.
- Field-of-view bins: raw 320x270 px cells (12x8 grid of the 3840x2160 frame, edge-based box centres); rectified 400x400 px cells aligned on the distortion centre; population = accepted sightings of readable tracks; greyed if < 30 sightings or < 5 tracks.
- Error anatomy: Levenshtein alignment truth -> consensus with a fixed backtrace preference (diagonal, deletion, insertion); the look-alike pair list is this script's choice (listed in the report) and the pattern counts are also given with only the spec's five core pairs; the truth's rank among the distinct accepted reads is 1 + the number of reads with a strictly larger count (rank 1 occurs only in ties: truth tied for first, lost to the tie rule, reported separately from the non-tie vote losses).
- Intervals beyond the spec (review fix): Kish-adjusted Wilson on n_eff (plug-in ICC of the cell) for track proportions; a clip or track bootstrap of a cell with k = 0 or k = n is reported as degenerate (null) rather than as the collapsed point interval; cells with K < 10 report per-sighting rates and CER as counts only.
- Geometry check covers all 45,081 rows (not a sample), recomputed from the full-precision DB boxes with the provenance's k_w, k_h and per-date pitch; cx_px/cy_px are written with 2 decimals so they are checked to 0.0051 px.
- String comparisons are exact (no O->0 folding as in cmd_stats' secondary column); 2 readable truths contain the letter O, which LPRNet cannot output.

## 15. Checks run

- Geometry columns of `sightings.csv`: all 45,081 rows recomputed from the full-precision telemetry boxes (`telemetry/clip.jsonl.gz`, the values the label database holds) through `rp_common.box_to_calib` + `box_geometry` + the box-chain k (provenance) and pitch; max |difference| per column: theta_deg 5.0e-04, az_deg 5.0e-04, el_deg_cam 5.0e-04, el_deg_level 5.0e-04, D_w_m 5.0e-04, D_h_m 5.0e-04, D_box_m 5.0e-04, X_right_m 5.0e-04, Y_up_m 5.0e-04, Z_fwd_m 5.0e-04, cx_px 5.0e-03, cy_px 5.0e-03 (tolerance 1e-3).
- Raw px -> ray -> rectified -> ray -> raw px round trip: max error 9.4e-13 px over all sightings (tolerance 1e-6).
- Public tables: every input's sha256 identical before and after; telemetry sha256 equal to the geometry provenance; card read counts and maximum widths agree with the sightings; `sightings.csv` boxes, scores, reads and accepted flags agree with the telemetry and the run's read rule row by row; `tracks.csv` equals the merge groups and categories computed here.
- ICC estimator simulation test passed (section 6), also on the set's real cluster sizes, with the coverage of every interval method reported.

