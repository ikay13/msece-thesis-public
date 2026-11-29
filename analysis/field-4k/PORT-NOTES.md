# Port notes: `eval4k_stats.py` from the label database to the public tables

`eval4k_stats.py` in this folder is a port of the validated primary implementation of the 4K field-evaluation
statistics (private file, 2,233 lines, sha256 `d5057cb25fed816bacb57c4a34c878a582db55e66b9466dcd39c1736c88e5b9a`;
the same value is stored in the port as `PORT_OF_CODE_SHA256` and written to every provenance block). The
validated implementation read a SQLite label database and the review page's embedded JSON. The port reads the
published files instead. Only the input layer, the provenance texts and the rater's name in one sentence of the
report (region 15) changed. Every computation line is byte-identical: constants, seeds (`SEED = 20261124`),
bootstrap sizes (`B_MAIN = 10_000`, `B_LOGIT = 2_000`, `COV_NSIM = 500`, `COV_B = 1000`), the metric engine, the
intervals, the ICC estimator and its simulation tests, the logistic fits, the error anatomy, the tables, the
figures and the plate-string scan of the outputs.

Port file: sha256 `384c2571a91ebdc26520865cd0074aa3d8bb56fd6f4eb031f57c174f65aee027`, 2,353 lines, LF line ends
(the private file has CRLF). `diff --strip-trailing-cr <private file> eval4k_stats.py` gives exactly the 25 hunks
grouped in the table below; nothing else differs.

## Changed regions

Line numbers are those of the port.

| # | Lines | What changed | Why |
|---|---|---|---|
| 1 | 2-18 | Module docstring: describes the port and what changed, the run command from the repository root and the output folder. | The old docstring gave an absolute run path and described the database rules. |
| 2 | 25, 30 | `import gzip` added; `import sqlite3` removed. | The telemetry is read from `clip.jsonl.gz`; no database is opened. |
| 3 | 39-72 | Paths: `REPO`, `OUT = analysis/field-4k/out`, `DATA`, `CAL`; the input map `INP` lists the public files (below); `PORT_OF_CODE_SHA256`; helper `rel()` for repository-relative paths. The location assert now checks that the file sits in `analysis/field-4k`. | Repository-relative inputs; outputs only in `out/`; no absolute path in any output. |
| 4 | 561-660 | New function `load_public_tables()`. | Rebuilds the database structures from the public files (column map below). |
| 5 | 669 | `OUT.mkdir(exist_ok=True)` before the existing `TABLES.mkdir` / `FIGS.mkdir`. | `out/` is git-ignored and does not exist in a fresh clone. |
| 6 | 674-676 | `sys.path` gets `calibration/python` (for `camera_model.py`) and this folder (for the `rp_common.py` excerpt). The assert loop on the output folders of the private `rp_common.py` is removed. | The excerpt creates no folders on import, so there is nothing to assert. |
| 7 | 700-702 | The database read (`sqlite3.connect(...?mode=ro)` and seven `SELECT *`) is replaced by `load_public_tables()`; one log line reports the telemetry sha256. | Same structures `V, verd, cand, S, clips_tab, runs` from the public files; the `meta` table is not published (see 11). |
| 8 | 785-792 | New check after the category block: `tracks.csv` must hold exactly the merge groups, members, categories and truths computed here. | Ties the published track table to the validated rule. |
| 9 | 795 | The review-page JSON read (HTML file, regular expression, `json.loads`) is replaced by `page = {"rows": page_rows}`. | The page is not published; the three fields read from it (`rbin`, `clip`, `plan[0]`) are columns of `cards.csv`. |
| 10 | 803-808 | `G` and `Rd` are both read from `sightings.csv` (`G` without the `read` column). The `dtype` entries of the two absent columns and the assert `alias_of == ""` / `label_vehicle_id == vehicle_id` are removed. | `sightings.csv` is the geometry CSV plus `read`, without `alias_of`, `label_vehicle_id` and `wall_time_local`; the export asserted both conditions on every row before dropping the columns. |
| 11 | 1508-1518 | The check "label database unchanged during the run" becomes "every input unchanged" (all 16 inputs re-hashed and compared). Provenance: repository-relative `code` and input paths; `port_of_code_sha256`; `inputs_unchanged_after_run`; `telemetry_decompressed_sha256`. Removed: `label_db_sha256_after`, `label_plan` (seed) and `label_plan_stop` (mid stop), which came from the unpublished `meta` table. | Provenance only. The plan seed `plan-20261124` and the mid stratum (312 cards, all labelled) are documented in `data/field-4k-2026-10/README.md` and `cards.csv`. |
| 12 | 1704 | `stats_full.json -> checks.label_db_unchanged` renamed `checks.inputs_unchanged` (value `true`). | There is no database in the port; the renamed check covers every input. |
| 13 | 1741-1742 | PNG metadata `Description`: the port's code sha256 and the `sightings.csv` sha256 instead of the database sha256. | Provenance only; the pixels are unchanged. |
| 14 | 1920-1925 | `STATS-RESULTS.md` line 3 (provenance sentence): names the public tables, the `sightings.csv` sha256 and the code sha256 of the port and of the ported file. | Provenance only. |
| 15 | 2220-2222 | `STATS-RESULTS.md` section 8 (blind audit), first sentence: the rater, named by first name in the validated file, becomes "the rater's (R1) blind reading"; a `# PORT` comment line is added and the two lines are re-wrapped. | The public tables name the single rater by the pseudonym `R1` (`labels.csv`, `blind_audit.csv`). Report wording only; no number changes. |
| 16 | 2335-2345 | `STATS-RESULTS.md` section 15 ("Checks run"), first and third bullets: name the public sources of the checked values (telemetry boxes; public-table checks) instead of the database. | The old bullets described checks on the database that the port does not run. |

## Inputs

| `INP` key | Public file | Replaces |
|---|---|---|
| `cards_csv` | `data/field-4k-2026-10/cards.csv` | database table `vehicles`; review page fields `rbin`, `clip`, `plan` |
| `labels_csv` | `data/field-4k-2026-10/labels.csv` | database table `verdicts` |
| `blind_audit_csv` | `data/field-4k-2026-10/blind_audit.csv` | `verdicts.blind_read` |
| `tracks_csv` | `data/field-4k-2026-10/tracks.csv` | (new cross-check only) |
| `candidates_csv` | `data/field-4k-2026-10/candidates.csv` | database table `candidates` |
| `sightings_csv` | `data/field-4k-2026-10/sightings.csv` | the private geometry and read tables; keys and `accepted` of table `sightings` |
| `clips_csv` | `data/field-4k-2026-10/clips.csv` | database table `clips`; `vehicles.src_w`, `src_h` |
| `provenance_json` | `data/field-4k-2026-10/sightings_provenance.json` | the private provenance file (same content; five absolute paths reduced to file names, plus a `_public_copy` note) |
| `telemetry_jsonl_gz` | `data/field-4k-2026-10/telemetry/clip.jsonl.gz` | `sightings.x, y, w, h, text, score` at full precision |
| `clip_tracks_json` | `data/field-4k-2026-10/telemetry/clip_tracks.json` | `runs.read_rule`, `runs.track_rule` |
| `run_json` | `data/field-4k-2026-10/telemetry/run.json` | `vehicles.proc_w` |
| `camera_model_py` | `calibration/python/camera_model.py` | same file; only its default calibration path differs |
| `calib_json` | `calibration/data/n4pro_scaramuzza_96img.json` | byte-identical (sha256 `57d60e77...`) |
| `rp_common_py` | `analysis/field-4k/rp_common.py` | excerpt of the range-prediction helpers (below) |
| `read_rules_py`, `read_rules_yml` | `analysis/read_rules.py`, `analysis/config/read_rules.yml` | byte-identical; also used by the loader to check every accepted flag |

Dropped from the input hash list: the source of the review tool and the analysis plan (neither is published; neither
was read by the computation, only hashed for provenance). `plate_tracks.csv` is not read: the statistics use only the
per-card module summary, which `cards.csv` carries.

## Column map used by `load_public_tables()`

| Database field (name kept in memory) | Public source |
|---|---|
| `vehicles.vehicle_id, clip_id, src` | `cards.csv` `vehicle_id, clip_id, file_name` |
| `vehicles.n_accepted, w_max` | `cards.csv` `n_accepted, w_max_px` (full precision) |
| `vehicles.range_m, range_bin` | `cards.csv` `plan_range_m, plan_range_bin` |
| `vehicles.thesis_outcome, thesis_consensus` | `cards.csv` `module_outcome, module_consensus` |
| `vehicles.pos_vote, top1, blind` | `cards.csv` `position_vote, top1_read, blind_audit` |
| `vehicles.src_w, src_h` | `clips.csv` `width, height` of the card's clip |
| `vehicles.proc_w` | `telemetry/run.json` `proc_w` |
| `vehicles.status` | not published: set to `review` for every card that has a `labels.csv` row |
| `verdicts.verdict, truth, same_vehicle_as` | `labels.csv` (empty field -> `None`, as the database's NULL) |
| `verdicts.blind_read` | `blind_audit.csv` `blind_read`; `None` for cards outside the blind audit |
| `verdicts.truth_from` | not published: `None` for every card |
| `candidates.text, acc_rank_score` | `candidates.csv` (full precision) |
| `sightings.vehicle_id, src, frame, track, uid, accepted` | `sightings.csv` |
| `sightings.x, y, w, h` | telemetry `p` record `det_box` (matched on `src`, `uid`) |
| `sightings.text, score` | telemetry `lpr_all`, `lpr_all_score` |
| `clips.clip_id, src` | `clips.csv` rows with `in_label_set = 1` (40 clips) |
| `runs.read_rule, track_rule` | `telemetry/clip_tracks.json` `config.read`, `config.track` |
| review page `rbin, clip, plan[0]` | `cards.csv` `plan_range_bin, file_name, plan_stratum` |

`sightings.csv` rounds the boxes to 0.01 px and the scores to 1e-4. Recomputed from the rounded boxes, the
box-chain ranges would move by up to 5.1e-3 m (above the 1e-3 tolerance of the geometry check) and the rectified
pixels by up to 0.024 px, so the loader takes the full-precision values from the telemetry, as the label database
did.

### Facts the map relies on

Checked on 2026-11-29, read-only, against the label database that the published tables were exported from
(sha256 `d17003035103b523...`, the value in the private reference provenance):

- each of the 545 cards has status `review`; `truth_from` is empty for all 545; `blind_read` is empty for all
  491 cards outside the blind audit;
- `sightings.x, y, w, h, text, score, frame, track` equal the telemetry's `det_box`, `lpr_all`, `lpr_all_score`,
  `frame`, `track` on all 45,081 rows (bit for bit);
- the review page's `plan[0]`, `rbin` and `clip` equal `cards.csv` `plan_stratum`, `plan_range_bin` and `file_name`
  for all 545 cards;
- `runs.read_rule` and `runs.track_rule` equal `config.read` and `config.track` of `telemetry/clip_tracks.json`.

## Assertions

- Kept and still testing data: card read counts and maximum widths against the sightings; rounded `sightings.csv`
  boxes against the telemetry boxes (0.0051 px); reads against the telemetry strings; every geometry column
  recomputed from the full-precision boxes (tolerance 1e-3) and the box centers (0.0051 px); the raw -> rectified
  -> raw round trip (1e-6 px); the lens sha256 in the provenance against `calib_json`; the read and track rules;
  the frame sizes; verdict and truth formats; no merge across clips; no conflicting truths.
- Kept but now internal consistency only (both sides come from the same public file): the review-page `rbin` and
  `clip` asserts; the `frame`, `track`, `accepted` and `src` asserts between `sightings.csv` and the rebuilt
  sightings; `status == "review"` (now: every card has a label row).
- Removed: `alias_of` / `label_vehicle_id` (columns not published; asserted by the export) and the existence of the
  private `rp_common.py` output folders.
- Added (loader and region 8): the telemetry's decompressed sha256 equals the provenance's; no duplicate telemetry
  sighting; every `sightings.csv` row has a telemetry record with the same frame and track; the 4-decimal score
  equals the telemetry score to 5e-5; every `accepted` flag equals `read_rules.accept_reading` with the run's read
  rule; `blind_audit.csv` agrees with `labels.csv` and `cards.csv`; `tracks.csv` equals the computed tracks; every
  input is unchanged after the run.

## Text inside the outputs

The definitions, the list of ambiguities and report sections 12-14 still name database tables and columns (for
example `vehicles.range_bin`, `sightings.accepted`, `verdicts.same_vehicle_as`). They are unchanged so that the
outputs stay equal to the run behind the thesis; the column map above gives the public column for each.

In the same way, three texts of the validated code and its outputs cite the review tool used for the labelling by
its file name, with function names, a version or line numbers: the category rule
(`stats_full.json -> definitions.category` and section 13 of `STATS-RESULTS.md`) and the meaning of
`vehicles.thesis_outcome` / `vehicles.thesis_consensus` and of `vehicles.pos_vote` (section 12). The review tool
is not published, so these references cannot be followed in this repository; each of the three texts also states
the rule itself. They are kept unchanged for the same reason as the database names.

## `rp_common.py` excerpt

Kept, unchanged line for line (66 lines, checked as an in-order subsequence of the original): the module docstring,
`PLATE_W`, `PLATE_H`, `model()`, `box_to_calib()`, `ang()`, `box_geometry()`, `size_range()` and the import from
`camera_model`. Removed: the private folder and database path constants, the import-time `os.makedirs` loop, the
`sys.path` insertion, and the helpers that `eval4k_stats.py` does not call (`clips`, `video_ids`, `unit`,
`view_basis`, `onaxis_width_px`, `width_px_at_theta`, `write_json`, `FRAME_W`, `FRAME_H`, `SEED`). A four-line
comment at the top states this.

## Result of the port

Run on 2026-11-29 from the repository root (Python 3.14.10, numpy 2.5.5, pandas 3.1.1, scipy 1.18.1,
matplotlib 3.11.2): 74.5 s; a second run took 59.2 s and gave byte-identical CSV files and `headline.json`. After
the change of region 15 (and of the matching docstring sentence in region 1), the final file was run twice on the
same day: the first of these runs is `reference-output/`, and the second (65 s) agreed with it
(`compare_reference.py`: 30 reference files, 0 with differences, exit status 0). Every run gave byte-identical CSV
files and `headline.json`. Compared with the private reference outputs of 2026-11-24 (every run):

- 26 CSV files (`track_outcomes.csv`, `track_pose_extra.csv`, `sighting_outcomes.csv` and the 23 files in
  `tables/`) and `headline.json`: byte-identical.
- `stats_full.json`: equal value for value except the `provenance` block and the renamed
  `checks.inputs_unchanged` (region 12).
- `STATS-RESULTS.md`: 400 lines each; only line 3 (provenance, region 14), line 230 (the rater's name, region 15;
  from the runs after that change) and the two bullets of section 15 (region 16) differ.
- Both PNG figures: pixel-identical (`fov_per_sighting_rate_raw_rectified.png` 1820 x 598 px and
  `legibility_system_vs_width_range.png` 1560 x 624 px, width x height, RGBA); only the `Description` metadata
  differs.
- `run_log.txt`: differs in the code sha256 and in the added loader line.
- `PROVENANCE.json`: same 32 outputs; the hashes differ only for the files listed above.
