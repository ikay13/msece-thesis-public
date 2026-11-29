# Calibration data and analysis: Vantrue N4 Pro front camera

This folder holds the fisheye calibration of the Vantrue N4 Pro front camera used in the thesis (Section "Camera
Calibration & Measurement Geometry", `sec:calibration`, and Appendix "Calibration Data", `app:calibration`): the 96
calibration photographs, the calibration result, and the scripts that reproduce the calibration-derived numbers and
figures. `NUMBERS.md` maps each thesis number to the script and the reference output that produce it, gives the
thesis values that differ from the script output and the reason, and lists the calibration numbers that this folder
does not reproduce.

## Contents

| Path | What it is | License |
|---|---|---|
| `images/charuco-96/` | The 96 ChArUco photographs of the final calibration, 3840x2160 JPEG, exactly as written by the camera (2025-11-10, photo mode). `SHA256SUMS` lists their hashes. | CC BY 4.0 |
| `data/calibration_96.mat` | The 96-image calibration (MATLAB `fisheyeParameters`, `fisheyeCalibrationErrors`, detected corners `imagePoints` 54x2x96, `worldPoints`, board settings, image file names). | CC BY 4.0 |
| `data/calibration_68.mat` | The earlier 68-image calibration (2025-12-03), used only as a robustness check; corners and result only. 45 of its 68 images are also in the 96-image set. | CC BY 4.0 |
| `data/n4pro_scaramuzza_96img.json` | The 96-image model at full precision with formal, image-clustered (CR1) and jackknife standard errors and the clustered covariance. Read by the Python code. | CC BY 4.0 |
| `data/derived/board_poses_96.csv` | Board distance and tilt per calibration image (from the 96-image solution). | CC BY 4.0 |
| `matlab/` | MATLAB scripts: the calibration itself (`calibrate_96.m`), field of view, wall-test prediction, thesis numbers, and the projection-model study (`projection-model/`). The `*_output.txt` and `*.csv` files next to the scripts are the reference outputs. | MIT (scripts); CC BY 4.0 (outputs) |
| `python/` | `camera_model.py` (the calibrated Scaramuzza model: pixel to ray and ray to pixel), `cal_numbers.py`, `cal_figures.py`, `results_model.py`, `checks/v1_numbers.py`, `checks/v3_mc_precision.py`; reference outputs in `reference-output/`. | MIT (scripts); CC BY 4.0 (outputs) |
| `figures/` | The six calibration figures of the thesis as PDF: `cal-rtheta`, `cal-equal-area`, `cal-fov`, `cal-scale` and `cal-sheet` (from `python/cal_figures.py`) and `results-predicted-width-error` (from `python/results_model.py`). | CC BY 4.0 |
| `validation/short-wall-sheet/alias-fit/` | Local-scale residuals of the short-wall sheet test (`s3_scale_residual_vs_theta.csv`), read by `cal_figures.py` for the `cal-sheet` figure. | CC BY 4.0 |
| `requirements.txt` | Exact versions of the Python packages that `python/` imports. | MIT |

## Calibration target and camera

- ChArUco board: 7x10 squares of 25.4 mm, 19 mm ArUco markers, dictionary `DICT_4X4_1000`, first marker ID 1,
  origin square black, printed on US Letter paper; 54 inner corners per view (settings in `matlab/calibrate_96.m`).
- The board was made with the calib.io pattern generator
  (https://calib.io/pages/camera-calibration-pattern-generator). Its PDF is not included: calib.io's terms allow the
  generator and its outputs "for internal development or educational use only". The board's printed caption gives
  the generator settings: `7x10 | Checker Size: 25.4 mm | Marker Size: 19 mm | Dictionary: ArUco DICT_4X4 | id: 1`.
- Camera recording 3840x2160 photographs. All 54 corners were detected in each of the 96 images (5184 corners).
- MATLAB Camera Calibrator (Computer Vision Toolbox), fisheye model (Scaramuzza polynomial), `EstimateAlignment`
  true. Original calibration: MATLAB R2025b; app session of 2025-12-12; the generated script `calibrate_96.m` and
  the stored workspace are dated 2025-12-15.
- Pixel convention of the MATLAB data and of the JSON: 1-based, the center of the top-left pixel is (1, 1) and the
  frame edges lie at 0.5 and 3840.5. `camera_model.py` converts to 0-based pixel centers.
- `data/n4pro_scaramuzza_96img.json` was dumped at full precision from the MATLAB workspace. Its intrinsics are
  bit-identical to `data/calibration_96.mat`, and its standard errors equal `matlab/projection-model/curve/se_table.csv`
  to 3e-15 (relative). No script in this folder writes the JSON.

## Software

- MATLAB R2026b Update 1 (26.2.0.3433840) for the check of 2026-11-29. MATLAB's dependency report
  (`matlab.codetools.requiredFilesAndProducts`, R2026b Update 1), run on every `.m` file under `matlab/` with the
  current folder set to that file's own folder, so that the helper functions next to a script are found, lists:

  | Toolbox | Files that need it |
  |---|---|
  | Computer Vision Toolbox | 17: `calibrate_96.m`, `fov_definitions.m`, `verify_fov_matlab_model.m`, `curve/curve_rtheta.m`, `empirical/angle_domain_core.m`, `empirical/ba_core.m`, `empirical/empirical_core.m`, `empirical/run_68.m`, `empirical/run_96.m`, `empirical/run_angle_68.m`, `empirical/run_angle_96.m`, `empirical/run_ba_68.m`, `empirical/run_ba_96.m`, `empirical/run_ba_boot_96.m`, `refit/refit_stage1_fit.m`, `verify-code/verify_code.m`, `verify-stats/verify_stats.m` |
  | Optimization Toolbox | 13: `empirical/angle_domain_core.m`, `empirical/ba_core.m`, `empirical/run_angle_68.m`, `empirical/run_angle_96.m`, `empirical/run_ba_68.m`, `empirical/run_ba_96.m`, `empirical/run_ba_boot_96.m`, `refit/refit_stage1_fit.m`, `refit/refit_stage2_cv.m`, `refit/refit_stage3_followup.m`, `refit/refit_stage5_repair.m`, `refit/rf_fit.m`, `verify-code/verify_code.m` |
  | Statistics and Machine Learning Toolbox | 3: `empirical/empirical_core.m`, `empirical/run_68.m`, `empirical/run_96.m` |
  | Image Processing Toolbox (reported as uncertain) | 7: `verify_fov_matlab_model.m`, `curve/curve_rtheta.m`, `empirical/empirical_core.m`, `empirical/run_68.m`, `empirical/run_96.m`, `refit/refit_stage1_fit.m`, `verify-code/verify_code.m` |
  | Point Cloud Toolbox (reported as uncertain) | 7: the same seven files as the Image Processing Toolbox |

  The report marks the Image Processing and Point Cloud entries as uncertain (`Certain` = false) for all seven
  files. The 23 one-line wrappers (`wrap_*.m`, `refit/run_stage1.m` to `refit/run_stage5.m`, `refit/run_figures.m`
  and `refit/run_final_figs.m`) only `run` the script or scripts named in them, which the report does not follow;
  each needs the toolboxes of those scripts. The report does not look inside .mat files: `thesis_numbers.m`,
  `predict_wall_test.m`, `verify-optics/optics_checks.m`, `verify-optics/angle_domain_check.m` and
  `verify-stats/verify_angles.m` load the fisheye camera parameters object, so they need the Computer Vision
  Toolbox as well. Paths in the table are relative to
  `matlab/` (`curve/`, `empirical/`, `refit/` and `verify-*/` sit under `matlab/projection-model/`).
- Python 3.14 with the packages in `requirements.txt` (NumPy 2.5.5, Matplotlib 3.11.2, pandas 3.1.1, OpenCV 5.1.0):

  ```
  python -m pip install -r calibration/requirements.txt
  ```

- Random seeds are fixed in every script (MATLAB `rng(20261117)` in `curve_rtheta.m`, `empirical_core.m` and
  `refit_stage2_cv.m`, other fixed values in the empirical and verify scripts; Python 20261121, and 20261122 and
  20261123 for the second and third draw sets of `results_model.py`), so the outputs repeated to the last digit in the check of
  2026-11-29 (same software versions, Windows PC); other CPUs or BLAS builds can change the last digits.

## Reproducing the numbers

Each MATLAB script runs from any current folder (paths are relative to the script) and writes its outputs into its
own folder, overwriting the reference `*.csv` files there. In a git clone, `git diff` then shows any difference.
Without git (for example in the archived release), copy the `calibration/` folder before running the scripts and
compare the two copies afterwards, for example with `diff -r` or `cmp` (`fc /b` on Windows). The `*_output.txt`
files are the command-window output of the reference runs. Several scripts also write PNG figures and `.mat` files
that are not part of the repository. Times are those of the reference outputs and of the check of 2026-11-29 on a
Windows PC.

The reference outputs (`*.csv`, `*.txt` and `*.json`) were written on Windows and end their lines with CRLF. A run
on Linux or macOS can write LF line ends instead; `git diff --ignore-cr-at-eol` and `diff --strip-trailing-cr`
ignore that difference.

### MATLAB: scripts that read only `data/`

```matlab
run calibration/matlab/calibrate_96.m              % corner detection + calibration from the 96 images (about 4 min)
run calibration/matlab/thesis_numbers.m            % parameters, formal SEs, FOV, coverage (seconds)
run calibration/matlab/verify_fov_matlab_model.m   % FOV cross-checked with worldToImage / undistortFisheyePoints
run calibration/matlab/fov_definitions.m           % chord angle, wall angle and wall length for every row and column
run calibration/matlab/predict_wall_test.m         % 921.23 mm wall test: predicted outline vs tape
run calibration/matlab/projection-model/empirical/run_96.m        % corner angles; writes rtheta_points_96.csv (106 s)
run calibration/matlab/projection-model/curve/curve_rtheta.m      % clustered and jackknife SEs, r(theta) fits (about 4 min)
run calibration/matlab/projection-model/refit/refit_stage1_fit.m  % re-calibration with each projection model (30 s)
run calibration/matlab/projection-model/verify-code/verify_code.m % independent re-computation (21 s to 2 min)
run calibration/matlab/projection-model/verify-optics/optics_checks.m
run calibration/matlab/projection-model/verify-optics/angle_domain_check.m
```

`calibrate_96.m` leaves its result in the MATLAB workspace and does not overwrite `data/calibration_96.mat`. Its
`cameraParams` can be compared with the stored one. `run_96.m` writes `empirical/rtheta_points_96.csv`, which
`python/cal_numbers.py` and `python/cal_figures.py` read (corner angles and coverage); `run_68.m` does the same for
the 68-image check.

### MATLAB: scripts that need intermediate `.mat` files

The intermediate files below are written by the scripts and are not in the repository. Run the producing script
first, in this order:

| Script | Reads (not in the repository) | Written by | Time |
|---|---|---|---|
| `curve/angle_error.m` | `curve/curve_results.mat` | `curve/curve_rtheta.m` | 12-26 s |
| `review-holdout/review_holdout.m` | `curve/curve_results.mat` | `curve/curve_rtheta.m` | 6-59 s |
| `refit/refit_stage2_cv.m` (5-fold held-out images, jackknife) | `refit/refit_results.mat` | `refit/refit_stage1_fit.m` | 208-265 s |
| `refit/refit_stage3_followup.m` | `refit/refit_results.mat`, `refit/refit_cv_results.mat` | stages 1 and 2 | 35-43 s |
| `refit/refit_stage4_tables.m` (writes `refit_model_table_all.csv`) | `refit/refit_results.mat`, `refit/refit_cv_results.mat`, `refit/refit_stage3_results.mat` | stages 1-3 | seconds |
| `refit/refit_stage5_repair.m` (writes `refit_k_definitions.csv`, `refit_angle_error_table.csv`, `refit_equal_area_index.csv`) | `refit/refit_results.mat`, `refit/refit_cv_results.mat`, `refit/refit_stage3_results.mat` | stages 1-3 | 670 s (reference); 1,738 s (2026-11-29) |
| `refit/refit_figures.m` (PNG figures only) | `refit/refit_results.mat` (and `refit/refit_cv_results.mat` if present) | stages 1-2 | seconds |
| `verify-stats/verify_stats.m` | `refit/refit_results.mat`, `refit/refit_cv_results.mat` | stages 1-2 | 322 s |
| `verify-stats/verify_angles.m` | `refit/refit_results.mat`, `refit/refit_stage3_results.mat` | stages 1 and 3 | 1.3 s |
| `verify-stats/verify_robust_mc.m` | `refit/refit_results.mat` | stage 1 | 42 s |
| `empirical/run_angle_96.m` | `empirical/results_96.mat`, `empirical/ba_results_96.mat` | `empirical/run_96.m`, `empirical/run_ba_96.m` | 433 s |
| `empirical/run_angle_68.m` | `empirical/results_68.mat`, `empirical/ba_results_68.mat` | `empirical/run_68.m`, `empirical/run_ba_68.m` | 119 s |

All paths in this table are relative to `matlab/projection-model/`. The refit stages therefore run in the order 1, 2,
3, then 4 and 5. `curve_rtheta.m` runs before `angle_error.m` and `review_holdout.m`. `run_ba_96.m` and
`run_ba_boot_96.m` (175 s) read only `data/`.

### Python

```
cd calibration/python
python -I -B cal_numbers.py              # calibration-section tables: SE ratios, correlations, s_r / s_t / E, FOV SDs, plate size, Z_max, board poses
python -I -B cal_figures.py              # the five cal-*.pdf figures (and PNG previews)
python -I -B results_model.py            # appendix tables: derived quantities (20 000 draws), plate size vs range, Z_max; needs OpenCV
python -I -B checks/v1_numbers.py        # wall-test z score, prediction at delta = 6.0 mm, yaw; needs pandas
python -I -B checks/v3_mc_precision.py   # 95 % intervals of d and E - 1 at 59.47 deg (10 x 20 000 draws)
```

All five scripts read `../data/n4pro_scaramuzza_96img.json` (through `camera_model.py` or directly).
`cal_numbers.py` also reads `../matlab/projection-model/curve/rtheta_curve_96.csv`,
`../matlab/projection-model/empirical/rtheta_points_96.csv` and `../data/derived/board_poses_96.csv`;
`cal_figures.py` also reads `rtheta_points_96.csv` and
`../validation/short-wall-sheet/alias-fit/s3_scale_residual_vs_theta.csv`; `checks/v1_numbers.py` also reads
`board_poses_96.csv`. Outputs are
written next to the scripts: `cal_numbers.json` and `cal_numbers_output.txt` in `python/`, the `cal-*.pdf` and
`cal-*.png` figures in `python/`, `results_model.py`'s tables and figure in `python/out_results_model/`, and the two
check outputs in `python/checks/`. The reference copies are in `python/reference-output/` and `figures/`; the PNG
previews have no reference copy.

## Notes on the reference outputs

- `thesis_numbers.m` is authoritative for the calibration parameters, the formal SEs, the field of view and the
  coverage. Its plate-size lines use a 305x152 mm plate (125.6 px at 5 m) and its last line gives on-axis ranges for
  p_min = 100 and 18 px; these lines are not the thesis values. The thesis uses 304.8x152.4 mm (12x6 in), as
  computed by `python/cal_numbers.py` (125.5 px at 5 m; Z_max for p_min = 18, 25, 60 and 100 px).
- `matlab/projection-model/curve/se_table.csv`, column `se_matlab`, keeps the order of MATLAB's stored stretch-matrix
  errors, which is column-major: row `S12` holds 1.11e-4 and row `S21` holds 1.32e-4. The JSON, the table
  `python/reference-output/results_model/calib_se_table.csv` and the thesis use the reordered values (S12 formal SE
  1.32e-4, S21 formal SE 1.11e-4). `thesis_numbers_output.txt` prints the stored vector as is
  (`[0.0001011 0.000111 0.0001316]`).
- `verify_fov_matlab_model.m` prints the path of each file it loads. Its reference output names the original MATLAB
  workspaces; the script in this folder loads `data/calibration_96.mat` and `data/calibration_68.mat`, which hold
  the same calibration results, and otherwise prints the same lines.
- No script prints the per-quadrant maxima of the corner angles quoted in the thesis (57.8 deg lower left, 56.6 deg
  lower right). They follow from `matlab/projection-model/empirical/rtheta_points_96.csv`, column `theta_poly_rad`,
  split at the distortion center (1955.06, 1115.74) px: top left 59.47, top right 57.38, lower left 57.75, lower
  right 56.60 deg; 12, 1, 2 and 0 of the 15 corners beyond 1 rad.
- Comments name James Isaac Alois Kay by first name: `matlab/fov_definitions.m` line 2 (a question of 2026-11-17)
  and `matlab/predict_wall_test.m` lines 2 to 4 (the 2025-11-12 wall test, its measurements and its world-frame
  convention); they are kept as written.
- Some code comments, and the text fields of `data/n4pro_scaramuzza_96img.json` (`Description`, `Verification`,
  `StandardErrors.Note` and the `Source` fields at the top level and under `StandardErrors`), refer to working notes, folders and files of the original analysis that
  are not part of this repository, some of them by their paths in the original folder layout. The JSON file is
  published unchanged. In the scripts, only the paths of their input and output files were adapted to this folder
  layout; their comments are left as written; the numbers that such references concern are covered by this
  README and `NUMBERS.md`.

## Check of 2026-11-29

From this layout, with MATLAB R2026b Update 1 and Python 3.14.10 (NumPy 2.5.5, Matplotlib 3.11.2, pandas 3.1.1,
OpenCV 5.1.0):

- `calibrate_96.m` on the 96 images found every corner at exactly the stored positions (maximum difference 0 px) and
  gave a0 = 2059.1781 px against the stored 2059.1718 px (0.006 px, against a clustered SE of 6.31 px); a3, c and S
  agree within their SEs, and HFOV, VFOV and DFOV agree to 0.001 deg.
- Identical to the reference outputs: `thesis_numbers.m`, `predict_wall_test.m`, `cal_numbers.py` (output text and
  JSON byte-identical), `checks/v1_numbers.py`, `checks/v3_mc_precision.py`.
- Identical apart from dates, run times and file paths in the log: `verify_fov_matlab_model.m`, `fov_definitions.m`
  (its last line gives the absolute path of its PNG figure, which depends on where the repository lies; the
  reference output gives it relative to the repository root), `empirical/run_96.m`
  (`rtheta_points_96.csv` byte-identical; the first line of the log names the file it loads,
  `calibration_96.mat`, where the reference output names the original MATLAB workspace), `curve_rtheta.m`,
  `angle_error.m`, refit stages 1-5, `review_holdout.m`, `verify_code.m`, `optics_checks.m`, `angle_domain_check.m`,
  `verify_angles.m`, `verify_robust_mc.m`.
- `cal_figures.py`: two runs gave byte-identical PNG previews (the repository holds no reference PNGs), and its five
  PDFs equal those in `figures/` byte for byte apart from the creation date (`/CreationDate`; the files carry no
  modification date). `results_model.py` (87 s) reproduced the eight files of
  `python/reference-output/results_model/` byte for byte, and its figure equals
  `figures/results-predicted-width-error.pdf` apart from `/CreationDate`. The PDFs in `figures/` are the files the
  thesis includes.
- All comparisons were made on Windows. The CSV and JSON outputs matched byte for byte; the captured command-window
  logs of `thesis_numbers.m` and `predict_wall_test.m` differed from the reference only in line ends (LF against
  CRLF).

## Notes on the images

- No EXIF or other metadata: the files contain only the JPEG image segments.
- The camera burns the date and time and the manufacturer's logos (VANTRUE, N4 PRO, PLATE PIX) into every image, and
  the board's printed caption, which begins with "www.calib.io", is legible in the images. These logos and the
  caption are trademarks or marks of their owners and are not covered by the CC BY 4.0 license of the images
  (Section 2(b)(2)). No GPS position appears in the band of these 96 images.
- The images show a university laboratory room (walls, floor, a net and a wire-mesh enclosure). A fingertip near the
  lens appears, blurred, in three images.

## Not included

- The board PDF (calib.io terms; see above).
- The MATLAB app session files and the original MATLAB workspaces: they store absolute file paths of the original
  computer, figure handles and full-resolution image arrays. `data/calibration_96.mat` and `data/calibration_68.mat`
  hold the variables the scripts use; the calibration result in them is bit-identical to the original workspaces.
- The intermediate `.mat` files of the projection-model study (see the table above); they are regenerated by the
  scripts.
- The 23 additional photographs of the 68-image calibration (2025-11-12); six of them carry a burned-in GPS position.
  The 68-image corners and result are in `data/calibration_68.mat`.
- The 101-image calibration mentioned in the thesis ("Earlier calibrations with 101 and 68 images").
- The data behind the calibration checks listed under "Numbers in the calibration text that this folder does not
  reproduce" in `NUMBERS.md`.
- Exploratory scripts and superseded outputs of the projection-model study.
