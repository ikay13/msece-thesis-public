# Companion data and code for "Distributed Edge ALPR System Using the Savant Framework: A Low-Cost Architecture for AMBER Alert Detection via Wireless Dash Camera"

This repository is the public companion of the master's thesis "Distributed Edge ALPR System Using the Savant
Framework: A Low-Cost Architecture for AMBER Alert Detection via Wireless Dash Camera" by James Isaac Alois Kay
(MS in Electrical & Computer Engineering, Department of Electrical Engineering & Computer Science, Embry-Riddle
Aeronautical University, Daytona Beach, Florida, December 2026). It holds the labeled 4K field data set, the
configuration of the Savant module that produced the telemetry analyzed in the thesis (every read in
`data/field-4k-2026-10/` and the validation runs), the run records, the camera calibration with
its photographs, and the scripts behind the numbers of the 4K field evaluation, the pipeline appendix and the
calibration. The folder READMEs list the thesis numbers and figures that the scripts here do not reproduce.
[`THESIS-LABELS.md`](THESIS-LABELS.md) maps the thesis labels that the documents cite (such as `tab:res4k-overall`)
to the printed table, figure and section numbers.

## Layout

| Path | Content | Thesis part | License |
|---|---|---|---|
| [`data/field-4k-2026-10/`](data/field-4k-2026-10/README.md) | Labels and telemetry of 41 native 3840x2160 clips (videos not included) of 2026-10-11 and 2026-10-13: 545 labeled detection cards (540 tracks), 45,081 plate sightings, the blind audit, the label log, 545 best plate crops, the crop manifest, the module telemetry and the run records | Section "Recognition over the Field of View: the Labeled 4K Recordings" | CC BY 4.0 |
| [`calibration/`](calibration/README.md) | 96 ChArUco photographs, the 96-image fisheye calibration, MATLAB and Python scripts with reference outputs, six figures; [`calibration/NUMBERS.md`](calibration/NUMBERS.md) maps the calibration numbers of the thesis to their scripts and lists those not reproduced here | Section "Camera Calibration & Measurement Geometry", Appendix "Calibration Data" | CC BY 4.0 (images, data, outputs); MIT (scripts) |
| [`pipeline/`](pipeline/README.md) | the thesis module `module_thesis.yml` with its stages, the NvDCF tracker configuration, the compose file, the runner scripts, the model lock file and the run records of 2026-11-18 and 2026-11-23 | Appendix "Pipeline Configuration" | MIT; Savant-derived files Apache-2.0; tracker configuration MIT (NVIDIA); run records CC BY 4.0 |
| [`analysis/`](analysis/README.md) | the offline read rules and the statistics of the 4K field evaluation, with reference outputs | Section "Recognition over the Field of View: the Labeled 4K Recordings" | MIT (code); CC BY 4.0 (reference outputs) |
| `tools/` | read-only pre-publication checks: file sizes, image and PDF metadata, required files (`prepublish_check.py`); local paths in `.mat` files (`mat_path_scan.m`) | | MIT |
| `LICENSE`, `LICENSE-DATA`, `LICENSES/`, `REUSE.toml`, `THIRD-PARTY-NOTICES.md` | license texts and the license of every path | | |
| `CITATION.cff`, `.zenodo.json` | citation and archive metadata | | MIT |
| `.gitattributes`, `.gitignore`, `.gitleaks.toml` | every file stored byte for byte (no line-ending conversion, no Git LFS); ignored caches and outputs; secret-scan configuration | | MIT |

## Licenses

- Code and configuration: MIT License (`LICENSE`).
- Data (images, plate crops, labels, transcriptions, blind-audit readings, telemetry, tables, run records, reference
  outputs): Creative Commons Attribution 4.0 International (`LICENSE-DATA`, `LICENSES/CC-BY-4.0.txt`).
- Third-party files keep their licenses (`THIRD-PARTY-NOTICES.md`): files taken from or derived from Savant v0.5.15
  stay under Apache-2.0 (`LICENSES/Apache-2.0.txt`), and the NVIDIA DeepStream tracker configuration
  `pipeline/samples/lpr_eff/tracker_sparse.yml` stays under NVIDIA's MIT notice; `pipeline/tests/test_lpr_ctc.py`
  contains a port of a decode loop from NVIDIA's MIT-licensed deepstream_lpr_app, whose notice is in
  `THIRD-PARTY-NOTICES.md`.
- `REUSE.toml` (REUSE Specification 3.3) states the license and copyright of every path.
- GitHub detects licenses from the files at the root and in `LICENSES/`, so the repository page may show several
  licenses, or "Other", instead of one. The split above is the statement that applies.

License plates are shown as recorded. The crops show plates unblurred, and the tables list the plate strings
(decision of James Isaac Alois Kay, 2026-11-28). CC BY 4.0 does not license privacy or publicity rights (Section
2(b)(1)) or trademarks (Section 2(b)(2)); logos and lettering in the images remain the marks of their owners.

## Not included, and where it is

- **The 41 source videos** (20,667,432,960 bytes). Only `data/field-4k-2026-10/videos.sha256` (a `sha256sum` line for
  each file) and the per-clip metadata in `data/field-4k-2026-10/clips.csv` are here. Every frame carries the camera's
  burned-in band with the GPS position, and 38 clips have an audio track.
- **Model weights.** `pipeline/models/models.lock.yml` gives the name, size, MD5 and SHA-256 of the three model files
  (YOLOv8n, LPDNet, LPRNet), their download sources and their terms, and the digests of the two container images.
- **The full crop set** (7,009 PNG files, 908,699,953 bytes). It is attached to the GitHub releases (v1.0.0 and later)
  as the file
  `crops-field-4k-2026-10.zip` (909,564,989 bytes, sha256
  `0c43475fe215c843abf0004034985653d091ca4e26fa392836fd349a49be8b61`), which holds exactly the files listed in
  `data/field-4k-2026-10/crops_manifest.csv` at the paths of its `file` column (`crops/V####/<name>.png`; names per kind in the `file` column). The 545
  `best_native` crops are also in this repository under `data/field-4k-2026-10/crops/best_native/`.
- **The ChArUco board PDF** (calib.io's terms allow internal development or educational use only; the generator is
  linked in `calibration/README.md`), the original MATLAB workspaces, and the intermediate `.mat` files of the
  projection-model study, which the scripts regenerate.
- **The data behind some calibration checks** (short-wall sheet, range scale k_D, tiled wall, video-mode field
  match) and the 101-image calibration. `calibration/NUMBERS.md` lists each such number and its source.
- **Figure scripts and other code named in the folder documentation:** the scripts that drew the figures of the 4K
  section, the prediction script for the lower resolutions, the two replicate implementations of the 4K statistics
  and the label review tool (see `analysis/field-4k/README.md` and `analysis/field-4k/PORT-NOTES.md`); the deployed
  batch module, which is cited by MD5 only, and the hotlist-matching code (see `pipeline/README.md`). The two READMEs
  name the thesis items concerned.
- **The code of the alert service** (Section "Alert Pipeline & Cloud Integration") and the hotlists.

## How to cite

Cite the thesis (preferred citation) and this repository. `CITATION.cff` holds both; GitHub's "Cite this repository"
shows the preferred citation (the thesis), and the repository entry is in `CITATION.cff` and `.zenodo.json`.

- Kay, J. I. A. (2026). *Distributed Edge ALPR System Using the Savant Framework: A Low-Cost Architecture for AMBER
  Alert Detection via Wireless Dash Camera* [Master's thesis, Embry-Riddle Aeronautical University].
- Kay, J. I. A. (2026). *Companion data and code for "Distributed Edge ALPR System Using the Savant Framework: A
  Low-Cost Architecture for AMBER Alert Detection via Wireless Dash Camera"* (Version 1.0.1) [Data set]. GitHub.
  https://github.com/ikay13/msece-thesis-public

The GitHub repository is the published source. Zenodo has reserved the DOI 10.5281/zenodo.24663637 for an archive
of this repository, but that archive is not published yet: it will be published only after the thesis is deposited
with the university library, and the DOI does not resolve until then. A later release will add the DOI to
`CITATION.cff`, `.zenodo.json`, `LICENSE-DATA` and this README.

## Quick checks

From the repository root, in Git Bash on Windows or a Linux shell:

```bash
# 1. the data set: every line ends in ": OK"
(cd data/field-4k-2026-10 && sha256sum -c SHA256SUMS)

# 2. the 96 calibration photographs
(cd calibration/images/charuco-96 && sha256sum -c SHA256SUMS)

# 3. the two pipeline files whose MD5 the thesis cites by its first 8 hex digits
#    (Appendix "Pipeline Configuration": 1b11af26..., 5dea252c...)
md5sum -c <<'EOF'
1b11af2643a4923d7cef0f2c97849801  pipeline/samples/lpr_eff/module_thesis.yml
5dea252cfb2c4a7b8e626c4c79ba46a3  pipeline/samples/lpr_eff/tracker_sparse.yml
EOF

# 4. the unit tests (CTC decoder and read rules); needs Python 3.12 or later (checked with CPython 3.14.10) with the packages of analysis/requirements.txt
python -m pip install -r analysis/requirements.txt
python -m pytest -q pipeline/tests analysis/tests
```

Expected: every checksum line ends in `OK`, and the tests report `17 passed` (9 in `pipeline/tests`, 8 in
`analysis/tests`; CPython 3.14.10, pytest 9.2.0, 2026-11-29). The checksums hold only on the stored bytes:
`.gitattributes` turns off line-ending conversion, so a clone or the source archive of a release keeps them.
The MATLAB part of the calibration needs MATLAB (checked with R2026b Update 1) and the toolboxes listed in
`calibration/README.md`; its Python part needs `calibration/requirements.txt`. The 4K statistics run as described
in `analysis/README.md`.

## Contact

James Isaac Alois Kay, james@jamesisaackay.com
