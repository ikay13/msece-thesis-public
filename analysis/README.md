# analysis

Offline analysis code of the thesis: the read rules applied to the module's telemetry, and the statistics of the
labelled 4K field recordings (Section "Recognition over the Field of View: the Labelled 4K Recordings",
`sec:res-4k`). Every command below runs from the repository root.

| Path | What it computes |
|---|---|
| `read_rules.py`, `config/read_rules.yml` | The read rules, applied offline to telemetry of schema `lpr-thesis-telemetry/3`: a read is accepted if it has 1-8 characters and a score of at least 0.5; per plate track, a position vote over the accepted reads of the modal length gives the consensus, which must win every position by at least half the votes and be supported for 0.5 s with gaps of at most 0.5 s, or for 1.0 s in all (video time), with no tie. Outcome per plate track: read, partial, no_read or not_attempted. `sweep` repeats this over a grid of rule settings. |
| `tests/test_read_rules.py` | 8 tests of `read_rules.py` on synthetic plate tracks. |
| `conftest.py` | Puts `analysis/` on `sys.path`, so that the tests import `read_rules.py` from any start folder. |
| `field-4k/` | The 4K field-evaluation statistics (`field-4k/README.md`). |
| `requirements.txt` | Exact versions of the packages these scripts import, as used for the published outputs. |

## Set-up

CPython 3.14 and:

```
python -m pip install -r analysis/requirements.txt
```

## Tests

```
python -m pytest analysis/tests
```

Result on 2026-11-29 (CPython 3.14.10, pytest 9.2.0): 8 passed in 0.8 s (1.6 s wall time). Without
`conftest.py` the collection fails with `ModuleNotFoundError: No module named 'read_rules'`.

`read_rules.py` and `config/read_rules.yml` are kept byte for byte as they ran, because their sha256 values are
inputs of the 4K statistics (`field-4k/reference-output/PROVENANCE.json`). Their header comments therefore keep an
internal development tag and a first name from the original analysis.

## Read rules on the field telemetry

`read_rules.py` reads plain JSON Lines, so the published telemetry is decompressed first:

```
python -c "import gzip, shutil; shutil.copyfileobj(gzip.open('data/field-4k-2026-10/telemetry/clip.jsonl.gz', 'rb'), open('clip.jsonl', 'wb'))"
python analysis/read_rules.py apply clip.jsonl --config analysis/config/read_rules.yml --out rr-out
```

Run time: about 4-9 s (3.7-8.9 s in four runs on 2026-11-29). On Windows the resulting `rr-out/clip_tracks.csv` is
byte-identical to `data/field-4k-2026-10/telemetry/clip_tracks.csv` (sha256 `ebef5502...`): 3,178 plate tracks, of
which 133 read, 1,298 partial and 1,747 no_read. `read_rules.py` writes the file with the platform's line end
(pandas `DataFrame.to_csv` uses `os.linesep`), and the published file has the CRLF line ends of the Windows run. On
Linux or macOS the re-run therefore has LF line ends, and a byte comparison fails although every value is equal;
there, compare the files without their carriage returns:

```
diff <(tr -d '\r' < rr-out/clip_tracks.csv) <(tr -d '\r' < data/field-4k-2026-10/telemetry/clip_tracks.csv)
```

No output means that the files agree (checked on 2026-11-29 with a run that wrote LF line ends).

The `module_outcome` and `module_consensus` columns of `plate_tracks.csv` equal the outcomes and consensus strings
of `clip_tracks.csv` on all 3,177 rows (checked on 2026-11-29); `cards.csv` carries per card those of a single
plate track of the card (rule in `field-4k/reference-output/STATS-RESULTS.md`, section 12). They give the
"track-rule consensus" of `sec:res4k-accuracy` (`tab:res4k-overall`: 77 of 334 readable tracks, 23.1 %).

The side file `rr-out/clip_tracks.json` records the absolute path of the telemetry file, so edit that field before
sharing the file. The published `telemetry/clip_tracks.json` has the file name in its place
(`clip.jsonl (gzip: clip.jsonl.gz)`) and ends with a line end; apart from these two points (and, on Linux or macOS,
the line ends) the two files are equal (checked on 2026-11-29).

## 4K field-evaluation statistics

```
python -I analysis/field-4k/eval4k_stats.py
python -I analysis/field-4k/compare_reference.py
```

59-75 s and under 3 s (measured on 2026-11-29). The first command writes `analysis/field-4k/out/` (git-ignored); the
second compares it with `analysis/field-4k/reference-output/` and exits with status 0 when they agree. Which
output backs which thesis table, figure and number, and what cannot be recomputed from the public files, is in
`field-4k/README.md`.
