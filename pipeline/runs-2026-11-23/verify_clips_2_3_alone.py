#!/usr/bin/env python3
"""Follow-up to verify_clips_1_10.py (review wf_943ab4b8, 2026-11-23): main-run clips 2 and 3 run ALONE.

In eval4k-native-1123-v1 the clips 00021, 00022, 00026 ran in the same order as in the main run, so 00022 and 00026
sat at the same position (27,000-81,000 frames after the module start) in both runs: v1 showed determinism, not that
their position did not matter. Here each runs alone from a fresh start (run_verify2_1123.sh: v3 = 00022, v4 = 00026)
and is compared with the main run and the final set, with verify_clips_1_10's signature (imported, not copied).

Writes results-1123/eval4k-native-1123-final/CHECKS_clips_2-3_alone.json (new file), then fails loudly on any
difference. Counts only, never a plate string.
"""
from __future__ import annotations

import datetime as dt
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # python -I leaves the script's folder off sys.path
from verify_clips_1_10 import BASE, FINAL, MAIN, counts, first_difference, sha256, signatures

RUNS = {"eval4k-native-1123-v3": "20261011_142445_00022_T_A.MP4", "eval4k-native-1123-v4": "20261011_172445_00026_T_A.MP4"}
OUT = FINAL / "CHECKS_clips_2-3_alone.json"


def main() -> None:
    assert not OUT.exists(), f"{OUT} exists; never overwritten"
    prov_main = {Path(i["path"]).name: i for i in json.loads((BASE / MAIN / "provenance.json").read_text("utf-8"))["inputs"]}
    sig_main, order_main = signatures(BASE / MAIN / "clip.jsonl")
    sig_final, _ = signatures(FINAL / "clip.jsonl")
    rows, ok = [], True
    for run, clip in RUNS.items():
        j = json.loads((BASE / run / "run.json").read_text("utf-8"))
        assert j["ok"] is True and j["clips"] == 1, (run, j)
        assert (j["proc_w"], j["proc_h"], j["native_w"], j["native_h"]) == (3840, 2160, 3840, 2160), run
        inputs = json.loads((BASE / run / "provenance.json").read_text("utf-8"))["inputs"]
        assert [Path(i["path"]).name for i in inputs] == [clip], (run, inputs)
        assert inputs[0]["sha256"] == prov_main[clip]["sha256"] and inputs[0]["nb_frames"] == prov_main[clip]["nb_frames"]
        sig_v, order_v = signatures(BASE / run / "clip.jsonl")
        assert order_v == [clip], (run, order_v)
        b = sig_v[clip]
        n = int(prov_main[clip]["nb_frames"])
        assert sorted(x[0] for x in b["f"]) == list(range(n)), f"{clip}: frames are not 0..{n - 1} once each"
        pos = order_main.index(clip) + 1
        same_main, same_final = sig_main[clip] == b, sig_final[clip] == b
        row = {"clip_no_in_main_run": pos, "clip": clip, "fresh_run": run, "alone": True,
               "identical_to_main_run": same_main, "identical_to_final_set": same_final, "counts": counts(b)}
        if not (same_main and same_final):
            ok = False
            row["difference_main_vs_fresh"] = first_difference(sig_main[clip], b)
        rows.append(row)
        print(f"  clip {pos} {clip} alone ({run}): main {'=' if same_main else 'DIFFERS'}, "
              f"final {'=' if same_final else 'DIFFERS'}  {counts(b)}")
    OUT.write_text(json.dumps({
        "written": dt.datetime.now().astimezone().isoformat(timespec="seconds"),
        "what": __doc__.split("\n\n")[1].replace("\n", " "), "all_identical": ok, "clips": rows,
        "input_sha256": {r: sha256(BASE / r / "clip.jsonl") for r in [MAIN, *RUNS]},
        "final_sha256": sha256(FINAL / "clip.jsonl"), "script_sha256": sha256(Path(__file__).resolve())},
        indent=1), encoding="utf-8")
    print(f"wrote {OUT}")
    if not ok:
        raise SystemExit("clips differ: see " + str(OUT))


if __name__ == "__main__":
    main()
