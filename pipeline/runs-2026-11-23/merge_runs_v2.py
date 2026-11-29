#!/usr/bin/env python3
"""Final telemetry set of the native-4K thesis run of 2026-11-23 (CC-DESK), replacing merge_runs.py's set.

What happened: eval4k-native-1123 (all 41 clips in one folder run) degraded SILENTLY. Plate detections fell from clip
13 (00344), clips 15-16 had vehicles but no plates, and clips 17-39 (00349-00424) had no detection at all although
they show heavy traffic; GPU load, memory and swap stayed flat and the log shows no error until an LPRNet "Internal
data stream error" stopped the run at clip 40 (00430). So only clips 1-12 of that run are usable, and only if a fresh
run reproduces them: the batches b1 and b4 start with 00343 and 00342 (main-run clips 12 and 11) for that check.

Sources, every clip exactly once:
  eval4k-native-1123         clips 1-12 (00021 ... 00343): kept only if 00342 and 00343 match the fresh runs
  eval4k-native-1123-b1..b4  00344-00424 (fresh module per batch of <= 8 clips); overlap clips used for the check only
  eval4k-native-1123-last2   00430, 00431
Output (git-ignored, local, holds plate strings): results-1123/eval4k-native-1123-final/ with clip.jsonl, run.json,
the source runs' run/provenance files and MERGE.json. Fails loudly on any mismatch or missing frame.
"""
from __future__ import annotations

import collections
import hashlib
import json
import shutil
from pathlib import Path

BASE = Path(r"C:\Users\Owner\src\orin-lpr-efficient\results-1123")
OUT = BASE / "eval4k-native-1123-final"
SCHEMA = "lpr-thesis-telemetry/3"
MAIN = "eval4k-native-1123"
BATCHES = ["eval4k-native-1123-b1", "eval4k-native-1123-b2", "eval4k-native-1123-b3", "eval4k-native-1123-b4"]
LAST2 = "eval4k-native-1123-last2"
CHECK = {"20261013_172424_00343_N_A.MP4": "eval4k-native-1123-b1", "20261013_172324_00342_N_A.MP4": "eval4k-native-1123-b4"}
N_MAIN_KEEP = 12  # clips 1-12 of the main run, in its processing order
TOTAL_FRAMES = 153675


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def records(run: str):
    with open(BASE / run / "clip.jsonl", encoding="utf-8") as fh:
        for line in fh:
            yield line, json.loads(line)


def signature(run: str, src: str) -> dict:
    """Everything a clip's processing produced except ids that depend on the run (track ids, uids, PTS offset):
    per frame the counts, every vehicle box with its confidence, every plate box with its read."""
    f, v, p = [], [], []
    for _, r in records(run):
        if r.get("src") != src:
            continue
        if r["t"] == "f":
            f.append((r["frame"], r["nv"], r["np"], r["src_w"], r["src_h"]))
        elif r["t"] == "v":
            v.append((r["frame"], tuple(r["det_box"] or ()), r["conf"]))
        elif r["t"] == "p":
            p.append((r["frame"], tuple(r["det_box"] or ()), r["conf"], r.get("lpr_all"), r.get("lpr_all_score")))
    return {"f": sorted(f), "v": sorted(v), "p": sorted(p)}


def main() -> None:
    assert not OUT.exists(), f"{OUT} exists; never overwritten"
    runs = {r: json.loads((BASE / r / "run.json").read_text(encoding="utf-8")) for r in [MAIN, LAST2] + BATCHES}
    for r in [LAST2] + BATCHES:
        assert runs[r]["ok"] is True, (r, runs[r])
    for r, j in runs.items():
        assert (j["proc_w"], j["proc_h"], j["native_w"], j["native_h"]) == (3840, 2160, 3840, 2160), r
    prov = json.loads((BASE / MAIN / "provenance.json").read_text(encoding="utf-8"))
    expect = {Path(i["path"]).name: i for i in prov["inputs"]}
    assert len(expect) == 41
    for r in [LAST2] + BATCHES:  # every rerun read the same content (hard links of the same files)
        for i in json.loads((BASE / r / "provenance.json").read_text(encoding="utf-8"))["inputs"]:
            n = Path(i["path"]).name
            assert i["sha256"] == expect[n]["sha256"] and i["nb_frames"] == expect[n]["nb_frames"], (r, n)

    # main-run clip order, and the clips kept from it
    order = []
    for _, r in records(MAIN):
        if r["t"] == "f" and (not order or order[-1] != r["src"]):
            assert r["src"] not in order, "a clip appears twice in the main run"
            order.append(r["src"])
    keep_main = set(order[:N_MAIN_KEEP])
    assert set(CHECK) <= keep_main, "the check clips must be among the kept main-run clips"

    # determinism check: the kept main-run clips 11 and 12 against fresh runs
    check = {}
    for src, rerun in CHECK.items():
        a, b = signature(MAIN, src), signature(rerun, src)
        same = {k: a[k] == b[k] for k in a}
        check[src] = {"rerun": rerun, "identical": same, "counts_main": {k: len(a[k]) for k in a},
                      "counts_rerun": {k: len(b[k]) for k in b}}
        assert all(same.values()), f"{src}: main run differs from {rerun}: {check[src]}"

    # which run supplies which clip
    owner = {s: MAIN for s in keep_main}
    for r in BATCHES + [LAST2]:
        srcs = {rec["src"] for _, rec in records(r) if rec["t"] == "f"}
        for s in srcs:
            if s in CHECK and CHECK[s] == r:
                continue  # overlap clip: used for the check only
            assert s not in owner, f"{s} supplied twice ({owner[s]}, {r})"
            owner[s] = r
    assert set(owner) == set(expect), sorted(set(expect) ^ set(owner))

    OUT.mkdir(parents=True)
    tmp = OUT / "clip.jsonl.part"
    frames = collections.defaultdict(list)
    counts = collections.Counter()
    with open(tmp, "w", encoding="utf-8", newline="\n") as out:
        for r in [MAIN] + BATCHES + [LAST2]:
            pending = None  # a run header is written only before a clip this run supplies
            last_kept = False  # an eos is written only after a clip this run supplies
            for line, rec in records(r):
                t = rec["t"]
                if t == "run":
                    assert rec["schema"] == SCHEMA
                    pending = line
                    continue
                if t == "eos":
                    if pending is None and last_kept:
                        out.write(line)
                    continue
                src = rec["src"]
                last_kept = owner[src] == r
                if not last_kept:
                    pending = None
                    continue
                if pending is not None:
                    out.write(pending)
                    pending = None
                out.write(line)
                counts[(r, t)] += 1
                if t == "f":
                    frames[src].append(int(rec["frame"]))
    per_clip = {}
    for name, i in sorted(expect.items()):
        n = int(i["nb_frames"])
        assert sorted(frames[name]) == list(range(n)), f"{name}: frames are not 0..{n - 1} once each"
        per_clip[name] = {"frames": n, "from": owner[name]}
    assert sum(v["frames"] for v in per_clip.values()) == TOTAL_FRAMES
    tmp.rename(OUT / "clip.jsonl")
    for r in [MAIN, LAST2] + BATCHES:
        shutil.copy2(BASE / r / "run.json", OUT / f"run_{r}.json")
        shutil.copy2(BASE / r / "provenance.json", OUT / f"provenance_{r}.json")
    shutil.copy2(BASE / MAIN / "provenance.json", OUT / "provenance.json")  # all 41 inputs with sha256
    (OUT / "run.json").write_text(json.dumps({
        "label": "eval4k-native-1123", "input": "4k_testing", "native_w": 3840, "native_h": 2160, "proc_w": 3840,
        "proc_h": 2160, "clips": 41, "processed_frames": TOTAL_FRAMES, "ok": True,
        "merged_from": {r: sorted(s for s, o in owner.items() if o == r) for r in [MAIN] + BATCHES + [LAST2]},
        "note": "timing and power per source run in run_<label>.json; the main run's are invalid (silent failure "
                "from clip 13); see MERGE.json"}, indent=1), encoding="utf-8")
    (OUT / "MERGE.json").write_text(json.dumps({
        "why": __doc__.split("\n\n")[1], "determinism_check": check, "per_clip": per_clip,
        "records_written": {f"{r}:{t}": c for (r, t), c in sorted(counts.items())},
        "input_sha256": {r: sha256(BASE / r / "clip.jsonl") for r in [MAIN, LAST2] + BATCHES},
        "output_sha256": sha256(OUT / "clip.jsonl"), "script_sha256": sha256(Path(__file__).resolve())},
        indent=1), encoding="utf-8")
    print(f"final set: 41 clips, {TOTAL_FRAMES} frames -> {OUT}")
    for src, c in check.items():
        print(f"  check {src}: identical to {c['rerun']} ({c['counts_main']})")
    for r in [MAIN] + BATCHES + [LAST2]:
        print(f"  {r}: {sum(1 for o in owner.values() if o == r)} clips")


if __name__ == "__main__":
    main()
