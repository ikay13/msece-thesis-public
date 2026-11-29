#!/usr/bin/env python3
"""Fresh re-run check of clips 1-10 of the final native-4K set (2026-11-23; James: "Yes you can re-run the main clips
1-10 fresh").

The final set (results-1123/eval4k-native-1123-final, merge_runs_v2.py) takes clips 1-12 from the 41-clip folder run
eval4k-native-1123, whose detections later failed silently (from clip 14). Clips 11 and 12 were reproduced exactly by
the batches b4 and b1 (CHECKS.json); clips 1-10 rested on the failure being one-way. Here they are re-run fresh on the
Orin in two batches (run_verify_1123.sh: v1 = the three Oct 11 time-lapse clips; v2 = 00115 and 00336-00341, each
batch with a fresh module start) and compared clip by clip with (a) the main run and (b) the final set.

Signature (the same fields as merge_runs_v2.signature): per frame (frame, nv, np, src_w, src_h); every vehicle record
(frame, det_box, conf); every plate record (frame, det_box, conf, lpr_all, lpr_all_score). Track ids, uids and PTS
offsets depend on the run and are left out. Each list is sorted by repr so that None and strings never compare.

Writes results-1123/eval4k-native-1123-final/CHECKS_clips_1-10.json (a new file; CHECKS.json stays as written), then
fails loudly if any clip differs. Prints and writes counts only, never a plate string.
"""
from __future__ import annotations

import collections
import datetime as dt
import hashlib
import json
from pathlib import Path

BASE = Path(r"C:\Users\Owner\src\orin-lpr-efficient\results-1123")
FINAL = BASE / "eval4k-native-1123-final"
MAIN = "eval4k-native-1123"
VERIFY = ["eval4k-native-1123-v1", "eval4k-native-1123-v2"]
N_CHECK = 10                      # clips 1-10 of the main run, in its processing order
OUT = FINAL / "CHECKS_clips_1-10.json"
SCHEMA = "lpr-thesis-telemetry/3"


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def signatures(path: Path) -> tuple[dict[str, dict[str, list]], list[str]]:
    """One pass over a telemetry file: per source clip its signature, and the clips in processing order."""
    sig: dict[str, dict[str, list]] = collections.defaultdict(lambda: {"f": [], "v": [], "p": []})
    order: list[str] = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            r = json.loads(line)
            t = r["t"]
            if t == "run":
                assert r["schema"] == SCHEMA, (path, r.get("schema"))
                continue
            if t not in ("f", "v", "p"):
                continue
            src = r["src"]
            s = sig[src]
            if t == "f":
                if not order or order[-1] != src:
                    assert src not in order, f"{path}: {src} appears twice"
                    order.append(src)
                s["f"].append((r["frame"], r["nv"], r["np"], r["src_w"], r["src_h"]))
            elif t == "v":
                s["v"].append((r["frame"], tuple(r["det_box"] or ()), r["conf"]))
            else:
                s["p"].append((r["frame"], tuple(r["det_box"] or ()), r["conf"], r.get("lpr_all"), r.get("lpr_all_score")))
    for s in sig.values():
        for k in s:
            s[k].sort(key=repr)
    return dict(sig), order


def first_difference(a: dict[str, list], b: dict[str, list]) -> dict:
    """Where two signatures part: counts and frame numbers only (no plate strings)."""
    out = {}
    for k in ("f", "v", "p"):
        ca, cb = collections.Counter(map(repr, a[k])), collections.Counter(map(repr, b[k]))
        only_a, only_b = ca - cb, cb - ca
        frames = sorted({int(x.split(",", 1)[0].lstrip("(")) for x in list(only_a) + list(only_b)})
        out[k] = {"only_first": sum(only_a.values()), "only_second": sum(only_b.values()),
                  "first_frames": frames[:10]}
    return out


def counts(s: dict[str, list]) -> dict:
    return {"frames": len(s["f"]), "vehicle_records": len(s["v"]), "plate_records": len(s["p"]),
            "plate_records_with_read": sum(1 for x in s["p"] if x[3])}


def main() -> None:
    assert not OUT.exists(), f"{OUT} exists; never overwritten"
    prov_main = {Path(i["path"]).name: i for i in json.loads((BASE / MAIN / "provenance.json").read_text("utf-8"))["inputs"]}
    assert len(prov_main) == 41
    runs = {}
    for r in VERIFY:
        j = json.loads((BASE / r / "run.json").read_text("utf-8"))
        assert j["ok"] is True, (r, j)
        assert (j["proc_w"], j["proc_h"], j["native_w"], j["native_h"]) == (3840, 2160, 3840, 2160), r
        runs[r] = j
        for i in json.loads((BASE / r / "provenance.json").read_text("utf-8"))["inputs"]:
            n = Path(i["path"]).name
            assert i["sha256"] == prov_main[n]["sha256"] and i["nb_frames"] == prov_main[n]["nb_frames"], (r, n)

    sig_main, order_main = signatures(BASE / MAIN / "clip.jsonl")
    sig_final, order_final = signatures(FINAL / "clip.jsonl")
    check_clips = order_main[:N_CHECK]
    assert order_final[:N_CHECK] == check_clips, "the final set's first clips are not the main run's"
    sig_v, order_v, owner = {}, [], {}
    for r in VERIFY:
        s, o = signatures(BASE / r / "clip.jsonl")
        for src in o:
            owner[src] = r
        sig_v.update(s)
        order_v += o
    assert order_v == check_clips, ("re-run order differs from main-run clips 1-10", len(order_v))

    rows, ok = [], True
    for k, src in enumerate(check_clips, 1):
        a, b, c = sig_main[src], sig_v[src], sig_final[src]
        n = int(prov_main[src]["nb_frames"])
        assert sorted(x[0] for x in b["f"]) == list(range(n)), f"{src}: re-run frames are not 0..{n - 1} once each"
        same_main, same_final = a == b, c == b
        row = {"clip_no": k, "clip": src, "fresh_run": owner[src], "identical_to_main_run": same_main,
               "identical_to_final_set": same_final, "counts": counts(b)}
        if not (same_main and same_final):
            ok = False
            row["difference_main_vs_fresh"] = first_difference(a, b)
            row["difference_final_vs_fresh"] = first_difference(c, b)
        rows.append(row)
        print(f"  clip {k:2d} {src}: main {'=' if same_main else 'DIFFERS'}, final {'=' if same_final else 'DIFFERS'}"
              f"  {counts(b)}")

    OUT.write_text(json.dumps({
        "written": dt.datetime.now().astimezone().isoformat(timespec="seconds"),
        "what": __doc__.split("\n\n")[1].replace("\n", " "),
        "signature": __doc__.split("\n\n")[2].replace("\n", " "),
        "all_identical": ok, "clips": rows,
        "runs": {r: {k: runs[r].get(k) for k in ("label", "input", "clips", "processed_frames", "ok")} for r in VERIFY},
        "input_sha256": {r: sha256(BASE / r / "clip.jsonl") for r in [MAIN] + VERIFY},
        "final_sha256": sha256(FINAL / "clip.jsonl"), "script_sha256": sha256(Path(__file__).resolve())},
        indent=1), encoding="utf-8")
    print(f"wrote {OUT}")
    if not ok:
        raise SystemExit("clips differ: see " + str(OUT))
    print(f"all {N_CHECK} clips identical to the main run and to the final set")


if __name__ == "__main__":
    main()
