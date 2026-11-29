# Correction to MERGE.json and run.json (2026-11-23, after an independent verification)

MERGE.json ("why") and run.json ("note") say the main run's plate detections fell from clip 13 (00344). That is
wrong. Frame-by-frame comparisons of the main run with fresh runs (b1 for clips 12-19, b4 for clip 11; for clips 1-10,
v1-v4, added later on 2026-11-23, see below) show:

- clips 1-13 of the main run are identical to fresh runs (00344's low plate count is its content);
- clip 14 (00345): first difference at frame 59; 19 frames have fewer vehicles; plates identical;
- clip 15 (00346): 22 frames have fewer vehicles; no plates in either run (content);
- clip 16 (00347): 527 frames differ (vehicles 946 vs 1656, plates 0 vs 239);
- clips 17-39 (00349-00424): nothing detected; clip 40 (00430): crash after 2 frames.

In every differing frame the main run has fewer detections, never more, and its frame rate stayed at 80-84 fps.

Scope of the checks (CHECKS.json): the last clip of every source run was reproduced exactly by a fresh run (main run:
00342, 00343; b1-b4: their last clips, in one 4-clip check run). The other clips rely on the failure being one-way.
eval4k-native-1123-last2 (00430, 00431) was not reproduced.

Added 2026-11-23 22:15 (CHECKS_clips_1-10.json, verify_clips_1_10.py): main-run clips 1-10 (00021, 00022, 00026,
00115, 00336-00341) were re-run fresh on the Orin in two batches, eval4k-native-1123-v1 (the three Oct 11 time-lapse
clips) and -v2 (the other seven), and are identical, clip by clip, to the main run and to this final set (frames,
vehicle boxes and confidences, plate boxes, confidences, reads and scores). In v1 the clips ran in the main run's own
order, so 00022 and 00026 sat at the same position as before (27,000-81,000 frames after the start): that showed
determinism, not independence of position. So, added 23:02 (CHECKS_clips_2-3_alone.json, verify_clips_2_3_alone.py,
after an independent review): 00022 and 00026 each ran alone from a fresh start (-v3, -v4) and are again identical. With
CHECKS.json, every clip the final set takes from the main run (1-12) is now reproduced from a fresh start. Still
resting on the one-way argument: the clips of b1-b4 before each batch's last clip; still not reproduced: last2 (00430,
00431). MERGE.json is left unchanged because its hashes are a
record; this note supersedes its onset sentence. It also supersedes CHECKS.json's "not_checked" remark that the
failure "appeared only after about 16 clips" (vehicle detections fell from clip 14, after 13 clean clips; plates from
clip 16). The argument there for not reproducing last2 (2 clips, far below the onset) still holds.
