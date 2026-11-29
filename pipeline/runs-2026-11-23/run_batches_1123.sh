#!/bin/bash
ROOT=${THESIS_RUN_ROOT:-$HOME/thesis-videos-1123}
# Re-run of the clips whose detections failed silently in eval4k-native-1123 (2026-11-23), in batches of at most
# 8 clips, each with a fresh module start. b1 starts with 00343 and b4 with 00342, which the main run processed
# while still healthy: identical counts there confirm the main run up to clip 12.
for b in b1 b2 b3 b4; do
  ~/lpr-efficient/scripts/run_thesis.sh eval4k-native-1123-$b 4k_testing_$b 3840 2160 VIDEO_ROOT=$ROOT/inputs RESULTS_ROOT=$ROOT/results > $ROOT/logs/eval4k-native-1123-$b.log 2>&1
  echo "$b RUN_RC=$?" >> $ROOT/logs/run_batches_1123.log
done
echo ALL_DONE >> ~/thesis-videos-1123/logs/run_batches_1123.log
