#!/bin/bash
# Fresh re-run of main-run clips 1-10 of eval4k-native-1123 (2026-11-23). The final set takes clips 1-12 from the main 41-clip run; clips 11 (00342) and 12 (00343) were already
# reproduced by b4 and b1. Two batches, each with a fresh module start and at most 8 clips:
#   v1 = the three Oct 11 time-lapse clips (00021, 00022, 00026)
#   v2 = 00115 and 00336-00341
# Inputs are hard links of the 4k_testing files (same inodes, so the same mtimes and the same order).
set -u
ROOT=${THESIS_RUN_ROOT:-$HOME/thesis-videos-1123}
IN=$ROOT/inputs
RES=$ROOT/results
LOG=$ROOT/logs
for b in v1 v2; do
  if [ -e "$RES/eval4k-native-1123-$b" ]; then echo "$b EXISTS, not run $(date -Is)" >> "$LOG/run_verify_1123.log"; continue; fi
  ~/lpr-efficient/scripts/run_thesis.sh eval4k-native-1123-$b 4k_testing_$b 3840 2160 VIDEO_ROOT=$IN RESULTS_ROOT=$RES > "$LOG/eval4k-native-1123-$b.log" 2>&1
  echo "$b RUN_RC=$? $(date -Is)" >> "$LOG/run_verify_1123.log"
done
echo "ALL_DONE $(date -Is)" >> "$LOG/run_verify_1123.log"
