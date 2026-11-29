#!/bin/bash
# Follow-up to run_verify_1123.sh (2026-11-23): in -v1 the clips 00022 and 00026 ran in the same
# order and at the same position (27,000-81,000 frames after start) as in the main run, so v1 showed determinism but
# did not move them to a fresh start. Here each runs ALONE, with a fresh module start:
#   v3 = 00022 (main-run clip 2), v4 = 00026 (main-run clip 3).
set -eu
cd "${THESIS_RUN_ROOT:-$HOME/thesis-videos-1123}"
IN=$PWD/inputs; RES=$PWD/results; LOG=$PWD/logs
declare -A CLIP=([v3]=20261011_142445_00022_T_A.MP4 [v4]=20261011_172445_00026_T_A.MP4)
for b in v3 v4; do
  [ ! -e "inputs/4k_testing_$b" ] && [ ! -e "$RES/eval4k-native-1123-$b" ] || { echo "$b exists, not run $(date -Is)" >> "$LOG/run_verify2_1123.log"; continue; }
  mkdir "inputs/4k_testing_$b"; ln "inputs/4k_testing/${CLIP[$b]}" "inputs/4k_testing_$b/"
  set +e
  ~/lpr-efficient/scripts/run_thesis.sh eval4k-native-1123-$b 4k_testing_$b 3840 2160 VIDEO_ROOT=$IN RESULTS_ROOT=$RES > "$LOG/eval4k-native-1123-$b.log" 2>&1
  echo "$b ${CLIP[$b]} RUN_RC=$? $(date -Is)" >> "$LOG/run_verify2_1123.log"
  set -e
done
echo "ALL_DONE $(date -Is)" >> "$LOG/run_verify2_1123.log"
