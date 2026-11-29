#!/usr/bin/env bash
# Matrix v2 (2026-11-18): fresh TensorRT engines, sparse-detection tracker, 4K clip chosen by a keyframe scan.
# Public copy: the two camera folders under the video root are parameters (CAM_N4, CAM_N5); pipeline/README.md
# lists every change from the script that ran.
set -u
: "${CAM_N4:?set CAM_N4 to the folder under the video root that holds the N4 Pro clips (Front-Forward/...)}"
: "${CAM_N5:?set CAM_N5 to the folder under the video root that holds the N5 clips (Front-Forward/...)}"
export RESULTS_ROOT=$HOME/lpr-efficient/results2; mkdir -p $RESULTS_ROOT
R=$HOME/lpr-efficient/scripts/run_one.sh
V=$HOME/Savant/data/downloads_for_lpr/videos
echo "=== 4K keyframe scan $(date +%T)"
best=""; bestn=-1; i=0
for f in $(cd $V && ls $CAM_N4/Front-Forward/3840x2160p/*/*.MP4); do
  i=$((i+1)); RESULTS_ROOT=$HOME/lpr-efficient/results2-scan $R scan4k-$i $f 3840 2160 SCHED_MODE=all KEYFRAMES_ONLY=1 >/dev/null
  n=$(grep -c '"t": "p"' $HOME/lpr-efficient/results2-scan/scan4k-$i/telemetry/clip.jsonl 2>/dev/null || echo 0)
  echo "scan4k-$i $f plates=$n"; [ "$n" -gt "$bestn" ] && { bestn=$n; best=$f; }
done
echo "4K clip chosen: $best ($bestn plate records at 2 fps)"
declare -A CLIP=(
  [1080]="$CAM_N4/Front-Forward/1920x1080p/0-1min/20251103_152221_00611_N_A.MP4 1920 1080"
  [1440]="$CAM_N5/Front-Forward/2560x1440p/0-1min/20250624_183554_00871_P_A.MP4 2560 1440"
  [2160]="$best 3840 2160"
)
for res in 1080 1440 2160; do
  set -- ${CLIP[$res]}; clip=$1; w=$2; h=$3
  echo "=== $res $clip $(date +%T)"
  $R ${res}-eff-all       $clip $w $h SCHED_MODE=all
  $R ${res}-eff-stride3   $clip $w $h SCHED_MODE=stride PLATE_GAP=3
  $R ${res}-eff-stride6   $clip $w $h SCHED_MODE=stride PLATE_GAP=6
  $R ${res}-eff-backoff   $clip $w $h SCHED_MODE=backoff PLATE_GAP=3 VEHICLE_GAP=6 IDLE_MAX_GAP=15 BACKOFF_FACTOR=3
  $R ${res}-eff-keyframes $clip $w $h SCHED_MODE=all KEYFRAMES_ONLY=1
  $R ${res}-eff-allveh    $clip $w $h SCHED_MODE=all MODULE_YML=lpr_eff/module_eff_allveh.yml
  $R ${res}-baseline      $clip $w $h BASELINE=1 MODULE_YML=license_plate_recognition/module_batch_1080p.yml CODEC=h264
done
echo "=== done $(date +%T)"
python3 $HOME/lpr-efficient/scripts/summarize.py $RESULTS_ROOT
