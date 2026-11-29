#!/usr/bin/env bash
# Thesis run on the Jetson Orin Nano (step 1, 2026-11-18, CC-DESK 0eea5220): module_thesis.yml with
# provenance and completeness checks. Self-contained: uses compose/lpr-eff.yml (CC-DESK e1aa642e) but
# not run_one.sh, which stays as it is for the efficiency matrix.
#
# Usage: run_thesis.sh <run_label> <input under VIDEO_ROOT: one file, or a folder of clips> <W> <H> [VAR=value ...]
#   W x H must equal the native size of every clip. By default the clips are processed at that native size.
#   PROC_SIZE=<w>x<h> (2026-11-23) processes them at a smaller size of the same aspect ratio instead: the module
#   decodes the native frames and scales them on the GPU to <w>x<h> before detection (as the on-demand
#   configuration does at 1920x1080), so a 4K recording can be tested as if processed at 1440p or 1080p without
#   re-encoding the file. Boxes in the telemetry stay in source (native) pixels.
#   Allowed VAR: SCHED_MODE PLATE_GAP VEHICLE_GAP IDLE_MAX_GAP BACKOFF_FACTOR KEYFRAMES_ONLY
#                VIDEO_ROOT RESULTS_ROOT SRC_TIMEOUT_S EOS_WAIT_S PROC_SIZE
# Writes $RESULTS_ROOT/<run_label>/: telemetry/clip.jsonl, logs/, tegrastats.log, run.json, provenance.json
# Exit 0 only if every clip was decoded completely and sent EOS; 3 if the run is incomplete; 2 on bad input.
set -uo pipefail
die() { echo "run_thesis.sh: $*" >&2; exit 2; }

LABEL=${1:?label}; INPUT=${2:?input}; W=${3:?W}; H=${4:?H}; shift 4
ALLOWED=" SCHED_MODE PLATE_GAP VEHICLE_GAP IDLE_MAX_GAP BACKOFF_FACTOR KEYFRAMES_ONLY VIDEO_ROOT RESULTS_ROOT SRC_TIMEOUT_S EOS_WAIT_S PROC_SIZE "
for kv in "$@"; do
  [[ $kv == *=* ]] || die "not VAR=value: $kv"
  name=${kv%%=*}
  [[ $ALLOWED == *" $name "* ]] || die "$name is not an allowed setting (allowed:$ALLOWED)"
  export "$kv"
done
export EFF_ROOT=${EFF_ROOT:-$HOME/lpr-efficient}
export VIDEO_ROOT=${VIDEO_ROOT:-$HOME/Savant/data/downloads_for_lpr/videos}
export RESULTS_ROOT=${RESULTS_ROOT:-$EFF_ROOT/results}
export MODULE_YML=lpr_eff/module_thesis.yml
[[ $W =~ ^[0-9]+$ && $H =~ ^[0-9]+$ ]] || die "W and H must be integers: $W x $H"
PW=$W; PH=$H
if [ -n "${PROC_SIZE:-}" ]; then
  [[ $PROC_SIZE =~ ^([0-9]+)x([0-9]+)$ ]] || die "PROC_SIZE must be <w>x<h>, e.g. 1920x1080: $PROC_SIZE"
  PW=${BASH_REMATCH[1]}; PH=${BASH_REMATCH[2]}
  [ "$PW" -le "$W" ] && [ "$PH" -le "$H" ] || die "PROC_SIZE $PROC_SIZE is larger than the native ${W}x${H}"
  [ $(( PW * H )) -eq $(( PH * W )) ] || die "PROC_SIZE $PROC_SIZE does not keep the ${W}x${H} aspect ratio"
  [ $(( PW % 2 )) -eq 0 ] && [ $(( PH % 2 )) -eq 0 ] || die "PROC_SIZE $PROC_SIZE must have even sides"
fi
export INPUT FRAME_WIDTH=$PW FRAME_HEIGHT=$PH SOURCE_ID=clip RUN_TAG=$LABEL
export SCHED_MODE=${SCHED_MODE:-all} KEYFRAMES_ONLY=${KEYFRAMES_ONLY:-0}
export RUN_DIR=$RESULTS_ROOT/$LABEL
command -v ffprobe >/dev/null || die "ffprobe not found on the host"
command -v file >/dev/null || die "file(1) not found on the host"
[ -e "$VIDEO_ROOT/$INPUT" ] || die "input not found: $VIDEO_ROOT/$INPUT"
[ -e "$RUN_DIR" ] && die "$RUN_DIR exists; use a new label (thesis runs are never overwritten)"
TMP=$(mktemp -d /tmp/run_thesis.XXXXXX)

# ---- input list, exactly as Savant's media_files source reads it (media_files_src_bin.py:210-245):
# top level only, regular files (symlinks dropped), MIME video/*, ordered by mtime (SORT_BY_TIME=True)
if [ -d "$VIDEO_ROOT/$INPUT" ]; then
  find "$VIDEO_ROOT/$INPUT" -mindepth 1 -maxdepth 1 -type f -printf '%T@\t%p\n' | sort -n | cut -f2- > "$TMP/candidates"
else
  [ -f "$VIDEO_ROOT/$INPUT" ] && [ ! -L "$VIDEO_ROOT/$INPUT" ] || die "input is not a regular file: $INPUT"
  printf '%s\n' "$VIDEO_ROOT/$INPUT" > "$TMP/candidates"
fi
: > "$TMP/clips.tsv"
while IFS= read -r f; do
  mime=$(file --no-pad --brief --mime-type -- "$f")
  [[ $mime == video/* ]] || continue
  # key=value output: ffprobe prints fields in its own order, not the order requested
  probe=$(ffprobe -v error -select_streams v:0 -show_entries stream=width,height,nb_frames,r_frame_rate \
          -of default=noprint_wrappers=1 -- "$f") || die "ffprobe failed on $f"
  pw=$(sed -n 's/^width=//p' <<< "$probe"); ph=$(sed -n 's/^height=//p' <<< "$probe")
  pn=$(sed -n 's/^nb_frames=//p' <<< "$probe"); pr=$(sed -n 's/^r_frame_rate=//p' <<< "$probe")
  [ "$pw" = "$W" ] && [ "$ph" = "$H" ] || die "$f is ${pw}x${ph}, not ${W}x${H} (mixed resolutions are not allowed)"
  [[ $pn =~ ^[0-9]+$ ]] || die "$f: ffprobe reports no frame count (nb_frames=$pn); completeness cannot be checked"
  printf '%s\t%s\t%s\t%s\t%s\n' "$f" "$pw" "$ph" "$pn" "$pr" >> "$TMP/clips.tsv"
done < "$TMP/candidates"
N=$(wc -l < "$TMP/clips.tsv")
[ "$N" -gt 0 ] || die "no video clips in $INPUT"
TOTAL_FRAMES=$(awk -F'\t' '{s += $4} END {print s}' "$TMP/clips.tsv")
SRC_TIMEOUT_S=${SRC_TIMEOUT_S:-$(( TOTAL_FRAMES / 10 + 600 ))}   # >= 10 fps processing, plus margin
EOS_WAIT_S=${EOS_WAIT_S:-600}
echo "run_thesis.sh: $N clip(s) of ${W}x${H}, processed at ${PW}x${PH}, $TOTAL_FRAMES frames, source timeout ${SRC_TIMEOUT_S}s"

state() {  # $1 = file
  {
    echo "date_utc=$(date -u +%FT%T.%NZ)"
    echo "nvpmodel=$(nvpmodel -q 2>&1 | tr '\n' ' ')"
    for c in /sys/devices/system/cpu/cpu[0-9]*/cpufreq; do
      echo "$(basename "$(dirname "$c")") cur=$(cat $c/scaling_cur_freq) min=$(cat $c/scaling_min_freq) max=$(cat $c/scaling_max_freq) gov=$(cat $c/scaling_governor)"
    done
    for d in /sys/class/devfreq/*; do
      echo "devfreq $(tr -d '\0' < $d/device/of_node/name 2>/dev/null || basename "$d") cur=$(cat $d/cur_freq) min=$(cat $d/min_freq) max=$(cat $d/max_freq) gov=$(cat $d/governor)"
    done
    for t in /sys/class/thermal/thermal_zone*; do echo "thermal $(cat $t/type)=$(cat $t/temp 2>/dev/null || echo unreadable)"; done
    free -m | sed 's/^/free /'
    echo "uptime=$(uptime)"
    ps -eo pid,pcpu,pmem,rss,comm --sort=-rss | head -12 | sed 's/^/ps /'
    docker ps --format 'container {{.Names}} {{.Image}} {{.Status}}'
  } > "$1" 2>&1
}
mkdir -p "$RUN_DIR"/{telemetry,bolo_hits,logs}
state "$TMP/before.txt"

# ---- sha256 of the same clip list, in the background at low priority
( set -o pipefail
  while IFS=$'\t' read -r f _; do
    h=$(nice -n 19 ionice -c3 sha256sum -- "$f" | cut -d' ' -f1) || h=FAILED
    printf '%s\t%s\t%s\t%s\n' "$f" "$(stat -c %s -- "$f")" "$(stat -c %Y -- "$f")" "$h"
  done < "$TMP/clips.tsv" > "$TMP/hashes.tsv" ) &
HASH_PID=$!

# ---- the run
C="docker compose -p lpreff -f $EFF_ROOT/compose/lpr-eff.yml"
TS=""
if command -v tegrastats >/dev/null; then tegrastats --interval 500 --logfile "$RUN_DIR/tegrastats.log" & TS=$!; fi
UP_OK=1
if $C up -d >"$RUN_DIR/logs/compose-up.log" 2>&1; then
  src=$($C ps -a -q video-source)
  [ -n "$src" ] && timeout "$SRC_TIMEOUT_S" docker wait "$src" >/dev/null
  for i in $(seq 1 $(( EOS_WAIT_S * 2 ))); do
    n_eos=$($C logs --no-color module 2>/dev/null | grep -c "Received EOS from source")
    [ "$n_eos" -ge "$N" ] && break
    [ "$(docker inspect -f '{{.State.Running}}' lpreff-module-1 2>/dev/null)" = true ] || break
    sleep 0.5
  done
else
  UP_OK=0
  echo "compose up failed:"; tail -5 "$RUN_DIR/logs/compose-up.log"
fi
sleep 3
for s in module video-source; do $C logs --no-color $s > "$RUN_DIR/logs/$s.log" 2>&1; done
$C down >/dev/null 2>&1
[ -n "$TS" ] && kill $TS 2>/dev/null
state "$TMP/after.txt"
wait $HASH_PID
docker image inspect --format '{{.Id}} {{join .RepoDigests ","}}' \
  "${MODULE_IMAGE:-ghcr.io/insight-platform/savant-deepstream-l4t:0.5.15-7.0}" \
  "${GST_IMAGE:-ghcr.io/insight-platform/savant-adapters-gstreamer-l4t:0.5.15}" > "$TMP/images.txt" 2>&1
( cd "$EFF_ROOT/samples/lpr_eff" && md5sum ./*.py ./*.yml ./*.txt ) > "$TMP/code_md5.txt"
md5sum "$EFF_ROOT/scripts/run_thesis.sh" "$EFF_ROOT/compose/lpr-eff.yml" >> "$TMP/code_md5.txt"

python3 - "$TMP" "$RUN_DIR" "$LABEL" "$INPUT" "$PW" "$PH" "$N" "$UP_OK" "$*" "$W" "$H" <<'PY'
import collections, datetime as dt, json, os, re, sys
tmp, run_dir, label, inp, w, h, n, up_ok, args, native_w, native_h = sys.argv[1:]
n, up_ok = int(n), up_ok == '1'
def lines(name):
    with open(os.path.join(tmp, name)) as fp:
        return fp.read().splitlines()
clips = []
for l in lines('clips.tsv'):
    f, pw, ph, nf, fr = l.split('\t')
    clips.append({'path': os.path.relpath(f, os.environ['VIDEO_ROOT']), 'width': int(pw), 'height': int(ph),
                  'nb_frames': int(nf), 'r_frame_rate': fr})   # int() crashes on a bad count: wanted
hashes = {}
for l in lines('hashes.tsv'):
    f, size, mtime, sha = l.split('\t')
    hashes[os.path.relpath(f, os.environ['VIDEO_ROOT'])] = (int(size), int(mtime), sha)
for c in clips:
    size, mtime, sha = hashes[c['path']]          # KeyError = a clip was not hashed: crash
    if not re.fullmatch(r'[0-9a-f]{64}', sha):
        raise SystemExit(f'sha256 failed for {c["path"]}: {sha!r}')
    c.update(bytes=size, mtime=mtime, sha256=sha)

log = open(os.path.join(run_dir, 'logs', 'module.log'), errors='replace').read()
def stamps(pat):
    out = []
    for m in re.finditer(r'(\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d\.\d+)Z[^\n]*' + pat, log):
        out.append(dt.datetime.fromisoformat(m.group(1)[:26]).replace(tzinfo=dt.timezone.utc).timestamp())
    return out
added, eos = stamps('Added source'), stamps('Received EOS from source')
t0, t1 = (min(added), max(eos)) if added and eos else (None, None)
frames = collections.Counter()
tel = os.path.join(run_dir, 'telemetry', 'clip.jsonl')
if os.path.exists(tel):
    for l in open(tel):
        r = json.loads(l)
        if r.get('t') == 'f':
            frames[r['src']] += 1
pw, gpu, ram = [], [], []
tpath = os.path.join(run_dir, 'tegrastats.log')
if os.path.exists(tpath) and t0:
    for l in open(tpath):
        m = re.match(r'(\d\d-\d\d-\d{4} \d\d:\d\d:\d\d)', l)
        if not m:
            continue
        t = dt.datetime.strptime(m.group(1), '%m-%d-%Y %H:%M:%S').timestamp()   # tegrastats: local time
        if not (t0 - 1 <= t <= t1 + 1):
            continue
        for rx, acc in ((r'VDD_IN (\d+)mW', pw), (r'GR3D_FREQ (\d+)%', gpu), (r'RAM (\d+)/', ram)):
            mm = re.search(rx, l)
            if mm:
                acc.append(int(mm.group(1)))
keyframes = os.environ.get('KEYFRAMES_ONLY') == '1'
per_clip = []
for c in clips:
    got = frames.get(os.path.basename(c['path']), 0)
    # every frame must reach the telemetry; with KEYFRAMES_ONLY only keyframes do (count not known here)
    per_clip.append({'clip': c['path'], 'expected_frames': None if keyframes else c['nb_frames'],
                     'processed_frames': got, 'complete': (got > 0) if keyframes else (got == c['nb_frames'])})
status = {'compose_up_ok': up_ok, 'expected_eos': n, 'eos': len(eos),
          'errors_in_module_log': len(re.findall(r'Traceback|ERROR', log)), 'per_clip': per_clip}
status['ok'] = (up_ok and len(eos) == n and status['errors_in_module_log'] == 0
                and all(p['complete'] for p in per_clip))
proc_s = (t1 - t0) if t0 else None
run = {'label': label, 'input': inp, 'native_w': int(native_w), 'native_h': int(native_h),
       'proc_w': int(w), 'proc_h': int(h), 'clips': n,
       'processing_s': round(proc_s, 2) if proc_s else None,
       'processed_frames': sum(frames.values()),
       'fps': round(sum(frames.values()) / proc_s, 1) if proc_s else None,
       'mean_power_W': round(sum(pw) / len(pw) / 1000, 2) if pw else None,
       'energy_J': round(sum(pw) / len(pw) / 1000 * proc_s, 1) if (pw and proc_s) else None,
       'mean_gpu_pct': round(sum(gpu) / len(gpu), 1) if gpu else None,
       'max_ram_MB': max(ram) if ram else None, 'ok': status['ok']}
prov = {'label': label, 'input': inp, 'args': args, 'video_root': os.environ['VIDEO_ROOT'],
        'run_dir': run_dir, 'module_yml': os.environ['MODULE_YML'],
        'env': {k: os.environ.get(k) for k in ('SCHED_MODE', 'PLATE_GAP', 'VEHICLE_GAP', 'IDLE_MAX_GAP',
                'BACKOFF_FACTOR', 'KEYFRAMES_ONLY', 'FRAME_WIDTH', 'FRAME_HEIGHT', 'PROC_SIZE', 'MODULE_IMAGE',
                'GST_IMAGE')},
        'inputs': clips, 'status': status,
        'state_before': lines('before.txt'), 'state_after': lines('after.txt'),
        'images': lines('images.txt'), 'code_md5': lines('code_md5.txt')}
json.dump(run, open(os.path.join(run_dir, 'run.json'), 'w'), indent=1)
json.dump(prov, open(os.path.join(run_dir, 'provenance.json'), 'w'), indent=1)
print(json.dumps(run))
if not status['ok']:
    print('INCOMPLETE RUN:', json.dumps(status), file=sys.stderr)
    sys.exit(3)
PY
RC=$?
[ $RC -eq 0 ] && rm -rf "$TMP" || echo "run_thesis.sh: kept raw state in $TMP" >&2
exit $RC
