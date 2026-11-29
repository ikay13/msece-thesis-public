#!/usr/bin/env bash
# Run one clip through one pipeline variant and record timing, power and memory.
# Usage: run_one.sh <run_label> <input path under VIDEO_ROOT> <W> <H> [VAR=value ...]
# Writes $EFF_ROOT/results/<run_label>/{telemetry/,logs/,tegrastats.log,run.json}
set -uo pipefail
export EFF_ROOT=${EFF_ROOT:-$HOME/lpr-efficient}
export VIDEO_ROOT=${VIDEO_ROOT:-$HOME/Savant/data/downloads_for_lpr/videos}
LABEL=${1:?label}; export INPUT=${2:?input}; export FRAME_WIDTH=${3:?W}; export FRAME_HEIGHT=${4:?H}; shift 4
for kv in "$@"; do export "$kv"; done
export SOURCE_ID=${SOURCE_ID:-clip} RUN_TAG=$LABEL
export RUN_DIR=${RESULTS_ROOT:-$EFF_ROOT/results}/$LABEL
rm -rf "$RUN_DIR"; mkdir -p "$RUN_DIR"/{telemetry,bolo_hits,logs}
PROFILE=""; [ "${BASELINE:-0}" = 1 ] && PROFILE="--profile baseline"
C="docker compose -p lpreff $PROFILE -f $EFF_ROOT/compose/lpr-eff.yml"

TS=""
if command -v tegrastats >/dev/null; then tegrastats --interval 500 --logfile "$RUN_DIR/tegrastats.log" & TS=$!; fi
t0=$(date +%s.%N)
if $C up -d >"$RUN_DIR/logs/compose-up.log" 2>&1; then
  src=$($C ps -a -q video-source)
  [ -n "$src" ] && timeout 1800 docker wait "$src" >/dev/null
  # wait until the module has logged one EOS per input file (N_EOS, default 1; max 600 s) unless it died
  for i in $(seq 1 1200); do
    [ "$($C logs --no-color module 2>/dev/null | grep -c "Received EOS from source")" -ge "${N_EOS:-1}" ] && break
    [ "$(docker inspect -f '{{.State.Running}}' lpreff-module-1 2>/dev/null)" = true ] || break
    sleep 0.5
  done
else
  echo "compose up failed (module not healthy?)"; tail -3 "$RUN_DIR/logs/compose-up.log"
fi
sleep 3
t1=$(date +%s.%N)
for s in module video-source json-sink video-sink; do $C logs --no-color $s > "$RUN_DIR/logs/$s.log" 2>&1 || true; done
$C down >/dev/null 2>&1
[ -n "$TS" ] && kill $TS 2>/dev/null
python3 - "$RUN_DIR" "$LABEL" "$INPUT" "$t0" "$t1" <<'PY'
import json, re, sys, datetime as dt
run_dir, label, inp, t0, t1 = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]), float(sys.argv[5])
log = open(f'{run_dir}/logs/module.log', errors='replace').read()
def ts(pat, last=False):
    ms = re.findall(r'(\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d\.\d+)Z[^\n]*' + pat, log)
    if not ms:
        return None
    s = ms[-1] if last else ms[0]
    return dt.datetime.fromisoformat(s[:26]).replace(tzinfo=dt.timezone.utc).timestamp()
# folder runs have one EOS per clip: first source start -> last EOS
a, e = ts('Added source'), ts('Received EOS from source', last=True)
init = re.search(r'Initialization took (\S+)\.', log)
sch = re.findall(r'(\d+) decoded frames, (\d+) ran the detector cascade', log)
sched = (sum(int(x) for x, _ in sch), sum(int(y) for _, y in sch)) if sch else None
pw, gpu, ram = [], [], []
try:
    for line in open(f'{run_dir}/tegrastats.log'):
        m = re.match(r'(\d\d-\d\d-\d{4} \d\d:\d\d:\d\d)', line)
        if m and a and e:   # keep samples inside the processing window (tegrastats uses local time)
            t = dt.datetime.strptime(m.group(1), '%m-%d-%Y %H:%M:%S').timestamp()
            if not (a - 1 <= t <= e + 1):
                continue
        m = re.search(r'VDD_IN (\d+)mW', line); pw.append(int(m.group(1))) if m else None
        m = re.search(r'GR3D_FREQ (\d+)%', line); gpu.append(int(m.group(1))) if m else None
        m = re.search(r'RAM (\d+)/', line); ram.append(int(m.group(1))) if m else None
except FileNotFoundError:
    pass
proc_s = (e - a) if (a and e) else None
out = {
    'label': label, 'input': inp, 'wall_s': round(t1 - t0, 1),
    'processing_s': round(proc_s, 2) if proc_s else None,
    'init': init.group(1) if init else None,
    'decoded_frames': sched[0] if sched else None,
    'cascade_frames': sched[1] if sched else None,
    'mean_power_W': round(sum(pw) / len(pw) / 1000, 2) if pw else None,
    'energy_J': round(sum(pw) / len(pw) / 1000 * proc_s, 1) if (pw and proc_s) else None,
    'mean_gpu_pct': round(sum(gpu) / len(gpu), 1) if gpu else None,
    'max_ram_MB': max(ram) if ram else None,
    'errors': len(re.findall(r'Traceback|ERROR', log)),
}
json.dump(out, open(f'{run_dir}/run.json', 'w'), indent=1)
print(json.dumps(out))
PY
