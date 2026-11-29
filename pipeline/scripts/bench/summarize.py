#!/usr/bin/env python3
"""Summarize benchmark runs (v2, 2026-11-18): speed, power, and agreement with the every-frame run.

Timing, efficient pipeline: the telemetry pyfunc sits at the END of the pipeline and writes
`wall_start` (first processed frame leaves the cascade) and `wall_end` (EOS leaves the cascade),
so [wall_start, wall_end] is the exact frame-active window. Speed is reported as x real time
(clip seconds / processing seconds), which is what matters for batch work.
Timing, old pipeline (no telemetry): module log "Added source" -> "Received EOS from source" at the
module's INPUT. Frames still in flight at EOS (x264 holds ~49) are not inside that window, so this
overstates the old pipeline's speed slightly.
Power: mean tegrastats VDD_IN inside the window (1 s samples, local time on the Orin).

Accuracy proxy (no ground truth yet): per plate track, consensus = most frequent LPRNet string of
length >= 5 (PlateGuard-style voting). recall = share of the every-frame run's consensus strings a
variant also produced; samples/track = processed sightings per plate track (what the offline
distance estimate averages over).
"""
import collections
import datetime as dt
import json
import os
import re
import sys


def read_jsonl(path):
    return [json.loads(l) for l in open(path)]


def tegra_power(path, t0, t1):
    pw, gpu = [], []
    if not os.path.exists(path):
        return None, None
    for line in open(path):
        m = re.match(r'(\d\d-\d\d-\d{4} \d\d:\d\d:\d\d)', line)
        if not m:
            continue
        t = dt.datetime.strptime(m.group(1), '%m-%d-%Y %H:%M:%S').timestamp()
        if not (t0 - 0.5 <= t <= t1 + 0.5):
            continue
        m = re.search(r'VDD_IN (\d+)mW', line)
        if m:
            pw.append(int(m.group(1)))
        m = re.search(r'GR3D_FREQ (\d+)%', line)
        if m:
            gpu.append(int(m.group(1)))
    mean = lambda v: round(sum(v) / len(v), 1) if v else None
    return (mean(pw) / 1000 if pw else None), mean(gpu)


def tracks(recs):
    per = collections.defaultdict(list)
    for r in recs:
        if r.get('t') == 'p':
            per[r.get('track')].append(r)
    out = {}
    for tid, rs in per.items():
        c = collections.Counter(r['lpr'] for r in rs if len(r.get('lpr') or '') >= 5)
        out[tid] = {'n': len(rs), 'consensus': c.most_common(1)[0][0] if c else None}
    return out


def run_stats(run_dir):
    info = json.load(open(os.path.join(run_dir, 'run.json')))
    tel = os.path.join(run_dir, 'telemetry', 'clip.jsonl')
    if os.path.exists(tel):
        recs = read_jsonl(tel)
        head = next((r for r in recs if r.get('t') == 'run'), {})
        eos = next((r for r in recs if r.get('t') == 'eos'), {})
        if head.get('wall_start') and eos.get('wall_end'):
            info['window_s'] = eos['wall_end'] - head['wall_start']
            info['W'], info['gpu'] = tegra_power(os.path.join(run_dir, 'tegrastats.log'),
                                                 head['wall_start'], eos['wall_end'])
        t = tracks(recs)
        info['tracks'] = len(t)
        info['records'] = sum(v['n'] for v in t.values())
        info['consensus'] = sorted({v['consensus'] for v in t.values() if v['consensus']})
        info['frames_with_plate'] = sum(1 for r in recs if r.get('t') == 'f' and r.get('np'))
    else:
        info['window_s'] = info.get('processing_s')
        info['W'], info['gpu'] = info.get('mean_power_W'), info.get('mean_gpu_pct')
        rows = []
        tdir = os.path.join(run_dir, 'telemetry')
        for f in (os.listdir(tdir) if os.path.isdir(tdir) else []):
            if f.endswith('.csv'):
                rows += [l.split(',') for l in open(os.path.join(tdir, f)).read().splitlines()[1:]]
        info['records'] = len(rows)
        info['raw_strings'] = len({r[5] for r in rows if len(r) > 5 and len(r[5]) >= 5})
    return info


def main(root):
    runs = sorted(d for d in os.listdir(root) if os.path.exists(os.path.join(root, d, 'run.json')))
    S = {d: run_stats(os.path.join(root, d)) for d in runs}
    order = ['baseline', 'eff-all', 'eff-allveh', 'eff-stride3', 'eff-stride6', 'eff-backoff', 'eff-keyframes']
    out_rows = []
    for res in sorted({d.split('-')[0] for d in runs}, key=int):
        ref = S.get(f'{res}-eff-all', {})
        src_frames = ref.get('decoded_frames') or 0
        clip_s = src_frames / 30.0 if src_frames else None
        for v in order:
            d = f'{res}-{v}'
            if d not in S:
                continue
            s = S[d]
            w = s.get('window_s')
            recall = None
            if s.get('consensus') is not None and ref.get('consensus'):
                recall = round(len(set(ref['consensus']) & set(s['consensus'])) / len(ref['consensus']), 2)
            out_rows.append({
                'res': res, 'variant': v,
                'proc_s': round(w, 2) if w else None,
                'x_realtime': round(clip_s / w, 1) if (w and clip_s) else None,
                'src_fps': round(src_frames / w, 1) if (w and src_frames) else None,
                'cascade_frames': s.get('cascade_frames'),
                'W': s.get('W'), 'J': round(s['W'] * w, 0) if (s.get('W') and w) else None,
                'gpu%': s.get('gpu'), 'ramMB': s.get('max_ram_MB'),
                'plate_tracks': s.get('tracks'), 'plate_records': s.get('records'),
                'consensus_strings': len(s['consensus']) if s.get('consensus') is not None else s.get('raw_strings'),
                'recall_vs_all': recall,
                'samples_per_track': round(s['records'] / s['tracks'], 1) if s.get('tracks') else None,
            })
    keys = list(out_rows[0].keys())
    print('| ' + ' | '.join(keys) + ' |')
    print('|' + '---|' * len(keys))
    for r in out_rows:
        print('| ' + ' | '.join('' if r[k] is None else str(r[k]) for k in keys) + ' |')
    json.dump({'rows': out_rows, 'runs': S}, open(os.path.join(root, 'summary.json'), 'w'), indent=1, default=str)


if __name__ == '__main__':
    main(sys.argv[1])
