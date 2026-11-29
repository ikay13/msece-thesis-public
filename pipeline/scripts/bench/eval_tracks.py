#!/usr/bin/env python3
"""Track-level comparison of schedule variants against the every-frame run (2026-11-18).

Exact-string recall (summarize.py) mixes "missed the plate" with "fewer OCR reads, different
majority string". This script separates them:
  - A variant plate track is LINKED to a reference track when, at a PTS processed by both, their
    plate boxes overlap with IoU >= 0.3 (majority vote over such pairs).
  - Reference tracks are split into all tracks and SOLID tracks: >= 15 sightings in the every-frame
    run (>= 0.5 s visible) and a max plate box height >= 20 source px (OCR-usable size).
  - track_recall  = share of reference tracks linked to some variant track
  - string_match  = share of linked SOLID tracks whose variant consensus equals the reference consensus
  - plate_time    = share of the clip's frames that lie inside a SOLID track's time span (+-0.5 s),
                    i.e. what a second, dense pass would have to decode.
Usage: eval_tracks.py <results root> [res ...]
"""
import collections
import json
import os
import sys


def load(path):
    recs = [json.loads(l) for l in open(path)]
    plates = [r for r in recs if r.get('t') == 'p']
    by_pts = collections.defaultdict(list)
    per_track = collections.defaultdict(list)
    for r in plates:
        by_pts[r['pts']].append(r)
        per_track[r['track']].append(r)
    frames = [r for r in recs if r.get('t') == 'f']
    return by_pts, per_track, frames


def iou(a, b):
    ax1, ay1, ax2, ay2 = a[0], a[1], a[0] + a[2], a[1] + a[3]
    bx1, by1, bx2, by2 = b[0], b[1], b[0] + b[2], b[1] + b[3]
    iw, ih = max(0, min(ax2, bx2) - max(ax1, bx1)), max(0, min(ay2, by2) - max(ay1, by1))
    inter = iw * ih
    u = a[2] * a[3] + b[2] * b[3] - inter
    return inter / u if u > 0 else 0.0


def consensus(rs):
    c = collections.Counter(r['lpr'] for r in rs if len(r.get('lpr') or '') >= 5)
    return c.most_common(1)[0][0] if c else None


def main(root, res_list):
    out = []
    for res in res_list:
        ref_path = os.path.join(root, f'{res}-eff-all', 'telemetry', 'clip.jsonl')
        if not os.path.exists(ref_path):
            continue
        r_pts, r_tracks, r_frames = load(ref_path)
        n_frames = len(r_frames)
        solid = {t for t, rs in r_tracks.items() if len(rs) >= 15 and max(r['box'][3] for r in rs) >= 20}
        # time covered by solid tracks (+-0.5 s), as a share of all frames
        frame_ns = 1e9 / 30
        covered = set()
        for t in solid:
            p = sorted(r['pts'] for r in r_tracks[t])
            lo, hi = int(p[0] / frame_ns) - 15, int(p[-1] / frame_ns) + 15
            covered.update(range(max(0, lo), hi + 1))
        plate_time = round(len(covered) / max(1, n_frames), 3)
        r_cons = {t: consensus(rs) for t, rs in r_tracks.items()}
        for v in ('eff-stride3', 'eff-stride6', 'eff-backoff', 'eff-keyframes', 'eff-allveh'):
            path = os.path.join(root, f'{res}-{v}', 'telemetry', 'clip.jsonl')
            if not os.path.exists(path):
                continue
            v_pts, v_tracks, _ = load(path)
            votes = collections.defaultdict(collections.Counter)
            for pts, vrs in v_pts.items():
                for vr in vrs:
                    best = max(r_pts.get(pts, []), key=lambda rr: iou(vr['box'], rr['box']), default=None)
                    if best is not None and iou(vr['box'], best['box']) >= 0.3:
                        votes[vr['track']][best['track']] += 1
            link = {}  # ref track -> list of variant tracks
            for vt, c in votes.items():
                link.setdefault(c.most_common(1)[0][0], []).append(vt)
            rec_all = len(link) / max(1, len(r_tracks))
            rec_solid = len([t for t in solid if t in link]) / max(1, len(solid))
            matched = 0
            linked_solid = [t for t in solid if t in link]
            for t in linked_solid:
                vrs = [r for vt in link[t] for r in v_tracks[vt]]
                if r_cons[t] and consensus(vrs) == r_cons[t]:
                    matched += 1
            out.append({
                'res': res, 'variant': v, 'ref_tracks': len(r_tracks), 'solid_tracks': len(solid),
                'track_recall_all': round(rec_all, 2), 'track_recall_solid': round(rec_solid, 2),
                'string_match_solid': round(matched / max(1, len(linked_solid)), 2),
                'plate_time_share': plate_time,
            })
    keys = list(out[0].keys())
    print('| ' + ' | '.join(keys) + ' |')
    print('|' + '---|' * len(keys))
    for r in out:
        print('| ' + ' | '.join(str(r[k]) for k in keys) + ' |')
    json.dump(out, open(os.path.join(root, 'eval_tracks.json'), 'w'), indent=1)


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2:] or ['1080', '1440', '2160'])
