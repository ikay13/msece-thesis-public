#!/usr/bin/env python3
"""Configurable read-acceptance rules for thesis telemetry (lpr-thesis-telemetry/3), applied offline.

Step 1, 2026-11-18 (CC-DESK 0eea5220), from James's brief: plates can have 1-8 characters (university
buses carry 4, specialty plates 1-2), so length must not decide; a score condition is wanted; the
reading must persist for a contiguous or a cumulative time; partial reads and no-reads must be
counted so that the cost of every rule is visible; the rules must stay adjustable as data comes in.

Per reading (one plate on one frame), from the stored raw LPRNet output:
  accepted   min_chars <= len(lpr_all) <= max_chars, lpr_all_score >= min_score and
             min(lpr_char_conf) >= min_char_conf
Per plate track (src, plate track id):
  consensus  track.consensus = 'mode': the most frequent accepted string, share = its fraction of the
             accepted readings; 'position_vote': per-character vote weighted by character probability
             over the readings of the modal length, share = the weakest position's vote fraction
  supporting readings: equal to the consensus ('mode'), or of its length and agreeing on at least
             min_position_agreement of its characters ('position_vote')
  contiguous_s  longest run of supporting readings whose successive gaps are <= max_gap_s,
                measured first-to-last plus one frame period
  cumulative_s  number of supporting readings times the clip's frame period
  outcome    'read'          share >= min_share and the time condition (`require`) holds
             'partial'       accepted readings exist but the track condition fails; the partial string
                             masks characters whose mean probability is below partial.char_conf_floor
             'no_read'       LPRNet ran but no reading was accepted
             'not_attempted' LPRNet never ran on the plate (possible only with skip schedules)
Times come from the video PTS (ns), not wall clock, and only as differences within one clip: in a
folder run Savant keeps PTS running across clips while frame numbers restart at 0 per clip, so tracks
are keyed by (src, track) and located by per-clip frame number.

Usage:
  read_rules.py apply <telemetry.jsonl> --config config/read_rules.yml [--out DIR]
  read_rules.py sweep <telemetry.jsonl> --config config/read_rules.yml --grid read.min_score=0.3,0.5,0.7 \
                      --grid track.min_cumulative_s=0.3,1,2 [--out DIR]
"""
from __future__ import annotations

import argparse
import collections
import copy
import hashlib
import itertools
import json
import os

import numpy as np
import pandas as pd
import yaml

SCHEMA = 'lpr-thesis-telemetry/3'
REQUIRE = ('contiguous', 'cumulative', 'any', 'both')


def load_plates(path: str) -> pd.DataFrame:
    rows = []
    with open(path, 'r', encoding='utf-8') as fp:
        for line in fp:
            r = json.loads(line)
            if r['t'] == 'run' and r.get('schema') != SCHEMA:
                raise ValueError(f"{path}: schema {r.get('schema')!r}, expected {SCHEMA!r}")
            if r['t'] == 'p':
                rows.append({k: r.get(k) for k in ('src', 'frame', 'pts', 'track', 'uid', 'lpr_ran', 'lpr_all',
                                                    'lpr_all_score', 'lpr_char_conf')})
    df = pd.DataFrame(rows)
    if df.empty:
        raise ValueError(f'{path}: no plate records')
    return df


def frame_period_s(df: pd.DataFrame) -> dict:
    """Median PTS step per clip, in seconds (the clip's frame period)."""
    out = {}
    for src, g in df.groupby('src'):
        pts = np.sort(g['pts'].unique())
        if len(pts) < 2:
            raise ValueError(f'{src}: fewer than 2 frames with plates; frame period unknown')
        out[src] = float(np.median(np.diff(pts))) / 1e9
    return out


def accept_reading(text, score, char_conf, cfg_read: dict) -> bool:
    if text is None:
        return False
    n = len(text)
    if not cfg_read['min_chars'] <= n <= cfg_read['max_chars']:
        return False
    if score < cfg_read['min_score']:
        return False
    if n and min(char_conf) < cfg_read['min_char_conf']:
        return False
    return True


def _longest_run_s(pts_s: np.ndarray, max_gap_s: float, period_s: float) -> float:
    if len(pts_s) == 0:
        return 0.0
    best, start = 0.0, pts_s[0]
    for a, b in zip(pts_s[:-1], pts_s[1:]):
        if b - a > max_gap_s:
            best = max(best, a - start + period_s)
            start = b
    return max(best, pts_s[-1] - start + period_s)


def consensus_mode(acc: pd.DataFrame):
    """Most frequent whole string. Returns (consensus, share, tie, supporting-reading mask)."""
    top = collections.Counter(acc['lpr_all']).most_common()
    consensus, k = top[0]
    tie = len(top) > 1 and top[1][1] == k
    return consensus, k / len(acc), tie, (acc['lpr_all'] == consensus).to_numpy()


def consensus_position_vote(acc: pd.DataFrame, min_agreement: float):
    """Character-wise vote weighted by each character's probability, over the readings of the modal
    length (length ties go to the length with the larger summed score). share = the weakest position's
    winning vote fraction. A reading supports the consensus if it has that length and agrees on at
    least ceil(min_agreement * length) positions."""
    lengths = collections.defaultdict(lambda: [0, 0.0])
    for text, score in zip(acc['lpr_all'], acc['lpr_all_score']):
        lengths[len(text)][0] += 1
        lengths[len(text)][1] += score
    ranked = sorted(lengths.items(), key=lambda kv: (kv[1][0], kv[1][1]), reverse=True)
    L = ranked[0][0]
    tie = len(ranked) > 1 and ranked[1][1] == ranked[0][1]
    same_len = acc[acc['lpr_all'].str.len() == L]
    chars, shares = [], []
    for i in range(L):
        votes = collections.defaultdict(float)
        for text, conf in zip(same_len['lpr_all'], same_len['lpr_char_conf']):
            votes[text[i]] += conf[i]
        best = sorted(votes.items(), key=lambda kv: kv[1], reverse=True)
        tie = tie or (len(best) > 1 and best[0][1] == best[1][1])
        chars.append(best[0][0])
        shares.append(best[0][1] / sum(votes.values()))
    consensus = ''.join(chars)
    need = int(np.ceil(min_agreement * L))
    support = np.array([len(t) == L and sum(a == b for a, b in zip(t, consensus)) >= need for t in acc['lpr_all']])
    return consensus, (min(shares) if shares else 0.0), tie, support


def evaluate_tracks(plates: pd.DataFrame, cfg: dict) -> pd.DataFrame:
    if cfg['track']['require'] not in REQUIRE:
        raise ValueError(f"track.require must be one of {REQUIRE}")
    method = cfg['track']['consensus']
    if method not in ('mode', 'position_vote'):
        raise ValueError("track.consensus must be 'mode' or 'position_vote'")
    periods = frame_period_s(plates)
    rows = []
    for (src, track), g in plates.groupby(['src', 'track'], sort=True):
        g = g.sort_values('pts')
        period = periods[src]
        ran = g[g['lpr_ran'].astype(bool)]
        acc_mask = [accept_reading(t, s, c, cfg['read']) for t, s, c in
                    zip(ran['lpr_all'], ran['lpr_all_score'], ran['lpr_char_conf'])]
        acc = ran[acc_mask]
        # first/last frame are per-clip indices (in a folder run Savant restarts frame_num per clip but
        # keeps PTS running across clips, so PTS is only used for differences within one clip)
        rec = {'src': src, 'track': int(track), 'n_sightings': len(g), 'n_attempts': len(ran),
               'n_accepted': len(acc), 'first_frame': int(g['frame'].iloc[0]), 'last_frame': int(g['frame'].iloc[-1]),
               'duration_s': (g['pts'].iloc[-1] - g['pts'].iloc[0]) / 1e9 + period}
        if len(ran) == 0:
            rec['outcome'] = 'not_attempted'
        elif len(acc) == 0:
            rec['outcome'] = 'no_read'
        else:
            if method == 'mode':
                consensus, share, tie, support = consensus_mode(acc)
            else:
                consensus, share, tie, support = consensus_position_vote(acc, cfg['track']['min_position_agreement'])
            same = acc[support]
            pts_s = same['pts'].to_numpy() / 1e9
            contiguous = _longest_run_s(pts_s, cfg['track']['max_gap_s'], period)
            cumulative = len(same) * period
            # per-position mean probability over the supporting readings of the consensus length
            conf = np.array([c for t, c in zip(same['lpr_all'], same['lpr_char_conf']) if len(t) == len(consensus)], dtype=float)
            mean_conf = conf.mean(axis=0) if (len(consensus) and len(conf)) else np.zeros(len(consensus))
            t_ok = {'contiguous': contiguous >= cfg['track']['min_contiguous_s'],
                    'cumulative': cumulative >= cfg['track']['min_cumulative_s']}
            req = cfg['track']['require']
            time_ok = (t_ok[req] if req in t_ok else
                       (t_ok['contiguous'] or t_ok['cumulative']) if req == 'any' else
                       (t_ok['contiguous'] and t_ok['cumulative']))
            ok = share >= cfg['track']['min_share'] and time_ok and not tie
            floor = cfg['partial']['char_conf_floor']
            rec.update({'consensus': consensus, 'consensus_len': len(consensus), 'share': share,
                        'tie': tie, 'n_support': int(len(same)), 'contiguous_s': contiguous, 'cumulative_s': cumulative,
                        'char_conf_mean': [round(float(x), 6) for x in mean_conf],
                        'partial_string': ''.join(ch if m >= floor else '?' for ch, m in zip(consensus, mean_conf)),
                        'outcome': 'read' if ok else 'partial'})
        rows.append(rec)
    return pd.DataFrame(rows)


def summarise(tracks: pd.DataFrame) -> dict:
    c = tracks['outcome'].value_counts().to_dict()
    return {k: int(c.get(k, 0)) for k in ('read', 'partial', 'no_read', 'not_attempted')} | {'tracks': len(tracks)}


def _set(cfg: dict, dotted: str, value):
    d = cfg
    keys = dotted.split('.')
    for k in keys[:-1]:
        d = d[k]
    if keys[-1] not in d:
        raise KeyError(f'unknown rule {dotted!r}')
    d[keys[-1]] = value


def _parse(v: str):
    for cast in (int, float):
        try:
            return cast(v)
        except ValueError:
            pass
    return v


def sweep(plates: pd.DataFrame, cfg: dict, grid: dict) -> pd.DataFrame:
    names = list(grid)
    rows = []
    for values in itertools.product(*(grid[n] for n in names)):
        c = copy.deepcopy(cfg)
        for n, v in zip(names, values):
            _set(c, n, v)
        rows.append({**dict(zip(names, values)), **summarise(evaluate_tracks(plates, c))})
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('mode', choices=['apply', 'sweep'])
    ap.add_argument('telemetry')
    ap.add_argument('--config', required=True)
    ap.add_argument('--grid', action='append', default=[], help='rule=v1,v2,... (sweep only)')
    ap.add_argument('--out')
    a = ap.parse_args()
    cfg = yaml.safe_load(open(a.config))
    plates = load_plates(a.telemetry)
    out = a.out or os.path.dirname(os.path.abspath(a.telemetry))
    os.makedirs(out, exist_ok=True)
    stem = os.path.splitext(os.path.basename(a.telemetry))[0]
    side = {'telemetry': os.path.abspath(a.telemetry),
            'telemetry_sha256': hashlib.sha256(open(a.telemetry, 'rb').read()).hexdigest(), 'config': cfg}
    if a.mode == 'apply':
        tracks = evaluate_tracks(plates, cfg)
        tracks.to_csv(os.path.join(out, f'{stem}_tracks.csv'), index=False)
        side['summary'] = summarise(tracks)
        json.dump(side, open(os.path.join(out, f'{stem}_tracks.json'), 'w'), indent=1)
        print(json.dumps(side['summary']))
    else:
        if not a.grid:
            raise SystemExit('sweep needs at least one --grid rule=v1,v2,...')
        grid = {}
        for g in a.grid:
            name, vals = g.split('=', 1)
            grid[name] = [_parse(v) for v in vals.split(',')]
        table = sweep(plates, cfg, grid)
        table.to_csv(os.path.join(out, f'{stem}_sweep.csv'), index=False)
        side['grid'] = grid
        json.dump(side, open(os.path.join(out, f'{stem}_sweep.json'), 'w'), indent=1)
        print(table.to_string(index=False))


if __name__ == '__main__':
    main()
