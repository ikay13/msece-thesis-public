"""Tests for read_rules.py on synthetic plate tracks (frame period 1/30 s)."""
import copy
import os

import numpy as np
import pandas as pd
import pytest
import yaml

from read_rules import accept_reading, evaluate_tracks, summarise, sweep

HERE = os.path.dirname(os.path.abspath(__file__))
CFG = yaml.safe_load(open(os.path.join(HERE, '..', 'config', 'read_rules.yml')))
NS = 1_000_000_000 // 30


def track(track_id, reads, src='c_N_A.MP4', start=0):
    """reads: list of (frame offset, text or None for 'LPRNet did not run', score, per-char confidence)."""
    rows = []
    for off, text, score, conf in reads:
        rows.append({'src': src, 'frame': start + off, 'pts': (start + off) * NS, 'track': track_id, 'uid': off,
                     'lpr_ran': text is not None, 'lpr_all': text, 'lpr_all_score': score,
                     'lpr_char_conf': conf})
    return rows


def steady(text, n, score=0.9, start=0, step=1):
    return [(start + i * step, text, score, [0.98] * len(text)) for i in range(n)]


def test_short_plates_are_not_excluded_by_length():
    assert accept_reading('1', 0.9, [0.9], CFG['read'])
    assert accept_reading('BUS4', 0.9, [0.95] * 4, CFG['read'])
    assert not accept_reading('', 0.0, [], CFG['read'])
    assert not accept_reading('ABCDEFGHJ', 0.9, [0.99] * 9, CFG['read'])  # 9 > max_chars


def test_outcomes_read_partial_no_read_not_attempted():
    rows = (track(1, steady('ABC1234', 60))                                   # 2 s steady: read
            + track(2, steady('XY12', 5))                                     # 5 frames: too short -> partial
            + track(3, [(i, 'Q', 0.1, [0.1]) for i in range(40)])             # LPR ran, nothing passes: no_read
            + track(4, [(i, None, None, None) for i in range(10)]))           # never ran
    # one more frame elsewhere so every clip has a frame period
    t = evaluate_tracks(pd.DataFrame(rows), CFG).set_index('track')
    assert t.loc[1, 'outcome'] == 'read' and t.loc[1, 'consensus'] == 'ABC1234'
    assert t.loc[2, 'outcome'] == 'partial'
    assert t.loc[3, 'outcome'] == 'no_read'
    assert t.loc[4, 'outcome'] == 'not_attempted'
    assert summarise(t.reset_index()) == {'read': 1, 'partial': 1, 'no_read': 1, 'not_attempted': 1, 'tracks': 4}


def test_contiguous_versus_cumulative_time():
    # 3 bursts of 11 frames (0.37 s each) separated by ~1 s gaps: cumulative 1.1 s, longest run 0.37 s.
    # (Not exactly 30 frames: PTS steps are integer ns, 33,333,333 ns, so 30 frames = 0.99999999 s.)
    reads = steady('7GH21', 11, start=0) + steady('7GH21', 11, start=40) + steady('7GH21', 11, start=80)
    df = pd.DataFrame(track(1, reads))
    r = evaluate_tracks(df, CFG).iloc[0]
    assert r['cumulative_s'] == pytest.approx(1.1, rel=1e-6)
    assert r['contiguous_s'] == pytest.approx(11 / 30, rel=1e-6)
    for req, expect in (('contiguous', 'partial'), ('cumulative', 'read'), ('any', 'read'), ('both', 'partial')):
        c = copy.deepcopy(CFG)
        c['track']['require'] = req
        assert evaluate_tracks(df, c).iloc[0]['outcome'] == expect, req


def test_share_and_ties():
    reads = steady('AB12', 30) + steady('A812', 30, start=30)        # 50/50 split: tie -> partial
    r = evaluate_tracks(pd.DataFrame(track(1, reads)), CFG).iloc[0]
    assert r['tie'] and r['outcome'] == 'partial'


def test_partial_string_masks_weak_characters():
    reads = [(i, 'AB12', 0.6, [0.99, 0.3, 0.99, 0.99]) for i in range(5)]
    r = evaluate_tracks(pd.DataFrame(track(1, reads)), CFG).iloc[0]
    assert r['outcome'] == 'partial' and r['partial_string'] == 'A?12'


def test_position_vote_recovers_a_plate_whose_votes_split_across_near_identical_strings():
    """20 x 'ABC1234', 12 x 'A8C1234', 12 x 'ABC1Z34' interleaved over 44 frames: no whole string has a
    majority (20/44), but every position does."""
    texts = ['ABC1234'] * 20 + ['A8C1234'] * 12 + ['ABC1Z34'] * 12
    order = [texts[i] for i in np.random.default_rng(3).permutation(len(texts))]
    reads = [(i, t, 0.8, [0.97] * 7) for i, t in enumerate(order)]
    df = pd.DataFrame(track(1, reads))
    m = copy.deepcopy(CFG); m['track']['consensus'] = 'mode'
    r_mode = evaluate_tracks(df, m).iloc[0]
    assert r_mode['outcome'] == 'partial' and r_mode['share'] == pytest.approx(20 / 44)
    v = copy.deepcopy(CFG); v['track']['consensus'] = 'position_vote'; v['track']['min_position_agreement'] = 6 / 7
    r_vote = evaluate_tracks(df, v).iloc[0]
    assert r_vote['consensus'] == 'ABC1234' and r_vote['outcome'] == 'read'
    assert r_vote['share'] == pytest.approx(32 / 44)   # weakest position: 32 of 44 equal-weight votes
    assert r_vote['n_support'] == 44                    # every reading agrees on >= 6 of 7 characters


def test_sweep_reports_every_setting():
    df = pd.DataFrame(track(1, steady('ABC1234', 20)) + track(2, steady('XY12', 40, score=0.6)))
    s = sweep(df, CFG, {'read.min_score': [0.5, 0.7], 'track.min_cumulative_s': [0.5, 2.0]})
    assert len(s) == 4
    row = s[(s['read.min_score'] == 0.7) & (s['track.min_cumulative_s'] == 0.5)].iloc[0]
    assert row['read'] == 1 and row['no_read'] == 1   # track 2's 0.6 scores fail min_score 0.7


def test_unknown_rule_name_fails_loudly():
    with pytest.raises(KeyError):
        sweep(pd.DataFrame(track(1, steady('AB1', 5))), CFG, {'read.min_scor': [0.5]})
