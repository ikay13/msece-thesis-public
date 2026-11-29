"""Unit tests for samples/lpr_eff/lpr_ctc.py (no Savant needed). Run: python -m pytest -q tests"""
import os
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'samples', 'lpr_eff'))

from lpr_ctc import ctc_greedy_decode, legacy_sample_decode, load_charset  # noqa: E402

DICT = os.path.join(HERE, '..', 'samples', 'lpr_eff', 'dict_us.txt')
CHARS = load_charset(DICT)
BLANK = len(CHARS)


def ix(c):
    return CHARS.index(c)


def test_charset_has_35_characters_and_no_empty_entry():
    assert len(CHARS) == 35
    assert '' not in CHARS
    raw = open(DICT).read().split('\n')
    assert len(raw) == 36 and raw[-1] == ''  # the trailing newline the sample converter trips over


def test_basic_collapse_and_first_step_confidence():
    idx = [ix('A'), ix('A'), BLANK, ix('B'), ix('B'), ix('C'), BLANK] + [BLANK] * 17
    prob = [0.9, 0.99, 0.5, 0.8, 0.95, 0.7, 0.6] + [0.99] * 17
    r = ctc_greedy_decode(idx, prob, CHARS)
    assert r.text == 'ABC'
    assert r.char_conf == pytest.approx([0.9, 0.8, 0.7])
    assert r.char_step == [0, 3, 5]
    assert r.score == pytest.approx(0.9 * 0.8 * 0.7)
    assert len(r.steps_idx) == 24 and len(r.steps_prob) == 24


def test_repeat_across_blank_is_two_characters_without_blank_is_one():
    assert ctc_greedy_decode([ix('7'), BLANK, ix('7')], [1, 1, 1], CHARS).text == '77'
    assert ctc_greedy_decode([ix('7'), ix('7'), ix('7')], [1, 1, 1], CHARS).text == '7'


def test_all_blank_gives_empty_text_and_zero_score():
    r = ctc_greedy_decode([BLANK] * 24, [0.99] * 24, CHARS)
    assert r.text == '' and r.char_conf == [] and r.score == 0.0


def test_out_of_range_index_raises():
    """An index above the blank (or negative) means a model/dictionary mismatch: fail loudly."""
    with pytest.raises(ValueError, match='model/dictionary mismatch'):
        ctc_greedy_decode([ix('X'), 99, ix('X')], [0.9, 0.9, 0.8], CHARS)
    with pytest.raises(ValueError):
        ctc_greedy_decode([-1, ix('X')], [0.9, 0.9], CHARS)


def test_probability_outside_unit_interval_raises():
    with pytest.raises(ValueError, match='outside'):
        ctc_greedy_decode([ix('X')], [1.5], CHARS)


def _nvidia_port(idx, prob, n_chars):
    """Line-by-line port of NVIDIA's nvinfer_custom_lpr_parser.cpp decode loop (deepstream_lpr_app):
    skip out-of-range steps, collapse repeats, push a character (and its first-step probability)
    when a new non-blank class starts, product of the pushed probabilities."""
    text, conf, prev = [], [], None
    for t, c in enumerate(idx):
        if not (0 <= c <= n_chars):
            continue
        if t == 0 or c != prev:
            prev = c
            if c != n_chars:
                text.append(CHARS[c]); conf.append(prob[t])
    return ''.join(text), conf


def test_matches_nvidia_parser_on_random_in_range_sequences():
    rng = np.random.default_rng(7)
    for _ in range(5000):
        idx = np.where(rng.random(24) < 0.5, BLANK, rng.integers(0, BLANK, 24))
        for t in range(1, 24):
            if rng.random() < 0.35:
                idx[t] = idx[t - 1]
        prob = rng.uniform(0.0, 1.0, 24)
        ours = ctc_greedy_decode(idx, prob, CHARS)
        text, conf = _nvidia_port([int(x) for x in idx], prob, BLANK)
        assert ours.text == text
        assert ours.char_conf == pytest.approx(conf)


def test_mismatched_lengths_raise():
    with pytest.raises(ValueError):
        ctc_greedy_decode([1, 2, 3], [0.5, 0.5], CHARS)


def test_score_differs_from_sample_only_by_blank_probabilities():
    """Property test: same text as the sample converter; the sample's score equals ours times the
    probability at the first step of every blank run (the bug), plus step 0 when it is a blank."""
    rng = np.random.default_rng(20261118)
    dict_lines = open(DICT).read().split('\n')
    for _ in range(3000):
        idx = np.where(rng.random(24) < 0.55, BLANK, rng.integers(0, BLANK, 24))
        # make runs: repeat previous class sometimes
        for t in range(1, 24):
            if rng.random() < 0.35:
                idx[t] = idx[t - 1]
        prob = rng.uniform(0.3, 1.0, 24)
        ours = ctc_greedy_decode(idx, prob, CHARS)
        text, score = legacy_sample_decode(idx, prob, dict_lines)
        assert text == ours.text
        blank_factor = 1.0
        prev = None
        for t in range(24):
            c = int(idx[t])
            if c != prev and c == BLANK:
                blank_factor *= prob[t]
            prev = c
        expected = (ours.score if ours.char_conf else 1.0) * blank_factor
        assert score == pytest.approx(expected, rel=1e-9)
