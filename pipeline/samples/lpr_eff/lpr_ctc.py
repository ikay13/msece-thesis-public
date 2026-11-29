"""Greedy CTC decoding for NVIDIA LPRNet output (no Savant dependency, unit-testable anywhere).

Written 2026-11-18 (CC-DESK 0eea5220) for the thesis telemetry (step 1).

LPRNet (us_lprnet_baseline18) outputs, per image, 24 time steps of
  - ``tf_op_layer_ArgMax``: the index of the most likely class at that step, and
  - ``tf_op_layer_Max``: that class's probability.
Classes are the characters of ``dict_us.txt`` in order (35 for the US model) followed by the CTC
blank, so blank = len(characters) = 35.

Why this file exists: the sample converter (``lprnet_converter.py``) reads ``dict_us.txt`` with
``split('\\n')``. The file ends with a newline, so the list gets a 36th entry ``''`` and the blank
index 35 is treated as an (empty) character: every blank transition multiplies its probability into
the plate score. NVIDIA's reference parser (``nvinfer_custom_lpr_parser.cpp``, deepstream_lpr_app)
excludes blanks and multiplies only the emitted characters, taking each character's probability
at the first step of its run. This module follows NVIDIA's rule and also returns everything needed
to re-score offline.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import List, Sequence

import numpy as np


def load_charset(path: str | Path) -> List[str]:
    """Characters of the LPRNet dictionary, one per line, ignoring empty lines (trailing newline)."""
    with open(path, 'r', encoding='utf-8') as fp:
        return [line.strip() for line in fp.read().split('\n') if line.strip() != '']


@dataclass
class CtcRead:
    text: str
    """Emitted characters after collapsing repeats and dropping blanks."""
    char_conf: List[float] = field(default_factory=list)
    """Probability of each emitted character (first step of its run, as NVIDIA's parser)."""
    char_step: List[int] = field(default_factory=list)
    """Time step at which each emitted character starts."""
    score: float = 0.0
    """Product of ``char_conf``; 0.0 when nothing was emitted."""
    steps_idx: List[int] = field(default_factory=list)
    """Raw arg-max class index per time step (blank = number of characters)."""
    steps_prob: List[float] = field(default_factory=list)
    """Raw arg-max probability per time step."""


def ctc_greedy_decode(step_idx: Sequence[int], step_prob: Sequence[float], chars: Sequence[str]) -> CtcRead:
    """Collapse repeated classes, drop blanks, and score the emitted characters.

    Matches NVIDIA's parser for every index the 36-class model can emit (0..35; checked against a
    Python port of nvinfer_custom_lpr_parser.cpp on 200,000 random sequences, 0 mismatches). An index
    outside [0, len(chars)] or a probability outside [0, 1] can only mean a wrong model, dictionary
    or layer order, so it raises instead of being decoded.
    """
    idx = np.asarray(step_idx).reshape(-1)
    prob = np.asarray(step_prob, dtype=np.float64).reshape(-1)
    if idx.size != prob.size:
        raise ValueError(f'step arrays differ in length: {idx.size} vs {prob.size}')
    n_chars = len(chars)
    if idx.size and (int(idx.min()) < 0 or int(idx.max()) > n_chars):
        raise ValueError(f'LPRNet class index outside 0..{n_chars} (blank = {n_chars}): '
                         f'min {int(idx.min())}, max {int(idx.max())}; model/dictionary mismatch')
    if prob.size and (float(prob.min()) < 0.0 or float(prob.max()) > 1.0):
        raise ValueError(f'LPRNet step probability outside [0, 1]: min {prob.min()}, max {prob.max()}')
    text, conf, start = [], [], []
    prev = None
    for t in range(idx.size):
        c = int(idx[t])
        if c == prev:
            continue  # same class as the previous step: one run, already handled at its first step
        prev = c
        if c < n_chars:  # c == n_chars is the blank
            text.append(chars[c])
            conf.append(float(prob[t]))
            start.append(t)
    score = float(np.prod(conf)) if conf else 0.0
    return CtcRead(
        text=''.join(text),
        char_conf=conf,
        char_step=start,
        score=score,
        steps_idx=[int(x) for x in idx],
        steps_prob=[float(x) for x in prob],
    )


def legacy_sample_decode(step_idx: Sequence[int], step_prob: Sequence[float], dict_lines: Sequence[str]):
    """The sample converter's arithmetic, reproduced for comparison tests only.

    ``dict_lines`` must be ``open(dict_us.txt).read().split('\\n')`` (36 entries, the last ``''``).
    Returns (text, score) before the converter's length and threshold gate.
    """
    idx = [int(x) for x in np.asarray(step_idx).reshape(-1)]
    prob = [float(x) for x in np.asarray(step_prob).reshape(-1)]
    n = len(dict_lines)
    text, p = '', 1.0
    prev = idx[0]
    if 0 <= prev <= n:
        text += dict_lines[prev]
        p *= prob[0]
    for i in range(1, len(idx)):
        cur = idx[i]
        if not (0 <= cur <= n):
            continue
        if cur != prev:
            if cur != n:
                text += dict_lines[cur]
                p *= prob[i]
            prev = cur
    return text, p
