"""LPRNet output converter for the thesis telemetry (step 1, 2026-11-18, CC-DESK 0eea5220).

Differences from ``lprnet_converter.py`` (kept unchanged for the matrix runs):
  - blanks are not characters, so the plate score is the product of the emitted characters'
    probabilities only (see lpr_ctc.py for the bug and NVIDIA's rule);
  - per-character probabilities and the raw 24-step arrays are attached to every plate LPRNet
    ran on, as *internal* attributes (declared ``internal: true`` in the module YAML, so they reach
    the pyfuncs but are never serialised to a sink);
  - the layers are validated on every call (dtype, shape, index range), so a wrong layer order or a
    model/dictionary mismatch stops the pipeline instead of producing plausible telemetry;
  - the gated reading is still attribute ``lpr`` (at least ``min_chars`` characters and score >= the
    ``lpr`` attribute's threshold, both required in the YAML) so code that reads ``lpr`` keeps
    working. Thesis analysis does not use the gate: it applies its own, configurable read rules to
    ``lpr_all`` + ``lpr_char_conf`` offline (savant-lpr/viz/read_rules.py).

Attributes produced (element LPRNet):
  lpr            str          gated reading (only when it passes the gate)
  lpr_all        str          every reading, possibly '' or short          [internal]
  lpr_char_conf  list[float]  probability per emitted character            [internal]
  lpr_steps      list[int]    arg-max class per time step (blank = 35)     [internal]
  lpr_step_prob  list[float]  arg-max probability per time step            [internal]
All carry the reading's score as their confidence.
"""
from pathlib import Path
from typing import Any, List, Optional, Tuple

import numpy as np

from savant.base.converter import BaseAttributeModelOutputConverter
from savant.base.model import AttributeModel

from samples.lpr_eff.lpr_ctc import ctc_greedy_decode, load_charset

N_STEPS = 24  # us_lprnet_baseline18: 96-px-wide input, stride 4


class LPRNetOutputConverterV2(BaseAttributeModelOutputConverter):
    def __init__(self, min_chars: int, **kwargs):
        super().__init__(**kwargs)
        self._chars = load_charset(Path(__file__).parent.resolve() / 'dict_us.txt')
        if len(self._chars) != 35:
            raise ValueError(f'dict_us.txt has {len(self._chars)} characters, expected 35')
        self._min_chars = int(min_chars)

    def __call__(
        self,
        *output_layers: np.ndarray,
        model: AttributeModel,
        roi: Tuple[float, float, float, float],
    ) -> Optional[List[Tuple[str, Any, float]]]:
        if len(output_layers) != 2 or output_layers[0] is None or output_layers[1] is None:
            raise ValueError('LPRNet: expected 2 output layers [tf_op_layer_ArgMax, tf_op_layer_Max]')
        idx, prob = output_layers
        if not np.issubdtype(idx.dtype, np.integer) or not np.issubdtype(prob.dtype, np.floating):
            raise TypeError(f'LPRNet layers out of order: expected [ArgMax int, Max float], '
                            f'got [{idx.dtype}, {prob.dtype}]')
        if idx.size != N_STEPS or prob.size != N_STEPS:
            raise ValueError(f'LPRNet: expected {N_STEPS} steps, got {idx.size} and {prob.size}')
        read = ctc_greedy_decode(idx, prob, self._chars)  # raises on out-of-range index/probability
        score = float(read.score)
        attrs: List[Tuple[str, Any, float]] = [
            ('lpr_all', read.text, score),
            ('lpr_char_conf', [float(x) for x in read.char_conf], score),
            ('lpr_steps', [int(x) for x in read.steps_idx], score),
            ('lpr_step_prob', [float(x) for x in read.steps_prob], score),
        ]
        gate = [a for a in model.output.attributes if a.name == 'lpr']
        if len(gate) != 1 or gate[0].threshold is None:
            raise ValueError("LPRNet: the module must declare attribute 'lpr' with a threshold")
        if len(read.text) >= self._min_chars and score >= float(gate[0].threshold):
            attrs.append(('lpr', read.text, score))
        return attrs
