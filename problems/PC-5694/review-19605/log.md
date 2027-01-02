# PC-5694 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T06:35:25+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005694/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T06:48:24+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I checked the correlation-time convention and the distinction between translational and orientational observables. I used moment interpolation with the lower support endpoint to construct an extremal law and separated permanent from fluctuating mobilities. I diagonalized the symmetric two-state model, matched relaxation times numerically and checked monotonicity before interpreting threshold crossings.

The issue search returned an unrelated problem proposal. Relative to the simulation comparisons in [Simon et al.](https://arxiv.org/abs/2506.21290), [Pihlajamaa et al.](https://arxiv.org/abs/2302.09549) and [Abraham and Bagchi](https://arxiv.org/abs/0809.0368), the additions are a sharp moment obstruction, an exact conditional-variance budget and a matched factorial control showing the interaction of observable and spread.

## Verification

- 2027-01-02T06:46:26+08:00 · Study file modification time.
- 2027-01-02T06:50:14+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- The script inverts the sharp bound, evaluates three target slowdowns for four diameter spreads and three probe or switching controls, checks moment feasibility and computes the 20% crossings by bisection.

**Scope.** The control is a stochastic benchmark with a specified barrier law. It does not measure the causal fraction in the interacting liquids. Independent rotational clocks or non-Gaussian conditional increments can invalidate the test.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-005694/) · [Simon et al.](https://arxiv.org/abs/2506.21290) · [Pihlajamaa et al.](https://arxiv.org/abs/2302.09549) · [Abraham and Bagchi](https://arxiv.org/abs/0809.0368) · [Long-time rotation](https://arxiv.org/abs/2604.21512)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.

## Review follow-up · 2027-01-02

[Review by Xiao Huang, #19605](https://github.com/OpenRSI-Foundation/physics-commons/issues/19605). I corrected the probe contribution in the result and manuscript to 0.218. The check now computes both order averages from the unrounded model outputs. They are 0.6712908885 and 0.2183597549 and add to the total before rounding.

Prepared with GPT-6 via Codex. The original fixed version remains accessible. This note records a revision and does not replace the original research history.
