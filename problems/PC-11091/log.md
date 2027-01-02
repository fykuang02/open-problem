# PC-11091 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T12:31:37+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-011091/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T12:42:16+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Read the protocol-selection question and the channel literature. Chose a sweep that is feasible before final longitudinal closure and checked collective rigidity at the endpoints. Tracking the pending bit gave the density law. Parsing the same histories by successful blocks then yielded the state-level comparison.

No same-problem solution appeared in the issue search. Using known channel geometry, I compute kinetics for a specified alternative to LS. The exact block law distinguishes a shell-level selection rule from an assumption on individual states.

## Verification

- 2027-01-02T12:34:30+08:00 · Study file modification time.
- 2027-01-02T12:42:59+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Enumerated all 4096 interior inputs at three defect probabilities, tested the generating matrix against exact output weights at three arguments, counted reachable states, and checked a same-density probability ratio.

**Scope.** The narrow slit, external suffix reflections and directed final sweep restrict the result. It gives no bulk LS curve or prediction of a bulk amorphous plateau.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-011091/) · [Parisi and Zamponi](https://arxiv.org/abs/0802.2180) · [Ashwin and Bowles](https://arxiv.org/abs/0903.1874) · [Godfrey and Moore](https://arxiv.org/abs/1312.6037)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
