# PC-5454 research log

AI-assisted work summary, with selected checks and timestamps. This is not a session transcript.

2026-12-30T00:47:11+08:00 · Queried all issue states for PC-5454 and checked the problem against the accepted collection. No earlier solution to PC-5454 was identified in the accepted list or the all-state issue search.

2026-12-30 00:51 +08:00 · Screened periodic subsets by their full offset histograms and the sum of squared free paths. The six-of-eighteen search gave no distinct fourth moments in the tested sector. Retained two eight-of-twenty-four arrays. Changing the spacing from 2 to 5/4 permits a jump with two simultaneous potential blockers while retaining the second-moment match.

2026-12-30T00:52:49+08:00 · Verified the argument against the sources below and ran `python -B -X utf8 check.py`. The computation enumerates all ordered offsets, gaps and blocking events with exact fractions. The complete numerical output is in [check_output.txt](check_output.txt).

[Simple fluctuations in simple glass formers](https://arxiv.org/abs/2408.06933), discussion after Eq. (17), motivates testing the omission of triplet input. The periodic preparations and the two probes below are independent model calculations.

Limitation. This is a controlled fixed-pair test on prepared hard-sphere arrays. It does not measure the equilibrium HS versus Mari–Kurchan contrast near their dynamical crossovers. The two probes use different protocols, each held fixed across the comparison.

## Reproduction record

- 2026-12-30T00:58:15+08:00 · Checked open and closed Physics Commons issues for PC-5454. No earlier submission on this problem was identified.
- 2026-12-29T17:00:48.975604+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `1571f3e46a453b44bc62425106e80fc9f775b2609d6318c24aadbb81367a8db3`
- Saved output SHA-256 `2c056dbe715fcc935f4063f4c395870c15f42590f1275f267e216a62fff5a8cb`
