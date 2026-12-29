# PC-3542 research log

AI-assisted work summary, with selected checks and timestamps. This is not a session transcript.

2026-12-30T00:47:14+08:00 · Queried all issue states for PC-3542 and checked the problem against the accepted collection. No earlier solution to PC-3542 was identified in the accepted list or the all-state issue search. [Earlier feedback on PC-11482](https://github.com/OpenRSI-Foundation/physics-commons/issues/11714#issuecomment-8171892357) explains why a gauge-removable layered model by itself cannot answer a spin-glass question. Only the information inequality and tail consequences here are asserted for genuine spin glasses.

2026-12-30 00:51 +08:00 · Compared independent signs and row-column products. A fixed orientation gives anisotropy. Investigated orientation averaging and the equal-minor issue. Switched from a maximal minor to a continuous mixture of well-conditioned pivots to handle exceptional limiting directions.

2026-12-30 01:00 +08:00 · Revisited the related PC-11482 scope decision. Kept the sheets as a comparison and derived a separate common-disorder information constraint on real spin glasses, including a high-moment obstruction.

2026-12-30T01:01:50+08:00 · Verified the argument against the sources below and ran `python -B -X utf8 check.py`. The finite example enumerates all row and column signs and checks the entropy, pair moments and a four-sheet distinction. The radial and large-window limits are analytic. The complete numerical output is in [check_output.txt](check_output.txt).

[Höller and Read](https://arxiv.org/abs/1909.03284), [Read](https://arxiv.org/abs/2108.11849) and [Metastates and Replica Symmetry Breaking](https://arxiv.org/abs/2204.10345) motivate comparing correlation and information. The calculation uses the classical ordered plus/minus phases of the square-lattice Ising model at sufficiently low positive temperature.

Limitation. The overlap inequality holds for the spin-glass question itself. It gives a necessary test and a conditional ordering, not equality. The explicit separation is in a correlated Mattis proxy with disconnected sheets and a global orientation variable, outside the usual frustrated spin-glass class.

## Reproduction record

- 2026-12-30T00:58:12+08:00 · Checked open and closed Physics Commons issues for PC-3542. No earlier submission on this problem was identified.
- 2026-12-29T17:02:06.477602+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `838290cd67014350ac706b3cf24ecf9796296b2fd94398cde93affa44a903910`
- Saved output SHA-256 `26cd9a27904b0fce3b7490ce379e9c8e185f1cf026764378b129f457577feecb`
