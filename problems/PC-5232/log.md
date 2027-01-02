# PC-5232 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T15:29:38+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005232/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T15:50:23+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Read the polarization geometry, width scale and twinning caveat, and checked the plane spacing against spectroscopy. I used spectral positivity to bound interzone suppression, chose the third zone so the envelope equation is monotone, then used two signed Markov channels and tested their combined line shape. The weak signals and domain allocations are synthetic.

Bounoua et al. discuss the two polarized peaks, fast decay along L and possible twin selectivity. No same-card solution was found. I derive a three-zone inversion and show explicitly how weak-component leakage modifies the detwinned prediction while preserving both twinned curves.

## Verification

- 2027-01-02T15:43:21+08:00 · Study file modification time.
- 2027-01-02T15:52:25+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Exercises the inversion on 20 parameter choices, computes the profiles and half-height widths, and verifies the two detwinned allocations average identically at the half-order peak.

**Scope.** The reported intensity table is a model prediction in arbitrary units. No fit to individual experimental counts, instrumental resolution or thermal evolution was performed. Actual form factors, microscopic order and detwinned signals remain open.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-005232/) · [Bounoua et al., 2023](https://arxiv.org/pdf/2302.01870) · [Bounoua et al., 2026](https://arxiv.org/pdf/2602.17311) · [YBCO6.9 spin spectroscopy](https://arxiv.org/pdf/1101.5934)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
