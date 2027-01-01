# PC-91712 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T00:23:54+08:00 · Read the catalogue and checked the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/17973) with an all-state GitHub issue search. The catalogue had no previously accepted answer for this question.
- 2027-01-02T00:44:38+08:00 · Searched both number formats again and checked recent issue titles. No additional same-problem submission appeared in this check.

## Work and comparison

2027-01-02 UTC+8. At 00:29–00:34 checked the recent order and fluctuation papers. A direct use of translation symmetry fails for the free cube. At 00:38–00:42 examined the respective coefficient and transitivity assumptions and documented the window transfer with its boundary cost. At 00:42:24 ran python -B check.py. All kernel, tile and projection checks passed. The tests do not validate the cited preprints.

Transfer the proof components of Franz, Parisi and Ricci-Tersenghi to three-dimensional mesoscopic windows by a free-cube variance perturbation, periodic pressure comparison and spatially interleaved dyadic pairs. Combine with the order input of Okuyama and Ohzeki and a tensor covariance projection to obtain a quantitative global bound.

## Verification

- 2027-01-02T00:45:25+08:00 · Study file modification time.
- 2027-01-02T00:45:27+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- The NumPy check tests parent and child kernels on sides 3 and 5, Morton geometry through 4096 sites, and the overlap covariance identities on three finite measures.

**Scope.** The boundary comparison loses a term of order window side squared divided by L. The global lower bound tends to zero and does not give a positive liminf. The cited preprint lemmas are not independently reproved.

## Sources

[Xiaotian Li, proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/17973) · [Okuyama and Ohzeki](https://arxiv.org/pdf/2612.40486v2#page=2) · [Franz, Parisi and Ricci-Tersenghi §§6.3–6.7, Appendices A–E](https://arxiv.org/pdf/2612.47081)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
