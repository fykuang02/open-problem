# PC-90920 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T03:36:18+08:00 · Read the catalogue and checked the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/6311) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T03:46:29+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I compared the derivative terms in Eqs. (15)–(16) with the subleading dimensions in the listing. Averaging at half offsets suggested inverting the cosine factor at low momentum. I bounded its truncated tail before computing independent rational moment weights.

Somoza, Serna and Nahum give the paired transformation and exhibit opposite-parity derivative terms. I use physical half-cell phases to construct bounded compact filters, with a uniform coefficient estimate and a matching support obstruction for this class.

## Verification

- 2027-01-02T03:40:48+08:00 · Study file modification time.
- 2027-01-02T03:50:11+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Exact rational axial moment checks through order r = 8 and numerical comparison over 39,304 cubic momenta test the interpolation and uniform bound.

**Scope.** This is an operator construction for separated insertions. It does not determine the four dimensions, remove same-parity descendants or account for the independent slow finite-size correction.

## Sources

[Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/6311) · [Somoza, Serna and Nahum §III A](https://arxiv.org/pdf/2012.15845#page=8) · [Oppenheim et al.](https://arxiv.org/abs/2311.17994) · [Bonati, Pelissetto and Vicari](https://arxiv.org/abs/2112.01824) · [Recent simulations](https://arxiv.org/abs/2612.02605)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
