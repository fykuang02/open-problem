# PC-91728 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T08:34:41+08:00 · Read the catalogue and checked the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/17963) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T08:50:03+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Compared the remaining four-mode gap with the existing weak and intermediate arguments. Kept a quantitative negative two-coordinate tail, bounded the remaining partial Fourier terms with complementary Gaussian heat, and estimated the HCIZ denominator via a commutator determinant. Replaced a fixed small neighborhood cutoff by local estimates at the axes. Implemented a Hadamard-coordinate integer computation, verified its first shells and ran all cells.

The trureturing four-mode note covers σ² ≤ 1/512 and σ² ≥ 3. Qingyun Qian (#19225) covers [1/4,3] and introduced a finite polynomial certificate with rank monotonicity in this range. Denis Titov (#18609) treats another regime, fixed rank and sufficiently many modes. Here sharper winding, cutoff and shifted-character estimates reach 1/20 from below, then 36 certified cells bridge to 1/4.

## Verification

- 2027-01-02T08:47:14+08:00 · Study file modification time.
- 2027-01-02T08:51:41+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Keep assertions enabled. This integer interval certificate can take several minutes. Its 36 rows check the polynomial lower bounds, with the analytic truncation, rounding and tail budgets given separately.

**Scope.** The general mode-count question is unresolved. The character, partial Poisson and two-coordinate inputs from trureturing are used explicitly. The endpoint-to-infinity synthesis relies on prior results, including Qian’s separate certificate.

## Sources

[Xiaotian Li, problem proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/17963) · [Baumann et al.](https://arxiv.org/abs/2612.03989) · [trureturing, four-mode bounds and two-coordinate estimate](https://the-omega-institute.github.io/trureturing-mdbook/Library/ProcessReconstruction/trureturing2026guefourmodes.html) · [trureturing, underlying formulas](https://the-omega-institute.github.io/trureturing-mdbook/Library/ProcessReconstruction/baumannkiskoltaivattay2026guecrosstalk.html) · [Denis Titov](https://github.com/OpenRSI-Foundation/physics-commons/issues/18609) · [Qingyun Qian](https://github.com/OpenRSI-Foundation/physics-commons/issues/19225) · [Qian, fixed proof](https://github.com/QingyunQian/OpenProblemHunter/blob/7671d2227cf8cc95cc4eb5ee72d895dfaa2ead1d/problems/optics-photonics/PC-091728-four-modes-rank-uniform/submission/solution.md)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
