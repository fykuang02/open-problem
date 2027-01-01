# PC-91699 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T06:35:26+08:00 · Read the catalogue and checked the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/17957) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T06:48:23+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I compared the proposal’s occupied comparison to the strip and cut construction of #18123. I separated the R<B/4 events before applying product domination. The first budget uses three added-noise sites per four-edge star. I checked the contraction with variable street rate, then used lattice RSW at a mesh depending on the crossing scale to keep the occupied comparison independent of any continuum RSW assumption.

[Denis Titov, #18123](https://github.com/OpenRSI-Foundation/physics-commons/issues/18123) gives the lower bound 10⁻¹³⁰⁰ and treats general exponential tails. I keep his split strip costs, reduce common small disks to stars of four edges and tighten the added-noise estimate. For the upper side I combine the proposal’s occupied comparison with counts of many streets and an invariant bond-crossing argument.

## Verification

- 2027-01-02T06:44:27+08:00 · Study file modification time.
- 2027-01-02T06:50:14+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Exact rational bounds check the domination and stretching budgets. A finite center grid checks the star rule and 39 square cuts test the large-bin count. The percolation implications are analytic.

**Scope.** The unit-rate constants are far apart. No sharp dense-limit constant or sparse-grid order is obtained. The quantitative claims use the cited stretched-lattice and RSW theorems.

## Sources

[Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/17957) · [Titov, fixed comparison](https://github.com/DTitovAI/physics-commons-research/blob/7b18280def54040b7e09cb7800abd53fae5511b6/pc-91699/proof.md) · [Hilário et al.](https://arxiv.org/pdf/2311.14644) · [Spinka](https://arxiv.org/abs/2506.04797) · [Jahnel et al.](https://arxiv.org/abs/2205.15366) · [Köhler-Schindler and Tassion](https://arxiv.org/pdf/2011.04618)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
