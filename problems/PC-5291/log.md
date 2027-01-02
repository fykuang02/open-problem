# PC-5291 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T16:35:59+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005291/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T16:46:53+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

The thermostat and unbounded speeds prevent using a fixed graph or finite propagation radius. I capped discrepancies between two copies and used moving weights at both positions. Transferring a weight requires matching positions only on the unsaturated target. Canonical insertion estimates then bound the integrated row maximum. I balanced the position and velocity terms and checked the transfer inequality and exponent arithmetic.

I found no same-card submission. Herrero and Berthier fit an exponential approach and use extrapolation at low temperature. I distinguish this operational fit from the ultimate tail by a weighted comparison across two moving contact graphs, with a canonical moment estimate for the singular force derivative and an explicit allowance for the common thermostat.

## Verification

- 2027-01-02T16:48:55+08:00 · Study file modification time.
- 2027-01-02T16:49:46+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Verifies the Taylor cutoff algebra on a rational grid, exponent constraints for three time scales and the two-geometry weight transfer on 30,000 random contacts. These checks do not estimate a measured length.

**Scope.** Volume goes to infinity before distance at fixed positive temperature. I use exact continuous dynamics with stationary canonical marginals and a regular threshold for the time statement. This does not settle finite-window fits, finite-step errors, the observed factor of four or Arrhenius behavior.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-005291/) · [Herrero and Berthier, slab measurements](https://arxiv.org/pdf/2310.16935) · [Berthier et al., soft potential and hybrid MD](https://arxiv.org/pdf/1811.12837) · [Raz and Sims, lattice locality](https://arxiv.org/abs/0902.0025)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
