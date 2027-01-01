# PC-11304 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T04:35:47+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-011304/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T04:49:26+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I compared the cell entropy of Scenario B with the cost of independent isotropic rattling, which retained the full d log d cost. The projection tail suggested keeping a larger radius. I checked the stochastic deformation estimates and used its shorter time to obtain simultaneous shell control. I then compared a single canonical term with the liquid pressure.

Scenario B of Charbonneau et al. gives d log d with a bounded free-volume coefficient. I use Klartag’s matrix process to bound nearby neighbor counts simultaneously with the density, and impose independent directional restrictions on much larger displacement balls. This tests liquid stability without assuming a crystal equation of state.

## Verification

- 2027-01-02T04:41:42+08:00 · Study file modification time.
- 2027-01-02T04:50:57+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- The script checks Gaussian shell and cap estimates at five illustrative dimensions and 76 exact cap integrals. This tests deterministic inequalities only. The dimensions printed need not satisfy every asymptotic event estimate.

**Scope.** The free-energy trial bound uses published process results. The ceiling on the liquid branch is conditional on its thermodynamic estimates. No equilibrium crystal or comparison on the finer 4.8d arrest scale is proved.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-011304/) · [Three scenarios](https://arxiv.org/pdf/2109.03063#page=3) · [Klartag, Proposition 2.3 and §§3–5](https://link.springer.com/article/10.1007/s00222-026-01412-w) · [Jenssen, Joos and Perkins](https://arxiv.org/abs/1707.00476) · [Abuya, Gargava and Zhao](https://arxiv.org/abs/2606.05105)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
