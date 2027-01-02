# PC-2851 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T11:28:00+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002851/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T11:39:45+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Compared #3811 with the scattering normalization and intensity law. Enumerated weight-eight differential monomials, spatial derivatives, stationary variations and first moments of conservation laws. They left free parameters, so I optimized two Gram matrices numerically with SciPy, rounded near-null directions and solved for the multipliers in rational arithmetic. I then used the sixth-moment cap to control the excess over the tangent of cos(sqrt(z)).

[Xiao Huang, #3811](https://github.com/OpenRSI-Foundation/physics-commons/issues/3811) proved a fourth-moment identity and finite-lag bounds, including a lower bound of cos(1) at unit separation in the Weyl example. I derive new order-six constraints and replace the fourth-order spectral tail hypothesis by one-point and scattering controls. Two Gram matrix inequalities exclude the previous unit-lag infimum under the extra assumptions.

## Verification

- 2027-01-02T11:34:48+08:00 · Study file modification time.
- 2027-01-02T11:40:55+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Exact rational polynomial elimination verifies two differential currents and six integrated identities. The script also checks both positive certificates, all displayed coefficients in (2) and the final numerical lower bound.

**Scope.** The uniform finite-cloud inequalities are unconditional within the specified ensemble. The numerical bulk statement assumes spectral convergence, convergence of the pole statistics and the Congy–El intensity law through order four. It does not identify the full correlation or prove existence of that limit.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-002851/) · [Xiao Huang, #3811](https://github.com/OpenRSI-Foundation/physics-commons/issues/3811) · [Pinned manuscript](https://github.com/xiaohuang-6/pc-2851-nls-correlations/blob/5e1039d1ab6ce5d6ee0dacf816f03171c257dc87/proof.md) · [Koch and Tataru](https://arxiv.org/pdf/2008.13352) · [Congy and El](https://arxiv.org/pdf/2605.06306)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
