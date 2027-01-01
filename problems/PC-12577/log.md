# PC-12577 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T02:28:09+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-012577/) with an all-state GitHub issue search. No earlier accepted solution appeared in the catalogue snapshot for this problem.
- 2027-01-02T02:39:10+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I read the momentum-space and stress-identity arguments, then derived an exact lattice summation formula at the passive preparation. I retained the discrete chain-rule correction and the derivatives of the test. After correcting a divergence sign in the numerical comparison, I checked the full nonlinear decomposition and the Gaussian covariance factors separately.

Zdybel's Ward identity motivates the current decomposition. I retain the contact terms produced by differentiating an arbitrary equal-time test, and give the exact momentum factors at finite cutoff. The unequal-input test resolves an amplitude missed when the two input momenta coincide.

## Verification

- 2027-01-02T02:33:41+08:00 · Study file modification time.
- 2027-01-02T02:42:08+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- The script verifies the quartic finite-difference decomposition on 49 sites and compares the projected formula with 147 direct Gaussian Wick contractions, including non-collinear modes. It does not test critical convergence.

**Scope.** The current term uses a specified local chain-rule stencil. The initial ensemble mixes conserved masses. The result concerns an instantaneous projection modulo an equilibrium tangent, not the full dynamical renormalization flow, memory terms or long-time stability.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-012577/) · [Zdybel, Eqs. 58–60](https://arxiv.org/pdf/2609.02351) · [Dynamic renormalization of scalar active field theories](https://arxiv.org/abs/2404.09999) · [Fejős, Szép and Yamamoto](https://arxiv.org/abs/2508.12065)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
