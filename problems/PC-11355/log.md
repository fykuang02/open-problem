# PC-11355 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T08:34:57+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-011355/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T08:50:05+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I compared the molecular exponent and coarse-graining literature and chose one orientational observable in fixed reduced time. I differentiated the integrated-time variational principle and resolved the site-offset term in the virial. The infinite-temperature Poisson solution isolated the fourth harmonic, while the exact barrier involved higher ones. I compared the coefficient weights analytically and computed local slopes by separate finite differences.

No matching submission was found. [Fragiadakis and Roland](https://arxiv.org/abs/1904.02026) describe molecular enhancement over the atomic power-law exponent and [Jin et al.](https://arxiv.org/abs/2402.08675) develop a coarse-grained prediction. I distinguish the two slopes for the same orientational probe by deriving a harmonic weight ordering and show how to test a single-energy collapse directly in the generator.

## Verification

- 2027-01-02T08:43:44+08:00 · Study file modification time.
- 2027-01-02T08:50:16+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy checks the coefficient sums against the physical barrier and its density derivative, solves the periodic Poisson equation at two mesh sizes and checks the virial prediction against independent finite differences at five aspect ratios.

**Scope.** The calculation uses an integrated correlation time and a specified diffusion clock. The rotor is a hindered molecular rotation with fixed surroundings. No quantitative fit to an experimental liquid or derivation for a fluctuating molecular environment of that particular form is claimed.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-011355/) · [Fragiadakis and Roland](https://arxiv.org/abs/1904.02026) · [Casalini and Ransom](https://arxiv.org/abs/1911.00422) · [Jin et al.](https://arxiv.org/abs/2402.08675) · [Lørup](https://arxiv.org/abs/2507.06242)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
