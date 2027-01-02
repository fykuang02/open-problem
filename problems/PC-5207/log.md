# PC-5207 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T10:35:08+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005207/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T10:44:22+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Compared the microscopic beta papers and complete-monotonicity extrapolation. A scalar window left a slow-rate ambiguity, so I constructed a signed interpolation measure. I expanded the lifted semigroup error twice and bounded the time triangle mode by mode. I tested the resulting residual integral on the cosine ring.

Laudicina, Janssen and Szamel derive stochastic beta dynamics. Building on parabolic output estimation, I give a finite-horizon triangular error identity specialized to the collective correlator and a sufficient flux scaling for growing windows. The moving-time obstruction adds exact moment matching to the completely monotone extrapolation question of Brown and Grabovsky.

## Verification

- 2027-01-02T10:45:51+08:00 · Study file modification time.
- 2027-01-02T10:46:48+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy compares two-body Fourier projections, tests residual orthogonality and the crossing bracket. Rational arithmetic verifies matching moments and separated slow mass for three orders.

**Scope.** No proof that the lift passes the test near the crossover, no full alpha closure and no glass simulation. The moment examples are abstract positive spectra. The ring checks the certificate in a small interacting system.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-005207/) · [Laudicina et al., PRL](https://arxiv.org/abs/2512.13082) · [Companion](https://arxiv.org/abs/2512.13092) · [Nguyen et al.](https://www.mit.edu/~cuongng/project/rbm10/rbm10.pdf) · [Brown and Grabovsky](https://arxiv.org/abs/2401.15178)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
