# PC-3927 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T12:31:35+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003927/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T12:42:16+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Compared prior return and activation studies with the problem's request for structural validation. Reduced the test to two kernel minima and an explicit finite gate. The one-step prediction left a two-step residual, so I bounded all higher spectral moments by quadratic interpolation, checked realizability and tested gate renewal as a hidden variable.

No same-problem submission appeared in the search. Building on return-based metabasin methods, I connect a restricted free-energy gate, its transmission probability and leakage to a test for rejecting a single-rate relaxation law. The moment extrema are sharp even as bounds over irreducible hidden Markov models in the interior.

## Verification

- 2027-01-02T12:42:53+08:00 · Study file modification time.
- 2027-01-02T12:42:59+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Constructed three four-state kernels, checked detailed balance, spectrum, return grouping and gate flux, computed integrated times using a linear solve, and tested both label and structural bounds for 200 lags each.

**Scope.** An analytical protocol and exact network test. No near-Tg particle trajectory, measured particle-liquid barrier or empirical structural validation. The spectral assumptions require separate justification for inertial dynamics.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-003927/) · [Scalliet et al.](https://arxiv.org/abs/2207.00491) · [Doliwa and Heuer](https://arxiv.org/pdf/cond-mat/0209139) · [Baity-Jesi et al.](https://arxiv.org/abs/2103.07211)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
