# PC-13488 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T09:33:08+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013488/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T09:48:47+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Compared the weak-disorder and defect pictures. I kept the full single-defect denominator and separated an interval of width comparable to the resonance position before taking the frequency limit. Gaussian quadrature gave an exact three-atom counterexample to a static covariance closure. I checked the matrix inverse, moment conditions and independent integration through the narrow resonance.

No same-card submission was found. Cui and Wang give weak-disorder prefactors. Kapteijns et al. study elastic fluctuations and Flenner and Szamel discuss soft defects. I retain repeated scattering from a strong bond exactly, evaluate a nonuniform near-resonance contribution and match both the static responses and their mixed covariances while varying that contribution.

## Verification

- 2027-01-02T09:42:01+08:00 · Study file modification time.
- 2027-01-02T09:48:52+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- The NumPy script solves finite softened tori, evaluates the bulk static Green function and compares the moment-matched defect ensembles at four margin scales. For the resonance integration check it uses the asymptotic local Green expansion.

**Scope.** The concentration derivative precedes the bulk, boundary-value and low-frequency limits. The scalar lattice is a mechanism test. Finite-density hybridization and quantitative validation on vector glasses prepared across thermal histories remain open.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-013488/) · [Szamel and Flenner](https://arxiv.org/abs/2505.04026) · [Flenner and Szamel](https://arxiv.org/abs/2406.18667) · [Kapteijns et al.](https://arxiv.org/abs/2008.08337) · [Cui and Wang](https://arxiv.org/abs/2605.09962) · [Lerner and Bouchbinder](https://arxiv.org/abs/2605.04986)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
