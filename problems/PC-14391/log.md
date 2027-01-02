# PC-14391 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T17:26:54+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014391/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T17:40:21+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I checked both terms in the Szamel–Flenner expression. A fixed displacement core by itself gives no bound on absolute extension tails, so I isolated both counts and tested the compact case by affine work. I then compared an acoustic network with and without an internal negative stiffness, retaining the optical component before taking the low-frequency limit. Normalizing the screened Gaussian field gave a finite integral for the coefficient and a separate test against static fluctuations.

No earlier same-card solution was found. The packing test combines the two terms of Szamel and Flenner with the actual contact factorization. The model derives its long-wave spectral height from a clamped internal response to independent random loads and retains the internal polarization in the scattering vertex.

## Verification

- 2027-01-02T17:30:53+08:00 · Study file modification time.
- 2027-01-02T17:41:04+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Checks positive modes of a finite central-force Hessian, a Fourier inversion on a 96³ grid, the acoustic vertex by direct block diagonalization and angular normalization. The grid illustrates the spectral limit, which is proved separately.

**Scope.** The contact bound assumes the leading spectral formula applies to the tested subset. The weak-disorder model has one acoustic polarization. It does not derive the disorder of the packing, and a different exponent for static stiffness noise could rule out the simplest identification. The experimental or simulated partition of the prefactor remains open.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-014391/) · [Mizuno and Ikeda](https://arxiv.org/pdf/1804.08854) · [Vogel et al.](https://arxiv.org/pdf/2405.06537) · [Mizuno et al.](https://arxiv.org/pdf/2402.17335) · [Modulus fluctuations](https://pubmed.ncbi.nlm.nih.gov/41696967/) · [Szamel and Flenner](https://arxiv.org/pdf/2107.14254) · [Shimada et al.](https://arxiv.org/abs/1804.08865)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
