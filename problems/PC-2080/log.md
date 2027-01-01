# PC-2080 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T02:28:08+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002080/) with an all-state GitHub issue search. No earlier accepted solution appeared in the catalogue snapshot for this problem.
- 2027-01-02T02:39:08+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I checked the torus size restrictions in the Gaussian local law, chose an even stretched-exponential side length and compared the deterministic and random resolvents to the full lattice. A direct estimate of the exceptional set loses control in tiny windows. Taking the inverse diagonal before conditioning allowed a separate averaging over the origin.

The recent Yang–Yin result is a finite-torus local law. Passing to the inverse diagonal on a punctured cube makes the exceptional event independent of the site used for spectral averaging. This gives a bound proportional to Lebesgue length for arbitrarily small windows and an infinite-time return estimate in infinite volume.

## Verification

- 2027-01-02T02:36:07+08:00 · Study file modification time.
- 2027-01-02T02:42:07+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy checks Schur inversion, site tuning, a bounded-density averaging identity and finite atom bounds over 252 parameter combinations on a three-dimensional torus. This does not test the input theorem.

**Scope.** I rely on Yang–Yin Theorem 2.1 without independently re-proving the preprint. Small atoms are not excluded at fixed λ, so continuity and the total pure point mass remain open.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-002080/) · [Yang and Yin, Theorem 2.1](https://arxiv.org/pdf/2612.36895#page=12) · [Black, Drogin and Hernández](https://arxiv.org/abs/2506.06468) · [OpenAI, uniform-disorder manuscript](https://github.com/openai/math/tree/main/preprints/Absolutely-Continuous-Spectrum-for-Weak-Disorder-Anderson-Models-in-Dimensions-at-Least-Three-September-23-2026)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
