# PC-2082 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T03:36:16+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002082/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T03:46:28+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I checked the plane and scale conditions in Proposition 2. Restricting to a regular spectral interval left a fixed loss for the origin state, so I used two intervals and a smooth free-measure approximation. The cyclic representation only requires the spectral estimate at the source. Counting the union of visited sites permits moving centers.

The local spectral input at one site yields a rank bound for all time-window density operators after handling the energies outside the regular bulk. This gives an unfiltered moving-center lower bound at exponential times, extending the time range of polynomial-time diffusion estimates with a weaker spatial conclusion.

## Verification

- 2027-01-02T03:43:51+08:00 · Study file modification time.
- 2027-01-02T03:50:11+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy compares the exact window and Gaussian kernels for 15 translated windows and checks 15 tube counts. It does not test the probabilistic input.

**Scope.** The recent preprint input has not been independently verified here. The bound misses the λ⁻¹ factor and loses T^ε in radius. It gives no diffusion profile, matching upper bound or bridge from polynomial times.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-002082/) · [Yang and Yin, Proposition 2](https://hexagonmath.org/pdf/2612.01988v1#page=5) · [Black, Drogin and Hernández](https://arxiv.org/abs/2506.06468) · [Guarneri transport bound](https://faubox.rrze.uni-erlangen.de/dl/fi6NRZqyNQpHdARouR9UTK/Scattering.pdf?inline=&skipCounter=true#page=12)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
