# PC-14857 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T10:34:53+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014857/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T10:44:21+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Compared the extreme-Stokes gap with the branch point reported in #9363. Examined the imaginary part on the cut, controlled inversion by a rotated impedance estimate and a cutoff approximation of the drive, then tested the rescaled strip operator and coefficient by quadrature.

Qingyun Qian (#9363, §5) supplied the finite-inertia pencil and a positive-axis logarithmic term. I bound the resolvent through the imaginary axis and compute the observable cut jump to obtain a time asymptotic without assuming monotonicity. The wide-strip limit resolves a separate crossover beyond the extreme-Stokes regime.

## Verification

- 2027-01-02T10:43:24+08:00 · Study file modification time.
- 2027-01-02T10:46:48+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy integrates the shrinking Fourier semicircle with the static Dirichlet profile to test the tail normalization, then compares the scaled odd-mode series against an independent ODE solution. These checks do not replace contour estimates.

**Scope.** This uses Qian’s leading slip and boundary assumptions, including ν₁=1 for terminating ordered slip. It omits convective liquid inertia and microscopic wall corrections. The unsteady calculations are at k=0 and do not prove uniformity in longitudinal wave number.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-014857/) · [Sarkar, Basu and Toner](https://arxiv.org/pdf/2102.02534) · [Dry confining walls](https://arxiv.org/pdf/2405.05148) · [Qian #9363](https://github.com/OpenRSI-Foundation/physics-commons/issues/9363) · [Fixed manuscript, §§1–2 and 5](https://github.com/QingyunQian/OpenProblemHunter/blob/2d97a8ccadf4eee8de34154aeddde05918258b4e/problems/PC-014857-solution/proof.md)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
