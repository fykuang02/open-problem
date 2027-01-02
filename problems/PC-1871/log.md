# PC-1871 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T16:36:08+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001871/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T16:46:54+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I read the projected-loading protocol and compared with the earlier full-line model. Minimizing the nonuniform compatible strains left an order-one derivative in the jump stiffness. A mere convergence of optimized scores could not distinguish a full line from one missing a vanishing gap. I used the cost of matching a nonzero slip on the gap and a cutoff at a zero for the opposite direction. Independent checks of the symbol gave K₁ = 4.6190224. Shortening a diagonal-wave trial fault by 1/32 increased its compliance per length by a factor 1.0244.

No earlier same-card submission was found. I build on the projection protocol of Morse et al. and Ghaznavi et al. and on my [PC-2537 study](https://github.com/fykuang02/open-problem/blob/86c5f6eab199c52ccd453f0557db70bbe540c501/problems/PC-2537/README.md). That model restricted slip to be constant and used a full-line traction threshold. Here variable slip on a full line competes with every shorter segment under a different, energetic failure law. The proof controls both tiny segments and arbitrarily short gaps in a spanning fault.

## Verification

- 2027-01-02T16:48:55+08:00 · Study file modification time.
- 2027-01-02T16:49:46+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- The script compares Fourier projection and the residual formula, checks the stiffness sum against a hyperbolic-function evaluation with a tail bound, tests three shorter segments numerically and checks the constraint relaxation in energy coordinates.

**Scope.** This is a first-failure model restricted to two families of straight faults in a homogeneous elastic medium. Global energetic activation neglects local nucleation barriers and leads to a vanishing first strain. The largest accessible single loss from intact material need not equal the largest observed drop through an entire particle-simulation loading cycle.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-001871/) · [Ghaznavi et al.](https://arxiv.org/html/2512.03252v1) · [Morse et al.](https://arxiv.org/pdf/2009.07706) · [Review](https://arxiv.org/pdf/2401.09385) · [Active particle doping](https://arxiv.org/abs/2508.06260) · [Earlier PC-2537 manuscript](https://github.com/fykuang02/open-problem/blob/86c5f6eab199c52ccd453f0557db70bbe540c501/problems/PC-2537/README.md)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
