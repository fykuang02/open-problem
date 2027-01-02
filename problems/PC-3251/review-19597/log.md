# PC-3251 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T07:27:04+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003251/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T07:38:37+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I compared the soft potential description with the card’s request for a particle interaction. I used a transverse spring to produce the local curvature, paired sliders so that their difference vanishes at the minimum, and a divergence-free map to keep the host distribution explicit. I evaluated the parameter Jacobian and tested the displacement derivative, Schur complement and two spectral bounds with numerical matrices.

Issue search hits concern another problem. The [Lerner and Bouchbinder review](https://arxiv.org/pdf/2108.13859) describes existing soft potential mechanisms. I derive the parameter law from an explicit spring geometry, construct a volume-preserving interaction with a quenched glass host, and bound the full Hessian spectrum at those cores without assuming a phonon gap.

## Verification

- 2027-01-02T07:35:49+08:00 · Study file modification time.
- 2027-01-02T07:41:47+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- The NumPy program integrates the transformed density, finite-differences the flow derivative and checks relaxed stiffness and spectral weight for three host matrix sizes. These controls do not sample real glass-forming melts.

**Scope.** This is a designed molecular mechanism with prescribed long-range coupling and quenched species. The host is assumed to quench to a stable amorphous packing with bounded local counts. No fourth-power upper bound on the full vibrational spectrum or general mechanism for simple pair-potential glasses is claimed.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-003251/) · [Lerner and Bouchbinder](https://arxiv.org/pdf/2108.13859) · [Test of heterogeneous elasticity](https://arxiv.org/abs/2405.07851) · [Lerner, Düring and Bouchbinder](https://arxiv.org/abs/1604.05187) · [Mean-field study](https://arxiv.org/abs/2611.27564) · [Local micromechanics](https://arxiv.org/abs/2607.23603)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.

## Review follow-up · 2027-01-02

[Review by Xiao Huang, #19597](https://github.com/OpenRSI-Foundation/physics-commons/issues/19597). I replaced the octave description by the actual frequency interval and its endpoint ratio 4√(2M). Taking square roots of the spectral endpoints leaves the fifth-power integrated weight unchanged.

Prepared with GPT-6 via Codex. The original fixed version remains accessible. This note records a revision and does not replace the original research history.
