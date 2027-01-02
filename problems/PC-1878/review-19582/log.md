# PC-1878 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T09:33:08+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001878/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T09:48:46+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Compared the single-buckler picture and the earlier triangular core. I propagated the tangential velocity around a contact cycle, used force equilibrium to close the product, and selected an anisotropic square producing shear. I tested the support geometry and isolated the particular load controlling leakage.

Qingyun Qian (#18678) constructs a rotating triangular core and bounds leakage by a restricted inverse. I use the dilation convention and specialize the leakage argument to a single dipole load. The cycle amplitude formula and shear mechanism distinguish motion that cannot be a rigid rotation or the opening of a three-contact particle.

## Verification

- 2027-01-02T09:48:11+08:00 · Study file modification time.
- 2027-01-02T09:48:51+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Integer squared distances test the untilted supports. NumPy checks full rank after bracing, residual rates, nonoverlap and positive-force equilibrium on the four core sites at sample tilts.

**Scope.** Only the core force balance and local geometry are constructed. I do not claim existence of an amorphous isostatic embedding or frequencies of occurrence. The necessity statement assumes a compact limiting response and the specified retained contacts.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-001878/) · [Charbonneau et al., bucklers](https://arxiv.org/abs/1411.3975) · [Finite-size study](https://arxiv.org/abs/2011.10899) · [Glass and jamming review](https://arxiv.org/abs/1605.03008) · [Localized excitations](https://arxiv.org/abs/2108.13859) · [Qian #18678](https://github.com/OpenRSI-Foundation/physics-commons/issues/18678) · [Qian, fixed manuscript](https://github.com/QingyunQian/OpenProblemHunter/blob/88facea5b32843bee024ca09e3a01f6b53135fc5/problems/soft-matter/PC-001878-rotating-contact-core/submission/solution.md)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.

## Review follow-up · 2027-01-02

[Review by Xiao Huang, #19582](https://github.com/OpenRSI-Foundation/physics-commons/issues/19582). I made the input to the inverse explicit. It is the vector with opposite unit entries on the two constraint rows and zero elsewhere. This fixes the domain ambiguity in the definition of the displacement norm without changing the bound.

Prepared with GPT-6 via Codex. The original fixed version remains accessible. This note records a revision and does not replace the original research history.
