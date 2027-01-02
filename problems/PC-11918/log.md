# PC-11918 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T13:33:47+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-011918/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T13:44:00+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Compared the published trap frequencies with the old preprint and checked the frequency correction. Reviewed the earlier thermal inequality and a lattice rotation argument. Replaced the lattice deformation cost by a continuum quadratic form, derived the trace-norm bound, and converted its partition ratio to a tilted mean. Checked whether the geometry alone gives useful suppression before evaluating auxiliary valley profiles. Corrected the sign of the conjugating exponential during review and inserted a separate trace identity check.

I use the published Er frequencies as clarified by [Xiao Huang #14462](https://github.com/OpenRSI-Foundation/physics-commons/issues/14462). Relative to my related [PC-2747 #19420](https://github.com/OpenRSI-Foundation/physics-commons/issues/19420) thermal commutator estimate, a continuum complex deformation now yields an exponential length law and an auxiliary equilibrium measurement for arbitrary transfer order. Koma and Tasaki studied related rotations in lattice models.

## Verification

- 2027-01-02T13:45:03+08:00 · Study file modification time.
- 2027-01-02T13:45:20+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Checks the many-atom norm prefactors, finite-matrix singular value inequalities, erbium unit conversions and two illustrative valley bounds. The matrix example uses the exact Hermitian part of a finite generator. Checks the signed conjugation identity directly at all twelve matrix settings.

**Scope.** Assumes a stable position-space prescription and equilibration in controlled final atom-number and temperature bins. The numerical example is a conditional measurement target. Actual Er valley counts, zero-temperature behavior and the phase boundary under other trap scalings are unresolved.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-011918/) · [Chomaz et al., published paper](https://journals.aps.org/prx/pdf/10.1103/PhysRevX.9.021012) · [Xiao Huang #14462](https://github.com/OpenRSI-Foundation/physics-commons/issues/14462) · [Koma and Tasaki](https://arxiv.org/pdf/cond-mat/9709068) · [Fixed PC-2747 note](https://github.com/fykuang02/open-problem/tree/ffddd2c698edf104bb964b02424450404c1914cc/problems/PC-2747)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
