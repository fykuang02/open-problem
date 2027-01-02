# PC-3364 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T14:33:09+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003364/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T14:51:36+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Read the trap and row geometry and compared the two dipolar interaction prescriptions with the chain instability literature. Tested a local transverse alternating displacement and eliminated its interaction strength using axial stationarity. Replaced particle assignments by smooth displacement profiles, derived their bridge corrections and checked a dilation observable with the lower powers removed.

No earlier solution appeared on this card. Zhang et al. observe two to four lobes, Ciardi et al. discuss metastability and Melero et al. model an angular core. I combine local axial balance with transverse buckling, derive a spacing-independent triple test and extend it to a correlated wavefunction. I also distinguish the unrelaxed dilation costs of two stabilization terms.

## Verification

- 2027-01-02T14:49:31+08:00 · Study file modification time.
- 2027-01-02T14:53:56+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Rational comparisons cover 1936 spacing and population choices and two error budgets. Finite differences check transverse curvature and synthetic energies check the four-scale filter.

**Scope.** The stress bounds are unverified for the observed arrays. Broad disks, strongly unequal lobes and two-lobe states can evade this exclusion. The dilation test retains the initial correlation structure and does not determine the relaxed equation of state or the transition order.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-003364/) · [Zhang et al.](https://arxiv.org/pdf/2507.15208) · [Ciardi et al.](https://arxiv.org/pdf/2606.30589) · [Melero et al.](https://arxiv.org/pdf/2607.06130) · [Kwak et al.](https://arxiv.org/abs/2608.19180) · [Astrakharchik et al.](https://arxiv.org/abs/0806.0039)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
