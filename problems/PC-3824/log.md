# PC-3824 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T13:33:58+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003824/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T13:44:00+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Read the fixed proof in #11106 and BGSS Chapter 7. Tested the geometric-mean bias against the collision reversal. Checked admissibility of the conserved-energy variation of the exposing test and separated the high-energy part of a weak path neighborhood using the initial law. Verified the balancing identity in rational arithmetic. Added a three-part energy split after independent review to obtain strict improvement for each fixed cold profile.

[Qingyun Qian, #11106](https://github.com/OpenRSI-Foundation/physics-commons/issues/11106) gives the peak-entropy bound and exact reverse-then-forward costs. These stationary targets lie outside that equality class. Using BGSS with a geometric-mean initial density, I retain a strictly positive dynamical cost even when energy can escape weak observation.

## Verification

- 2027-01-02T13:45:03+08:00 · Study file modification time.
- 2027-01-02T13:45:20+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Checks an elastic scattering and reversal, strict pair dissipation, velocity scaling and the energy-threshold balance. The program does not simulate a rare microscopic path.

**Scope.** Partial result on the torus with bounded continuous log tilt of the initial law. The exact long-duration family uses low thermal speeds and a short rescaled time. No full large-deviation principle at fixed speed or additivity over many windows is claimed.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-003824/) · [BGSS, Theorems 3, 5, 8, 9 and Chapter 7](https://arxiv.org/pdf/2008.10403) · [Published article](https://annals.math.princeton.edu/2023/198-3/p03) · [Qian #11106](https://github.com/OpenRSI-Foundation/physics-commons/issues/11106) · [Fixed proof](https://github.com/QingyunQian/OpenProblemHunter/blob/9512dcec30792e0c8439ea2690ae80cd0e146f8f/problems/mathematical-physics/PC-003824-long-time-deviations/proof.md)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
