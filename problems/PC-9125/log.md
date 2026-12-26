# Research log for PC-9125

2026-12-26, local time UTC+8

- 07:56. Read the problem, the empty accepted and prior-issue matches and the primary sources on deformation generators and spin crossovers. Previous materials on exchange fitting and bare charges use different observables.
- A norm bound on a commutator defect alone did not give a prediction for the crossover of the spin profile. Instead I looked for disjoint rotations that close exactly on the affected bonds. Taking every second bond would leave each intervening bond touching two swaps, so I used every third bond. This gives a two-dimensional rotation on the odd part and its commutator.
- Tested the matrix element in the degenerate one-magnon pair by evaluating the four bond differences in Python at momenta pi divided by the unit-cell length, for lengths 3 through 8. At length 3 the modulus is 1/3. Rechecked the sign using the action of the three-cycle difference on a single down spin. This distinguishes the perturbations at first order even though the rotation relates the full dynamics.
- 07:59. Ran `python -B -I -X utf8 check.py` using direct spin matrices. For the full six-site space and the 12-site blocks of dimensions 12 and 924 the obstruction modulus was 0.2886751346. Both signs passed the Hamiltonian transformation. Independent eigendecompositions also agreed on the time-dependent cell correlation. The checks are in [check_output.txt](check_output.txt).
- Kept the theorem about the crossover conditional on existence. Equality of the blocked dynamics is unconditional. The one-magnon obstruction survives projection to zero magnetization but alone cannot prove thermalization of a typical state.

The obstruction statement tests the energy current. I narrowed the classification explicitly because one failed charge does not by itself exclude every extensive family.
