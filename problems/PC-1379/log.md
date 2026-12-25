# PC-1379 · Research log

26 December 2026, UTC+8. Selected record.

- 06:55–06:58. Read the question and original overlap protocol, including its finite-history variant. Tested direct finite-step paths with and without a smooth local deformation. Their varying endpoints motivated separating winding from the issue of matching an eigenvalue modulo a full turn.
- 06:58–07:01. Used the translation-exchanged layers to reduce the crossing problem to intersections of parity subspaces. Constructed polynomial bases for both rectangular projections and tested pairs of maximal minors.
- 07:01–07:03. Replaced slow rational rank elimination for the initial Hamiltonian by a modular lower bound paired with an exact index upper bound. An initial interpolation gave incorrect constant gcds.
- 07:03 onwards. Audited the integer ranges, reflection convention, comparison to protected Floquet modes and limitations for finite step size.

- 07:05 onwards. Independent review of the automaton rank exposed reversed forward differences. Corrected the order, added direct determinant tests including an extrapolation, and verified the endpoint rank separately. The corrected gcds exclude interior roots and permit additional endpoint degeneracy. Reworked the endpoint argument for the closing gap.

Run `python -B -I -X utf8 check.py` for the [certificate output](check_output.txt).
