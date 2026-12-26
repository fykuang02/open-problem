# PC-4420 · Local calculation record

The [posing article](https://arxiv.org/pdf/2605.28946) uses a ten-label fusion path, with only preliminary entropy and gap slopes through length 15. I transcribed the real unitary root ordering from [Huang and Lin](https://arxiv.org/pdf/2007.00670) and used the sign of the Physics Commons question. At length three the Hamiltonian has a ground state saturating all three projectors. The sign and the half-ring slopes give two distinct checks of convention. The preceding five-clock study PC-4422 used a Tambara–Yamagami input and a different Hamiltonian.

The noninteger quantum dimension motivated a check of possible gapped explanations. In a commensurate vacuum module the neutral trace of the noninvertible line is much more restrictive if translation is retained. The orbit sum calculation and the explicit row test distinguish three possible component sizes. Disconnected modules and translation cycles are allowed. The component count refers to the representation on the full periodic vacuum band. A momentum of a charged state above the measured ground need not be a momentum of a vacuum at larger size.

I checked the transparent gauge in two ways. Each full recoupling matrix is orthogonal, and the unconsolidated dense three-site line satisfies the fusion ring and commutes with the Hamiltonian. An initial candidate for the noninvertible line had a spurious dependence of its second index on the first path color. The dense line relations exposed that error. I used the shift formula for the middle argument of the F-symbol and checked the corrected matrices before measuring the larger rings. No guessed symmetry eigenvalue was assigned by the energy ordering.

The numerical eigenvectors are sparse-sector Ritz approximations with fixed random starts. The norm residuals test individual eigenpairs, not eigenvalue completeness. The use of one component to measure the line is appropriate for isolated levels and can fail at degeneracies. The finite-band obstruction is conditional on the ranks and the vacuum convention of the note. No infinite-size extrapolation is used as proof.

At lengths four through nine I compared the charge sectors before using the multiple-of-three subset as candidate untwisted rings. The off-multiple ground-state charge provides a distinction independent of entropy. The charge and momentum reduction also reproduces the complete unsymmetrized four-site spectrum. The large change with the size of the anchor rings is retained in the output to make the twist diagnostic falsifiable.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
