# H3 work log, 2026-12-24

Local research and verification for PC-4354. This is a summary of the steps run, with relative paths for reproduction. The original model, factors and energetic input are from OpenRSI-Physics, revision a1992a2d6795ab26172d34e8d69c8484cf523824. The other-density strip input and the comparison strategy are credited in [README.md](submission/README.md).

## Energy transfer and the short bound

- Compared both declarations of the sector Hamiltonian, all sufficiently large sizes, the H3 trial definition, the sign of the H13 energy, and the normalization of the pair observable. Wrote the spin argument using the compression to the ground eigenspace to deal with degeneracies.
- Took the positive energy tolerance 3/5000000. Substituted 11271/15625 and 12791/156250 into the three pairs of finW tests, preserving the other hypotheses. Checked the source digits, signs, widths and strict integer slack. The smallest slack was 2084702956071360000000. This gives A < 0.231542.
- Ran python -I -B -S verify_all.py --source PATH_TO_FOUR_FILES --base and lean Endpoints.lean. Also generated an experimental combined Lean project locally. It is excluded from this certificate because no complete build was checked.
- Local Lean compilation required adapting the Real import and the name of a finite-sum limit lemma, increasing the heartbeat budget, and first proving the site count before unfolding the lattice side. Compiled Hubbard, Ground, H3Base and Bridge with the commands in [REPRODUCE.md](submission/REPRODUCE.md). H13's energy conclusion is explicit. No complete joint compilation is reported.

## Successive improvements

- Reconstructed all ordinary and ground-state Gram products independently from the factors. Replaced the loose residual estimate by expanding around centered occupations and grouping the remaining off-diagonal singleton modes. The first interval needed a direct local bound on the lower endpoint of the field when using only this refinement. Ran python -I -B algebra/verify.py PATH_TO_FOUR_FILES. Result A < 0.230736.
- Tested comparisons at two other densities. Derived an integer trial from the pinned 16 by 4 strip, checked the two integers by 84 modular contractions, and evaluated a half-filled Slater upper bound by a rational moment expansion with a tail estimate. Ran python -I -B wang/prepare34.py PATH_TO_STRIP_NPZ, python -I -B wang/verify34.py 4 and python -I -B -S wang/verify_fields.py. The field lines alone with the original residuals gave A < 0.230781. Running python -I -B -S combine.py with the improved residuals gave A < 0.230714.
- The middle interval still failed at 0.23. Searched for additions to the ordinary positive forms with translated onsite probes and rounded the resulting factors. Kept 24 extra rows and 11 nodes. Ran python -I -B ideas/delta.py PATH_TO_FOUR_FILES and python -I -B -S sharpen.py. Verified the signed cross terms, error allowances, interpolated signs and Bernstein tests. This gave A < 0.230496. Both energy switches still fail the 0.23 test, as quantified in [README.md](submission/README.md).


## Review and full integer replay, 24 December 2026

- Checked the H3 block and earlier work. The parent Lean checker concerns a different target. This submission uses H3's exact-certificate route. Unless specified otherwise, run commands in submission/.
- Revisited the other-density comparison with local matrix units. Counted the boundary bonds explicitly and checked the same auxiliary field is used for both trials. The first replay used bounded integer-valued binary64 dot products. For this release we replaced the coefficient search and all modular products by signed integer arithmetic.
- Corrected a reference in step 4 of the main proof. The intermediate fixed energy inequality alone did not justify the stronger field-dependent substitution. The displayed inequality (4) now retains the actual energy through interpolation. The checkers already used this order. No numerical certificate changed.
- Ran python -I -B -S verify_all.py --source PATH_TO_FOUR_FILES --strip PATH_TO_STRIP_NPZ --workers 6 on a clean copy. All tests passed, including reconstruction of the two strip integers. Ran lean Endpoints.lean again.
- Ran python -I -B wang/audit_reverse.py PATH_TO_STRIP_NPZ with independent integer square roots, a right-to-left contraction modulo 67108859 and closed-walk moments. The two residues 35109271 and 17273062 agree with the saved norm and energy.
- Ran python -I -B -S ideas/audit_nodes.py PATH_TO_FOUR_FILES. All 11 corrections and their errors agree. Minimizing on the 14 pieces gave minimum margin floor 8818143527. The strict squared-amplitude slack was 6018599/50000000000000. See [check_output.txt](check_output.txt) for the full runs. This work log summarizes the investigation and is not a session export.
