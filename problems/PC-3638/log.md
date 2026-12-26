# PC-3638 · Research record

I started from [the 14-coupling question and the partial classification in Appendix A](https://arxiv.org/pdf/2405.15848). The later [constrained anyonic analysis](https://arxiv.org/pdf/2605.28946) discusses the status of this range. A separate answer for the double golden Lax problem concerns a lower range. The aim here was to exhaust the polynomial conditions including number-changing matrix elements and to avoid conflating a vanishing charge with a hierarchy.

## Computation

I replaced the Pauli list by independent constrained matrix elements. A placement average is important for the sign of the correction. Commutators are taken before stripping exterior identities on the first bracket. Early attempts solved several restricted systems. Searching the weighted degree-four prolongation after normalization by the long spectator, together with a factored row, then excluded that entire chart. The remaining branches use the indicated Gröbner reductions and explicit substitutions. A transcription of the double golden correction initially multiplied by the free parameter instead of dividing. Direct substitution into the original equations detected it and the corrected form passed. No coupling is divided out before its zero case has been considered.

## Checks and limits

The elimination uses Python integer arithmetic and rational lex calculations in SymPy. The proof requires only inclusion of the tested polynomials in the generated ideal. The root constraint on the split branch is reduced by its two defining equations, and its negative root is selected by realness. A separate construction checks the split charge without the word reduction by building the complete allowed periodic basis at length 11. It also confirms sensitivity to a small spectator perturbation at fixed correction. The local proof does not depend on this finite-size test. The other range-five branches still need full commuting hierarchies.

## Enlarged correction support

The phrase "range at most five" could refer to the physical support after putting in guards, or to the raw support before projection. A separate calculation handles the latter convention. I inserted the forced outer projectors on every changed boundary before taking the new brackets. A first check of a width-eight linear implication failed until the corresponding products by the two shorter couplings were included. Those are polynomial consequences without divisions. I also checked sufficiency on the two added spaces by inspection of the boost support itself. The extended calculation does not alter the compatible classification.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
