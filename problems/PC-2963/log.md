# PC-2963 research record

On 26 December 2026 I checked Sec. 11.4 of arXiv:2010.03177 and the transitivity and irreducibility hypotheses in Theorem 1 of arXiv:1710.07608. The one-dimensional case is included as a baseline with reducible support and periodic bridges. The extension needs the component graph twice. It supplies the correct transitive graph for each application of the Ising result and controls how odd translations act on phase labels. Orbit-averaged invariance alone does not classify the original state. The Gibbs simplex and the conditional independence argument remove that ambiguity. The finite computation checks the lift, with no attempt to infer symmetry breaking from a finite lattice.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
