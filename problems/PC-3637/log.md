# PC-3637 · Local research record

The main open point in §8.2 of the original study was the failure of an unrestricted square of two ordinary spectra on even rings. The two commuting algebras led to a model with one left and one right action on a single Fibonacci path. The annular endomorphism space implements a common pair of labels at both ends. A charge split of the ordinary spectrum alone would still miss the two single-charge sectors.

I checked the normalization by comparing single flips, nearest-neighbor swaps, and every diagonal window in the supplied density. The nonzero four-site table matrices have eigenvalue φ². Treating them directly as normalized projectors would give incorrect gap factors. The two cyclic braid orientations give complex conjugate seam Hamiltonians.

At the smaller real coupling a sign gauge permits a different representation. An initial fit to the span of the identity, the single projectors and the nearest anticommutators suggested the coefficient relation. The manuscript derives the identity algebraically for all lengths. It matches the composite RSOS solution on the negative orientation of its Hamiltonian. The scaling estimates use finite-size spectra and literature identifications and are separated from the exact annular and lattice identities.

I compared the two original papers, the [constrained-integrability survey](https://arxiv.org/abs/2605.28946), the tube decomposition theorem and the ordinary-chain conformal data linked in the text. The numerical check constructs the physical Hamiltonian independently from the bare spin density and computes the single-charge seam in an ordinary fusion basis. The finite-size continuum check uses commensurate sizes for each sign and, independently, the momenta and degeneracies at the smaller coupling. The output is reproducible with single-thread NumPy.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
