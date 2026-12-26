# PC-90905 · Local research record

The motivating question is [Xiao Huang's formulation](https://github.com/OpenRSI-Foundation/physics-commons/issues/7926). I checked the hypotheses about finite rates, possible zero coefficients, a common expansion of a correlation and its conjugate, and the maximal domain. The two linked primary articles in the note were used for context. I did not assume that the oscillator density operator and hierarchy norms are equivalent.

The initial approach through a spectral similarity would have required decay of generalized eigenvectors and control of the unbounded inverse. The two-source construction bypasses both. One variable tests every initial auxiliary component. A second variable tests the output. The direct transmission of an untouched degree is damped at every positive time. The interacting vertices remaining after pairing have integrable source coefficients independent of the interval length.

Checks included the side of the earlier vertex in a pair, the order of bath factors inside the trace, matrix norm contraction with ancillary spaces, convergence through occupation cutoffs, and factorials at both boundaries. The numerical pair test uses two different residues at conjugate rates and an intermediate map that does not preserve trace. The commuting case tests independent complex source variables without taking conjugates at the output. None of the bounds extrapolates from a finite cutoff.

The total-degree cutoff corollary uses two different source radii. Radius m at each large-degree boundary is essential to get the factorial factor. A separate review of the proof improved the short-interval error by including the initially empty high-level block. For the direct time-ordering check the noncommuting system uses two rates and occupation cutoffs two through five. A matrix exponential on a larger block system reproduces the boundary convolution.

For the physical lower bound a zero-frequency spectral zero leaves a non-decaying coherence. A two-pole example with residues of opposite signs originally suggested a complex-time estimate. A degree-preserving finite change of basis instead gives an accretive displaced oscillator and a rotated gap on the coherent complement. Separate review checked the finite similarity, top-degree residual, Schur correction, and order of limits in the vacuum test. The numerical check uses ordinary diagonalization only at small depths. For higher depths it solves a bordered linear system in the orthogonal complement to avoid loss of the factorial shift. The conclusion concerns a global hard cutoff on total occupation, with no claim about an individual-mode cutoff.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
