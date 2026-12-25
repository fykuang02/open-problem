# PC-1538 · Triangular antiferromagnetic Ising correlations

For every positive finite inverse temperature the absolute spin correlation is at most $e^{-a_\beta r}$ at graph distance $r$. We give the optimal uniform exponent explicitly. The limit is independent of the aspect ratio of the periodic tori. Perpendicular to a lattice axis the positive asymptotic has algebraic power $-1/2$, changing to $-1/4$ at the merging of the two minimizing momenta.

## Reading guide

1. [The theorem and explicit bound](theorem.md) answer the question. The proof uses [finite signs](signs.md), [the bulk determinant in section 1](solution.md) and [the shape-independent limit](periodic.md). The main estimate does not require the additional asymptotics.
2. [Sharpness](sharp.md) uses the [axial determinant](axis.md) and the joint translation and transfer spectrum to show that spin correlations reach the limiting odd-sector rate.
3. [The amplitude and uniform error](amplitude.md) determine the algebraic factor by matching the axial branch singularity. The error in Eq. (24) is absolute.
4. [A second proof](solution.md) obtains qualitative exponential decay from complex coupling and a regularized determinant. It uses the two odd sites in section 3 of [the sign calculation](signs.md).
5. [Sources and comparison](sources.md) · [Research log](log.md)

## Verification

Use Python 3.10+ from this directory. Run `python -B -I check.py` for [exact checks](check.py) with the standard library. The [reference output](check_output.txt) covers the Fourier polynomial, axial cofactors, physical and matrix twists, two versions of the spin insertion, and the joint spectral traces.

With mpmath 1.3.0 installed, run `python -B -I diagnostic.py` for a [numerical test](diagnostic.py) of the additional amplitude formula. Compare with [the recorded values](diagnostic_output.txt). This calculation has no certified rounding or finite-size bounds. It supplies no premise of the proof. There is no official checker for the problem.

## Revision of 23 December 2026

The [comparison with parallel work](sources.md) now identifies the shared contribution and transfer method in #4950. No precedence is inferred from local timestamps. The mathematical text, tests and recorded outputs are unchanged.

[Earlier version](https://github.com/fykuang02/PC-1538/tree/a4b89c87aa3f34f9903a1517679b71171d1af7c7) · [Redacted research tool extract](trace/README.md) · [Original work log](log.md)
