# PC-4354 H18 research log

This log summarizes the work for the H18 submission. Times below
are UTC. The [selected session excerpts](trace/session.jsonl) carry
the original timestamps of the public progress updates and tool
excerpts. They include preliminary estimates that were superseded.

## 2026-12-28 and 2026-12-29, initial comparison

The first trial localized opposite signs on four short arcs. It gave
an attractive Rayleigh quotient but no exclusion of competing
representations. The accepted [H18 entry](https://openrsi.foundation/openrsi-physics/hubbard-2d/H18/)
and the [scope of #8618](https://github.com/wwwbxy123/physics-commons-solutions/blob/fe05cb3e5e9aac02395822e240a893d48a3917d5/pc-4354-h18-v6/PROOF.md#L150)
motivated the full spectral comparison. The numerical weak-coupling
prediction predates this work.

## 2026-12-29, 11:16–11:36

The first whole-curve computation used eight signed images and an
arithmetic-geometric mean evaluation. The main obstacle was a moving
logarithmic singularity. We bounded its integral inside each box
and replaced the numerical quadrature with integer enclosures.
Increasing the octant partition from 384 to 768 panels separated
the lowest mode using rank-one comparison kernels and residual
Hilbert-Schmidt norms. The odd two-component block was included.

The first theorem for the original vertex had a restriction
$U/T^3\to0$. Centering the expansion at a shifted chemical potential
and keeping one loop momentum at low orders improved it to
$U\le cT^{3/2}$. Parallel work addressed density, full amputation,
the pressure and the separate BCS variational problem. Six finite
checks passed at this stage.

## 2026-12-29, 11:53–12:09

We reviewed the spectral proof and the low-order expansion.
A full-frequency inverse gives the power-law irreducible result.
The dynamic bubble comparison uses a surface mean-square error.
In the effective model restriction to the even complement of one
harmonic yields the enlarged upper endpoint 328 and uniqueness
up to phase.

For exponentially small temperatures we examined the limitations
of the sector argument in Bai Part I. Counting the two linked
vertices together before refinement gives a summable improvement
at order two in a six-leg subtree. This saves one logarithm in
the higher four-leg increments. We separated the constant Cooper
recursion from the transfer-dependent terms and bounded the latter
using shell intersections. The final inverse uses only the full
internal pair measure, including when the external legs are on
the free curve.

## Submission review, 2026-12-29

Parallel reviews checked the RG inputs, geometric count, source
substitution, thermodynamic limit and ladder estimates. We added
the explicit slot-count argument, the finite degree bound for four
sources and the high-frequency product justification. We reran
Bai's verifier at two precisions and the nine local checks in a
fresh directory. See [AUDIT.md](AUDIT.md) for the dependency
limits and [check_output.txt](check_output.txt) for the local
commands and results. All proofs here are written mathematics
with finite computations. The original-model conclusion remains
a normal-state spectral result at small $U\log(1/T)$.
