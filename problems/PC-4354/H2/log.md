# PC-4354 H2 research log

Feng-Yuan Kuang, Huazhong University of Science and Technology.
Research and verification assisted by OpenAI Codex (GPT-6) with parallel
agents. The times below are UTC on 29 December 2026. The
[session excerpts](trace/session.jsonl) retain original timestamps.
The [manifest](trace/manifest.json) describes the selection. Preliminary
constants in the excerpts were superseded during the calculations.

## 12:28–12:36 · Choice of problem and energy comparison

We compared the [H2 target](https://openrsi.foundation/openrsi-physics/hubbard-2d/H2/)
and [Xiao Huang's result](https://github.com/OpenRSI-Foundation/physics-commons/issues/9337)
with the other blocks. An earlier exploratory note suggested a finite-size
estimate for number-projected pairs. The key question was how to keep
an interaction bound when the projected state loses Wick factorization.
We kept an occupation penalty in a one-body square completion. Numerical
searches with NumPy and SciPy suggested momentum weights. We replaced
the search by specific rational choices with directed bounds on the
cosine table. The first calculation excluded seven paired factors and
28 spin orbitals with arbitrary internal correlations.

## 12:37–12:42 · Overlap and background subtraction

Keeping the overlap with the sublattice spin flip strengthens the
one-body estimate. The negative occupation covariance and the
off-diagonal pair transfer can be controlled together. A scalar
inequality on two probabilities and a half-line then gave nine
factors. Allowing larger auxiliary weights with an explicit error
charge later gave ten. The two independent subdivisions for the final
inequality are described in [TEN.md](TEN.md).
In parallel, decomposing the annulus mask into constant and signed
parts improved the classical-mixture estimate. The observable and
its averaging convention are stated in [MIXTURE.md](MIXTURE.md).

## 12:42–12:51 · Active orbitals and coherent states

Freezing certainly occupied and empty orbitals compresses a pair of
fluctuation norms. A scalar cubic bound gave 41 active orbitals.
A joint polynomial for the local particle and hole inequalities
then gave 42. The proof in [CUBIC.md](CUBIC.md) treats the matrix
arguments as noncommuting. The independent interval proof uses
Bernstein coefficients and rational supporting lines.

For two determinants, the first estimates used different comparisons
for small and large total mismatch. A common binary variable with a
different attenuation for each principal pair removed that split.
The resulting comparison in [TWO.md](TWO.md) preserves the one-body
density and costs at most one double occupancy in total.

## Submission checks

Separate reviews examined the pair-transfer terms, the compressed
operators, the symmetric cubic identity, the common binary ensemble and
the normalization of the annulus observable. We clarified the assumption
that the two-mode filters in the circuit corollary conserve particle
number. The full suite ran in normal and optimized Python modes with
identical [output](check_output.txt). Child scripts use the standard
library with environment overrides and site packages disabled.
The printed energy bounds are rounded down. The proofs of the general
operator inequalities require mathematical review.

This is an exclusion result for specified trial families. We did not
generate a candidate satisfying both sampled tests or run a formal
checker for a different claim of the parent problem.
