# Research record and scope of the checks

30 December 2026, UTC+8. Continuation of [Width ratios](../width-ratios/README.md). The four issue numbers below concern earlier work. This record covers the subsequent investigation and review.

## Intake and question

At 00:20 and again at 00:50 the public issue records for
[#13653](https://github.com/OpenRSI-Foundation/physics-commons/issues/13653#issuecomment-8186049490),
[#13654](https://github.com/OpenRSI-Foundation/physics-commons/issues/13654#issuecomment-8186053332),
[#13655](https://github.com/OpenRSI-Foundation/physics-commons/issues/13655#issuecomment-8186056735) and
[#13657](https://github.com/OpenRSI-Foundation/physics-commons/issues/13657#issuecomment-8186061787)
each showed one PC-627 intake acknowledgment, an open issue, and the labels needs-review and no-checker. These receipts carry no mathematical verdict.

The objective was to exclude a power discrepancy in the distant energy–spin–spin covariance and infer sublogarithmic log-width differences at fixed positive coupling ratios. We treated the subcritical infinite-volume Ising correlations as the inputs. Earlier notes supply the plane and infrared estimates, the conditional current kernel and the comparison of reverse and ordinary widths. This work does not rely on a claimed numerical or analytic value of an isotropic critical power.

## Development

1. Test how the positions responsible for a large mixed response may vary with temperature. Monotonicity of the negative fourth cumulant bounds the entire spatial upper or lower envelope on the appropriate side of a level. The all-orders contraction in [Shape](shape.md) supports the two-sided version. The coarse sum comparison from the previous round alone would allow the spatial locations to vary arbitrarily.
2. Use a transfer matrix in one direction at a time, staying away from coordinate coincidences. A polynomial estimate on the lattice gives a short list of boxes. Pigeonholing the boxes under the original thermal measure gives one product recurring on many disjoint intervals. Normalizing by the product of coordinate sizes makes a separate comparison possible at each model's own spatial scale.
3. In parallel, examine same-side products and the sixth cumulant. Reflected energy averages allow a growing deletion. A rooted version of the bubble estimate restricts the conditional component sizes. The example in [Field §5](field.md) prevents an unrestricted positive-association shortcut.
4. Test whether a centered Gram bound plus transport of the displacement law suffices. [Obstruction](obstruction.md) retains these ingredients with unequal widths. The test fails at the actual bond endpoints. This led to a separate use of the spin identities, a translation bound and the alignment calculation in [Contacts](contacts.md). The part fixed by the two-point function is too small to explain a discrepancy. The orientations left over are not controlled between shapes.
5. Check the interval directions, transfer polynomial degree, coordinate cutoffs, normalization of the width and the difference between a necessary condition and exclusion. The one-sided interval proof survives without the all-orders bound. The spatially weighted comparison is stronger than testing the same physical positions at both shapes. No estimate here supplies the remaining cross-shape inequality.

## Reproduction

The six original programs use only the Python standard library. See [commands and output](check_output.txt). They were run under Python 3.14.0 with `-I -B` and `-I -B -OO`. The outputs agreed. No random samples or fitted parameters enter the tests.

| Program | Finite targets |
|---|---|
| [check_persistent.py](check_persistent.py) | Exact spin enumeration on three tori at six temperatures, including repeated parallel bonds. Independent displacement and energy derivatives, 5,760 interval-entry checks and 3,126 subset tests. |
| [check_rectangles.py](check_rectangles.py) | Exact layer propagation versus spectral decomposition on a two-spin cylinder. The 84 Taylor checks use 105-digit decimal arithmetic. The integer tests count 430,080 grid pieces and check 363,392 long intervals. |
| [check_contacts.py](check_contacts.py) | Rational positive-semidefinite tests and contact decomposition on a ring and an anisotropic cube. Synthetic displacement and reversible-completion identities on a prescribed finite row. This checks the algebra, not the infinite-lattice evolution. |
| [check_shape.py](check_shape.py) | Alternating pairing cycles and finite induced-graph identities with direct spin cumulants up to order eight. |
| [check_field.py](check_field.py) | Rooted bubble estimates, component losses, transitive bond sums and the finite positive-association test. |
| [check_spatial.py](check_spatial.py) | Exact transfer sums on two 96-site tori and separate geometry and sign checks. |

Initially six deliberate changes were tested in memory on independent copies of program text. Changing the covariance normalization or the displacement map triggered the derivative test. Changing the sphere normalization or the synthetic diagonal triggered the respective normalization and completion tests. Changing a transfer eigenvalue or dropping an interval piece triggered the spectrum and coverage tests. No modified test file was retained.

These checks cannot establish infinite-volume estimates, their asymptotic constants, or universality. The full local working record is kept separately from this public-facing research summary.

## Independent review and changes before release

The [trajectory](trace/README.md) includes excerpts from the original discovery process and the new review. The [audit](AUDIT.md) records the proof checks, literature search and earlier submissions. The following six additional programs were run alongside the six primary checks. All twelve agreed in isolated mode with and without level-two optimization. The last two use NumPy 2.4.3. All commands are in [README](README.md).

* [Independent parity expansion](audit_parity.py) uses integer high-temperature coefficients and their derivatives instead of direct spin sums. It tests 617,274 choices of a subset and first site across three tori and six parameter choices. The alignment check uses 100-digit decimal arithmetic for square roots, with absolute tolerance $10^{-42}$.
* [Direct edge states](audit_direct.py) enumerates zero, positive even and odd totals on each edge in four examples, 63,504 states in all. It checks the component identities in unequal real fields, nine orders of loss moments, the differentiated disconnected mass and the rooted bounds. It also recomputes the weighted example using subgraph parity sums. The first version of this independent check omitted the contribution to the mean row sum at site 4 if site 1 was deleted. Keeping every surviving site 4 corrects that denominator and reproduces the original five ratios. The supplementary sizes are checks only.
* [Sensitivity](audit_sensitivity.py) found that the original Taylor orders 6, 18, 36 and 80 let even the zero polynomial pass at all tested sites. The final check includes degree 300 with tolerance below every signal. At that order it rejects a zero approximation on all 21 lines and rejects constant and reversed-exponent approximations on all 18 nonzero shifts. The mesh tests now use the stated logarithmic scale and integer ceiling at the cutoff. The grid count above reflects this change.
* [Deliberate changes](audit_controls.py) tests ten one-at-a-time alterations, including changes to transfer eigenvalues, interval coverage, covariance scaling, translation, sphere normalization, the reversible diagonal, the sixth cumulant, the second log derivative and energy averaging. Each must fail at its intended test.
* [Array check](audit_arrays.py) verifies oriented responses on two rational tori with actual inverse square-root susceptibility factors. The original completion check was also changed to a perfect-square rational level, so its two scale factors correspond to the endpoints of the claimed parameter range.
* [Transfer audit](audit_transfer.py) moves the in-plane weights to the destination layer and directly multiplies marked transfer matrices. It compares 38 rational quantities with those extracted from the polynomial moment recursion.

The proof of the box result now names the corner and relative gap restrictions in the set used for every selection step. The sixth-cumulant test now explicitly checks the input bounds on the fourth cumulant. The nontransitive counterexample has an exact unweighted construction with finite couplings. No general cross-shape vanishing theorem is claimed.
