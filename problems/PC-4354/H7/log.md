# H7 research and verification log

These are selected milestones in UTC on 26 December 2026 (27 December in China for the work below). The [redacted excerpts](trace/session.jsonl) preserve the original event timestamps for selected public-facing research steps from the primary session. The [manifest](trace/manifest.json) lists omissions. The record excludes the raw conversation, private data, unrelated activity, parallel sessions and some intermediate calculations. Earlier exploratory formulas in the excerpts were superseded. Reproduce the result with [verify_all.py](verify_all.py) and the proof files.

## Question and earlier work

The [H7 target](https://openrsi.foundation/openrsi-physics/hubbard-2d/H7/) concerns a positive two-electron energy difference on large square tori. [Xiao Huang's #9204](https://github.com/OpenRSI-Foundation/physics-commons/issues/9204) reports the upper bound $15.748328$ at $U=8$, as well as a weak-coupling bound of order $\sqrt U$. Those numbers are comparison points. We did not independently certify that submission. The fixed-coupling proof here uses the [H13 energy lower bound](https://openrsi.foundation/openrsi-physics/hubbard-2d/H13/) directly. The weak-coupling argument is independent of H13. We do not assert priority over the broader literature.

## Development

- Before 16:13. Began with canonical variations on a momentum window ordered by the free dispersion. A cutoff on its measured occupation makes the normalization controlled. Splitting the fields by distance from the free Fermi surface bounds the kinetic excess. A separate local addition and removal channel at $U=8$ led to the preliminary value $11.458$.
- 16:13–16:23. Tested the local identities in signed Fock matrices and checked the quadratic discriminant. Reworked the occupation cutoff and the filled-side anticommutator. Centering by the density of the state under consideration cancels this term exactly.
- 16:23–16:31. Used NumPy, SciPy and Clarabel to explore filtered addition and removal fields with increasing polynomial degree. Added inequalities on a square of four sites. The optimization variables for the two signs refer to one set of limiting moments. Simultaneous concentration and the regularized channel in [STRONG.md](STRONG.md) justify this for general subextensive increments.
- 16:31–16:35. An exact verification attempt rejected the exploratory value $8.78$. Corrected the mass in the mixed addition entry and rebuilt the dual factors. Even increments also admit a constraint from pseudospin raising. The corrected 27 intervals certify $9.14$ for two particles. The floating-point search plays no role in the validity of the certificate.
- 16:35–16:45. Independently reconstructed the sums with ordinary powers of the dispersion. For weak coupling, a single energy denominator and a three-field CAR inequality first gave a logarithmic loss at second order. Bounding the excitation probabilities of the deep modes and using curvature of the free Fermi surface for the nonresonant terms made both sums converge. The proof retains the simpler estimates for separate review.

## Pre-submission review

From 17:31 UTC, rechecked the matrix orders and signs, the scalar and operator-valued Gram estimates, the contractions, the neighboring sectors, the Laplace integral and the order of the limits. Added the explicit compression formula, the signed odd-sector energy shift and a uniform integrable bound. The H13 theorem and definition files at the revision linked in [STRONG.md](STRONG.md) matched the locally inspected source files byte for byte. The upstream Lean build was not rerun.

First reran all five existing checks from an input-only temporary directory. Their standard output matched the prior record after newline normalization. Two additional independent finite checks use a four-site stationary state calculation and a 12-mode three-copy calculation in exact arithmetic. Each check was also executed separately in isolation with Python 3.14.0. See [check_output.txt](check_output.txt) for the full combined run. These checks do not establish the analytic steps or decide the positive-gap question.
