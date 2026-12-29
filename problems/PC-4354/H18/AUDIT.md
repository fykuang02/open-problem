# H18 proof review, 2026-12-29

The review separates the finite calculation, the analytic arguments
in this directory, and the external RG inputs. All statements use
$t=1$ and spin-summed filling $7/8$. No claim of formal verification
is made.

## Checks of the preceding draft

| Step | Potential failure | Resolution |
|---|---|---|
| [Full curve](SPECTRUM.md) | A negative Rayleigh quotient need not exclude a better mode, or a mode varying within a panel. | Keep the octant matrix in the odd representation. Bound each residual in the continuum Hilbert-Schmidt norm. Only the $B_{1g}$ template is negative and it has rank one. Min-max applies to the orthogonal complement of its harmonic. |
| [Singular integration](ARCS.md) | A saddle or a collapsed band can cross a box. | The moving logarithmic singularity and the weighted first bin have separate majorants. The first-bin branch cannot be replaced by ordinary AGM evaluation at an endpoint. The integer root proposals are checked by squares. |
| [Amputation](AMPUTATION.md) | Using free external lines as the final denominator leaves a spurious second-order correction. | The four first-order leg insertions cancel against the four factors of the interacting denominator. The crossed bubble has positive sign in the convention of the action. The reducible particle-particle contribution is negative. |
| [Power-law remainder](VERTEX.md) | A bound on one fixed diagram does not imply summability, and the free Taylor radius can collapse. | The replicated trace bounds each determinant minor. The centered loop estimate applies at low orders only. The determinant majorant controls the remaining tail. Fix density through the pressure and center at the auxiliary free chemical potential before estimating. |
| [Dynamic bubble](DYNAMIC.md) | Pointwise convergence fails at zero momentum transfer for nonstatic frequencies. | The dynamic difference is controlled in surface mean square. The sum-map Jacobian degenerates on a small angular set, which is removed before applying the area formula. |
| [Effective functional](BCS.md) and [asymptotics](ASYMPTOTIC.md) | Constraining the trial state only to leading order or dropping the repulsive constant direction changes the variational problem. | The two energy sides compensate exactly including their Jacobians. In the normalized linearized problem the rank-one repulsion enforces zero surface mean in the limit. The zero-temperature result is a relative mass statement. [UNIQUENESS.md](UNIQUENESS.md) uses positive-temperature strict convexity separately. |

The original six finite checks passed in a fresh invocation. As a
separate diagnostic, 390 representative transfer boxes were compared
against scalar rational and integer-root arithmetic, covering 99,840
bins including the exceptional first bin. This spot check was performed
in memory. The reproducible certificate is the full enumeration,
not the sample. The [recorded final run](check_output.txt) includes
additional checks for the dynamic bound, external legs and the
implications of the operator error estimates.

## Additional checks for the exponential extension

* [SIX](SIX.md) retains the two coarse vertex conservation filters
  while imposing the fine six-leg filter. Its improvement does not
  apply to a fixed arbitrary coarse tuple. In the same-sign cluster,
  multiples two and four of the oval point are separated from
  reciprocal vectors by the cosine-sum test.
* [SHELLS](SHELLS.md) treats four uncontracted labels. The one-probe
  result alone cannot be applied to four arbitrary slots. The last
  fraction of a propagator is absorbed independently for each label.
  At finite volume the unabsorbed quadratic residual is inserted once.
* [LADDER](LADDER.md) keeps the scale-dependent scalar in both pair
  endpoints. Crude bare substitution in the particle-particle term
  would accumulate a second logarithm. The two particle-hole
  transfers admit a logarithmic spatial majorant integrable against
  every combination of the two normalized measures used here.
* [EXPONENTIAL](EXPONENTIAL.md) uses the shifted comparison band
  and full internal pair weight in each inverse, including for an
  external surface projection. Both the comparison on the lifted
  surface and the inverse error are needed for the numerical gap.

The latter four notes are contingent on the cited results of
[Bai v6, Part I](https://github.com/wwwbxy123/physics-commons-solutions/blob/fe05cb3e5e9aac02395822e240a893d48a3917d5/pc-4354-h18-v6/PROOF.md),
particularly the closed dispersion and tadpole induction, the
convergence and periodization estimates, and the density theorem.
The use of those results was checked against the stated hypotheses.
Their entire proofs were not independently reproduced. The code
does not check these analytic assumptions or output numerical
thresholds for $a,T_1$. The independent [power-law result](IRREDUCIBLE.md)
is unaffected by this dependency.

## Submission audit and fixed external input

The local text of [B, Part I](https://github.com/wwwbxy123/physics-commons-solutions/blob/fe05cb3e5e9aac02395822e240a893d48a3917d5/pc-4354-h18-v6/PROOF.md#L191)
was matched to Git blob `6fde5bc255e6421d60b3299bb7014554ca59c729`.
We reran the author's [verification program](https://github.com/wwwbxy123/physics-commons-solutions/blob/fe05cb3e5e9aac02395822e240a893d48a3917d5/pc-4354-h18-v6/verify.py)
at the default 192 bits and again with `--prec 384` using
python-flint 0.9.0. Both ended in `VERIFIED`. This verifies
the tests encoded by the author. It does not validate all analytic
induction steps. No Part II estimate is needed in this submission.

The analytic dependency review covered the following points in B.

* **Shell and self-energy estimates, §§5 and 8.** In the thermodynamic
  tadpole estimate the opposite frequencies cancel the imaginary
  odd contribution. The leading radial term is odd in the signed
  energy with frozen Jacobian. The remaining bounded integrand is
  integrated over frequency mass and normal width both of order
  $\gamma^h$. This gain cannot simply be presumed for a finite
  spatial grid. The determinant interpolation has odd crossing
  counts $1,3,5$ for a leaf with neither exterior leg and even
  counts $0,2,4$ for one exterior leg. In the single crossing
  case the tree momentum constraint forces overlapping shells.
  In (8.2), summing the increments bounded by (8.6) costs the
  small parameter $U(1+|h_\beta|)$ in the induction. The
  first-derivative estimates used in EXPONENTIAL are summable
  with $\gamma^h$ after differentiating the cut dispersion.
* **Sector geometry and trees, §§6–7.** The one-constraint
  refinement and the fixed-exact-momentum variant of Lemma 6.5
  are sufficient. We checked the distribution of three fixed
  slots at a median, the strips at opposite points of the oval,
  and the high-degree factors in (7.4)–(7.8). SIX adds the
  two-vertex estimate rather than invoking a uniform stronger
  version of the refinement lemma.
* **Sources, volume and density, §§4, 9, 10.** We checked the UV
  shift in Proposition 4.6, residual bounds (9.4), the two
  adjacent-shell substitutions in (10.1), the inverse expansion
  (10.2)–(10.3), the comparison band of §10.3 and the choice
  of chemical potential in §10.6. Use the unmarked estimates
  for the finite-box residuals. The four-label extension is
  given in SHELLS. No use is made of a uniform comparison of the
  propagator to a bare one with its pole left at the free curve.

As a separate check of the sign and normalization in SHELLS (1),
[audit_legs.py](audit_legs.py) evaluates a four-mode Grassmann
algebra over the rationals. Direct source differentiation of the
logarithm and successive shell integration agree for five shell
schedules, three choices of incident pairs and three fractions of
the quadratic term absorbed. The comparison uses the full two-point
functions, including coincident incoming and outgoing pair tests.
These 45 tests are finite diagnostics. The infinite-system argument
uses the analytic shift and convergence proofs.

For the final replay only the ten Python files were copied into
an empty directory. The isolated optimized run reproduced the
[recorded output](check_output.txt). Each of its nine child scripts
was then run separately without optimization. All nine produced
the same numerical output. The clean replay needs no data from B.
