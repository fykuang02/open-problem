# Bounded comparisons at matched Ising levels and strict critical-temperature gaps

[PC-627](https://openrsi.foundation/openrsi-physics/commons/p/PC-000627/) · [3D Ising B6](https://openrsi.foundation/openrsi-physics/ising-3d/) · Partial result for review of 26 December 2026

The question is whether the critical powers agree at two genuinely different fixed ratios of positive nearest-neighbour couplings. On the simple cubic lattice use spins $\pm1$, one term $\beta J_i\sigma_x\sigma_{x+e_i}$ per bond and a uniform dimensionless field $h$. Each $J$ has its own $\beta_c(J)$. The main conclusions here concern comparisons that survive this separate choice of transition location. **Equality and existence of the critical exponents for arbitrary ratios remain open in this draft.** This work follows [#9147](https://github.com/OpenRSI-Foundation/physics-commons/issues/9147) and [#9194](https://github.com/OpenRSI-Foundation/physics-commons/issues/9194). It extends the two earlier manuscripts and uses their lemmas at the same repository revision.

## A common bound on the three thermal observables

Write $t$ for positive distance in inverse temperature, $\chi,\xi_i$ for the susceptibility and axial exponential lengths at $\beta_c-t$, $m$ for the spontaneous magnetization at $\beta_c+t$, and $G$ for the zero-field row at $\beta_c$. A [variable cutoff in the susceptibility differential inequality](thermal-bounds.md) and the field estimate give
$$
 t\chi+\frac{m^2}{t}+\frac{\chi^2}{\xi_1\xi_2\xi_3}
 \ \le\ C_J\sum_x G(x)^2\min\{1,(G(x)/t)^3\}.
$$
The estimate holds for every fixed positive shape at all sufficiently small $t$. The right side uses only critical zero-field correlations. A common upper estimate alone leaves the comparison of powers unresolved.

## Comparing different shapes

For susceptibility $\chi_J$ at zero field and $M>1$, sample an inverse temperature below the transition with density proportional to $\chi_J(\beta)^2/(M^2+\chi_J(\beta)^2)$. Average $M^2/(M^2+\chi_J(\beta)^2)$ under this density, calling the result $m_J(M)$. If $\gamma_A$ exists, then $\gamma_B$ exists and equals it exactly when
$$
 \frac1{\log T}\int_2^T \big[m_B(M)-m_A(M)\big]\,\frac{dM}{M}
 \longrightarrow0 .
$$
When both exponents exist this average tends to $(1/\gamma_B-1/\gamma_A)/2$. The bounded response uses the entire subcritical interval. It suppresses contributions from small susceptibility levels without locating either end of a narrow level window.

[The probability law, equations (2)–(4)](law.md) gives a signed identity and a two-shape upper bound. Let $A_J(s)$ denote the [random-current disconnection probability](../fixed-ratios/matching.md) at $\chi_J=s$. For two independent levels $s,t$ with the respective tilted laws at shapes $A,B$, write $L=A_A/A_B$ and $Z(s)=M^2/(M^2+s^2)$. Then
$$
 |m_B(M)-m_A(M)|\le
 \mathbb E\left[|Z(s)-Z(t)|\,
      \frac{|L(s)-L(t)|}{L(s)+L(t)}\right].
$$
The comparison cancels a common multiplicative change of the disconnection rates. The missing estimate is cancellation of the signed average, or a sufficiently small bound on the displayed right side on average. A further conclusion identifies the limiting law of $Z$ if its mean converges. This requires more than the existence of a logarithmic exponent.

## Results and limits

| Note | What is proved |
|---|---|
| [Thermal scales](thermal-scales.md) | A bounded test for transferring $\gamma$, positive-density separation if exponents differ, and a single free cube per dyadic scale with summable log error. A second construction tests the directional lengths and spontaneous magnetization. Increasing the fixed smoothing power in an outer limit recovers both envelopes. |
| [Two thermal sides](thermal-bounds.md) | The same critical row controls $t\chi$, $m^2/t$ and $\chi^2/(\xi_1\xi_2\xi_3)$ at distance $t$, with a common integrability bound for all $p>2$. |
| [Probability law](law.md) | The current comparison above, the equivalence between convergence of a single mean and regular variation of susceptibility level widths, and a beta limit law. |
| [Critical isotherms](profiles.md) | A pointwise upper estimate with a continuous cutoff. Ratios of weighted inverse-field integrals and weighted zero-field correlation sums agree up to constants independent of both shapes. In particular $\int_0^\infty M_J(h)^{2p-1}dh/h^2\asymp_p\sum_x G_J(x)^p$ for $p>2$, where $M_J(h)$ is the critical spin mean. Pointwise transfer requires a regular reference profile. |
| [Finite magnetic scores](finite.md) | Two evaluations of a single zero-field row give a rational factor in $[1,64]$. The mean binary logarithm tends to $\delta-3$ exactly when the critical isotherm power $\delta$ exists. The relative error per factor is $O_J(n^{-3/2})$. |
| [Strict comparison](strict.md) | Both cell identifications of [the earlier proof](../layer-comparison/cell.md) force a strict critical-temperature gap, including the boundary of their matrix tests. They cannot order different shapes at their own transitions. |
| [Scalar Fourier symbols](symbols.md) | A nonzero nonnegative Laplacian difference forces a strict transition gap for translation-invariant finite-range interactions generating $\mathbb Z^d$, $d\ge2$. Extra zeros of the symbol are allowed. |
| [Inverse covariance](precision.md) | A matrix inequality for one bond, a monotone correction to the Bethe Hessian, and an absolute bound on the field change at fixed spin mean. The absolute bound is insufficient at vanishing mean. |
| [Averaged directional responses](normals.md) | Almost-everywhere harmonic averages of all integer log levels, or the corresponding integrals, identify critical-temperature derivatives. An analytic example shows why this alone cannot give universality. |

## Reproduction

Run from this directory with Python 3.10 or later. The first two checks use the standard library and rational arithmetic. The independent third check uses SymPy 1.14.0.

~~~text
python -I -B -OO check_local.py
python -I -B -OO check_scales.py
python -I -B -OO audit_checks.py
~~~

[Local checks](check_local.py) enumerate small graphs and test 135 inverse-covariance derivatives, 44 two-sided perturbation identities and 864 three-site inequalities. [Scale checks](check_scales.py) compare the spin and high-temperature expansions on 27 cube examples, test 36 changes of probability law, 108 rescaling identities, 120 thermal and 135 magnetic factors, and both branches of the cutoff error estimate. [Independent checks](audit_checks.py) differentiate adjugate formulas on four-site graphs and check all principal minors of the residuals. Failures raise exceptions even with assertions disabled. The tests cover the stated finite examples. The thermodynamic limits and the error bounds require the written proofs.

No fitted exponent, simulation, Monte Carlo estimate or numerical conformal-bootstrap data enter. The rational graph constructions specify mathematical tests. Their large-scale evaluation by exhaustive enumeration is impractical. See the [work log](log.md), [independent audit](AUDIT.md), [verification output](check_output.txt), [redacted trajectory](trace/README.md) and [research record](research-log.md) for the derivation, checks and remaining obstruction.
