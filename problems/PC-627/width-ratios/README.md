# Can different couplings give different thermal widths?

[3D Ising B6](https://openrsi.foundation/openrsi-physics/ising-3d/B6/) · [PC-627](https://openrsi.foundation/openrsi-physics/commons/p/PC-000627/) · Partial results for review, 29 December 2026

For the zero-field Ising model on $\mathbb Z^3$ take spins $\pm1$ and log weight $\sum_{x,i}\beta J_i\sigma_x\sigma_{x+e_i}$, all $J_i>0$, once per undirected edge. Fix each shape separately. Put $s=\chi_J(\beta)$ below criticality, $b_J(s)=\chi_J^{-1}(s)$ and
$$
 \mathcal A_J(s)=\chi'_J(b_J(s))/(2s^2),\qquad
 W_J(M)=\int_1^\infty\frac{ds}{2(M^2+s^2)\mathcal A_J(s)},\qquad
 d\pi_{J,M}=\frac{ds}{2W_J(M)(M^2+s^2)\mathcal A_J(s)} .
$$
The reverse width $W_J^{\rm rev}$ replaces $\mathcal A_J$ by the total current return weight $T_J$ in [Windows](windows.md). The two widths are comparable at every shape by [Domination §4](../thermal-weight/domination.md).

**Status.** We can dispense with the old count condition in the reductions and bounds below. We have not proved $\log(W_A^{\rm rev}/W_B^{\rm rev})=o(\log M)$ for arbitrary fixed shapes. [Threshold](threshold.md) explains why applying the old sufficient condition to both shapes would force $\gamma=1$, and gives a scalar example showing why thermal nonconcentration alone does not imply the target.

## One spatial measurement at each level

Let $e_0=\frac12\sum_iJ_i\sigma_0(\sigma_{e_i}+\sigma_{-e_i})$. Pick any axis $i$ and its exponential length $\xi_i$ at level $s$. Use the fractional boundary cells in [Shells](shells.md), so each lattice site has weight equal to the volume of its unit cell lying in the specified region. For $U=\{x_i<0\}$ and $V=\{x_i\ge\xi_i/4\}$ the following absolutely convergent covariance sum satisfies
$$
 K_J(s)=s^{-2}\sum_{x\in U,y\in V}\operatorname{Cov}(e_0,\sigma_x\sigma_y),
 \qquad \boxed{\quad \mathcal A_J(s)/12\le K_J(s)\le \mathcal A_J(s)\quad}
$$
when $\xi_i\ge1$. The proof uses a centered squared-distance representation, reflection symmetry and the plane marginal bound. For large $s$ restricting both sites to $\|x\|_\infty\ge s^{1/4}/\sqrt{\log s}$ and $|x_j|\le2\xi_j\log s$ for all $j$ costs relative $O_J(1/\log s)$. The two sites are separated from each other by at least $\xi_i/4-1$. The restricted sum is just one covariance with a product of two finite weighted spin sums in the infinite-volume state.

For the resulting restricted $K_J^*$, take a large enough fixed $j_0$. Combining [Shells (4)–(5)](shells.md) with [Windows (3)–(4)](windows.md) gives
$$
 W_J^{\rm rev}(M)\asymp_J
 \sum_{j=j_0}^{\lfloor M\rfloor}\frac1{K_J^*(j^2)}
           \int_{j^2}^{(j+1)^2}\frac{ds}{2(M^2+s^2)}
 \quad(M\to\infty).
$$
The finitely many initial cells cost $O_J(M^{-2})$. Hence replacing both widths by these sums changes their log difference by $O_{A,B}(1)$.

## How a failure of the comparison would appear

Failure would give an ordering $A,B$ and a sequence with $W_A^{\rm rev}/W_B^{\rm rev}\ge M^\lambda$ for some $\lambda>0$. For any $0<\rho<\lambda$ the following consequences hold.

* At least $c M^\lambda$ distinct intervals $[j^2,(j+1)^2]$ with $j\le M$ have $K_B^*(t)\ge c M^\rho K_A^*(u)$ for **every** $t,u$ in that same interval. See [Windows (7)](windows.md).
* With $s$ sampled under the original probability $\pi_{A,M}$, the same separation holds on the full square of offsets $t=(\sqrt s+v)^2$, $u=(\sqrt s+w)^2$, $0\le v,w\le M^\delta$ for $0<\delta<\min(\rho,\lambda-\rho)$ except with probability $O(M^{\rho+\delta-\lambda})$. The deletion radius for $B$ can even grow by a power as in [Shells (6)](shells.md).
* Both offsets can have either sign on a growing interval of size $o(\log M)$ outside a set of vanishing probability. A power interval is available for a range of $\rho$ when $\lambda>1/4$. See [Back](back.md).

This locates the remaining comparison in spatially separated responses. The estimates do not exclude a separation of that kind. By [the signed identity](../thermal-weight/comparison.md), at $M=2^{n+1}$,
$$
 2n\log 2\,D_n=\log(W_A^{\rm rev}/W_B^{\rm rev})+O_{A,B}(1).
$$
Since $|d\log W/d\log M|\le2$, the desired sublogarithmic bound is equivalent to $D_n\to0$. If $\gamma$ exists at one shape, this limit transfers its existence and value to the other by [Thermal scales](../critical-comparison/thermal-scales.md). It would not settle all the other exponents.

## Further results and their limitations

| Note | Result |
|---|---|
| [Energy](energy.md) | A family of separated same-side covariances bounded by energy correlations using reflection positivity. Under the stated length, cube-mass and energy hypotheses, $\underline\gamma\ge (3-p)/(3-E)$. A missing mixed lower bound would give equality. |
| [Curves](curves.md) | A lower susceptibility curvature bound, an $O(s^{5/4})$ bound for the matched log-level graph Hessian, and absolute variation bounds for inverse slopes. |
| [Windows §§3–4](windows.md) | A cell-weighted reciprocal return with bounded normalization error and a two-shape resampling identity. Its mean is comparable to the width ratio. |
| [Field](field.md) | A uniform-field specialization of recent capacity and current methods giving $D_4\asymp s^4/\mathcal B_s$, the field response scale and bounds on the thermal width. |
| [Response](response.md) | A positive sixth-cumulant deficit $Q_{6,i}$ with $cA_i^{5/2}\le Q_{6,i}\le1$ and a width integral in the variable $\log D_4$. The measure and deficit both depend on the shape. |

## Checks

The seven programs use Python 3.10 or newer and the standard library. Run each from this directory with Python's isolated mode as in [recorded output](check_output.txt). [Shells](check_shells.py) uses three exactly enumerated tori and tests the tree and single-product constants. [Energy](check_energy.py) uses 52-site strips with exact transfer sums and a separate geometry test. [Curves](check_curves.py) and [Field](check_field.py) use finite induced-subgraph calculations. [Windows](check_windows.py) uses scalar profiles and reversible kernels. [Asymmetric graphs](check_asymmetric.py) check both root terms separately, and [negative controls](check_controls.py) inject deliberate mistakes into the six programs in memory. They check finite identities and estimates, with no simulation, bootstrap data, critical temperature or numerical exponent as input. They do not verify infinite-volume limits or critical universality.

See the [independent review](AUDIT.md), [redacted research timeline](trace/README.md) and [research record](log.md) for dependencies and the scope of these tests.
