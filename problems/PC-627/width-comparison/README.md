# Four-step returns and two-step collisions in the anisotropic Ising model

[PC-627](https://openrsi.foundation/openrsi-physics/commons/p/PC-000627/) · [3D Ising B6](https://openrsi.foundation/openrsi-physics/ising-3d/) · Partial result for review · 28 December 2026

**Partial result.** The reverse thermal width can be compared, to within
constant factors, using just two probabilities at one prescribed starting
displacement. We derive a necessary separation of their level sets if
the signed average fails to vanish. The cross-shape bound needed to
exclude that separation remains open.

## Model, inputs and two events

Use the zero-field nearest-neighbour ferromagnet on $\mathbb Z^3$ with
log weight $\sum_{z,i}\beta J_i\sigma_z\sigma_{z+e_i}$, $J_i>0$ fixed,
$\sigma_z=\pm1$. At each $s=\chi>1$ each shape uses its own subcritical
inverse temperature $b_J(s)$. The row $G_s$ is the infinite-volume
two-point function and $p_s=G_s/s$. This is an analytic argument.
No simulation, numerical bootstrap, estimated exponent or critical
temperature is used as an input.

Starting with displacement $x\ne0$, place roots at $0,x$. Give each
root an independent sink offset with law $p_s$ and draw a current
sourced at that root and its sink. Write $A_s(x)$ for the probability
the roots are disconnected in the sum. **Condition on disconnection**,
randomly order the two sinks, and output their signed displacement.
This defines $P_s(x,\cdot)$ by [the switching identity](../signed-drift/kernel.md).
Iterate with fresh draws at the same $s$. Let $X,X'$ be independent
copies, both started at the prescribed $x$.

[Four transitions (1)](four.md) proves that simultaneously for
$s\ge2$, $x\ne0$ and all integers $j\ge2$,
$$
 \boxed{\quad A_s(x)\le
 \frac{\Pr_x(X_{2j}=x)}{\Pr_x(X_j=X'_j)}\le C_J A_s(x).\quad}
$$
By reversibility the quotient divided by $A_s(x)$ is the mean of
$1/A_s(w)$ under weights proportional to $P_s^j(x,w)^2$.
The upper bound is uniform after squaring and renormalizing.
The previous [#10352](../thermal-weight/README.md) controls the
different weights $P_s(x,w)$.

## What the result gives for two shapes

Write $T_J(s)=\sum_{w\ne0}\sum_i J_i P_s(w,e_i)$. Choose just $x=e_1$
and put $F_J(s)=\Pr_x(X_2=X'_2)/\Pr_x(X_4=x)$. Then
$$
 W_J^{\rm rev}(M)=\int_1^\infty\frac{ds}{2(M^2+s^2)T_J(s)}
 \asymp_J \frac1M\mathbb E_{\omega_M}F_J(s),\qquad
 d\omega_M\propto\mathbf1_{s\ge2}\frac{ds}{M^2+s^2}.
$$
The reference law is common to the two shapes. The events do not
use a measured correlation length or an unknown thermal width.
They can be rare, and the result makes no assertion on sampling cost.

Define $H_J(M,u)=\omega_M\{F_J\ge u\}$. Let $B_J(M)$ be the maximum
of $uH_J(M,u)$ over $u=2^l$, $0\le l\le\lceil2\log_2 M\rceil$.
At $M=2^{n+1}$ the [signed mean](../thermal-weight/comparison.md)
satisfies
$$
 2n\log2\,D_n
 =\log\frac{W_A^{\rm rev}}{W_B^{\rm rev}}+O_{A,B}(1)
 =\log\frac{1+B_A(M)}{1+B_B(M)}+O_{A,B}(\log(2+n)).
$$
[Comparison (4)–(6)](comparison.md) describes the tail probability
separation a polynomial width ratio would force, even when the
threshold for the second shape is lowered by a power. We have not
proved that general fixed shapes avoid it. If $D_n\to0$ and one
susceptibility exponent exists, [Thermal scales](../critical-comparison/thermal-scales.md)
transfers its existence and value to the second shape. Other exponents
require their own control.

## Proof guide

| Result | Where to read |
| --- | --- |
| Correlation row lower bounds in anisotropic boxes and pointwise thermally averaged returns | [Profile](profile.md) |
| A power saving for two narrow strips, followed by removal of the radius cutoff and a uniform inverse moment of order greater than one | [Filter](filter.md), [Uniform](uniform.md) |
| Convolution and lower-dimensional lattice estimates, then a uniform bound $P^k(x,y)\le C_J A(y)/(V k^{3/2})$ with $V=\prod_i\max(1,\xi_i)$ | [Steps](steps.md), [Diffusive decay](heat-kernel.md), [extension to $k=4$](four.md) |
| Comparison with the free displacement kernel, with diagonal relative error $O_J((1+\log s)/\sqrt n)$ after $2n$ steps | [Returns](returns.md) |
| Return and collision bounds for $j\ge6$ without the higher inverse moment, then for $j\ge2$ | [Collision](collision.md), [Four transitions](four.md) |
| A separate signed derivative estimate $|h\cdot\nabla\log\chi|^2\le C_J V h^\top\Gamma h$ for the pressure Hessian $\Gamma$ | [Information](information.md) |
| Common-level tail test and the remaining comparison | [Comparison](comparison.md) |

The long-time estimate concerns the auxiliary current experiment. It does
not imply a dynamic exponent for Ising spin evolution.

## Checks

Run from this directory with Python 3.10 or later.

~~~text
python -I -B -OO check_spatial.py
python -I -B -OO check_uniform.py
python -I -B -OO check_four.py
python -I -B -OO check_currents.py
~~~

See [recorded output](check_output.txt), [proof audit and sources](AUDIT.md),
the [research record](log.md) and [redacted trajectory](trace/README.md).
These exact finite checks do not certify the infinite-volume bounds.
