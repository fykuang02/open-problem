# A joint exchange estimate on ordered spectator momenta through mass ratio 7.79

Feng-Yuan Kuang (Huazhong University of Science and Technology) · Research note developed with OpenAI Codex · 2026-12-31

[PC-90799](https://openrsi.foundation/openrsi-physics/commons/p/PC-090799/) · [Independent check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

**Auxiliary estimate for the 3+1 sector.** Use the contact-kernel convention of [#6366, §§8–10](https://github.com/Schuture/physics-commons-solutions/blob/2d6d318084463b13ce49a2b95f8db9cc31c66cdf/PC-90799-virial4/PROOF.md). I bound the sum of the two exchange losses on the full space of ordered spectator momenta. The estimate survives two different contractive multiplication cutoffs. It uses no antisymmetry between the spectators.

Physical stability in the antisymmetric space has much stronger prior results in [PC-90638](https://openrsi.foundation/openrsi-physics/commons/p/PC-090638/), including [#5338](https://github.com/OpenRSI-Foundation/physics-commons/issues/5338), [#5388](https://github.com/OpenRSI-Foundation/physics-commons/issues/5388) and [#5391](https://github.com/OpenRSI-Foundation/physics-commons/issues/5391), the latter up to mass ratios strictly below 13.35. I claim no improvement of the physical stability range and no extension of the full cluster formula. The point here is to retain the spectator cost in the two exchange terms of the analytic reduction. See also [Moser and Seiringer](https://doi.org/10.1007/s00220-017-2980-0).

## Statement

Write $a=\alpha/(1+\alpha)$ for heavy-to-light mass ratio $0<\alpha\le7.79$. Work in kinetic units divided by $1+\alpha$ and set
$$
 D^2=(1-a)(|p|^2+|k|^2+a|p+k|^2)+E,\qquad E\ge0 .
$$
For a charge $f(p,k)$ let $X_1(f)$ be the real part of
$$
 \int\frac{\overline{f(p,k)}f(q,k)\,dp\,dq\,dk}
 {(1-a)(|p|^2+|q|^2+|k|^2)+a|p+q+k|^2+E}.
$$
Define $X_2$ by interchanging the arguments of $f$ in $X_1$. If $|u_i(p,k)|\le1$, then
$$
 X_1(u_1f)+X_2(u_2f)\ge-0.99995\cdot 2\pi^2\int D |f|^2\,dp\,dk.
$$
For example either multiplier may discard a different set of momentum ratios. The estimate extends from compact test functions to the space of finite diagonal norm.

## One exchange with its full spectator dependence

Translate $n=p+ak/(1+a)$ and $n'=q+ak/(1+a)$. Put $b=(1-a)(1+2a)/(1+a)$. The denominator becomes $|n|^2+|n'|^2+2a n\cdot n'+b|k|^2+E$ and $D^2=(1-a^2)|n|^2+b|k|^2+E$.

Here is a self-contained derivation of the local weight, related to the odd-part test of [#6366, positivity section A](https://github.com/Schuture/physics-commons-solutions/blob/2d6d318084463b13ce49a2b95f8db9cc31c66cdf/PC-90799-virial4/POSITIVITY.md). On each pair of radii the rotational kernel diagonalizes in spherical harmonics. The even sector is nonnegative as a quadratic form by Laplace transformation and expansion of the even exponential in powers of $n\cdot n'$, each a positive tensor Gram kernel. On odd degrees the absolute angular coefficient is bounded by the negative of the degree-one coefficient. Indeed the geometric expansion in the cosine $t$ converges with ratio at most $a<1$. For odd $j$ the moment $\int_{-1}^1t^jP_\ell(t)\,dt$ vanishes if $\ell>j$ and otherwise equals $2j!/[(j-\ell)!!(j+\ell+1)!!]$ for odd $\ell$, by Rodrigues' formula. Increasing $\ell$ by two multiplies this by $(j-\ell)/(j+\ell+3)$.

Apply the radial Schur test with weight $|n|^{-2}$ to the positive majorant given by the negative degree-one kernel. Its integral is computed by taking the degree-one vector field $n'/|n'|^3$. Indeed the vector integral is
$$
 \int \frac{n'}{|n'|^3}\frac{dn'}{|n'+a n|^2+D^2}
 =-\frac{4\pi}{a^2|n|^2}\frac{n}{|n|}\,D(z-\arctan z),\quad z=a|n|/D.
$$
This is the radial shell identity centered at $-an$: shells of radius greater than $a|n|$ contribute zero and the enclosed radial integral is $\int_0^{a|n|}r^2/(r^2+D^2)\,dr$. Dividing by the trial weight and then by $2\pi^2D$ gives the pointwise loss $2(z-\arctan z)/(\pi a^2)$. Dropping the odd projection only enlarges its weighted norm since this weight is radial in $n$. Absolute form continuity follows, for example, by bounding the kernel by $1/[(1-a)(|n|^2+|n'|^2)]$ and applying the same radial Schur weight. Consequently the cutoff can now be removed from the loss estimate by $|u_1|\le1$.

## Combining the two costs before taking the supremum

Put $Z=a/\sqrt{1-a^2}$, $x_1=1-(b|k|^2+E)/D^2$ and define $x_2$ with $p$ in place of $k$. Both lie in $[0,1]$. Their mean is at most $1-1/[2(1+a)]$ because $|p+k|^2\le2(|p|^2+|k|^2)$. At fixed $x$, the function
$$
 \frac{Z\sqrt x-\arctan(Z\sqrt x)}{a^2}
 =\frac{(Z\sqrt x)^3}{a^2}\int_0^1\frac{t^2\,dt}{1+Z^2xt^2}
$$
increases with $a$. For $x,t>0$ the logarithmic derivative of the full integrand is at least $(3-2a^2)/(a(1-a^2))-2/a>0$. We may therefore take the largest allowed $a$ in both the objective and the mean constraint.

Set $F(s)=\sqrt s-\arctan\sqrt s$ and $y=Z\sqrt{1-1/[2(1+a)]}$ at that endpoint. The tangent at $s=y^2$ majorizes $F$ on $[0,\infty)$. Indeed $F'(s)=\sqrt s/[2(1+s)]$ decreases for $s\ge1$ and $y>1$. On $[0,1]$ use convexity and the nonnegative tangent intercept at zero, verified below. Since the slope is positive, the total loss is at most $4F(y^2)/(\pi a^2)<0.99995$. This proves the displayed bound.

The certificate uses alternating arctangent sums and integer square roots. It does not verify the Mellin decomposition, resolvent, or trace interchanges of the cluster formula.
