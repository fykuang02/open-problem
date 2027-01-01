# A single weak-height interval for every shape

**Theorem.** For the equal-rate, unit-period, unit-diffusivity model in [PC-91246](https://github.com/OpenRSI-Foundation/physics-commons/issues/11147), there is an absolute $H_{\rm w}>0$ such that for every $0<H<H_{\rm w}$ and every $0<a<1/2$ the signed current has exactly one critical point. It is a nondegenerate maximum. The derivative is positive to its left and negative to its right.

The quantifier on $H_{\rm w}$ strengthens the fixed-shape result in [Sun, Theorem 4](https://github.com/DavetheSlayer/physics-commons-solutions/blob/123046c267e7a3658c467d0ee8b4b88203839c75/pc-91246/proof.md) and in our [original manuscript](https://github.com/fykuang02/open-problem/blob/307224be32682a7b0a8bcf2786796c469beb978c/problems/PC-91246/README.md). The threshold is existential.

## 1. Factoring out the symmetric zero

The [narrow-branch theorem](shape/README.md) with $M=1$ takes care of $0<a<\epsilon$ for some fixed $\epsilon>0$. We treat $\epsilon\le a<1/2$ and set $b=1-a,\ d=b-a$. With $f$ in a compact interval including zero, the conditional stationary densities $u,v$ and $J$ depend smoothly on $(a,H,f)$ near $H=0$, including $d=0$. Propagate $(u,v,v')$ using $u'=-V'u-v'-2J$, $v''=f(v-u)$, with values matched at the corners, periodic $u,v$ and both masses fixed at one. The other periodicity condition follows by integration. At zero height the homogeneous problem with zero masses has $u+v$ constant, $J=0$, and $v''=2fv$. Thus it has only the zero solution. The finite linear system is invertible and smooth on a neighborhood of the compact set.

Reflection about the origin changes $d$ to $-d$ and reverses the current. Reflection $x\mapsto a-x$ replaces $V$ by $H-V$ and also reverses it, so the current is odd in $H$. Moreover $2J=-\int V'u$ and $u=1$ at zero height, hence there is no linear term. Thus
$$
\mathcal Q(f,H,d)=J/(dH^3)
$$
extends smoothly to both axes. At $H=0$ its value is $Q(f)/d$ in the notation of [our original proof, Sections 1–3](https://github.com/fykuang02/open-problem/blob/307224be32682a7b0a8bcf2786796c469beb978c/problems/PC-91246/README.md), interpreted at $d=0$ by a limit. In particular it has a positive initial slope and a single nondegenerate peak for each $d>0$.

## 2. The limiting profile at symmetry

The coefficient ratios of the positive-power series quotient for $Q/d$ in that proof, apart from a common positive factor independent of the series index, are $M_m/d$ for even $m\ge4$. The denominator is $x^3\sinh^2 x$, $x=\sqrt{f/2}$. Differentiating the exact coefficients there at $d=0$ gives
$$
\lim_{d\to0}\frac{M_m}{d}=\frac{m-6+((m+1)^2+7)2^{-m}}{m^3-m}.
$$
The hyperbolic formulas are analytic on compact $x$ intervals, so the limit series is legitimate. Its ratios at $m=4,6,8,10$ are respectively $0,1/240,25/5376,1/240$. Both summands are strictly decreasing for $m\ge10$. For the first, the derivative numerator is $-2m^3+18m^2-6$. For the second, the polynomial in the numerator grows by a factor less than two per unit step. Thus the ratios are positive after their initial zero, have a single peak and tend to zero.

Consequently the quotient starts with positive slope in $f$ and tends to zero at infinity (bound a finite prefix separately from the tail). At any positive level, the numerator minus that level times the denominator has at most two positive zeros counted with multiplicity. Indeed, after cancellation of $x^5$, use $x^2$ as variable. When there is a block of positive coefficients, divide by the monomial at its first index and differentiate. The resulting Laurent series has positive coefficients followed by negative ones. Dividing by the monomial of the last positive coefficient gives a strictly decreasing function with negative derivative. Rolle's theorem yields the claimed count. With no positive coefficient there is no root. The maximum level must therefore be attained once with contact order two. Each lower positive level has two simple crossings. This supplies the missing endpoint $d=0$ of the normalized family.

## 3. Uniform control at arbitrarily large rates

Use $h=1/\sqrt{2f}$, $w=(u+v)/2$ and $z=hv'$. On a branch with constant $D=V'/2$ the equations are
$$
 w'=-J-D(2w-v),\quad h v'=z,\quad h z'=v-w.
$$
The matrix of this system in the fast coordinate $x/h$ at $h=0$ has simple eigenvalues $0,\pm1$. A homogeneous eigenvector with eigenvalue $\lambda$ is $(1-\lambda^2,1,\lambda)$ and the equation for it is
$$
\lambda(1-\lambda^2)=-hD(1-2\lambda^2).
$$
The slow root satisfies $\lambda_0/h=-D+O(h^2)$ smoothly, and the two fast roots tend to $\pm1$. In the eigenbasis the forcing $(-J,0,0)$ has smooth coefficients. The slow forcing is $-J/(1+O(h^2))$, since the fast eigenvectors have first components $O(h)$ and the projections of $(1,0,0)$ onto the fast coordinates are $O(h)$ by vanishing at zero. Anchor the fast homogeneous data at the end where each exponential is largest. Endpoint and integral coefficients extend smoothly through $h=0$ by the exponential formulas in [the matching argument](shape/README.md#1-matching-in-two-variables). Both lengths are bounded below. The forced fast terms have size $O(h^2 J)$.

At $h=0$ the slow components match as a continuous periodic $w$ with $w'=-J-Dw$, $\int w=1$. This has the unique solution $J=0$, $w=e^{-V/2}/\int e^{-V/2}$. At either joint the two fast traces in the last two coordinates are independent, with vectors $(1,1)$ and $(1,-1)$. Their amplitudes vanish. The homogeneous mass-zero problem is thus trivial and the full matching system is smoothly invertible for small $h$, uniformly on the compact shape interval and bounded heights near zero.

In particular fast amplitudes are $O(h)$ and their contribution to $w$ is $O(h^2)$. The slow equations and normalization therefore agree with the limiting scalar problem to $O(h^2)$, at endpoints and in the integrated mass. This proves $J=O(h^2)$ with smooth dependence. Taylor division at $h=0$, followed by division at $H=0,d=0$ using the same symmetries, yields
$$
 J=dH^3 h^2 C(h,H,d)
$$
with $C$ smooth. For $H=0$ and $d>0$ the large-frequency asymptotic $Q\sim d/(16 a^2 b^2 f)$ in the original proof gives $C(0,0,d)=1/(8a^2b^2)$. This value continues to $d=0$ and is bounded away from zero. Hence $2C+h C_h>0$ for sufficiently small $h,H$ uniformly in shape, which forces the strict negative derivative in $f$.

## 4. Conclusion

On the remaining compact frequency interval the normalized profiles at $H=0$ have strictly positive initial slopes and precisely one critical point each, with strictly negative second derivative there. The signs including the high-frequency endpoint persist locally in shape by compactness outside a small peak neighborhood and strict concavity inside it. A finite subcover gives a common weak-height interval. Combining it with Section 1 for the narrow shapes proves the result. The symmetric point itself has zero physical current and is excluded.
