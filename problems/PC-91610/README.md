# Optimizing both edge positions of a contact-limited transmission window

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91610](https://openrsi.foundation/openrsi-physics/commons/p/PC-091610/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with source comparison, derivation, drafting and verification. This is a research note for expert review.

**Archive update.** [Yohtaro Soga, #15957](https://github.com/OpenRSI-Foundation/physics-commons/issues/15957) reports a two-end variational limit and an upper bound below 0.1. See the [fixed proof](https://github.com/gawakkyu0603-bit/physics/blob/8a217917d246a968b70fff90e83d9a14642dcf73/OpenRSI-Physics/physics-commons-pc91610/proof.md). The present note only optimizes a two-shift trial family. I have not checked that convergence claim independently and do not claim a sharper certified constant.

For $\Gamma_n=2\log(n)/\pi$ write $E_n=n^4[L_n(\Gamma_n)-L_\infty(\Gamma_n)]$. I obtain the explicit upper bound
$$
 \boxed{\displaystyle
 \limsup E_n\le \frac A2\sum_{j=\pm}a_j[H_{a_j}(1)-B_{a_j}^2] .}
$$
Here $A=4\exp(\tfrac12\int_{-1}^1\log w)$, $\alpha_j=|w'(j)|$ for $j\in\{-1,1\}$, and $a_j=A/\alpha_j$. The integrals below give approximately **0.09810**, compared with **0.11730** for the unshifted construction. The strict improvement is analytic. The decimals are numerical quadrature without certified error bars. This does not prove convergence or global optimality.

I use the reference loss, polynomial synthesis, semicircle comparison and trial polynomials of [Zhang and Cui, #15813](https://github.com/OpenRSI-Foundation/physics-commons/issues/15813), [pinned proof §§1–6](https://github.com/DelicateNorman/contact-limited-thermal-window/blob/3d2630e561a103d4f9a6f4e3916d9a26654cb29d/proof.md), hereafter ZC. They established positive finite bounds on this scale. The new steps are an edge integral, its exact quadratic dependence on inward shifts and an estimate showing that matching the budget does not change its leading value.

## Edge costs

For $a>0$, $c\ge1$ and real $r$ define the squared reflection polynomial profile
$$
 P_c(r)=2a\left(\frac{\sin\sqrt{2a(r-c)}}{\sqrt{2a(r-c)}}\right)^2,\quad
 R_c(r)=\frac{P_c(r)}{1+P_c(r)}.
$$
Use the continuous value at zero argument and hyperbolic sine for negative radicand. Put
$$
 K(v)=2\sqrt{v(1+v)}+2\operatorname{arsinh}\sqrt v,\qquad
 D(t)=\begin{cases}2\sqrt{t(t-1)}-2\operatorname{arcosh}\sqrt t&t>1,\\0&0\le t\le1.\end{cases}
$$
The relevant quantities are
$$
 H_a(c)=\int_0^\infty D(r R_c(r))\,dr
 +\int_0^\infty [K(v)-K(vR_c(-v))]\,dv,
$$
$$
 B_a=\int_0^\infty\frac{\sqrt{u(1+u)}(z\coth z-1)}
 {(1+P_1(-v))(1+v)}\,dv,\quad
 u=vR_1(-v),\quad z=\sqrt{2a(1+v)} .
$$
I will show for each of the two $a$'s that
$$ H_a(1+s)=H_a(1)-2B_a s+s^2\quad (s\ge0). \tag{1} $$
In particular $s=B_a>0$ minimizes this family. At $s=0$ the first integral is zero because $(r-1)P_1(r)\le1$ for $r\ge1$. Its right derivative is zero too. Indeed on $1<r<1+s$ the positive excess of $rR_c$ over one is at most $s$, and for $r\ge c=1+s$ it is at most $s R_c(r)$ by $(r-c)P_c\le1$. Use $D(1+h)=O(h^{3/2})$ and $R_c(r)\le\min(1,1/(r-c))$ for $r>c$. The exterior integral has derivative $-2B_a$ at 1 by $K'(v)=2\sqrt{1+1/v}$ and
$$ \partial_c\log P_c(-v)=
 \frac{\sqrt{2a(c+v)}\coth\sqrt{2a(c+v)}-1}{c+v}. $$
This differentiation is dominated near zero by $O(\sqrt v)$ and at infinity by polynomial times exponential decay in $\sqrt v$, uniformly on compact $c$ intervals.

## A family with common polynomial coefficients

Use $b=\pi(\gamma_L+\gamma_R)$, $b_\lambda=\int t_\lambda$, $F(\lambda)=B_\lambda+\lambda b_\lambda$ in ZC's notation. Write $I=(-1,1)$. Start with their polynomial on the active interval $w>\lambda$, whose affine coordinate is $x_0(y)=m+h y$, $|y|\le1$. In that coordinate write $p_0(y)$ for the degree $n$ polynomial of ZC §5. It has the form
$$
 p_0(\cos\theta)=\sqrt\lambda\,|q_n(e^{i\theta})|
 \frac{\sin\phi}{\sin\theta},\qquad
 \phi=(n+1)\theta-\arg q_n(e^{i\theta}).
$$
Here $|q_n|$ approximates $\sqrt{(1-y^2)/(w(x_0(y))-\lambda)}$ from above to exponentially small relative error. The analytic logarithms give bounded derivatives of the phase correction through every fixed order uniformly for large $n$. Throughout the construction $n^2\lambda$ stays in a fixed compact subinterval of $(0,\infty)$.

For bounded independent shifts $s_\pm\ge0$ let $d$ be affine with
$$ d(-1)=s_-/\alpha_-,\qquad d(1)=-s_+/\alpha_+ . $$
Use the polynomial $p$ defined by
$$ x_s(y)=x_0(y)+\lambda d(y),\qquad
 p(x_s(y))=(1+M\lambda)p_0(y),\qquad T=1/(1+p^2). \tag{2} $$
Here $M$ is fixed sufficiently large for the chosen bounded shift box, **the same for all shifts**. Its purpose is to retain the real-zero comparison in ZC. In fact
$$ w(x_s)-\lambda\ge(1-C\lambda)(w(x_0)-\lambda),\quad |y|\le1 . $$
The difference $w(x_s)-w(x_0)$ is nonnegative at the endpoints and has derivative $O(\lambda)$ in $y$, while $w(x_0)-\lambda\gtrsim 1-|y|$. Hence $(w(x_s)-\lambda)p^2>\lambda$ at the $n+1$ alternating peaks $|\sin\phi|=1$. All $n$ roots are simple and real and ZC §2 realizes (2) with $2b=\int J$, $J=\log(1+1/p^2)$. The positive leading coefficient and degree are preserved.

## Limit of the penalized loss

For any sequence $n^2\lambda\to A$,
$$
 n^4[L(T)+\lambda b-F(\lambda)]\longrightarrow
 \frac A2\sum_{j=\pm} a_j H_{a_j}(1+s_j). \tag{3}
$$
To verify this, the exact contour comparison in ZC (2),(4) and §5 gives, up to an exponentially small error,
$$
 \frac2\lambda [L+\lambda b-F(\lambda)]
 =\int_I D\left(\frac w\lambda(1-T)\right)\,dx
 +\int_{\mathbb R\setminus I}
 \left(\mathbb E I_\xi+\frac{2|w|}\lambda T\right)\,dx .
$$
The parameter $\xi/\lambda$ has the $\mathrm{Beta}(1/2,3/2)$ law obtained by squaring half a semicircle variable. Here $I_\xi$ is ZC's logarithmic comparison. To detail the use of (4), its comparison numerator has $2n+2$ zeros in the doubled rectangle, all real by the peak inequalities above, the intervening polynomial zeros and the two outer points $w=\xi$ for $0<\xi\le\lambda$. The boundary estimate is unchanged since $x_s$ is an affine perturbation of order $\lambda$ and the lower hyperbolic bound ZC (7) still applies in $y$. Outside the rectangle the omitted $J-I_\xi$ is between zero and $J$ with exponentially small integral by the same bound. The last integrand above equals
$$ K(v)-K(v(1-T)),\qquad v=|w|/\lambda . $$
Indeed $I_\xi=\log[(v+\xi/\lambda)/(v(1-T)+\xi/\lambda)]$. The derivative of the average log at $v>0$ is $2(\sqrt{1+1/v}-1)$ by the beta density and a tangent substitution.

Use signed inward physical distance from edge $j$ equal to $\lambda r/\alpha_j$. Then $w/\lambda\to r$ locally, and (2) gives $p^2\to P_{1+s_j}(r)$. In detail the shifted endpoint lies at inward distance $(1+s_j)\lambda/\alpha_j+O(\lambda^2)$, so $n^2(1\mp y)\to a_j(r-1-s_j)$ at the corresponding edge. The sine formula gives the profile since $|q_n(\pm1)|\to\sqrt{2/\alpha_j}$. The Taylor coefficients of $q_n$ decay uniformly exponentially, so the Chebyshev sum divided by $n$ has the same limit with hyperbolic sine outside the shifted interval. Equivalently use the two exponentials following ZC (7). The Jacobian is $\lambda/\alpha_j$.

Here are bounds justifying the integration. On the shifted interval, writing $\rho=1-|y|$, we have $p^2\le C\lambda/\rho$ and
$$ (w(x_s)-\lambda)p^2/\lambda\le1+C\lambda/\rho . $$
The latter follows by the sine envelope, the common inflation and the $O(\lambda)$ change of $w$. Thus for $\rho\ge C_0\lambda$ the interior integrand is $O((\lambda/\rho)^{3/2})$, integrable in the rescaled tails. In the remaining interior strips $w=O(\lambda)$ and the integrand is bounded. Outside $I$ write $|y|=\cosh t$. ZC (7) gives $J\le C\sinh^2 t/(\lambda\sinh^2((n+1)t))$ and $|w(x_s)|\le C(\lambda+t^2)$. Since $I_\xi,T\le J$, after $z=nt$ the exterior integral divided by $\lambda$ is dominated by a constant times $(1+z^2)z^3 e^{3z/n}/\sinh^2 z$ integrated in $z$, uniformly integrable for large $n$. Large exterior distances in the rescaled variable require large $z$. This proves (3), and the same bounds give $O(n^{-4})$ penalized errors throughout the stated compact range of $n^2\lambda$. For $s=0$ the argument also applies with $M=0$.

## Why the cost is quadratic

Fix one shift, varying it along a ray with $x_t=x_0+t\lambda d$ and the other shift zero. Keep $M$ common for a bounded $t$ interval. The transmission in $y$ is independent of $t$ by (2), and $b$ is affine in $t$ by its integral formula. Write $L=\int_I w-\int_{\mathbb R} w(x_t(y)) T(x_t(y)) x_t'(y)\,dy$, using the sign of $w$ outside the window. Its second derivative in $t$, divided by $\lambda^2$, is
$$
 -\int_{\mathbb R} [w''(x_t)d^2 x_t'+2w'(x_t)dd'] T(x_t(y))\,dy
 \longrightarrow -[w'(y)d(y)^2]_{-1}^{1}=\sum_j s_j^2/\alpha_j .
$$
The transmission tends almost everywhere to the interval indicator in $y$. Exponential decay of the weight derivatives gives uniform domination for bounded $t$. Integrate this second derivative twice, or subtract the chord joining the endpoints of any fixed $t$ interval. In (3) the limit along that ray is therefore quadratic with second derivative $A^2\sum s_j^2/\alpha_j$. Taking the varying shift to have unit speed proves (1) with the right derivative already computed. This argument does not differentiate the oscillatory interior integral twice.

## Equal contact budgets

Let $b_{\lambda_0}=2\log n$. By ZC §1, $n^2\lambda_0\to A$. For these trials
$$ b-b_\lambda=O(\lambda\log(1/\lambda)) \tag{4} $$
uniformly on $\lambda\in[\lambda_0/2,2\lambda_0]$. Indeed the contour identity, the interior comparison and the above bounds give
$$ b-b_\lambda=\int_I\frac w\lambda(T-\tanh t_\lambda)\,dx+O(\lambda). $$
On $\rho\ge C_0\lambda$ the quantity $w(1-T)/\lambda$ equals $\sin^2\phi+O(\lambda/\rho)$ by (2), while $w(1-\tanh t_\lambda)/\lambda=1/2+O(\lambda/\rho)$. On the remaining strips both are bounded. The integral of $\cos(2\phi)$ over the full shifted interval is $O(n^{-2})$ by twice integrating against $e^{2i(n+1)\theta}$, since the remaining amplitude has uniformly bounded second derivative and vanishes at $0,\pi$ from the Jacobian. This proves (4).

Continuity as in ZC §6 and (4) give a trial $\lambda_*$ in that interval with $b=2\log n$. Since $b_\lambda$ decreases with slope magnitude at least $c/\lambda$ on any fixed interior subinterval's contribution by the arcosh formula, (4) gives $|\lambda_*-\lambda_0|=O(\lambda_0^2\log(1/\lambda_0))$. By $F'=b_\lambda$ and monotonicity, the tangent error in replacing $F(\lambda_*)-\lambda_* b$ by $F(\lambda_0)-\lambda_0 b=L_\infty(\Gamma_n)$ is at most $|\lambda_*-\lambda_0||b_{\lambda_*}-b_{\lambda_0}|=o(n^{-4})$. Thus (3) is the exact excess limit of these budget-matched trials. Equations (1) and (3) prove the stated bound, strictly below the corresponding limit for the ZC unshifted trials.

The accompanying check uses SciPy quadrature, two integration cutoffs and a derivative comparison. It does not certify the displayed decimals or address arbitrary-chain lower bounds.
