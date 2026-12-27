# Monotonicity of every normalized Fourier mode

Use [Domination](domination.md) with roots $0,x$, $x\ne0$. Write $F(k)=\sum_y G(y)e^{ik\cdot y}$, $p=G/s$ and $\widehat p=F/s$. Let $\partial_x$ mean the simultaneous derivative on all translated bonds of displacement $x$ (one orientation), in particular $\partial_{e_i}=\partial_{K_i}$. We only need derivatives in the nearest-neighbour directions. For every nonzero displacement, the formulas below for the covariance sums also hold without adding a new coupling.

For nearest-neighbour directions at every subcritical point we obtain
$$
 \boxed{\qquad
 \partial_{K_i}\frac{s}{F(k)}
 \ \ge\ s(1-\cos k_i).
 \qquad}                                                       \tag{1}
$$
In particular $F(k)/s$ decreases under increasing couplings, strictly if an increased coordinate has $k_i\ne0$ modulo $2\pi$. For the weighted second moment $V=\sum_y p(y)yy^\top$, (1) gives $\partial_{K_i} V\succeq s\, e_i e_i^\top$.

## 1. The sine term

For tests on the joint law $D$ of the two sinks, use midpoint coordinates $u-x/2$ and write
$$
 c(u)=\cos(k\cdot(u-x/2)),\qquad d(u)=\sin(k\cdot(u-x/2)),\qquad
 \theta=k\cdot x/2 .
$$
The full signed-field inequality before the centering in [Domination §1](domination.md) gives for any bounded real $f$,
$$
 A(x) f^\top D f\le
   \left(\sum_u p(u)f(u)\right)
   \left(\sum_u p(u-x)f(u)\right).
$$
Both sides pass to infinite volume by absolute summability. The two factors for $d$ have opposite signs, so $d^\top D d\le -\widehat p(k)^2\sin^2\theta/A(x)$. For $c$, the centered bound $D\preceq(p\otimes r+r\otimes p)/2$ from [Domination (3)](domination.md) gives
$$
 c^\top D c\le\widehat p(k)\cos\theta\sum_u r(u)c(u)
                 \le\widehat p(k)|\cos\theta|.
$$
Adding,
$$
 \widehat p(k)-\widehat P_x(k)\ \ge\
 \widehat p(k)(1-|\cos\theta|)
       +\frac{\widehat p(k)^2\sin^2\theta}{A(x)} .               \tag{2}
$$
This uses the random ordering of the sinks. It gives an upper bound on the signed transform, with no absolute value on $\widehat P_x$.

## 2. Differentiating

The Fourier transform $F$ is strictly positive. Indeed in a large cube condition on the spins of one parity and all exterior spins. The remaining spins are conditionally independent and each has conditional variance at least $\operatorname{sech}^2(2\sum_i K_i)$. Apply the variance decomposition to a plane wave, summing its real and imaginary parts, then divide by the cube volume. The limit is $F(k)$ by summability and is at least half this constant.

By [Kernel (1)–(2)](../signed-drift/kernel.md) the directional derivatives for $x=e_i$ are $\partial_x s=2s^2 A(x)$ and $\partial_x F(k)=2s^2 A(x)\widehat P_x(k)$. Thus
$$
 \partial_x(s/F)=\frac{2s A(x)}{\widehat p(k)^2}
                   [\widehat p(k)-\widehat P_x(k)] .
$$
Keeping the last term in (2) proves (1). The moment assertion follows by setting $k=\epsilon v$, dividing by $\epsilon^2/2$ and letting $\epsilon\to0$. All second moments and their derivatives converge locally uniformly. The switching majorant for the derivative is a sum of convolutions of exponentially decaying rows at a slightly larger subcritical coupling, by [Planes](../fixed-ratios/planes.md).

Along a fixed thermal ray, the law with masses $G_\beta(y)/s$ decreases in the sense that its integral against **each** positive-definite test decreases. Indeed for any such bounded real test $f$, the convolution $G*f$ is positive definite and hence maximal at zero. One can check this by testing a finite sum of plane waves and then using the positive spectral measure of $f$, or by applying the positive semidefinite trace inequality to finite cubes and taking overlap fractions. Now apply [Domination (4)](domination.md) with coefficient one and the derivative formulas. For example the central plane fraction $\sum_{y_i=0}G_\beta(y)/s$ is nonincreasing.

## 3. What the sign gives after retuning

At level $s$, let $J_i(t)$ follow a smooth path and $K_i(t)=b_{J(t)}(s)J_i(t)$. Then $\sum_i A(e_i)\dot K_i=0$. If $h_i=\dot J_i/J_i$ and $\lambda_i=J_i A(e_i)/\mathcal A$, for any fixed frequency we have
$$
 \left.\frac d{dt}\widehat p(k)\right|_s
   =2 b_{J(t)}(s)s\mathcal A
            \operatorname{Cov}_{i\sim\lambda}(h_i,\widehat P_{e_i}(k)).
$$
This follows by solving $\dot b/b=-\sum_i\lambda_i h_i$. Set $a_i(k)=\widehat p(k)-\widehat P_{e_i}(k)\ge0$. Taking absolute values gives the transport bound
$$
 \left|\left.\frac d{dt}\widehat p(k)\right|_s\right|
 \le b_{J(t)}(s)\operatorname{osc}(h)
              \big(-\partial_\beta\widehat p(k)\big).
$$
Here $\partial_\beta$ is taken at the fixed instantaneous shape. The right side has integral at most $\beta_c\operatorname{osc}(h)$ in $d\beta$ at that shape, since $\widehat p$ runs from one to a nonnegative limit. In particular for each $M$ the integral of the left side against the **unnormalized** weight $f_M(\chi)\,d\beta$ has the same bound. Dividing by the shrinking width need not preserve this control. Nonnegative deficits for every direction still permit either sign of their covariance with a prescribed change of coupling ratio.
