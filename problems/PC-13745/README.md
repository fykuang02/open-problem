# PC-13745. Fixed ring modes of the repulsive gas through the sound and curvature time scales

**Partial result.** I take a single homogeneous filled interval, including its Galilean boosts, at zero entropy. The observable is the connected density smeared on the scale of the ring. The result includes a positive spectral remainder estimate and the resolution of each sound harmonic on a second, longer time scale. It does not treat an inhomogeneous background, a split sea, or pointwise microscopic oscillations.

Use $H=-\sum\partial_j^2+2c\sum_{i<j}\delta(x_i-x_j)$ with $c>0$ fixed, $N/L=D>0$ fixed, on a circle of length $L$. Put $q_m=2\pi m/L$ and $R_m=\sum_j e^{iq_m x_j}$. In the ground state define
$$
 B_m(t)=\langle R_{-m}(t)R_m(0)\rangle_c .
$$
For a positive fixed integer $m$, the result is
$$
 B_m(t)=Z_*^2\sum_{l=0}^{m-1}
 \exp\left[-it\left(v_*q_m+
 \frac{(2\pi)^2}{2L^2}\,v'_p\,m(m-2l-1)\right)\right]+o(1),
 \qquad |t|\le C L^2. \tag{1}
$$
Negative indices follow by reflection and the zero mode is absent. For a quantized boost $u_L=4\pi d/L$, $d\in\mathbb Z$, multiply by $e^{-iu_L q_m t}$. The Euler limit at $t=L\tau$ for smooth periodic test functions $f,g$ and $u_L\to u$ reads
$$
 \left\langle\sum_j f(x_j(t)/L)\sum_j g(x_j(0)/L)\right\rangle_c
 \longrightarrow Z_*^2\sum_{m\ne0}|m| f_{-m}g_m
 e^{-2\pi i \tau(v_*|m|+um)} . \tag{2}
$$
Here $f(y)=\sum f_m e^{2\pi imy}$ and time dependence means Heisenberg evolution of the density observable. This gives the two chiral sound covariances with Luttinger parameter $Z_*^2$. At $t=L^2\tau$ after removing the exact sound and boost phases, (1) is a finite interference sum instead. No thermodynamic form-factor series is exchanged with a long-time limit.

## Inputs and conventions

I use the finite twisted-overlap determinant of [Kozlowski and Terras, Eqs. (4.10)–(4.12) and Appendix A](https://arxiv.org/pdf/1101.0844#page=12), the relation to the density as in [Kitanine et al., Appendix B](https://arxiv.org/pdf/1206.2630#page=29), and the repulsive Bethe basis (see [Emsiz and the reference there to Dorlas](https://arxiv.org/abs/1009.4487)). Compare [critical form factors](https://arxiv.org/abs/1110.0803), [thermodynamic particle-hole analysis](https://arxiv.org/abs/1712.06581) and [quantum generalized hydrodynamics](https://arxiv.org/abs/1910.00570). My point here is to control the remainder by positivity for fixed harmonics, including after the linear phases have separated from their curvature corrections.

Write $\theta(x)=2\arctan(x/c)$, $K=\theta'$, and $\mathcal K$ for integration against $K(x-y)/(2\pi)$ on $[-Q,Q]$. Define
$$
 (1-\mathcal K) Z=1,\qquad (1-\mathcal K) F=2x,\qquad
 \int_{-Q}^Q Z(x)\,dx=2\pi D,\qquad p(x)=\int_0^x Z(y)\,dy .
$$
Use $Z_*=Z(Q)$, $v_*=F(Q)/Z_*$ and $v'_p=[(F/Z)'/Z]_{x=Q}$. The kernel is a strict contraction in sup norm at finite $Q$. The density condition has a unique solution by positivity, continuity and monotone interval enlargement. Differentiation and integration by parts give
$$
 (1-\mathcal K) F'=2-\frac{F(Q)}{2\pi}(K(x-Q)+K(x+Q)).
$$
Pair with $Z$ and use parity to get $v_*Z_*^2=2\pi D$.

## 1. Bethe energies to the second order

For increasing distinct quantum numbers $I_j$ on the integer or half-integer grid the equations are
$$
 L\lambda_j+\sum_k\theta(\lambda_j-\lambda_k)=2\pi I_j.
$$
The ground numbers are $I_j=j-(N+1)/2$. The Jacobian $G$ is $L$ times the identity plus a positive-weight graph Laplacian. Its inverse is positive with row and column sums $1/L$. These facts follow by the minimum principle. The equations are strictly convex gradient equations and can also be solved along paths of nonordered real numbers, including crossings.

Move one ground number $I_{N-l}$ to $I_{N-l}+m$ for $0\le l<m$, keeping its label along the path. Only at the endpoint reorder the roots. The sum of absolute changes of all roots is at most $2\pi m/L$ by positivity. Every unchanged label moves by $O(L^{-2})$ by its equation. At any point of the path, the energy derivative with respect to the moving number $I$ is $(2\pi/L)V_j$ with $V=G^{-1}(2L\lambda)$. Uniformly over this bounded move,
$$
 \lambda_j=p^{-1}(2\pi I_j/L)+O(L^{-2}),\qquad
 V_j=(F/Z)(\lambda_j)+O(L^{-2}). \tag{3}
$$
To verify, continue the integral definitions a short way outside the sea by the same kernels. The continuum equation $p(x)=x+\int\theta(x-y)Z(y)\,dy/(2\pi)$ follows by differentiation and oddness. Substituting the indicated mesh into the discrete equation divided by $L$ makes a midpoint quadrature error $O(L^{-2})$ in the $p$ variable. One changed node contributes only $O(L^{-2})$ since its displacement is $O(1/L)$ and the weight is $1/L$. The averaged Jacobian divided by $L$ has inverse of sup norm one. The same quadrature in the equation for $V$ gives the second estimate because $(1+\mathcal K Z)F/Z-\mathcal K F=2x$. To see that the splitting is genuine, replace $\mathcal K$ by $a\mathcal K$ at fixed $Q$ for $0\le a\le1$ and denote the corresponding ratio by $V_a=F_a/Z_a$. Then
$$
 Z_a(x)V_a'(x)=2+a\int_{-Q}^Q K'(x-y) Z_a(y)(V_a(y)-V_a(x))\,dy/(2\pi).
$$
The functions depend continuously on $a$ in $C^1$ by uniform contraction and differentiation. At the first loss of strict positivity of $V_a'$ the integral would be nonnegative everywhere, a contradiction. Hence $v'_p>0$ and the different $l$ give distinct energies for large $L$. Integrating the linear Taylor expansion of the velocity in $p$ from $\pi D-2\pi(l+1/2)/L$ through a displacement $q_m$ now gives precisely the energy in (1), up to $O(L^{-3})$.

## 2. Uniform lower gap needed for the summation

For completeness there is a simple bound $\Delta E\ge c_0/L$ for every excited level, with $c_0>0$ depending only on $D,c$. Write the change in the ordered numbers as a nondecreasing integer vector $d$, and interpolate linearly. Let $w=G^{-1}d$. Then
$$
 w_{j+1}-w_j\ge\frac{d_{j+1}-d_j}{L+2N/c}.
$$
Indeed the heat flow of the graph Laplacian with negative sign preserves nondecreasing vectors: at equality of consecutive components the derivative of the difference is nonnegative, since the weights decrease with rapidity distance on either side. The resolvent integral gives monotonicity of $w$. Subtract the two equations for $Gw$ using the upper row's weights on $w_{j+1}-w_j$. The remaining sum is $\sum_k(K_{j+1,k}-K_{j,k})(w_j-w_k)\le0$, giving the bound. The rapidity spacings are at least $2\pi/(L+2N/c)$ by the Bethe equations. Thus if $d$ jumps at $i$, the centered dot product of $\lambda$ with $w$ is at least
$$
 \frac{2\pi}{N(L+2N/c)^2}\sum_{j\le i<k}(k-j)
 =\frac{\pi i(N-i)}{(L+2N/c)^2}.
$$
This uses the pair-difference identity for a centered dot product. The means have nonnegative product since the mean rapidity starts at zero and moves proportionally to the mean shift. Integrate the energy derivative $4\pi\lambda\cdot w$. If $d$ is a nonzero constant the boost energy is $N(2\pi d/L)^2$. This proves the claim for all sufficiently large $L$.

## 3. One particle and one hole carry a unit of dressed weight

Let $h=N-l$ denote the removed label, and call the added number $I_h+m$ the particle. For each of these $m$ excited states $e$ I claim
$$
 |\langle e|R_m|0\rangle|^2\longrightarrow Z_*^2. \tag{4}
$$
The following details address the order of twist differentiation and the edge limit. Use a twist $\alpha$ in units of one Bethe integer. Every root shifts by $b=2\pi\alpha/L$, so the twisted wave function is obtained by multiplication by $\exp(i b\sum_j x_j)$. Write $T_e(\alpha)$ for the squared normalized overlap of this twisted state with the untwisted ground state and $T_0$ for a twisted ground state instead. Analytically continue the product, conjugating Taylor coefficients of the second factor, not the complex argument. The quadratic Taylor coefficient of $T_e$ is $|\langle e|R_m|0\rangle|^2/m^2$ by the Fourier coefficients of $2\pi x/L$ and momentum conservation.

Here is a small-circle comparison from the **finite** determinant. On $|\alpha|=r$ with $r>0$ small and fixed let $g_i=\lambda_i+b$. The excited roots there are $\mu_i=g_i+O(L^{-2})$ at the common labels $i\ne h$ and
$$
 \mu_p=g_h+\frac{2\pi m}{L Z_*}+O(L^{-2})
$$
for the new particle by (3). Write the overlap product as $\widehat D\,\widehat G$ in the cited Eqs. (4.10)–(4.12). On that circle
$$
 \frac{\widehat D_e}{\widehat D_0}
 =\left(\frac{\alpha Z_*}{m}\right)^2(1+O(r)+o_r(1)),
 \qquad
 \frac{\widehat G_e}{\widehat G_0}=1+o_r(1). \tag{5}
$$
Here $o_r(1)$ goes to zero at fixed radius, and the $O(r)$ constant is independent of small $r$.

**Discrete part.** To make the cancellation explicit, the expression before squaring is, up to a sign,
$$
 \prod_i\frac{\sin(\pi\widehat F(\lambda_i))}
 {\pi L\sqrt{\xi_0'(\lambda_i)\xi_\alpha'(\mu_i)}}
 \det_{ij}\frac1{\lambda_i-\mu_j}.
$$
Use the particle for column $h$. The counting functions have derivative $(1+\sum_j K(x-\mu_j)/L)/(2\pi)$ for the appropriate roots, and $\widehat F=L(\xi_0-\xi_\alpha)$ with the twist included. The changes of excited versus ground counting derivatives at the common labels are $O(L^{-2})$ and at the particle $O(L^{-1})$, hence their product ratio tends to one. At a common label the shift is exactly $L(\mu_i-\lambda_i)$ times the averaged twisted counting derivative on the segment. Dividing the sine by its diagonal Cauchy denominator thus leaves the averaged derivative times a sinc. The derivative ratios cost $1+O(L^{-2})$ each. Sinc ratios have log bounded by $C(r+1/L)/L$ each, since the shifts differ by $O(L^{-1})$ and have size $O(r+1/L)$. At the hole the two sines have ratio $1+o_r(1)$ since their shifts differ by $O(L^{-1})$ and the ground shift is $\alpha Z_*+O(1/L)$.

For common pairs $i<j$ the off-diagonal Cauchy factor is
$$
 \frac{(\lambda_i-\lambda_j)(\mu_i-\mu_j)}
 {(\lambda_i-\mu_j)(\mu_i-\lambda_j)} .
$$
It differs from one by the product of the two displacements divided, up to sign, by the denominator. On changing $g$ to $\mu$ its log changes by at most $C(r+1/L)/(L|i-j|^2)$ by the mesh spacing. Summing gives $O(r)+o(1)$. For pairs with the hole compare the products of
$(\mu_i-\mu_p)/(\lambda_i-\mu_p)$ with $(g_i-g_h)/(\lambda_i-g_h)$. At $d=|i-h|>2m$ each log difference costs $C_m(r/d^2+1/(Ld))$ by subtraction. The bounded number of other factors cost $O_m(r)+O_m(1/L)$ since the particle is outside the sea. Finally $(\mu_i-\lambda_h)$ versus $(g_i-\lambda_h)$ costs a total $O(\log L/L)$. The diagonal at the hole therefore leaves the factor $b/(\mu_p-\lambda_h)$, proving the first part of (5) after squaring.

**Smooth part and division.** For clarity the contour argument used for the second comparison is as follows. On a fixed narrow contour around the sea and its interior $\widehat F=\alpha Z+O_r(L^{-1})$ uniformly by summing the smooth phase differences, using the common shifts $b$ and the one moved root. Choose the strip so $Z$ has no zeros there, the shifted kernel poles stay outside and the contour diameter in the imaginary direction is less than $c$. At fixed small radius the denominators $1-e^{-2\pi i\widehat F}$ in (A.7)–(A.8) are bounded away from zero there for large $L$. Take the auxiliary real parameters in the sea. The finite products over roots in the contour kernels and the auxiliary prefactors have the same uniform limit for both states. Indeed their logs are sums of differences of smooth functions, with bounded first and second derivatives at the roots, and the total absolute root change between the states is $O(1/L)$. The double product (A.6) has a log that is a sum of mixed differences in the two displacements relative to the untwisted roots. Their absolute sum is bounded by a constant times the square of the sum of the absolute displacements. Changing one set of displacements by total $O(1/L)$ changes that log by $O_r(1/L)$. The Gaudin denominators converge by quadrature to the same nonzero determinants of $1-\mathcal K$. Uniform convergence of the kernels implies convergence of contour determinants by the absolutely dominated determinant series (Hadamard bound). For complex twists use the connected annulus $r/2<|\alpha|<2r$. The denominator bounds hold throughout this annulus for large $L$, so the identity theorem continues the determinant from its real interval without crossing the center. Together these estimates give $\widehat G_e-\widehat G_0=o_r(1)$.

To justify division, for the ground overlap $\widehat D_0$ is analytic and nonzero throughout a sufficiently small fixed disk by the diagonal cancellations, mesh separation and nonvanishing counting derivatives just used. Thus $\widehat G_0=T_0/\widehat D_0$ is analytic there and equals one at zero. It is bounded uniformly on a fixed outer small circle by the same contour estimates independently of $L$. By Cauchy's estimate it is bounded away from zero on a smaller fixed disk. This proves (5) and also excludes zeros of $T_0$ in that disk. No nonvanishing claim is needed about $\widehat D_e$ inside the circle.

Now the quadratic Taylor coefficient of $T_e/T_0$ is that of $T_e$, since $T_e$ has a double zero and $T_0(0)=1$. Cauchy's formula applied to (5), taking $L\to\infty$ and **then** $r\downarrow0$, proves (4).

**A quantitative version.** For a fixed mode the error in (4) is in fact $O_m(L^{-1})$. Here are details that avoid shrinking the twist radius. Fix the small circle on which $\widehat G_0$ is separated from zero. The difference estimate for the smooth factors above is $O_r(L^{-1})$ there. For the determinant differences replace columns successively in each term of the series. This costs at most the order of the term times the Hadamard majorant times $O_r(L^{-1})$, still summable. For the finite Gaudin determinants use the discrete series with measure of mass $1/L$ at each label, aligning the particle with the hole. Corresponding entries of the kernels including their derivative weights then differ by $O(L^{-1})$ uniformly. This establishes the rate also for both denominators.

Write the discrete ratio as $(B U)^2$ on the circle, where
$$
 B=\frac{b\sin(\pi\widehat F_e(\lambda_h))}
 {(\mu_p-\lambda_h)\sin(\pi\widehat F_0(\lambda_h))}
$$
and $U$ collects the counting derivatives, the common sinc factors and the off-diagonal ratios. Both are analytic throughout the disk after removing the indicated diagonal singularities, taking continuous square roots from positive counting derivatives. Orient the products to be positive at zero for the common factors. The estimates above bound both on the fixed circle, hence also their first two Taylor coefficients. At zero the common displacements are $O_m(L^{-2})$ and the particle displacement is $O_m(L^{-1})$. The two off-diagonal factors for a pair with the hole must now be estimated **together**. Their ratio to the ground value is
$$
 \frac{(\lambda_i-\lambda_h)(\mu_i-\mu_p)}
 {(\lambda_i-\mu_p)(\mu_i-\lambda_h)} .
$$
Its difference from one is $O_m(1/(Ld^2))$ for $d>2m$, and $O_m(1/L)$ otherwise, by the product of the two displacements. The common pairs contribute $O_m(1/L)$ in total by the preceding estimates at $r=0$. Thus $U(0)=1+O_m(1/L)$. Further $B(0)=O_m(1/L)$ and $B'(0)=Z_*/m+O_m(1/L)$ by the particle spacing and the twist derivative of the shift at the hole, $1+L^{-1}\sum_i K(\lambda_h-\mu_i)=Z_*+O_m(1/L)$ (up to a common sign convention in both shifts). Hence the quadratic coefficient of $(BU)^2$ is $Z_*^2/m^2+O_m(1/L)$. On the fixed circle the full ratio differs from this analytic discrete ratio by $O_m(1/L)$, so its quadratic coefficient has the same estimate.

## 4. No hidden contribution at this scale

The exact positive first moment of the density spectrum at $q_m$ is $Nq_m^2$. This follows from half the double commutator by reflection, with the interaction commuting with multiplication and the kinetic term evaluated by the quadratic form. The $m$ states in (4) contribute
$$
 m Z_*^2 v_* q_m+o(1/L)=Nq_m^2+o(1/L).
$$
The omitted first moment is therefore $o(1/L)$. Section 2 bounds its total weight by $o(1)$, uniformly controlling its time transform at **all** real times. This proves (1) since the retained frequency errors are $O(L^{-3})$. More precisely, with the quantitative estimate in Section 3 the missing first moment is $O_m(L^{-2})$, its mass is $O_m(L^{-1})$, and the total error in (1) is $O_{m,C}(L^{-1})$. The same gap argument gives $|B_m(t)|\le C m^2$ uniformly for all nonzero integers, allowing smooth smearing in (2). Orthogonality between Fourier indices follows from translation. Boosting the ground state transports every frequency by $u_L q_m$ exactly.

## Check

Run `python -IB check.py` with NumPy and SciPy. It checks $v_* Z_*^2$, the finite-ring energies including their signed curvature splitting, and the scale of the residuals. The determinant limit and the missing-weight estimate are analytic parts of the argument.
