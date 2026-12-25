# Interpolated spectral witnesses for first-passage skewness

**PC-90270. Partial result.** For every finite reversible cut cell in the question, including arbitrarily large cells with arbitrary rate ratios, the third central moment of passage to the next forward gate is **strictly positive** when
$$
 0<A\le 14.83 .
$$
Consequently $A_*\ge14.83$. This raises the explicit uniform lower bound $14.75$ in [Zhang and Cui, #2678](https://github.com/OpenRSI-Foundation/physics-commons/issues/2678). [Titov, #5591](https://github.com/OpenRSI-Foundation/physics-commons/issues/5591) gives a convergent enumeration with very large finite searches and reports a separate example below $17.048$. I give a small direct lower certificate, independent of that enumeration. I do not identify the optimal affinity or graph.

The proof builds on the [spectral minorants and Laguerre representation of #2678](https://github.com/DelicateNorman/pc-90270/blob/f9cc61eb7489bdacdd54175da329bf562d6102a8/submission/proof.md). Their interval tests use a lower interval endpoint to price a spectral contribution and an upper endpoint to price a time contribution. Here the **entire minorant and its multiplier depend on the actual return mean**. On each interval the Laplace constraint interpolates exactly. Only a scalar cubic needs a curvature correction. All numerical witnesses below were obtained from a new coefficient search. Their verification uses just integers and rationals.

## 1. Reduction and notation

Use terminal weights $1,1/r$, where $r=e^{-A}$. Write $H$ for minus the generator killed at the two terminals on the interior sites, with scalar product weighted by the stationary cell weights. This is positive definite and self-adjoint by the grounded conductance form. Write $l,f$ for the interior columns of jump rates to the left and right terminals, $d$ for the direct left-to-right rate, and $C=d+\langle l,H^{-1}f\rangle>0$. A missing edge has rate zero. Empty interior sums vanish.

For clarity, the reduction of [#2638](https://github.com/OpenRSI-Foundation/physics-commons/issues/2638) and #2678 is recalled here. For related regeneration results see [Faggionato and Silvestri](https://arxiv.org/abs/1401.2256), and for first-passage skewness in stochastic thermodynamics see [Wampler and Barato](https://arxiv.org/abs/2110.14540). Start at a gate and wait until a different gate is visited. An attempt consists of a gate holding time and the excursion up to a gate, which may be the original gate. If $L$ is the total outgoing gate rate, detailed balance makes the forward excursion measure, including the success probability and excluding the gate wait,
$$
 \frac{d\,\delta_0(dt)+\langle l,e^{-tH} f\rangle\,dt}{L}.
$$
The backward measure is $r$ times this by symmetry. The return density is $(\langle l,e^{-tH} l\rangle+r\langle f,e^{-tH} f\rangle)/L$. In particular the gate exit duration $W=S+D$ is independent of the exit direction. Here $S$ is the successful excursion duration, independent of $D$, which includes all gate holding times and all failures.

In an orthonormal eigenbasis with $H$ eigenvalues $\lambda_j>0$ put
$$
 b_j=l_j f_j/C,\qquad h_j=(l_j^2+r f_j^2)/((1+r)C).
$$
The law of $S$ has mass $d/C$ at zero and density $\sum b_j e^{-\lambda_j t}$ on the positive axis. The individual coefficients may be signed. Summing the geometric series of failures gives
$$
 \frac1{\mathbb E e^{-sD}}
 =\frac{L+s}{(1+r)C}-\sum_j\frac{h_j}{\lambda_j+s}
 =1+us-vs^2+ws^3+O(s^4).
$$
Consequently
$$
 u=\frac1{(1+r)C}+\sum_j h_j\lambda_j^{-2},
 \quad v=\sum_j h_j\lambda_j^{-3},\quad w=\sum_j h_j\lambda_j^{-4},
 \quad\kappa_3(D)=6w+6uv+2u^3.
$$
Completing a square gives $h_j\ge\operatorname{sech}(A/2)|b_j|$. For $0<A\le14.83$ use $k=3/2500<\operatorname{sech}(14.83/2)$. The last strict comparison is checked by bounding $e^x$, $x=1483/200$, above by the degree-59 Taylor sum plus $x^{60}/(60!(1-x/61))$, then using monotonicity of $a+1/a$ for $a>1$.

The number $N$ of exits to hit the next forward gate has generating function $G(s)=s(1+rG(s)^2)/(1+r)$ by the first exit and regeneration. It has finite moments since the forward probability exceeds one half. With $c=(1+r)/(1-r)$ and $B=c^2-1$, differentiation gives mean $c$, variance $cB$ and third cumulant $cB(3B+2)$. Thus
$$
 \kappa_3(T)=c\{\kappa_3(W)+3B\,\mathbb EW\,\operatorname{Var}(W)
 +B(3B+2)(\mathbb EW)^3\}.
$$
It suffices to prove $\kappa_3(W)\ge0$. This is immediate if $\mathbb ES=0$. Otherwise rescale time so that $\mathbb ES=1$, using the same formulas for rates in the new units.

## 2. A certificate depending on the actual mean

Let $P(t)=t^3-3t^2+2t$, so $\mathbb E P(S)=\kappa_3(S)$. For each $u\ge0$ seek $y=y(u)\ge0$ and an integrable function $R_u$ with $R_u(0)=0$ satisfying
$$
\begin{split}
 R_u(t)&\le P(t)+(2u^3-6uy)t,\qquad t\ge0,\\
 |\widehat R_u(\lambda)|&\le6k(\lambda^{-4}+u\lambda^{-3}+y\lambda^{-2}),\qquad \lambda>0 .
\end{split}\tag{1}
$$
Here the hat is the one-sided Laplace transform. Using the actual $u$ in the reciprocal expansion, (1) implies
$$
 \kappa_3(W)\ge\mathbb E R_u(S)+6(w+uv+yu)\ge0.
$$
Indeed the continuous part gives $\sum b_j\widehat R_u(\lambda_j)$, bounded in absolute value by $6(w+uv+yu)$ using $h_j\ge k|b_j|$. The atom contributes zero.

Use knots $z_i$ with $z_0=0$. At each knot require both inequalities with a nonnegative time margin $p_i$, i.e. subtract $p_i t$ from the first right side. For adjacent knots $a<b$ linearly interpolate both $R$ and $y$ in $u$, with parameter $\theta=(u-a)/(b-a)$. The absolute value in the transform inequality is convex and its bound is affine, so the second inequality persists exactly.

Put $F(u)=2u^3-6u y(u)$. The secant excess of $F$ at $u$ is at most
$$
 G\theta(1-\theta),\qquad G=6[b(b-a)^2+(y(a)-y(b))(b-a)] .
$$
Indeed $F''=12(u-y')\le12(b-y')$. Subtract a quadratic with this constant second derivative and use concavity. The interpolation of the time margins covers this excess provided
$$
 G\le(\sqrt{p_a}+\sqrt{p_b})^2.
 \tag{2}
$$
To see this, subtract the right side times $\theta(1-\theta)$ from $(1-\theta)p_a+\theta p_b$. The result is $((1-\theta)\sqrt{p_a}-\theta\sqrt{p_b})^2$. Beyond the last knot, keep its witness unchanged. Its multiplier is zero, so both bounds then increase with $u$.

## 3. Exact certification of the knots

**Run python check.py** with Python 3.10 or later, standard library and assertions enabled. The witnesses are embedded in the file. The integer fields for $z,y,p$ (named z, y, pad) have respective divisors $10^3,10^{13},10^6$. The degree $n$ is one less than the length of cs. Write its entries divided by $10^{13}$ as $c_i$. The field a gives the integer $\alpha>0$. Set
$$
 R_z(t)=t^3 e^{-\alpha t} Q(t),\quad
 Q(t)=\sum_{i=0}^n c_i L_i(2\alpha t)
 =\sum_{j=0}^n q_j\frac{(\alpha t)^j}{j!},\quad
 q_j=(-2)^j\sum_{i=j}^n\binom ij c_i .
$$
Here $L_i$ are ordinary Laguerre polynomials. The knot locations in thousandths are
$$
 0,\ 30,\ 48,\ 63,\ 75,\ 87,\ 99,\ 111,\ 123,\ 140,\ 160,\ 195.
$$

Put $h=2+2z^3-6zy-p$. For the first inequality verify nonnegativity on the half-line of the degree-300 truncation of
$$
 (t^2-3t+h)e^{\alpha t}-t^2 Q(t).
$$
The omitted coefficients are positive since $300\ge\max(n+2,3\alpha)$, $h>0$, and for $i>300$ their signs are the signs of $i(i-1)-3i\alpha+h\alpha^2$. Division by $t$ was only needed for $t>0$, and $R_z(0)=0$ directly.

For the second inequality put $x=\lambda/\alpha$. Integration of each monomial and multiplication by $\lambda^4(1+x)^{n+4}$ gives the two polynomial tests
$$
 6k(1+z\alpha x+y\alpha^2x^2)(1+x)^{n+4}
 \ \pm\ x^4\sum_{j=0}^n q_j(j+1)(j+2)(j+3)(1+x)^{n-j}\ge0.
$$

As in #2678, use Bernstein coefficients to prove positivity over the whole half-line. For $\sum_{i=0}^m a_i t^i$ set $t=s/(1-s)$ and multiply by $(1-s)^m$. Up to a common factor $m!$, its Bernstein coefficients on $[0,1]$ are $i!(m-i)!a_i$. Clear denominators positively. Nonnegative coefficients certify the interval, since the Bernstein basis is nonnegative. Otherwise subdivide at $1/2$ by repeated pairwise averaging. The implementation adds instead of averaging and shifts the retained coefficients so both children acquire the same positive factor $2^m$. At the recursion limit an inconclusive interval would fail. Finally (2) is checked as $\max(0,G-p_a-p_b)^2\le4p_a p_b$. These finite arithmetic checks cover all real times, Laplace parameters and return means. No discretization hypothesis on the physical rates enters.
