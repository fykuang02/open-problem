# A dimensionless test for the alternating Lanczos ratios

[Microscopic products](../../advance/lanczos/README.md) · [Amplitude theorem](../../advance/inverse.md) · [Width constraints](../../deeper/parity/README.md) · [Arithmetic check](check.py) · [Enclosures](check_output.txt)

The two cumulative ratios can be tested by a single scale-dependent quantity between zero and one. Its critical value for a two-thirds law is **$3/4$**. We prove a two-sided exponent constraint, an equivalence for regular variation, and sufficient conditions giving an actual amplitude. The test uses all the gaps between nodes, makes no smoothness assumption on individual Lanczos coefficients, and does not use an assumed form of the spin scaling function. The required asymptotic control of the test is still open for the XXX chain.

## 1. Definitions and physical consequences

Take the infinite XXX chain at infinite temperature with $H=\sum_i S_i\cdot S_{i+1}$, $S_i=\sigma_i/2$, and the positive Lanczos coefficients of $[H,\cdot]$ starting at $j=(S_0\times S_1)^z$ normalized by $\|j\|_2=1/\sqrt8$. Define
$$
 w_i=\prod_{k=1}^i\frac{b_{2k-1}^2}{b_{2k}^2},\qquad
 \ell_i=\frac1{w_i b_{2i+1}^2},\qquad
 x_n=\sum_{i<n}\ell_i,\qquad M_n=\sum_{i\le n}w_i,\qquad
 M(x)=\sum_{x_i\le x}w_i .
$$
Here $i$ starts at zero, $w_0=1$, and $x_n\to\infty$. For $x>0$ put
$$
 F(x)=\int_0^x M(u)\,du,\qquad Z(x)=\int_0^x\sqrt{M(u)}\,du,
 \qquad r(x)=\frac{Z(x)^2}{xF(x)}.                              \tag{1}
$$
Thus $0<r\le1$ by Cauchy–Schwarz. Through $x_n$ the two integrals are sums of $\ell_i M_i$ and $\ell_i\sqrt{M_i}$ for $i<n$. Between consecutive nodes interpolate both integrals linearly, then take the ratio. Statements about the limit of $r$ use the **whole** curve.

Write $q_-,q_+$ for the lower and upper limits of $\log M(x)/\log x$, and $r_q=4(q+1)/(q+2)^2$. Then
$$
 \liminf r\ \le\ r_{q_+}\ \le\ r_{q_-}\ \le\ \limsup r .         \tag{2}
$$
In particular the following implications hold for the physical chain.

* If $\liminf r\ge3/4$, then $q_+\le2$. Thus on every sufficiently large interval $[T,2T]$ a fixed positive fraction of times have $V(t)\ge T^{2/3-\epsilon}$ for each fixed $\epsilon>0$. The same power follows for the box width $W(t)$ at those times. Here $V(t)=\|\int_0^t U_s j\,ds\|_2^2$ is the zero-bias transfer derivative. This is a sufficient criterion for raising the width exponent.
* More generally the lower and upper logarithmic growth exponents of the bond resolvent $R_J(1/T)$ lie in the interval with endpoints $\mathcal B(\liminf r)$ and $\mathcal B(\limsup r)$, where $\mathcal B(u)=2u/(1+\sqrt{1-u})^2$. In particular if $W(t)\le t^{\nu+o(1)}$ for $0<\nu\le1$ then $\liminf r\le 8\nu/(2+\nu)^2$. At the earlier cubic width threshold this gives $0.7445777172\ldots$ as an upper bound on the lower limit.
* For any $q>0$, $r(x)\to r_q$ is **equivalent** to $M(cx)/M(x)\to c^q$ for every fixed $c>0$. Consequently $r\to3/4$ fixes the mass exponent and its relative scaling. It still permits a slowly varying prefactor.
* If $\int_1^\infty (3/4-r(x))_+\,dx/x<\infty$, the two ratios $M_{n-1}/x_n^2$ and $M_n/x_n^2$ converge to the same **finite** $A\ge0$. It is positive if $R_J(1/T)/T^{2/3}$ is bounded on even one sequence $T\to\infty$. In particular this is true under $W(t)=O(t^{2/3})$.
* A sufficient condition yielding $0<A<\infty$ with no width assumption is $r(x)=3/4+O((\log x)^{-1-\epsilon})$ for some $\epsilon>0$. Section 4 gives the integral formula and a quantitative convergence estimate.

For clarity, $R_J(1/T)=8\int T^2/(1+T^2\xi^2)\,d\mu_j(\xi)$ with $\mu_j$ the spectral measure of the unnormalized current. By [the exponent identities](../../advance/inverse.md), its exponents are $2/(1+q_+)$ and $2/(1+q_-)$. The physical bounds $1\le q_-\le q_+\le4$ ensure that we use the increasing branch of the map $\beta\mapsto8\beta/(2+\beta)^2$ for $0\le\beta\le2$, whose inverse is $\mathcal B$. The [bond multiplier bounds](../../further/cut.md) bound the maximum of $V$ on $[T,2T]$ from above and its mean from below by constant multiples of $R_J(1/T)$. The [transfer estimate](../../push/area.md) gives $V(t)\le C(1+W(t))$. A bound on $W$ extends to the resolvent by exponential averaging, as in the [earlier proof](../../deeper/bridge.md). These facts give the stated physical implications of (2).

## 2. The exponent comparisons

The logarithmic exponents of $F$ are $1+q_-$ and $1+q_+$ since $(x/2)M(x/2)\le F(x)\le xM(x)$. Fix $q>0$. Use normalized distribution functions on $[0,1]$
$$
 G(v)=F(xv)/F(x),\qquad H(v)=v^{q+1},
$$
with increasing densities $g,h$. Then $\int_0^1\sqrt g=\sqrt{r(x)}$ and $\int_0^1\sqrt h=\sqrt{r_q}$.

If $q>q_-$, take arbitrarily large $x$ at which $F(x)/x^{q+1}$ is a new minimum on $(0,x]$. Such values exist since the ratio tends to infinity at zero and has lower limit zero at infinity. Then $G\ge H$. Concavity gives
$$
 \int_0^1(\sqrt h-\sqrt g)\,dv
 \le \int_0^1\frac{h-g}{2\sqrt g}\,dv\le0 .
$$
The last inequality is integration by parts of $H-G\le0$ against the decreasing weight $1/(2\sqrt g)$, with both endpoint values of $H-G$ zero. For each fixed $x$ this weight is bounded since $M\ge1$.

If $0<q<q_+$, choose arbitrarily large $x$ at a new maximum of $F(x)/x^{q+1}$ on $[1,x]$. Now $G\le H$ on $[1/x,1]$. On this interval compare $\sqrt g-\sqrt h$ to $(g-h)/(2\sqrt h)$. Integration by parts gives an upper bound of $H(1/x)/(2\sqrt{h(1/x)})=O(x^{-1-q/2})$, and the omitted integral of $\sqrt g$ is at most $1/\sqrt x$. Letting $q$ approach the respective exponents proves (2).

## 3. What convergence of the test means

Suppose $r(x)\to r_q$, $q>0$. Put $y=xM(x)/F(x)\ge1$ and denote differentiation in $\log x$ by a dot. Away from nodes,
$$
 \dot r=2\sqrt{ry}-r(1+y).                                     \tag{3}
$$
This holds almost everywhere, and $r$ is locally absolutely continuous. At $r=r_q$ the right side has roots $q+1$ and $1/(q+1)$ in $y$. It is positive for $1\le y<q+1$, negative for $y>q+1$. One must exclude narrow excursions of $y$ before inferring convergence from (3).

Monotonicity of $M$ gives, for $u>0$,
$$
 y(x(1+u))\ge\frac{1+u}{1/y(x)+u},\qquad
 y(x(1-u))\le\frac{1-u}{1/y(x)-u}\quad(0<u<1/y(x)).
                                                                    \tag{4}
$$
The first follows by bounding $F(x(1+u))-F(x)$ above by $ux M(x(1+u))$, the second by bounding $F(x)-F(x(1-u))$ above by $ux M(x)$. Thus any fixed upward deviation from $q+1$ persists at half size on a fixed relative interval to the right, and a downward deviation persists to the left. On either such interval (3) has a fixed sign and is bounded away from zero uniformly for $r$ sufficiently close to $r_q$. For unbounded $y$ use the dominance of $-ry$. This contradicts convergence of $r$. Hence $y\to q+1$.

Integrating $\dot F/F=y$ gives $F(cx)/F(x)\to c^{q+1}$ and $M(cx)/M(x)\to c^q$ by the definition of $y$. Conversely, if $M$ has these ratios, dominated convergence on $[0,1]$ applied to $M(xv)/M(x)\le1$ and its square root gives $r(x)\to r_q$.

For instance the continuous mass curve $M(x)=x^2(2+\sin(\log\log x))$ at large $x$ is increasing there and has index two, although $M(x)/x^2$ has no limit. Sampling it at integers and holding it constant until the next integer gives the same behavior. This example is solely an illustration of the criterion.

## 4. From the shape of the cumulative mass to its prefactor

Put $r_*=3/4$ and define
$$
 D(x)=\log\left(\frac{3F(x)}{x^3}\left(\frac{r(x)}{r_*}\right)^3\right).
$$
A direct completion of the square in (3) gives
$$
 \dot D
 =6\left(\frac{r_*}{r}-1\right)
   -2\left(\sqrt y-\frac{3}{2\sqrt r}\right)^2 .                  \tag{5}
$$
Assume first the one-sided integral condition in Section 1. The identity $\dot r=1-r-(\sqrt{ry}-1)^2\le1$ implies $\liminf r\ge r_*$. Indeed any fixed downward excursion persists on an interval to its right in log length, violating integrability if repeated arbitrarily late. In particular $r$ is bounded below away from zero eventually. Therefore the positive part of (5) is integrable in $\log x$, and $D$ tends to a finite limit or to $-\infty$.

If $D\to-\infty$, then $F(x)/x^3\to0$. By $M(x)\le F(2x)/x$ we have $M(x)/x^2\to0$. In this case $R_J(1/T)/T^{2/3}\to\infty$ by using $x=K T^{2/3}$ with any fixed $K>0$ in the [trial bound](../../advance/lanczos/README.md)
$$
 R_J(1/T)\ge \frac{x}{1+xM(x)/T^2}.
$$

If $D$ has a finite limit, (5) implies integrability of $(r-r_*)_+$ and the square term. Every upward excursion of fixed size persists on an interval to the left by $\dot r\le1$. Thus $r\to r_*$. Section 3 gives $y\to3$. It follows that $M(x)/x^2=yF(x)/x^3\to\exp(D(\infty))$. This proves convergence in both cases and automatically on each side of every node. For any $x_0>0$ the resulting formula is
$$
 A=\frac{3F(x_0)}{x_0^3}\left(\frac{r(x_0)}{r_*}\right)^3
 \exp\left(\int_{x_0}^\infty
 \left[6\left(\frac{r_*}{r(u)}-1\right)
 -2\left(\sqrt{y(u)}-\frac{3}{2\sqrt{r(u)}}\right)^2\right]\frac{du}{u}\right).
                                                                    \tag{6}
$$
The zero case corresponds to exponent $-\infty$. In the positive case, by the [two-sided string theorem](../../advance/inverse.md),
$$
 \lim_{t\to\infty}\frac{V(t)}{t^{2/3}}
 =\frac{1}{4\Gamma(5/3)\Lambda(2A)^{1/3}},\qquad
 \Lambda=-\operatorname{Ai}'(0)/\operatorname{Ai}(0).
$$

**Quantitative condition.** Suppose now that $e(x)=\sup_{x/2\le v\le2x}|r(v)-r_*|$ tends to zero. Then
$$
 |y(x)-3|\le C\sqrt{e(x)},\qquad |\dot D(x)|\le C e(x)            \tag{7}
$$
for large $x$ (the derivative estimate holds almost everywhere). Indeed we already know $y\to3$. The function on the right of (3) has $y$ derivative $-1/4$ at $(r_*,3)$, so that derivative is uniformly negative nearby and the $r$ derivative is bounded. Set $d=|y(x)-3|$. When $d$ is larger than a sufficiently large multiple of $e(x)$, use (4) over an interval of log length at least $c d$, on the appropriate side of $x$, retaining a deviation of size $d/2$. This is possible since the rational bounds in (4) have bounded derivatives near $u=0$, uniformly for $y$ near three. Then $|\dot r|\ge c'd$ with fixed sign there. The total change is at most $2e(x)$, giving $d^2\lesssim e(x)$. The remaining case is immediate. Substitution into (5) proves (7).

Consequently if $\int_1^\infty e(x)\,dx/x<\infty$, then $A$ is positive and finite and
$$
 \left|\log\frac{M(x)}{A x^2}\right|
 \le C\left[\sqrt{e(x)}+\int_x^\infty e(u)\frac{du}{u}\right]     \tag{8}
$$
eventually. This follows from the exact identity $\log(M/x^2)=D+\log(y/3)-3\log(r/r_*)$. In particular an $O((\log x)^{-1-\epsilon})$ error in $r$ gives $O((\log x)^{-\min(\epsilon,(1+\epsilon)/2)})$ in (8).

## 5. What the twelve known coefficients certify

The [check](check.py) uses the [exact squared coefficients](../../further/jacobi_output.txt) through $b_{12}^2$ and bounds each square root by rational bisection on a fixed decimal grid. Throughout $0<x\le x_6$ it gives $r(x)>0.88$ and at $x_6$ it gives $0.88847369<r(x_6)<0.88847370$. On each interval it checks the quadratic inequality for the entire interval including an interior minimum when applicable. The same program verifies $F(x_n)=\tfrac12\operatorname{Tr}J_{2n}^{-2}$ for $1\le n\le6$, a useful independent diagnostic for the accumulated products.

To see this last identity for every $n$, write the even-to-odd block of the finite Jacobi matrix as the upper bidiagonal $B$ with entries $B_{i,i}=b_{2i+1}$ and $B_{i,i+1}=b_{2i+2}$, indices starting at zero. The squared modulus of $(B^{-1})_{ij}$ is $w_i\ell_j$ for $i\le j$ and zero otherwise. Thus $\tfrac12\operatorname{Tr}J_{2n}^{-2}=\|B^{-1}\|_{\rm HS}^2=\sum_{j<n}\ell_jM_j$.

The available length is only $x_6\simeq1.375$. These finite inequalities do not justify a lower bound on $r$ at unbounded depth. Formula (6) determines the coefficient only after an infinite-scale estimate has been obtained.

## 6. Transfer on the intrinsic time scale before convergence of the prefactor

Assume only $r(x)\to3/4$, and put
$$
 T_x=\sqrt{xM(x)},\qquad C_*=\frac{1}{4\Gamma(5/3)\Lambda\,2^{1/3}} .
$$
Then
$$
 \frac{V(T_x t)}{x}\longrightarrow C_*t^{2/3}
 \quad\text{locally uniformly for }t\ge0,\qquad
 \frac{V(T_x)}{T_x^{2/3}}=(C_*+o(1))\left(\frac{M(x)}{x^2}\right)^{-1/3}.       \tag{9}
$$
Thus any slowly varying factor left over from Section 3 appears with a specified power in the observed coefficient.

Indeed $M(xu)/M(x)\to u^2$ for every $u>0$. For each fixed $s>0$, rescale the [Jacobi string energy](../../further/jacobi.md) at spectral parameter $s/T_x$ by length $x$. Then $x/R_J(s/T_x)$ is the minimum energy (in the sense of an infimum)
$$
 \int_0^\infty |g'|^2\,du+s^2\int_{[0,\infty)} |g|^2\,d[M(xu)/M(x)]
$$
at $g(0)=1$. The rescaled measures converge locally to $2u\,du$. The variational argument of the linked proof applies unchanged, using compact trials for the upper bound and uniform convergence on compact sets of a subsequence of bounded-energy near minimizers for the lower bound. The Airy minimum gives $x/R_J(s/T_x)\to\Lambda(2s^2)^{1/3}$.

Set $v_x(t)=V(T_x t)/x$. The spectral multiplier comparison gives
$$
 \sup_{0\le t\le d} v_x(t)\le C R_J(1/(dT_x))/x
$$
for $d>0$, and the cocycle gives $|\sqrt{v_x(t)}-\sqrt{v_x(t')}|\le\sqrt{v_x(|t-t'|)}$. The upper limit of the displayed bound is $O(d^{2/3})$. This gives local compactness along any sequence $x\to\infty$. Also $v_x(t)\le C'(1+t^2)$ for all large $x$ by the bound for $d=1$ and subdivision. Direct integration of the transfer multiplier gives
$$
 s\int_0^\infty e^{-st}v_x(t)\,dt
 =\frac{R_J(s/T_x)}{4x}\longrightarrow\frac{1}{4\Lambda(2s^2)^{1/3}} .
$$
Every locally uniform limit therefore has the Laplace transform of $C_* t^{2/3}$. For uniqueness take $s$ a positive integer and change variables to $e^{-t}$, reducing to uniqueness of a finite signed measure on $[0,1]$ from its polynomial integrals. This proves (9). The jump ratios $M(x)/M(x^-)$ tend to one by comparison with $M((1-\epsilon)x)$ followed by $\epsilon\downarrow0$. Thus for any prescribed large $T$ one may also use the least $x$ with $T_x\ge T$, since then $T/T_x\to1$.
