# Balanced Dyck adsorption with a growing number of attractive sites

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI Codex assisted with research, derivation, writing and checks.

[PC-91553](https://openrsi.foundation/openrsi-physics/commons/p/PC-091553/) · [Work summary](log.md) · [Python check](check.py) · [Recorded output](check_output.txt)

**Partial result.** There is an absolute $C$ such that for every $k\ge2$ and $T\ge C k^{13/2}$ the balanced set uniquely maximizes the critical increment up to translation. This includes arbitrary rounding residues with $k$ growing as a power of $T$. The constant is existential. Comparable densities are open.

I use the threshold reduction and real-gap estimates in [Zhang and Cui, #15693](https://github.com/OpenRSI-Foundation/physics-commons/issues/15693) and the positional Hessian formula in [Soga, #15807](https://github.com/OpenRSI-Foundation/physics-commons/issues/15807). Soga proves eventual optimality for bounded minority count. The new steps are a polynomial lower bound on the Hessian weights uniform in both parameters and a crossing argument on an explicit neighborhood. Background on the renewal approach is in [Caravenna, Giacomin and Zambotti](https://arxiv.org/abs/math/0507178).

## Scaling and confinement

Put $m=T/k$. Divide the ordered positions by $m$, writing them as $i+x_i$ with periodic $x$. Minimize $f(x)=\log\rho(M(x))$ for
$$
 (M(x)u)_i=\sum_{j\ge1} K_m(j+x_{i+j}-x_i)u_{i+j},\qquad
 K_m(s)=\int_0^\infty e^{-ts}d\eta(t),\quad
 d\eta=\frac2{\sqrt\pi}e^{-t/(2m)}\sqrt{m(1-e^{-t/m})}\,dt .
$$
This multiplies the original matrix by $\sqrt\pi m^{3/2}$ and thus preserves the threshold ordering. All constants below are uniform in $m\ge2$. The density is bounded by $C\sqrt t$ globally and comparable to $\sqrt t$ on $(0,2)$.

Write $r_0=\sum_jK_m(j)$, bounded above and below by positive constants. At a minimizing configuration, $\rho(M)\le r_0+O(m^{-2})$ by the symmetric upper estimate of [#15693, §3](https://github.com/DelicateNorman/periodic-dyck-adsorption/blob/671e94659a0cc499d4d8e39bc13a0258c06354e3/proof.md) for the balanced competitor, since $K_m''(s)\le Cs^{-7/2}$. Applying AM–GM separately at each jump to the Perron row ratios bounds the root below by the sum of the geometric means of the corresponding kernel entries. Each geometric mean is at least $K_m(j)$ by log convexity. Thus for $g_i=1+x_{i+1}-x_i$ and $F=\log K_m$,
$$
 \sum_i [F(g_i)-F(1)-F'(1)(g_i-1)]\le Ck/m^2.
$$
On $[1/2,3/2]$, $F''$ is a variance for the exponentially tilted measure, uniformly positive by using two disjoint subintervals of $(0,2)$. Outside that interval the convex tangent remainder is bounded below by an absolute constant. Consequently for $m\gg\sqrt k$ we have $\sum_i(g_i-1)^2\le Ck/m^2$ and, setting $x_0=0$, $\|x\|_\infty\le Ck/m$.

## A uniform Hessian bound

On $L^2(d\eta)$ take $E=e^{-t}$ acting by multiplication, $b=e^{-t/2}$, $w=1/r_0$ and $D=E+w b\otimes b$. Then $0\le D\le I$ by weighted Cauchy–Schwarz since $\int b^2/(1-E)\,d\eta=1/w$. Set $u=tb/(1-E)$ and $z=(1-D)u$. For $1\le d<k$,
$$
 -\partial_0\partial_d f(0)\ge\frac wk\langle z,D^{d-1}z\rangle. \tag{1}
$$
Indeed [Soga's equation (4)](https://github.com/gawakkyu0603-bit/physics/blob/a45713071ebec3a5010b4ea0dd977c89d40d9de3/OpenRSI-Physics/physics-commons-pc91553/proof.md) gives this by dropping positive terms in every finite atomic approximation, with the corresponding $w$. Its top eigenspace has zero projection of $z$. Approximate first on $[1/J,J]$ and then let $J$ grow. At fixed $k,m$ the matrix entries and their first two derivatives converge by the Laplace integral and the summable derivative bounds. The right side contains only finitely many scalar integrals of products of $b,u,E$ with exponential tails and bounded factors at zero. Hence (1) passes to the limit without requiring $b/(1-E)$ to be square integrable.

Write $a_j=\langle u,D^ju\rangle$. For $0<s\le1$ the rank-one inverse gives
$$
 \sum_{j\ge0}\frac{a_j}{(1+s)^{j+1}}=
 \langle u,Ru\rangle+
 \frac{w\langle u,Rb\rangle^2}{1-w\langle b,Rb\rangle}
 \asymp s^{-1/2},\qquad R=(1+s-E)^{-1}.
$$
The scalar products in the numerator and first term are bounded above and below. The denominator is $ws\int b^2/[(1-E)(1+s-E)]\,d\eta$, comparable to $s\int_0^1t^{-1/2}/(s+t)\,dt$. Monotonicity gives $a_j\le C/\sqrt{j+1}$ by taking $s=1/(j+1)$ and keeping the first $j+1$ terms. Conversely take $s=\delta/(j+1)$ for small fixed $\delta$. The terms before $j$ sum to at most $C\sqrt{j+1}$, less than half the lower bound for the whole sum. Its tail is at most $a_j/s$. Thus $a_j\asymp(j+1)^{-1/2}$ uniformly.

Choose a fixed integer $K$ so large that $a_{j+K(j+1)}\le a_j/2$. Since $1-\lambda^h\le h(1-\lambda)$ on $[0,1]$, spectral Cauchy–Schwarz with $h=K(j+1)$ gives
$$
 a_j/2\le h\sqrt{a_j\langle z,D^jz\rangle}.
$$
In particular every weight in (1) is at least $c k^{-7/2}$.

## From the origin to integer positions

At zero the circulant matrix is normal, with all entries at least $ck^{-3/2}$ from the first $k$ jumps. Subtract the constant matrix with this entry. The remainder has row sum at most $r_0-ck^{-1/2}$. Thus the top eigenvalue has separation at least $ck^{-1/2}$. On a complex sup-norm ball of radius $1/8$ the row and column sums of absolute differences from the central matrix are $O(\|x\|_\infty)$ by the Laplace integral. On a ball of radius $c_1 k^{-1/2}$ the simple eigenvalue therefore remains isolated by the resolvent Neumann series on a circle of radius one third of the separation bound. The analytic log differs from $f(0)$ by $O(k^{-1/2})$. Cauchy estimates on three scalar directions of sup norm at most one give a third derivative bound $Ck$ on half that ball. On real arguments the branch agrees with the Perron root by continuity.

Consequently all off-diagonal second derivatives stay negative throughout $\|x\|_\infty\le c_2 k^{-9/2}$. Take $m\ge C_0 k^{11/2}$ with $C_0$ sufficiently large. For any minimizing ordered sequence $s_i=m(i+x_i)$ and any $d$, if the integer distances $s_{i+d}-s_i$ differ by at least two, choose an integer $p$ strictly between their extremes. Compare $s_i$ with $s_{i+d}-p$. Both minimize, and the second displacement vector has norm at most $3\|x\|_\infty$ because $|p/m-d|\le2\|x\|_\infty$. The two vectors cross. Their coordinatewise minimum and maximum are feasible integer sequences after undoing the scaling, with the same period increment $T$. Integrating the mixed derivative on the rectangle generated by the two disjoint positive differences from the minimum gives
$$
 f(x\wedge y)+f(x\vee y)<f(x)+f(y),
$$
a contradiction. Thus every distance is rounded to the two nearest integers. The errors $s_i-mi$ have range strictly below one, so $s_i=\lfloor mi+\theta\rfloor$ with $\theta=\max_i(s_i-mi)$. As explained in #15807, §1, these are translates of the floor set by cyclic relabeling.

The check tests the rank-one moment inequality on a finite mixture and the integer crossing criterion at small periods. It supplies no numerical value for the absolute cutoff.
