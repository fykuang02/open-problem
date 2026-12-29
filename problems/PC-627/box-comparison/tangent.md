# Summing the response along critical chords

We use [the signed array bound](signed.md) and the same zero-field
cubic model. Let $x$ vary on $[0,1]$, let $a(x)=a_0+xb$ be any
fixed affine segment in log coupling space, and put
$$
 J_i(x)=\exp(a_i(x)),\quad t=\log\beta,\quad
 K_i(x,t)=e^t J_i(x),\quad g(x)=\log\beta_c(J(x)).
$$
The endpoints can have any two prescribed positive coupling ratios.
The graph $g$ is Lipschitz with constant at most $\|b\|_\infty$
by [Levels §1](../levels.md). Let $g_k$ be its piecewise affine
interpolant at the multiples of $2^{-k}$ and $u_k=g_k'$ almost
everywhere. This chord slope equals the interval average of $g'$.
For $d_k=A2^{-k}$ with $A=8(1+\|b\|_\infty)$ define
$$
 D_k=\{(x,t):0\le x\le1,\ d_k\le g(x)-t\le 2d_k\},\quad
 h_{k,i}=K_i(x,t)(b_i+u_k(x)),\quad
 L_k=d_k^{-1/2}\int_{D_k} h_k^\top\Gamma h_k\,dx\,dt .
$$
Use $k\ge k_0$ sufficiently large. We obtain the following estimate
for **every finite set** $S$ of such scales,
$$
 \boxed{\qquad \sum_{k\in S}L_k\le C\log(2+|S|).\qquad}           \tag{1}
$$
The constant can be uniform for bounded $a_0,b$. A bound for
any single scale by a constant follows from energy regularity alone.
Here the $j$th largest such response is $O(\log(2+j)/j)$.
There is no assumption that $g'$ has bounded variation.

For a spatial form write $s,V,R$ as in [Signed](signed.md).
Define $\mathcal R_h=\sup_{U,W}|\sum_{U\times W}R_h|$, with the
supremum taken separately at each coupling. Then (1) holds, with
a new constant, for
$$
 d_k^{-1/2}\int_{D_k}
 \left[
 \frac{\mathcal R_{h_k}^2}{s^2 V}
 +\frac{(\sum_{z,w}|R_{h_k}(z,w)|)^2}{(1+\log s)^{24}s^2 V}
 +\frac{v^2}{V}\left|\sum_i b_i P_i+u_k\right|^2
 \right] dx\,dt,                                                \tag{2}
$$
where $v=\partial_t\log s$ and $P_i=K_i\partial_{K_i}s/(sv)$.
Indeed the last numerator equals $|h_k\cdot\nabla_K\log s|^2$,
and $\sum R_h=h\cdot\nabla_K s$. The full signed sum is included in
$\mathcal R_h$ by absolute convergence. Large $k_0$ ensures $s\ge2$:
each point of the critical graph has a finite free sum above two,
so use continuity of finite sums and compactness.

## 1. Positivity on an approximating strip

Let $p(K)$ be pressure per site and $F(x,t)=p(K(x,t))$.
With $B$ the $3\times2$ matrix with columns $K\odot b$ and $K$,
where $\odot$ denotes coordinatewise multiplication, we have
$$
 F''= B^\top\Gamma B+
 \sum_i K_i G(e_i)\begin{pmatrix} b_i^2&b_i\\ b_i&1\end{pmatrix}
 \succeq B^\top\Gamma B .
$$
By GKS all entries of $\Gamma$ are nonnegative, and all entries
of $F''$ are bounded in modulus by $C F_{tt}$. See
[Information §1](../width-comparison/information.md) for the
pressure formula. By [Regularity (1)](../layer-comparison/regularity.md)
the gradient $\nabla F$ at distance $O(d)$ in log temperature below
the graph differs from its critical value by $O(\sqrt d)$. Here
the critical value denotes the expression in terms of the critical
free pairs. Along the graph this vector is $1/2$-Hölder. Both
assertions use regularity at critical points only, uniformly on
compact positive coupling sets.

The layer $D_k$ lies inside the strip
$d_k/2\le g_k(x)-t\le3d_k$ since $\|g_k-g\|_\infty\le d_k/8$.
The latter strip is strictly subcritical. Put
$$
 M_k(x)=d_k^{-1/2}\int_{d_k/2}^{3d_k}F''(x,g_k(x)-y)\,dy,\quad
 f_k(x)=d_k^{-1/2}\int_{d_k/2}^{3d_k}\nabla F(x,g_k(x)-y)\,dy,\quad
 w_k=(1,u_k).
$$
By integrating $F_{tt}$ and using regularity, $0\preceq M_k\preceq C I$.
The function $f_k$ is continuous and piecewise continuously
differentiable, with $f'_k=M_k w_k$ away from the interpolation
nodes. Hence
$$
 L_k\le T_k:=\int_0^1 w_k\cdot f'_k\,dx,\qquad
 \|f'_k\|_2^2\le C T_k .                                       \tag{3}
$$
Also, for $|x-y|\ge 2^{-k}$,
$$
 |f_k(x)-f_k(y)|\le C\sqrt{d_k}\sqrt{|x-y|} .
$$
Indeed compare to $(5/2)\sqrt{d_k}$ times the critical vectors,
with errors $O(d_k)$ at both points. This controls every coarse
cell average. With $E_j$ the conditional expectation on dyadic cells
of length $2^{-j}$,
$$
 \|E_j f'_k\|_\infty\le C2^{-(k-j)/2}\qquad(0\le j\le k).        \tag{4}
$$

## 2. The scale sum

Let $w=(1,g')$, so $w_k=E_k w$. Decompose $E_k$ into the
orthogonal projections $P_0^*=E_0$ and $P_j^*=E_j-E_{j-1}$
for $1\le j\le k$ (these are unrelated to the response weights).
Let $N=|S|\ge1$ and $m=\lceil 2\log_2(2+N)\rceil$. In (3) the
part of $w_k$ up to $j=k-m$ is absent when $k<m$. Otherwise
its pairing with $f'_k$ costs $C2^{-m/2}$ by (4). Summing over
$S$ costs at most $C$. In the remaining pairings each projection
$P_j^*w$ is used at most $m$ times. Thus, by Cauchy–Schwarz and
orthogonality,
$$
 \sum_{k\in S}T_k
 \le C+
 \left(\sum_{k\in S}\sum_{k-m<j\le k,\ j\ge0}\|P_j^* w\|_2^2\right)^{1/2}
 \left(\sum_{k\in S}\|f'_k\|_2^2\right)^{1/2}
 \le C+C\sqrt{m\sum_{k\in S}T_k}.
$$
This proves (1). The same proof on any interval of length $r\le1$
uses its own subdivisions, $d_k=Ar2^{-k}$ and normalized measure
$dx/r$. Indeed (4) uses only the ratio of strip width to cell size.
The constants are independent of $r$.

## 3. Tangents and limitations

At any fixed path, replacing $u_k$ by $g'$ in $L_k$ still gives
convergence to zero. The replacement in square-root norm costs at
most $C\|u_k-g'\|_2$ by the uniform integrated $F_{tt}$ bound. We
make no claim of (1) for that replacement. If $g$ is $C^{1,\alpha}$
with $\alpha>0$, pair each $\|P_j^*w\|_2\le C2^{-\alpha j}$ with
(4). This gives $L_k\le C2^{-k\min(\alpha,1/2)}$ for $\alpha\ne1/2$
and $L_k\le C(k+1)2^{-k/2}$ at equality. If $g'$ instead has bounded
variation, so does $u_k$ uniformly by averaging. Integration by parts
against $\|f_k\|_\infty\le C\sqrt{d_k}$ gives $L_k\le C2^{-k/2}$.
All these bounds still hold after replacing $u_k$ by $g'$, since
$\|u_k-g'\|_2^2$ costs $O(2^{-2\alpha k})$ for Hölder slopes and
$O(2^{-k})$ for bounded variation by the sum of the cell oscillations.
Neither extra regularity assumption is needed for (1).

For a square of shape coordinates $J=(e^{x_1},e^{x_2},1)$ on $[0,1]^2$,
apply (1) in each coordinate and integrate the other coordinate.
For clarity let
$$
 N_k(x)=d_k^{-1/2}\int_{g(x)-2d_k}^{g(x)-d_k}
          \operatorname{diag}(K)\Gamma\operatorname{diag}(K)\,dt .
$$
This matrix is uniformly bounded and positive semidefinite. Up to
an error tending to zero in $L^1(dx)$ it equals
$$
 (\mathbf1^\top N_k\mathbf1)\,n n^\top,\qquad
 n=(-g_{x_1},-g_{x_2},1+g_{x_1}+g_{x_2}).
$$
Indeed $v_i=e_i+g_{x_i}\mathbf1$, $i=1,2$, have integrated quadratic
cost tending to zero. Decompose $z=(n\cdot z)\mathbf1+
\sum_{i=1}^2(z_i-z_3)v_i$ and apply Cauchy–Schwarz. With the two
coordinate chord slopes in place of the two derivatives, even the
sum over $k\in S$ of the **squared** $L^2$ matrix errors is bounded
by $C\log(2+|S|)$, by the same decomposition. This is absolute
control at the scale $d_k^{1/2}$ for integrated energy. The radial
coefficient may itself tend to zero. The conclusions also hold on
translated compact squares, with constants depending on the square.

The weight $v^2/V$ in (2) matters. A logarithmic change of $\log\chi$
over the path can cost much less than the bound in (1), even more so
when the correlation volume is large. The estimates give no
relative lower bound for the response on a prescribed remote box and
do not rule out the radial discrepancy in
[Rectangles (1)](../mixed-comparison/rectangles.md).

## 4. Finite check

[check_tangent.py](check_tangent.py) uses exact rational arithmetic
to test the gradient identity, projections and window decomposition
on a convex quartic function with a prescribed piecewise linear
graph. It also tests the change of basis used for the matrix defect.
The potential is a test function. No physical measurements or
assumed critical slopes enter the theorems.
