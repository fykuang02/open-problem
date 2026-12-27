# A uniform bound for every pair of roots

Consider the zero-field ferromagnet on $\mathbb Z^3$ with spins $\pm1$ and one log-weight term $\beta J_i\sigma_z\sigma_{z+e_i}$ per undirected bond, $J_i>0$. Fix $0<\beta<\beta_c(J)$ and write $G(z)=\langle\sigma_0\sigma_z\rangle$, $s=\sum_z G(z)$. For distinct roots $a,b$ let $x=b-a$. Use the experiment in [Folding](../signed-drift/folding.md) and [Kernel](../signed-drift/kernel.md). Independently at each root $c$ choose a sink $u$ with law $G(u-c)/s$ and a current with sources $c,u$. Let $A(x)$ be the probability that the roots are disconnected in the sum of the two currents. Given disconnection, put the sinks in uniformly random order. The second sink minus the first has law $P_x$ on nonzero displacements.

We prove
$$
 \boxed{\qquad 1\le \sum_{w\ne0}\frac{P_x(w)}{A(w)}\le C_J
       \quad\text{for every }x\ne0,\quad 1<s<\infty .\qquad}       \tag{1}
$$
The constant is independent of the distance between the roots and of the susceptibility. The main step is to retain a full unconditioned correlation row in a bound for the joint law **after** conditioning on disconnection. This avoids any cost proportional to $1/A(x)$.

## 1. A finite-graph inequality for the conditional sink law

First use a finite connected graph of positive couplings in zero field. Allow any distinct roots $a,b$. Put $G(c,u)=\langle\sigma_c\sigma_u\rangle$, $s_c=\sum_u G(c,u)$ and take $p(u)=G(a,u)/s_a$. Let
$$
 R_{uv}=\operatorname{Cov}(\sigma_a\sigma_b,\sigma_u\sigma_v),
 \quad H=\sum_{u,v}R_{uv},\quad D=R/H,\quad q=D\mathbf1 .
$$
Here $H>0$ by GKS and $R_{ab}=1-G(a,b)^2>0$. The diagonal of $D$ is zero. In the experiment with root-specific denominators $s_a,s_b$, $D$ is the joint conditional law in random order and $q$ is its common marginal.

Indeed, writing $E$ for disconnection and $\Pr^{au,bv}$ for the two current laws at the indicated sources, switching gives
$$
 R_{uv}=G(a,u)G(b,v)\Pr^{au,bv}(E)
       +G(a,v)G(b,u)\Pr^{av,bu}(E).
$$
As in [Currents §4](../fixed-ratios/current.md), subtracting the product of the two pair means retains the disconnected sector of the four-source and sourceless sum. Each root must then pair with one sink. Switching the pair at the second root gives the two terms, including paths of length zero when a sink coincides with a root. Consequently $H=2s_a s_b\Pr(E)$.

For any real vector $c$ set $Y=\sum_u c_u\sigma_u$. By [Ding, Song and Sun, Corollary 1.3, Eq. (1.4)](https://arxiv.org/pdf/2107.09243#page=2), the covariance of $\sigma_a,\sigma_b$ under the tilt $\exp(tY)$ has a maximum at $t=0$. Spin-flip symmetry and the second derivative give
$$
 c^\top R c\le 2\langle\sigma_a Y\rangle\langle\sigma_b Y\rangle .
$$
In particular $c^\top D c\le0$ whenever $p^\top c=0$. Apply this to $c-(p^\top c)\mathbf1$ for unrestricted $c$. Using $D\mathbf1=q$ and $\mathbf1^\top D\mathbf1=1$ gives
$$
 \boxed{\quad F=q\otimes p+p\otimes q-p\otimes p-D\succeq0.\quad} \tag{2}
$$
Here $(p\otimes q)_{uv}=p(u)q(v)$. The centering uses only the row at the first root, so no transitivity assumption enters (2).

Define $r=2q-p$. Since $F_{uu}=p(u)r(u)$ and $p(u)>0$, $r$ is a probability vector. Set $C=(p\otimes r+r\otimes p)/2$, so $D=C-F$. By positivity of $F$,
$$
 |F_{uv}|\le\sqrt{p(u)r(u)p(v)r(v)}\le C_{uv}.
$$
We have obtained both an entrywise upper bound and a quadratic-form upper bound
$$
 \boxed{\quad D_{uv}\le p(u)r(v)+r(u)p(v),\qquad D\preceq C.\quad} \tag{3}
$$
Either root can supply $p$, with the corresponding choice of $r$.

## 2. Spatial and Fourier tests

Pass through a free exhaustion at fixed subcritical couplings and fixed roots. Extend the finite laws by zero. By switching, each $R_{uv}$ is bounded by
$$
 G(u-a)G(v-b)+G(v-a)G(u-b),
$$
a summable infinite-volume majorant by Griffiths monotonicity. Local convergence and dominated convergence therefore give $\ell^1$ convergence of $R,D,q,p,r$, with $H\to2s^2 A(x)>0$ by the current limit in [Currents §4](../fixed-ratios/current.md). This passage also proves (2) for bounded test vectors by absolute summability. In the limit $p(u)=G(u-a)/s$.

For any even bounded $f\ge0$ on the lattice, (3) gives
$$
 \sum_w P_x(w)f(w)
 \le 2\sum_v r(v)\sum_u p(u)f(v-u)
 \le \frac{2}{s}\sup_z\sum_y G(y)f(z-y).                         \tag{4}
$$
For a bounded real positive-definite $f$, the same bound holds with both factors of two replaced by **one**, even if $f$ takes both signs. Indeed $\sum_{u,v}F_{uv} f(v-u)\ge0$ by taking the trace of a product of two positive semidefinite matrices on finite subsets and passing to the limit. Thus the expectation under $D$ is bounded by that under $C$.

For example take $f(w)=\cos(k\cdot w)$, with $\widehat g(k)=\sum_w g(w)e^{ik\cdot w}$. Since $G$ is a summable covariance kernel, $\widehat G(k)\ge0$ by testing plane waves in growing cubes and dividing by volume. The inner convolution with $G$ is $\widehat G(k)\cos(k\cdot z)$. Hence
$$
 \boxed{\qquad \widehat P_x(k)\le\widehat G(k)/s
           \qquad(k\in[-\pi,\pi]^3).\qquad}                    \tag{5}
$$
This is a one-sided bound on the real transform. Another positive-definite test is $f(w)=\mathbf1_{\{w_i=0\}}$, whose matrix splits into all-ones blocks indexed by the coordinate. It gives $P_x\{w_i=0\}\le \sum_{w_i=0}G(w)/s$ by coordinate monotonicity of $G$.

## 3. A summable bound for the reciprocal disconnection probability

Let $\xi_i$ be the three axial exponential lengths and set
$$
 Z=\max_i \xi_i,\qquad d(w)=\max_i |w_i|/\xi_i,\qquad
 f(0)=Z,\quad f(w)=1/d(w)\quad(w\ne0).
$$
For $w\ne0$ we have $A(w)\ge 1-\exp(-d(w)/2)$. Here is a direct application of the switching argument of [Folding §3](../signed-drift/folding.md) that works off the axes too. Choose an index attaining the maximum and reflect so that $k=w_i>0$. With roots $0,w$ the joint weight of the original ordered sinks $y,z$ on connection is bounded by both $G(y)G(z-w)/s^2$ and $G(y-w)G(z)/s^2$. For the second bound, switch the roots along a path in the summed current and then drop the connection requirement. On $y_i\ge k/2$ sum the first bound, and on $y_i<k/2$ sum the second one. The result for $X\sim G/s$ is
$$
 1-A(w)\le \Pr(X_i\ge k/2)+\Pr(X_i>k/2)\le e^{-k/(2\xi_i)}.
$$
For the last inequality let $p_j=\Pr(X_i=j)$ and $r_i=e^{-1/\xi_i}$. The plane ratio bound $p_{l+m}\le r_i^m p_l$ for $l,m\ge0$ from [Planes §2](../fixed-ratios/planes.md) gives $p_0\ge(1-r_i)/(1+r_i)$. For $k=2m$ shift both tails by $m$ to obtain $r_i^m$. For $k=2m+1$ the bound is $r_i^m(1-p_0)\le r_i^{m+1/2}$. The transverse components of $w$ have disappeared upon summation. Therefore
$$
 1/A(w)\le 1+2f(w).
$$
Both $G$ and $f$ are even and nonincreasing in the absolute value of each coordinate separately. For $G$ this follows from [Planes §2](../fixed-ratios/planes.md). For $f$ use $d(w)\ge 1/Z$ off zero. Then
$$
 \sup_z\sum_y G(y)f(z-y)=\sum_y G(y)f(y).                       \tag{6}
$$
Indeed, holding the other coordinates fixed, express each one-dimensional sequence by its superlevel intervals centered at zero. The number of common sites of two such intervals is maximal when the centers agree. Integrate over the levels, sum in the other coordinates and successively set each shift to zero.

We include the bound on the last sum, as in [Kernel §4](../signed-drift/kernel.md). Put $B_i=\sum_{y_i=0}G(y)$. The plane inequality [Planes (2)](../fixed-ratios/planes.md) gives $\xi_i B_i\le s$ when $\xi_i\ge1$, and $B_i\le s$ suffices otherwise. In particular $Z\le s$, so the origin costs at most $s$.

At sites with at least two nonzero coordinates, assign the site to an index $i$ minimizing $|y_i|/\xi_i$ among its nonzero coordinates, breaking ties by index. For fixed remaining coordinates let $d_*=\max_{j\ne i}|y_j|/\xi_j>0$. Each assigned site has $d(y)=d_*$, and there are at most $2d_*\xi_i$ possible nonzero values of $y_i$. Bound its $G(y)$ by the value at $y_i=0$. Summing gives a contribution at most $2\xi_i B_i\le2s$ for each choice of $i$.

On axis $i$ the sum away from zero is
$$
 2\xi_i\sum_{k\ge1}G(k e_i)/k\le C_J \xi_i.
$$
In fact the [weak cubic count (6)](../layer-comparison/field-counts.md) at criticality, GKS and coordinate monotonicity imply $G(k e_i)\le C_J k^{-1/3}$ by counting the first $k$ sites on this axis. This proves $\sum_y G(y)f(y)\le C_J s$ without comparing the three lengths to one another. Combining (4) and (6) proves the upper bound of (1). The lower bound follows from $A(w)\le1$.

## 4. Consequence for the reverse probabilities

Write $\mathcal A(s)=\sum_i J_i A(e_i)$, $L_s=\sum_i J_i A(e_i)P_{e_i}/\mathcal A(s)$ and $T(s)=\sum_{w\ne0}\sum_i J_i P_w(e_i)$. By [Kernel (1)–(2)](../signed-drift/kernel.md) and (1) above,
$$
 1\le B(s)=\frac{T(s)}{\mathcal A(s)}
   =\sum_{w\ne0}\frac{L_s(w)}{A(w)}\le C_J .
$$
Thus the exceptional sets $\{B\ge b\}$ are empty for $b>C_J$ under every sampling law on levels. In particular the two widths of [Kernel §5](../signed-drift/kernel.md) satisfy $W_J^{\rm rev}\le W_J\le C_J W_J^{\rm rev}$. Comparing the reverse widths at two distinct coupling ratios remains a separate question.
