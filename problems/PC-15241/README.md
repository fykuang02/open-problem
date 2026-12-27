# PC-15241 · A high-intensity tail bound for the nearest Anderson eigenstate from a one-site minor

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015241/). **Partial result.** For the specified periodic cubic Anderson model with uniform disorder I reduce the disorder-averaged nearest-state moments to a single probability distribution computed from a deleted-site matrix. Each sample needs at most three intervals and one nonreal resolvent evaluation per interval after determining their endpoints. The comparison constants are independent of volume and gaps. I prove a superpolynomial tail estimate near a fixed high-intensity edge at every interior target energy, including an interior critical pair. The usual intensity–moment criterion is background. The dependence of $D_q$ on $q$ remains open.

See the [problem report](https://ems.press/content/serial-article-files/54363), [finite-size analysis](https://arxiv.org/abs/1107.5736), [Anderson transitions review](https://arxiv.org/abs/0707.4378) and [a different higher-dimensional model](https://arxiv.org/abs/2611.08087). The underlying one-site change of variables is spectral averaging. The steps below handle the nearest-level selection and obtain a uniform comparison despite poles near the selected level.

## 1. The three intervals

Write $N=L^3$ and condition on all variables except the potential $a$ at the origin, uniform on $[a_-,a_+]$ of width $W>0$. In block form set
$$
 H(a)=\begin{pmatrix}a&h^*\\h&K\end{pmatrix},\qquad
 F(t)=t+\langle h,(K-t)^{-1}h\rangle,\qquad
 B(t)=F'(t)=1+\|(K-t)^{-1}h\|^2.
$$
Here $h$ has ones at neighbors of the origin. Almost surely $K$ has simple spectrum and $h$ is cyclic. To see this, the determinant of the columns $h,Kh,\ldots,K^{N-2}h$ is polynomial in the remaining potentials. For nonvanishing test diagonal entries $R d_y$ with distinct $d_y$ and $R$ large. The eigenvector of $K/R$ near the coordinate $y$ can be chosen with component one at $y$. Its overlap with $h$ has first possible term at order $R^{-k}$ where $k$ is the graph distance to the support of $h$ in the deleted graph. The coefficient is the sum over shortest paths $y=y_0,\ldots,y_k$ to that support of $\prod_{j=1}^k(d_y-d_{y_j})^{-1}$. This follows by expanding the eigenvector equation on the complement of $y$ as a Neumann series. Each such rational coefficient is nonzero for $d_y$ largest, hence generically nonzero. Finitely many can thus be made nonzero simultaneously. Simplicity for large $R$ and the Vandermonde determinant prove the polynomial claim.

Between consecutive eigenvalues of $K$, including the two exterior intervals, $F$ increases strictly from $-\infty$ to $+\infty$. Its inverse branches $\lambda_i(a)$ in increasing order are the eigenvalues of $H(a)$ and their normalized weights at zero are $1/B(\lambda_i(a))$, by the block equations.

On branch $i$ the nearest-level condition is exactly
$$
 \lambda_{i-1}(a)+\lambda_i(a)\le2E_*\le\lambda_i(a)+\lambda_{i+1}(a),
$$
omitting a condition at either spectral end. Strict increase makes the allowed values of $a$ a single interval, after intersecting with the potential support. Ties have zero probability. At most three branches are possible since only the gap of $K$ containing $E_*$ and its immediate neighbors can contribute. Every more distant level has an intervening level closer to $E_*$. The null event $E_*\in\sigma(K)$ can be dropped.

Map each surviving interval by $\lambda_i$ to its energy interval $J_i$ and discard zero lengths. Endpoints are found using the monotone inverse branches, including the scalar midpoint equations above. Put
$$
 d_i=|J_i|/2,\qquad m_i=\mathrm{midpoint}(J_i),\qquad
 b_i=1+\|(K-m_i-id_i)^{-1}h\|^2,
$$
where the imaginary unit in $id_i$ multiplies the positive half-width.

## 2. One law for all orders

Define a probability measure $\nu_L$ by
$$
 \int g\,d\nu_L=\frac{N}{W}\mathbb E_K\sum_i |J_i|\,g(\log_L b_i).
$$
Indeed translation symmetry and the change $a=F(t)$ give the exact identity
$$
 \mathbb E P_q=\frac N W\mathbb E_K\sum_i\int_{J_i}B(t)^{1-q}\,dt ,
$$
so $P_1=1$ gives normalization. The factor $|J_i|$ is essential. Uniform sampling of the surviving intervals would change the law.

For all $q>1$ put $s=q-1$. Then
$$
 \tfrac12\,8^{-s}\int L^{-sx}d\nu_L(x)
 \le \mathbb E P_q\le 4^s\int L^{-sx}d\nu_L(x). \tag{1}
$$
For a pole $\mu$ we have $|\mu-m_i|\ge d_i$. Throughout $J_i$ its distance is at most $2|\mu-m_i|$. On the central half it is at least $|\mu-m_i|/2$. Comparing termwise the positive spectral expansions gives $B(t)\ge b_i/4$ throughout and $B(t)\le8 b_i$ on the central half. These inequalities prove (1). Even if tiny widths occur, the total contribution to $\mathbb E P_q$ from $|J_i|<N^{-q-\delta}$ is at most $3N^{1-q-\delta}/W$, negligible compared with the deterministic lower bound $N^{1-q}$ for fixed $\delta>0$.

There is also an additive entropy comparison
$$
 \left|\mathbb E\!\left[-\sum_y|\psi_L(y)|^2\log|\psi_L(y)|^2\right]
 -(\log L)\int x\,d\nu_L(x)\right|\le \log 4+2.
$$
Indeed the same change of variables inserts $\log B(t)$ into the integral for $q=1$. Writing $u=|t-m_i|/d_i$ gives $B(t)\le 2b_i/(1-u)^2$ by the lower distance bound $(1-u)|\mu-m_i|$. The integral average of $-\log(1-u)$ on the interval is one. Use $B(t)\ge b_i/4$ for the other direction.

## 3. A disorder bound at the high-intensity edge

Fix **any** $W>0$ and $E_*$ in the interior of the almost-sure spectrum, including an interior critical pair. Let $D=\max(|a_--E_*|,|a_+-E_*|)>0$. In the infinite cubic lattice with the origin removed let $T$ be the remaining adjacency operator, $h$ the six-neighbor vector and
$$
 u=(D^2+T^2)^{-1}h,\qquad b_*=1+\langle h,u\rangle>1 .
$$
For each $0<\alpha<1$ there is $c>0$ such that for large $L$,
$$
 \nu_L([0,\log_L(b_*+L^{-\alpha})])
 +\Pr\{\max_y |\psi_L(y)|^2\ge (b_*+L^{-\alpha})^{-1}\}
 \ \le\ \exp[-c(\log L)^2]. \tag{2}
$$
In particular $\mathbb E P_{1+s}\le (b_*+L^{-\alpha})^{-s}+\exp[-c(\log L)^2]$ for all $s>0$. The edge concerns order-one intensities. Its width in exponent coordinates tends to zero. This does **not** bound the mass up to any fixed positive exponent or decide $D_q$.

**Uniform control of all selected intervals.** Put $\epsilon=L^{-\alpha}$. The integrated density of states for uniform diagonal disorder assigns at least $c_0\epsilon$ to $[E_*-\epsilon,E_*+\epsilon]$ by [the lower density-of-states theorem, Theorem 1](https://web.ma.utexas.edu/mp_arc/c/07/07-120.pdf). The density is bounded above and below on its support as required for the single-site distribution, and the usual Wegner bound gives absolute continuity of the integrated density of states. Expected counts in the periodic box differ from $N$ times the infinite-volume increment by $O(L^2)$ uniformly in the interval. Indeed tile a much larger cube with independent periodic boxes, change the interface edges at rank cost $O(L^2)$ per box, apply interlacing at both endpoints and take the large-cube limit. Deleting the origin costs at most two more in the count. Thus the expected minor count is at least $c_1N\epsilon$. A change of one diagonal entry changes this count by at most two. Bounded differences give probability at most $\exp(-c_2N\epsilon^2)$ of fewer than two minor levels in the interval. With two, full eigenvalues interlace them for **every** value of the deleted potential. Every selected $J_i$ therefore lies in this same energy interval. In particular $|m_i-E_*|,d_i\le\epsilon$.

**Odd-sublattice test.** The vector $u$ is supported on odd sites and has exponentially small norm outside radius $R$. Indeed expand the inverse as the geometric series in $(36-T^2)/(D^2+36)$ divided by $D^2+36$. Its norm ratio is below one and the $j$th term has range $2j$. Truncate $u$ at radius $\lfloor L/4\rfloor$ and embed it as $v$ in the periodic minor. No wrap-around affects this local calculation, even for odd $L$. For $z=m_i+id_i$, complete the square for the inverse of $(K-m_i)^2+d_i^2$. This gives
$$
\begin{aligned}
 b_i &\ge 1+2\langle h,v\rangle-\|(K-\bar z)v\|^2\\
 &\ge b_*+\sum_y [D^2-(a_y-E_*)^2]|v_y|^2-C\epsilon-Ce^{-c_3 L}.
\end{aligned}
$$
The cross term vanishes because $Tv$ and $v$ have opposite parity. The errors use the bounded potential range and the truncation estimate. Exactly the same bound holds for $B(t)$ at real $t\in J_i$ by taking zero imaginary part. At the band center for symmetric disorder the baseline for the resolvent test is attainable in the bipartite model at zero energy. Put opposite endpoint potentials on the two sublattices, so $K^2=T^2+D^2$. This is a deterministic comparison, with no claim about the probability of this configuration.

**Many simultaneous endpoint constraints.** There are at least $c_4\log L$ distinct sites in the truncation with $|u_y|\ge L^{-\alpha/4}$. To see this start at $e_1$, where the value is positive by cubic symmetry and $\langle h,u\rangle>0$. For a current site $y$ with first coordinate positive apply $(D^2+T^2)u=h$ at $y+2e_1$. Its right hand side vanishes. The coefficient of $u_y$ is one and every other term has strictly larger first coordinate. Their absolute coefficient sum is at most $D^2+36$. Thus one can advance to another site, distance at most four, with amplitude at least $|u_y|/(D^2+36)$. Iterating for a sufficiently small constant times $\log L$ proves the assertion, along a deterministic path independent of the disorder.

If any tested $b_i$ or $B(t)$ is at most $b_*+\epsilon$, nonnegativity in the last sum forces $D^2-(a_y-E_*)^2\le C' L^{-\alpha/2}$ at each of these sites. Each constraint costs at most $C'' L^{-\alpha/2}$ in probability by uniformity and $D>0$. Independence gives the stated exponential in $(\log L)^2$. We bound this event unconditionally and add the probability of the bad level count, without assuming independence from the level count. For $\nu_L$ use $\sum_i |J_i|\le W$ by the change of variables and the disjoint potential intervals. For the actual largest intensity use the same real-axis estimate at each possible deleted site and a union bound. Both costs are at most a factor $N$, absorbed by reducing $c$. This proves (2). Finally $P_{1+s}\le(\max_y|\psi_L(y)|^2)^s$ gives the moment bound.

## 4. Relation to the standard moment test

The following equivalence is the usual intensity–moment transform argument, see [Evers and Mirlin, Eqs. (33)–(34)](https://arxiv.org/pdf/0707.4378). Indeed for the disorder-averaged law of $-\log_L|\psi_L(y)|^2$ weighted by $|\psi_L(y)|^2$, its transform is exactly $\mathbb E P_{1+s}$. The same reasoning works for $\nu_L$ by (1). The additional information from the minor is the disorder estimate (2), independent of this transform argument.

For $0\le D\le3$, the existence of all the averaged dimensions $D_q$ with common value $D$ is equivalent to the following two properties, for every $\delta>0$.

* $\nu_L([0,D-\delta])$ decays faster than every inverse power of $L$ (the interval is empty for $D<\delta$).
* $\nu_L([0,D+\delta])=L^{-o(1)}$.

In fact the common-dimension hypothesis means the transform in (1) equals $L^{-sD+o(1)}$ for every fixed $s>0$. The first mass is at most $L^{-s\delta+o(1)}$, and $s$ can be taken arbitrarily large. The second is at least $L^{-sD+o(1)}-L^{-s(D+\delta)}$, and $s$ can be taken arbitrarily small. Conversely split the transform at $D-\delta$ for an upper bound and restrict to $[0,D+\delta]$ for a lower bound, then send $\delta$ to zero.

In particular, suppose for some $0\le a<b$ and $c,C>0$ one has $\nu_L([0,a])\ge L^{-C}$ and $\nu_L([0,b])\le L^{-c}$ eventually. Any limiting dimensions at orders $1+s$ lie between $\min(b,c/s)$ and $a+C/s$ (the respective liminf and limsup bounds hold separately). Thus widely separated orders already force a strict difference if their limits exist. The required estimates at fixed positive exponents remain open. The moving edge in (2) controls a smaller interval.

[Finite check](check.py) · [Output](check_output.txt) · [Record](log.md). The computation compares integration over the original single-site disorder to the minor formula and bounds, keeping the nearest-level rule at each potential. It also checks the odd-site inequality and staggered saturation on two even tori.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
