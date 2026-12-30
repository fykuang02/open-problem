# When do the joint four-arm radii of critical FK–Ising become Poisson?

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-9122](https://openrsi.foundation/openrsi-physics/commons/p/PC-009122/) · Research extension for review

## Question and result

Use the full-plane square-lattice random-cluster law with $q=2$ and $p=\sqrt2/(1+\sqrt2)$. Write $A_y(r,m)$ for four alternating primal-open and dual-open arms between the concentric squares of radii $r,m$ about $y$. Use the nested crossing convention, with arms stopped at the outer cut. Define
$$
 H_y=\sup\{m\in\mathbb N:m>r,\ A_y(r,m)\},
$$
taking zero for the empty set. Thus $\{H_y\ge m\}=A_y(r,m)$ for integers $m>r$. We give a joint asymptotic for the same arm test on a deterministic grid. The test squares can overlap extensively.

We assume the [fixed-start and uniform ordinary-square estimates of Jacob Damböck, #10479](https://github.com/JD-AI-Research-Labs/physics-commons-pc9122/blob/3587494e37c1687dfe1cba0019c66a35c309a3a5/README.md). With $\alpha=35/24$, $D=2-\alpha=13/24$, these are
$$
 \Pr(A_y(r,m))=C(r)m^{-\alpha}(1+O((r/m)^\eta)),\qquad
 C(r)/r^\alpha=C_*+O(r^{-\eta}),\qquad C(r),C_*>0.
 \tag{1}
$$
In particular $\Pr(A_y(r,m))\le C_1(r/m)^\alpha$ with a uniform constant $C_1$. We do not reprove (1) or improve its one-center error. Our [previous note](https://github.com/fykuang02/open-problem/blob/26ebf48284f1624944fe0d79337dfe2edbf09308/problems/PC-9122/README.md) treats dense sampling in a box of side comparable with the outer radius. Here the aim is a sharp threshold and an explicit joint law for rare events. The argument uses only (1) and ratio mixing.

Let $R\to\infty$. The feasible integer inner radius $r$ is fixed or tends to infinity, with $r/R\to0$. Let $s\ge1$ be an integer grid spacing. Put
$$
 v=(r/R)^\alpha,\qquad L=s/\sqrt v,\qquad
 \omega=(R/L)^2=\frac{r^\alpha R^D}{s^2},\qquad \lambda_r=C(r)/r^\alpha.
$$
Observe all centers in $s\mathbb Z^2$ in spatial units $L$. Form the point process
$$
 \Xi_R=\sum_{y\in s\mathbb Z^2:H_y>0}\delta_{(y/L,H_y/R)}
 \quad\text{on }\mathbb R^2\times(0,\infty).
$$
Write $\lambda=\lim\lambda_r$, positive and finite by (1).

**Theorem.** The marked process converges in law, with the vague topology, to a Poisson process with intensity $\lambda\,dx\,\alpha u^{-1-\alpha}du$ **if and only if**
$$
 \frac{s}{r^{35/48} R^{13/48}}\longrightarrow\infty. \tag{2}
$$
For instance, fixed $r$ and $s=\lceil R^{1/3}\rceil$ satisfy (2), even though an arm test at height $R$ overlaps order $R^{4/3}$ other grid tests.

For fixed disjoint cells $B_j\times[a_j,b_j)$ with bounded half-open spatial rectangles, $0<a_j<b_j\le\infty$, the vector of counts is within
$$
 C\left(\omega^{\xi/(2+\xi)}+\sqrt v+(r/R)^\eta\right)
 \tag{3}
$$
in total variation of independent Poisson variables with respective means
$\lambda_r |B_j|(a_j^{-\alpha}-b_j^{-\alpha})$.
Here $\xi>0$ is a ratio-mixing exponent and constants may depend on the cells. In particular under (2),
$$
 \Pr\left(\max_{y\in s\mathbb Z^2\cap LB}H_y<zR\right)
 =e^{-\lambda_r |B|z^{-\alpha}}+O_B\big(\omega^{\xi/(2+\xi)}+\sqrt v+(r/R)^\eta\big)
$$
for each fixed $z>0$, with the implied constant also depending on $z$.

If $s/(r^{35/48} R^{13/48})\to0$, the process tends to zero in probability on compact height windows away from zero despite convergence of the first moments to those of the displayed Poisson law. At order-one spacing ratios we exclude the stated Poisson law. We leave the actual critical law open. The necessity in (2) concerns the full marked process over all test windows.

## 1. Dependence estimates

By [Duminil-Copin and Manolescu, Proposition 2.9, (Mix)](https://arxiv.org/pdf/2011.15090#page=19), if $U,V$ use edges inside a square of radius $h$ and outside its concentric enlargement to $k$ with $k/h$ sufficiently large, then
$$
 |\Pr(U\cap V)-\Pr(U)\Pr(V)|\le C (h/k)^\xi\Pr(U)\Pr(V).
 \tag{4}
$$
Take the infinite-volume limit for the finite events used here. This estimate applies to nonmonotone events and arbitrary unions of atoms outside the larger square.

Fix $a>0$, write $E_y=\{H_y\ge aR\}$ and put $d=\|y-y'\|_\infty>0$. We claim
$$
 \Pr(E_y\cap E_{y'})\le C_a v\min\{1,(r/\min(d,R))^\alpha\}. \tag{5}
$$
For $d\le M^2 r$ use the one-point bound, where $M$ is a sufficiently large fixed number. For $M^2r<d\le aR/(4M)$ require both arm tests up to radius $d/M$ and also the ordinary concentric annulus at $y$ from $Md$ to $aR/2$. These are necessary by restricting the paths. Use (4) first to separate the outer annulus from the two inner tests together, then to separate the two inner tests. The product bound is $C(r/d)^{2\alpha}(d/R)^\alpha$. For $d>aR/(4M)$ cut each test at $aR/(16M^2)$ and use (4) once, giving $Cv^2$. The constants absorb bounded lattice margins, with cuts rounded so that the required crossings are subcrossings. Taking $M$ large ensures separation even for the dual edges. This proves (5).

## 2. Comparison of the whole label vector with independent sites

In a fixed bounded spatial window in units $L$ there are at most $N\le C/v$ grid sites. Give each site a label $X_i$. The zero label means $E_i$ fails, with $a$ the minimum requested height. Otherwise record the exact integer value of $H_i$ capped at $\lceil bR\rceil$, where $b$ exceeds all finite endpoints. Such labels depend on edges only within $O_b(R)$ of the site, including the test of whether the capped value is reached. A label may be coarsened freely. In particular the number of nonzero labels can grow.

Order the sites arbitrarily. Call previous sites within $TR$ near and the other previous sites far, taking $T$ sufficiently large depending on $b$. For any nonzero label $h$ write $p_{ih}=\Pr(X_i=h)$ and $p_i=\Pr(E_i)$. Given an event $F$ on previous sites, let $F_0$ be the same Boolean test evaluated with all near labels set to zero. The two tests differ only if a near site is active. Apply (4) to $X_i=h$ and $F_0$, then use union bounds for both replacements. This gives
$$
 \left|\Pr(X_i=h,F)-p_{ih}\Pr(F)\right|
 \le C_b T^{-\xi}p_{ih}+\sum_{j\ {\rm near}}\big[\Pr(X_i=h,E_j)+p_{ih}p_j\big].
$$
For any event on the previous vector together with $X_i$, its sections can be different for each $h$. The discrepancy for the zero section is bounded by the sum of nonzero discrepancies on that section, since their signed sum over all labels vanishes. Summing the last inequality therefore bounds the TV cost of making site $i$ independent of the previous vector by
$$
 2C_b T^{-\xi}p_i+2\sum_{j\ {\rm near}}\big[\Pr(E_i,E_j)+p_i p_j\big].
$$
Telescoping from the last site backwards, the sum of these costs bounds the distance of the whole vector from the product of its marginals.

There are $8k$ grid sites at distance $ks$ on the infinite square grid. By (5) the inner sum for one site, without its factor two, is at most
$$
 C v\left(
 \sum_{1\le k\le R/s} k(r/(ks))^\alpha
 +v\sum_{1\le k\le TR/s} k
 \right)\le C v(\omega+T^2\omega).
$$
The first estimate uses $\alpha<2$ and empty sums vanish. Multiplying by $N$ and choosing $T=\omega^{-1/(2+\xi)}$ for small $\omega$ gives the bound $C\omega^{\xi/(2+\xi)}$ for the complete label vector. For $\omega$ bounded below one can enlarge the constant using the trivial TV bound.

## 3. From sites to counts

After the independent replacement each site contributes to at most one cell. Replace its categorical count vector by independent Poisson counts with the same means. This costs $O(p_i^2)$ in TV by coupling the total Bernoulli contribution with a Poisson of equal mean, then using the same conditional category if both totals are one. The sum of costs is $O(v)$. The grid in scaled coordinates has mesh $\sqrt v$, so the number of sites in $B_j$ is $|B_j|/v+O(v^{-1/2}+1)$. By (1) and rounding the thresholds, the one-site probability for its specified mark interval equals
$$
 v\lambda_r(a_j^{-\alpha}-b_j^{-\alpha})+O(v[(r/R)^\eta+R^{-1}]).
$$
As $R^{-1}\le\sqrt v$, coupling Poisson variables of different means by adding independent Poisson differences proves (3). The same mean calculation holds irrespective of dependence. Rectangle convergence implies point-process convergence under (2), for example by approximating continuous compactly supported Laplace tests by step functions and using the uniform first-moment bound on a containing window. The maximum formula uses the interval $[z,\infty)$ directly.

## 4. Why the spacing threshold is necessary

Write $L/R=\omega^{-1/2}$. When $L/R\to0$, the existence in a fixed bounded window of even one site with $H_y\ge aR$ forces an annular four-arm event about the origin from radius $C_B(L+r+1)$ to $aR/2$. Indeed the inner square lies within that first cut and the outer arm endpoints are all outside the second. The disjoint alternating paths restrict to this annulus by planarity. Its probability tends to zero by (1).

More generally on any subsequence $L/R\le C_0<\infty$ take the spatial square centered at zero of side $u=\varepsilon z/(1+C_0)$, in units $L$, and the height interval $[z,2z)$. The event of a point there forces the common annular test from $2\varepsilon zR$ to $zR/2$ for all sufficiently large $R$, as $r/R\to0$. Thus the probability of nonemptiness is at most $C\varepsilon^\alpha$. Choose $\varepsilon$ so small that this is less than $1/4$. The proposed Poisson mean is
$$
 \lambda(1-2^{-\alpha})\varepsilon^2 z^{2-\alpha}/(1+C_0)^2.
$$
Since $2-\alpha>0$, take $z$ fixed sufficiently large for the Poisson nonemptiness probability to exceed $3/4$. This bounded cell has null boundary measure for that process. The contradiction excludes convergence to it on every such subsequence.

[Finite checks](check.py) · [Output](check_output.txt) · [Research record](log.md). This extension addresses joint alternating bulk four-arm events. Other arm sequences and half-plane asymptotics remain outside the result.
