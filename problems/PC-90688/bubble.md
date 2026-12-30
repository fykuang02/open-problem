# A lower bound for the critical energy pair at every radius

Partial result for [PC-90688, 3D Ising B3](https://github.com/OpenRSI-Foundation/physics-commons/issues/4789). This note concerns the microscopic normalization. It does not assume a scaling limit.

## Statement

In the critical zero-field nearest-neighbour Ising model on the simple cubic lattice, write
$$
 G(x)=\langle\sigma_0\sigma_x\rangle,\quad g(r)=G(r e_1),\quad
 \varepsilon_x=\sum_{z\sim x}(\sigma_x\sigma_z-G(z-x)),\quad
 h(r)=\langle\varepsilon_0\varepsilon_{r e_1}\rangle,\quad
 B(r)=\sum_{|x|\le r}G(x)^2.
$$
Here $|x|=\|x\|_\infty$, spins are $\pm1$ and each undirected edge is counted once in the Hamiltonian. For every sufficiently large integer $r$,
$$
 \boxed{\qquad
 \sqrt{h(r)}\ \ge\ c\,\frac{g(r)}{B(r)}\ \ge\ c' r^{-2}.
 \qquad}                                                     \tag{1}
$$
Thus $h(r)\ge c r^{-4}$ on **all** large radii. In particular the lower logarithmic density in the normalized two-point theorem of [#8487](https://github.com/OpenRSI-Foundation/physics-commons/issues/8487) can be increased to $(\gamma-4)/(\gamma-1)$ for $4<\gamma<9$, as explained below. This is not a reverse-doubling estimate for $h$.

The proof uses a spatially restricted version of the pointwise Aizenman–Graham estimate. A remote spin is placed well past the region in which the first marked component is retained. An auxiliary half-space prevents paying for contacts near the other spin. The two spins need not be on one side of the energy insertion. A Hilbert space distance controls these opposite-side placements.

### Inputs and provenance

[W](https://github.com/wwwbxy123/physics-commons-solutions/blob/fb54f634ea744f66d525a4c361557495300e6956/pc-90688/proof.md) denotes the pinned manuscript from #8487. We use its Lemmas 2.1, 2.3, 2.4 and Proposition 1.3 on switching, correlation inequalities, reflection positivity, monotonicity and critical spin scales. In particular
$$
 g(\|x\|_1)\le G(x)\le g(|x|),\quad g(t)\le C/t,\qquad
 c(t/r)^2\le g(r)/g(t)\le C t/r\quad(1\le t\le r).            \tag{2}
$$
The axial sequences $g,h$ are decreasing and convex from distance four onward, by the positive transfer representation. We need only monotonicity for $h$. We adapt the component argument of W Lemma 2.2(b), and reproduce the plane bound used here from [Huang, §§4.3.1–4.3.2, Theorem 4.4 and Lemma 4.7](https://hexagonmath.org/pdf/2612.02399v2#page=31). No continuum claims of that preprint are used. The signed-field step uses [Ding, Song and Sun, Corollary 1.3](https://arxiv.org/pdf/2107.09243#page=2). This use of a Hilbert distance is related to [PC-627, Shells §1](https://github.com/fykuang02/open-problem/blob/7c036697b2b0dffa624e23e997f7e3d00ffe47bc/problems/PC-627/width-ratios/shells.md). The half-space argument uses the same folding as in [Mirrors §1](https://github.com/fykuang02/open-problem/blob/7c036697b2b0dffa624e23e997f7e3d00ffe47bc/problems/PC-627/box-comparison/mirrors.md).

## 1. Two geometric estimates

Work first on a finite zero-field ferromagnetic graph. Write $G_D$ for a pair on an induced subgraph $D$, $Z_D(A)$ for its current sum with odd set $A$, and $Z_D=Z_D(\varnothing)$. Current weights are $\prod_e K_e^{n_e}/n_e!$. Use symmetric difference for repeated marks. The law of an independent current with sources $o,a$ and a vacuum current is denoted $\mathbb P_D^{oa,0}$. Let $C$ be the component of $o$ in the occupied union, containing $a$ by parity.

**Plane estimate.** Let $P$ be an axial site plane to one side of both distinct marks. In any finite lattice box $D$ at couplings $\beta_c$, with $\theta$ reflection in that plane,
$$
 G_D(o,a)\,\mathbb P_D^{oa,0}(C\cap P\ne\varnothing)
 \le 2\big(G(o-\theta a)+G(a-\theta o)\big).                 \tag{3}
$$
We give details since the two-current law and the constant in the comparison matter.

Take the marked half of $D$ up to and including $P$, with all edges lying in the plane omitted. Call this graph $L$. Include all needed isolated vertices. Complete the graph on the other side to include its reflected copy and the original right-hand edges and plane edges, forming $H$. The graph stays a subgraph of the full lattice at the original strengths. Set $D_0=L,D_1=H$. Let $m_{ij}$ be the mass of a miss in a source current on $D_i$ and a vacuum on $D_j$, dividing by $Z_{D_i}Z_{D_j}$, so total mass is $G_{D_i}(o,a)$. Summing over possible missed components $A$ gives
$$
 m_{ij}=\sum_A w(A)z_i(A)z_j(A),\qquad
 z_i(A)=Z_{D_i\setminus A}/Z_{D_i}.
$$
Here $w(A)$ is the internal two-current sum with the marked component equal to $A$, common to all choices. It is common because a miss stays strictly in the first half. The ratio $z_i(A)$ decreases on adding bonds, by differentiating in their strengths and applying Griffiths to the remaining pair. Consequently the normalized hit mass increases from $D$ to $H$, since total mass increases. Also $2m_{10}\le m_{00}+m_{11}$ and $m_{00}\le G_H(o,a)$. Thus the hit mass on $H$ is at most twice $G_H(o,a)-m_{10}$.

In the latter mixed experiment fold the reflected copy of $L$ onto $L$. On each edge fix the total of the vacuum on $L$ (colour $X$) and the currents on the two halves of $H$ (colours $Y,Z$ respectively). Fix counts on all extra edges first. Label the copies at each edge. Each compatible colouring has the same weight, by the factorials and equal strengths of the three colours. The constraints are $\partial X=\varnothing$ and $\partial Y$ off $P$ equal to $\{o,a\}$. The other parities are determined by totals and extra edges. In particular only the combined parity of $Y,Z$ matters at $P$.

For a hit in $X\cup Y$, order $P$ and take the first vertex $p$ reached from either mark. Charge it to one reaching mark $u$ by a fixed rule. Write $v$ for the other mark. We inject these colourings into those with $\partial X=\varnothing$ and $\partial Y$ off $P$ equal to $\{u\}$. First switch $X,Y$ on a deterministic path from $u$ to $p$ chosen from their union. Now $\partial X=\{u,p\}$, so $X$ itself connects them, and the only off-plane source of $Y$ is $v$. Freeze $X$ and the colours of every edge touching the union $A$ of the $X\cup Y$ components of the plane sites preceding $p$. This union misses $u,v,p$ and all its exiting edges are $Z$. On the unfrozen edges the $Y$ bits solve the binary incidence equations with boundary $v$, omitting rows on $P$ and the frozen vertices in $A$. Translate by a canonical solution of these same equations, which exists by the current colouring. The new $Y$ has zero boundary off $P$. The set $A$ stays unchanged and $p$ is still the first plane site reached from $u$ because of the frozen $X$ path. Switch $X,Y$ from $u$ to $p$ again, choosing the path deterministically in their new union. This finishes the injection. Indeed its image determines $p$, allowing inversion of the second switch, recovery of $A$ and the canonical solution, and inversion of the first switch. For this image the reflected current toggles its parity at $\theta v$, and the full source pair becomes $u,\theta v$. Summing over the two choices of $u$ gives the desired mixed bound. Griffiths on passage to the full lattice proves (3).

**Half-space estimate.** In the left or right open half-space $H_P$ with free boundary, for $x,y$ in that half-space,
$$
 G_{H_P}(x,y)\ge G(x-y)-G(x-\theta y).                       \tag{4}
$$
Here and below use free exhaustion. In a symmetric box keep all bonds within each open half fixed. Increase all bonds between the halves and the plane from zero to their full strength. For each reflected pair let $s_z=(\sigma_z+\sigma_{\theta z})/2$ and $t_z=(\sigma_z-\sigma_{\theta z})/2$. Given $S=\{z:s_z\ne0\}$ in one half, the $s$ spins together with plane spins and the remaining $t$ spins form independent zero-field ferromagnets. Intra-half bonds are doubled on both induced graphs and incident bonds to the plane are doubled on the $s$ graph.

The weights of $S$ are log-supermodular. Extend each partition sum by isolated spins at omitted vertices, whose two factors have constant product. In the active edge vector, intersections give componentwise minima and unions dominate maxima. Apply the nonnegative first and mixed derivatives of log partition sums from Griffiths. Complementation preserves log-supermodularity for the $t$ system. The derivative of the log weight along the increase of the incident bonds is increasing in $S$ by the same inequalities. Thus $S$ is stochastically increasing by FKG. By reflection the pair difference equals $2\langle t_x t_y\rangle$, whose conditional mean decreases with $S$, with zero assigned when a mark is missing. At zero incident bonds the difference is just the free half-space pair. This proves (4).

## 2. Restricting the contact points

Take a large integer $r$, $o=0$, $a=-4r e_1$, $y=2Lr e_1$ with $L\ge16$ an integer to be fixed. Keep only components $C$ missing all six planes of the cube $[-Lr,Lr]^3$. Denote this event by $F$. By (3), the lost pair mass is at most $24g((2L-4)r)$. Choose $L$ once so this is at most $g(4r)/4$ for all $r$ by (2). For each $r$, in sufficiently large finite boxes $D$,
$$
 G_D(o,a)\mathbb P_D^{oa,0}(F)\ge g(4r)/2 .
$$
Set $U=D\cap\{z_1>-2r\}$. By (4) the limiting $G_U(o,y)$ is at least $g(2Lr)-g((2L+4)r)\gtrsim_L g(r)$. Indeed choose a fixed integer $J>2$ with $g(Js)\le g(s)/2$ for every $s\ge4$ by (2). Convexity at $s=2Lr$ gives a drop at least $4r\,g(s)/(2(J-1)s)$ over the first $4r$ steps. Use (2) again.

Multiply the retained mass by $G_U(o,y)$. We claim
$$
 G_D(o,a)\mathbb P_D^{oa,0}(F)\,G_U(o,y)
 \le\sum_{(u,v)\in\mathcal A}
 G_D(o,u)G_D(o,v)
 \operatorname{Cov}_D(\sigma_u\sigma_v,\sigma_a\sigma_y),    \tag{5}
$$
where $\mathcal A$ consists of ordered nearest neighbours $u,v\in U$, $|u|<Lr$. In particular $|u-a|\ge 2r$ and $|u-y|\ge Lr$.

To see this, fix a retained $C$. In $U$ apply the Simon–Lieb boundary estimate (W Lemma 2.2(a)) with $S=U\setminus C$, $y\in S$ and $o\notin S$. The form of that estimate used here is
$$
 G_U(o,y)\le\sum_{v\in\partial_{\rm in}^{U}S}G_S(y,v)G_U(o,v).
$$
For clarity, take a current on $U$ with sources $y,o$ and a vacuum on $S$. The first exit from $S$ of a source path leaves a site $v$ connected to $y$ in the restriction to $S$ of their union. Bound by the sum of these connection indicators over the inner boundary. Switching $yv$ on $S$ changes the two source sets to $v,o$ on $U$ and $y,v$ on $S$. This gives the displayed inequality after dropping the connection event (when $v=y$ no switch is needed). Each such $v$ has a neighbour $u\in U\setminus S$. The boundary pairs have $u\in C\cap U$, $v\in U\setminus C$. Thus
$$
 G_U(o,y)\le \sum_{(u,v)\in\mathcal A}
 {\bf1}_{u\in C,\,v\notin C}\, G_D(o,v)\,G_{D\setminus C}(y,v)
$$
by Griffiths. It is essential to use the boundary inside $U$ before increasing the two pair functions.

Write $p(A;x,z)$ for the raw source-vacuum weight on the subgraph induced by $A$ with component of $x$ equal to $A$ and sources $x,z$. The mass of $C$ is $p(C;o,a)Z_{D\setminus C}^2/Z_D^2$. For each fixed ordered pair expand $G_{D\setminus C}(y,v)$ over the analogous component $T$, disjoint from $C$, then sum over $C$ first, dropping retention only now. The factor besides $G_D(o,v)$ is bounded by
$$
 \sum_{\substack{T\ni y,v\\ T\not\ni a,u,o}}
 \frac{p(T;y,v)Z_{D\setminus T}^2}{Z_D^2}\,
 G_{D\setminus T}(o,u)G_{D\setminus T}(u,a).
$$
Indeed the inner sum over $C$ with $u\in C$ is the single-visit switching identity. Increase the first pair to $G_D(o,u)$ and remove the restriction $o\notin T$. The remaining sum is the current mass with sources $\{u,v\}\triangle\{a,y\}$ and a vacuum, with $v,y$ connected and $u,a$ off their component. By switching this is bounded by the mass with $u$ disconnected from $v$, exactly the covariance in (5). This proves the claim.

The right hand side has finitely many possible contacts for fixed $r,L$. Take free exhaustion, use $G(v)\le G(u)/\tanh\beta_c$ and sum the nonnegative bond covariances into $\varepsilon_u$. With constants depending on the fixed $L$ we obtain
$$
 g(r)^2\lesssim \sum_{\substack{|u|<Lr\\u_1>-2r}}G(u)^2
 \langle\varepsilon_u\sigma_a\sigma_y\rangle .                 \tag{6}
$$

## 3. A shell estimate without an angle restriction

For fixed $A\ge2$ and $2r\le |x|,|z|\le Ar$,
$$
 0\le R(x,z):=\langle\varepsilon_0\sigma_x\sigma_z\rangle
 \le C_A g(r)\sqrt{h(r)}.                                    \tag{7}
$$
We prove this even when $x,z$ are very close.

First, for every finite real family $c_x$ with $\sum c_xG(x)=0$ we have $\sum c_xc_z R(x,z)\le0$. In a finite box tilt by $tY$ for $Y=\sum c_x\sigma_x$. The second derivative at zero of the covariance of a central bond's endpoint spins is nonpositive by the signed-field maximum. Thus for each neighbour $b$,
$$
 \operatorname{Cov}(\sigma_0\sigma_b,Y^2)
 \le 2\langle\sigma_0Y\rangle\langle\sigma_bY\rangle.
$$
Pass this inequality to the infinite volume before imposing the cancellation and sum in $b$. Since $R(x,x)=0$, the numbers
$$
 d(x,z)=\sqrt{R(x,z)/(G(x)G(z))}
$$
are Hilbert distances, possibly zero. Indeed with any anchor $w$ the matrix with entries $(d(x,w)^2+d(z,w)^2-d(x,z)^2)/2$ is positive semidefinite by the preceding quadratic bound after division by $G$. We use only the triangle inequality.

For a hop $x,z$ with $2r\le |x|,|z|\le A'r$, $|x-z|\ge r$ and both projections onto a signed coordinate at least $2r$, reflect through that coordinate at height $r$. Cauchy–Schwarz by reflection positivity gives
$$
 R(x,z)^2 \le h(2r)
 \langle\sigma_x\sigma_z\sigma_{\theta x}\sigma_{\theta z}\rangle
 \lesssim h(r) g(r)^2.
$$
All four sites are pairwise separated by at least $r$, so the last step uses the Lebowitz pairing bound and (2). Thus each such hop costs $d\lesssim_{A'}(\sqrt{h(r)}/g(r))^{1/2}$.

Connect each endpoint to $Dr$ times a signed maximal axis of that endpoint, with $D=\lceil A\rceil+2$. These are valid hops. Connect two different nonopposite axis tips $Dr b,Dr b'$ by $Dr(b+b')$ in two hops. For opposite axes use a third axis perpendicular to both and repeat this construction. Equal tips need no hop. Thus at most six hops suffice and $A'=D$ works throughout. The triangle inequality with (2) proves (7).

## 4. Conclusion and logarithmic density

Apply (7) to $a-u,y-u$ in (6) with $A=3L+4$. Then $g(r)\lesssim B(Lr)\sqrt{h(r)}$. By (2), $B(Lr)\lesssim_L B(r)$, using $B(r)\gtrsim r^3g(r)^2$ for the last annulus. Also
$$
 B(r)\lesssim 1+\sum_{j=1}^r j^2\min\{j^{-1},r^2g(r)j^{-2}\}^2
 \lesssim r^2 g(r).
$$
Split at $j=r^2g(r)$, using $r^2g(r)\gtrsim1$ by (2). This proves (1).

For $4<\gamma<9$, $\tau>0$, let $M_\gamma(R)=\max_{4\le r\le R}r^\gamma h(r)$ and
$\mathcal E=\{R\ge4:M_\gamma(R)\le R^{\gamma+\tau} h(R)\}$. Then
$$
 \liminf_{X\to\infty}\frac{1}{\log X}
 \sum_{\substack{4\le R\le X\\R\in\mathcal E}}\frac1R
 \ \ge\ \frac{\gamma-4}{\gamma-1}.                            \tag{8}
$$
Indeed $M_\gamma(R)\gtrsim R^{\gamma-4}$ by (1), so apply W Lemma 3.5(a). This last input uses the relative energy decay W Lemma 3.4(b).

**Example for the rotation exponent.** Take $\gamma=8$ and $\tau=1/1800$. W Theorem 1.1(a) gives exponent $23/4500-1/1800>1/220$ for the separately normalized energy pair, uniformly on every compact separated set on these radii of lower logarithmic density at least $4/7$. Keeping $\gamma$ fixed slightly closer to nine gives a density arbitrarily close to $5/8$, with a smaller positive exponent and a correspondingly smaller $\tau$.

The same density improvement applies at the near-record scales required in W Theorem 1.6 or [#12656](https://github.com/OpenRSI-Foundation/physics-commons/issues/12656), with their respective geometries, normalizations and choices of $\tau$. No angle restriction appears in the size estimate (7). We do not deduce a rotation error on the whole shell from this size estimate.

Finally, if $g(r)=r^{-p+o(1)}$ for $1\le p\le3/2$, summation gives $B(r)\le r^{3-2p+o(1)}$, including at the endpoint. Hence $h(r)\ge r^{-2(3-p)+o(1)}$. The exponent implication $E\le3-p$ for $h=r^{-2E+o(1)}$ also appears in [Goel, Remark 1.4](https://hexagonmath.org/pdf/2612.04100v2#page=5) by a different argument. See the [proof of Proposition 3.29, p. 18](https://hexagonmath.org/pdf/2612.04100v2#page=18), using $m(t)\ge ct^{1/2}$, $m(t)^2=t^{\nu p+o(1)}$ and $\nu=1/(3-E)$. The present bound (1) needs neither exponent to exist.
