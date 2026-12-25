# Fixed-order comparison on two cylinders

All estimates in this file are for one **fixed** integer $n\ge1$. We keep formal power series through degree $n$. Constants and the powers of logarithms may depend on $n$. There is no convergence claim for the matching series as $n$ tends to infinity.

The run expansion below is the fixed-order form of [Giuliani, Mastropietro and Toninelli, Proposition 4](https://arxiv.org/pdf/1406.7710). Their continuum reference interaction in (6.82) motivates the use of two chiral currents. Here both models are on the same lattice and the range of the second interaction grows with the circumference.

## 1. Conventions and statement

Use the skew matrix $K$ given by
$$
 K(x,x+e_1)=1,\qquad K(x,x+e_2)=i,\qquad
 K(p)=2i(\sin p_1+i\sin p_2).
$$
Write $S_0=\frac12\psi K\psi$ with the plus sign in the exponential. The covariance for $\widehat\psi(p)\widehat\psi(-p)$, with momentum conservation understood, is $G(p)=-1/K(p)$. Inverse Fourier transforms use $e^{ipx}$. On an infinite cylinder of even circumference $B$ give the fermion the antiperiodic horizontal momenta $(2j+1)\pi/B$ and integrate the vertical momentum on the circle. The measures are $B^{-1}\sum$ and $dp_2/(2\pi)$, respectively. All lattice momenta are modulo $2\pi$. For an interaction $U$ with zero constant term in the formal parameter, let $P_B(U)$ denote the per-site connected expansion of
$$
 \log\langle e^U\rangle_{0,B}.
$$
Concretely use connected Wick contractions, remove the overall momentum delta, and sum or integrate the independent loop momenta. This is also the limit per site of the coefficients with an additional periodic direction as its length tends to infinity through even integers. At fixed $B$ the transverse antiperiodic gap makes these Riemann sums regular. Write $\mathcal D_L P(U)=P_L(U)-P_{2L}(U)$, using **the same** coefficients and length parameters in $U$ for both cylinders.

For $o=1,2$ put $E_o(x)=K(x,x+e_o)\psi_x\psi_{x+e_o}$, using the lifted field for bonds at a seam. In this notation the coefficient is the bulk one and only the field supplies the seam sign. The interaction of interest is
$$
 V(\lambda)=\sum_{r=1}^n(e^\lambda-1)^r
     \sum_{o=1}^2\sum_x \prod_{j=0}^r E_o(x+je_{3-o})
       \pmod{\lambda^{n+1}}.                                      \tag{M1}
$$
Indeed, mark any subset of the parallel pairs present in a covering, with a factor $e^\lambda-1$ per mark. Two distinct marked squares sharing a vertex must share its matching edge. Thus a component under vertex contact is a run of consecutive squares with $r+1$ forced parallel edges. At fixed order and for $B>4n+4$ there is no cyclic run. The even Grassmann products commute and kill overlapping runs. The exponential of the sum of run weights inserts each disjoint collection once, while $e^{S_0}$ supplies the remaining matching edges. This is an identity with the signs of the chosen fermion kernel. The argument here only uses this interaction at fixed order.

Index the four zeros of $K$ by $\pi a$, $a\in\{00,11,01,10\}$. Take a real radial $C^\infty$ function $\chi$ equal to one near zero and supported in $|p|<\pi/8$. With the above Fourier convention define
$$
 \psi_a(x)=\int e^{ipx}\chi(p)\widehat\psi(\pi a+p)\,dp/(2\pi)^2,
 \qquad
 J_+=\psi_{00}\psi_{11},\qquad J_-=\psi_{01}\psi_{10}.
$$
Here and below the horizontal integral becomes the appropriate sum on a cylinder. Take another real radial $C^\infty$ function $\phi$, supported in $|q|<1$ with $\phi(0)=1$. Let $W_R$ have Fourier transform $\phi(Rq)$ in the fundamental square, extended periodically. Use **periodic** horizontal momenta for this kernel. Our reference is
$$
 V_R=\sum_{x,y}W_R(x-y)J_+(x)J_-(y).                             \tag{M2}
$$

**Comparison lemma.** Fix $0<\epsilon<1$ and set $R=L^{1-\epsilon}$. There exist formal polynomials $c(\lambda),g(\lambda)$ of degree at most $n$ without constant terms, common to both cylinders, with coefficients bounded in absolute value by $C(1+\log L)^C$, such that for $1\le m\le n$
$$
 [\lambda^m]\left(\mathcal D_L P(V(\lambda))-
        \mathcal D_L P(c(\lambda)S_0+g(\lambda)V_R)\right)
            =O(L^{-2-\epsilon/8}).                              \tag{M3}
$$
The polynomials may depend on $L,n,\epsilon$. A scalar change of Grassmann variables in finite volume gives, coefficient by coefficient,
$$
 P_B(cS_0+gV_R)=\tfrac12\log(1+c)+P_B\left(\frac{g}{(1+c)^2}V_R\right).
                                                                    \tag{M4}
$$
The scalar disappears under $\mathcal D_L$. Thus bounds on the coefficients of the reference suffice even if the matching parameters are complex and depend on the circumference.

## 2. Plane symmetries and the two local coordinates

Perform all adjustments of coefficients on the infinite plane with an infrared cutoff. The action is invariant under translations, the quarter turn $T(x_1,x_2)=(-x_2,x_1)$ and the reflection $F_j$ reversing the $j$th coordinate, the last two acting on fields by
$$
 \psi_x\longmapsto e^{i\pi/4}\psi_{Tx},\qquad
 \psi_x\longmapsto(-1)^{x_j}\psi_{F_jx}.                          \tag{M5}
$$
In particular a marked bond term goes to the corresponding bond term, including the reordering sign if the direction is reversed. These transformations preserve (M1). Under translation by $u$, the slow field $\psi_a$ acquires $(-1)^{a\cdot u}$ as well as the translation. Thus both currents have the same sign character. The rotation exchanges $01,10$ and fixes $00,11$, multiplying every field by $e^{i\pi/4}$. A reflection flips bit $j$ of every label, interchanging the two currents up to signs with product $+1$. Radiality and evenness of $W_R$ give invariance of (M2). The high and low covariances used below preserve these symmetries, so the effective actions inherit them.

Use antisymmetric momentum kernels of the effective interaction with a prefactor $1/p!$ for $p$ fields and the full translation delta removed. In any fixed order $m$ there are at most $4m$ fields. In sufficiently small corner neighborhoods the labels must sum to zero modulo two and the small momenta sum to zero. In the quadratic kernel the two corners are identical. In the ordering $(-k,k)$ the kernel is odd in the small momentum at each corner. Its constant therefore vanishes. Reflections change the sign of the coefficient of $k_j$ when bit $j$ is flipped and preserve the other coefficient. At $00$ the quarter turn gives $W_2(-Tk,Tk)=iW_2(-k,k)$. Thus the linear Taylor polynomial at every corner is one scalar multiple of the corresponding Taylor polynomial of $K$. Call this scalar the quadratic coordinate. By antisymmetry a quartic kernel evaluated at zero small momenta can be nonzero only if all four labels differ. Call its value in the order $00,11,01,10$ the quartic coordinate. These are the only two local coordinates used below. For $S_0$ the quadratic coordinate is one. For $V_R$ the quartic coordinate is one by the normalization of $\chi,\phi$.

## 3. Exact shell steps at fixed order

Choose a radial smooth $\eta$, equal to one on $|k|\le1/2$ and zero for $|k|\ge1$, and set
$$
 C_h(k)=\sum_a\eta((k-\pi a)/h),\qquad G_{>h}=(1-C_h)G .
$$
Use periodic copies and start at $h_0>0$ so small that $4n h_0<1$. Scales are $h_0, h_0/2,\ldots$. The effective interaction including its vacuum term is the formal logarithm of the Wick average of $\exp U(\psi+\xi)$ with $\xi$ of covariance $G_{>h}$. This defines each plane kernel by absolutely finite integrals of smooth functions. Going from $2h$ to $h$ uses just the covariance $(C_{2h}-C_h)G$. This identity follows by splitting every contraction into its two possible covariances, or by successive Gaussian integration. A vacuum term passes through unchanged and never enters a connected graph with another vertex.

For $p\ge2$ write $W_{p,h}^{(m)}$ for the order $m$ kernel. Use the seminorms
$$
 N_{p,j,h}(W)= h^{p/2-2+j}\sup|\partial^j W|,\qquad
            j=0,1,2,\qquad N_{p,h}=\max_{0\le j\le2} N_{p,j,h}.
                                                                    \tag{M6}
$$
Take all partial derivatives of the stated total order on the conservation plane with the last momentum eliminated. Take the supremum over corner choices and small momenta of length at most $h$ for every leg, including the last. Under a change of independent external variables only fixed constants occur. For direct restriction of a kernel to a smaller domain keep the same variables and ordering.

We record the shell estimate in detail. With $v$ vertices having leg counts $p_i$, $I$ internal lines and $p=\sum_i p_i-2I$ external legs, a connected contraction has $I-v+1$ free momenta. One can choose the non-tree lines as independent, eliminating along any spanning tree. Each free momentum is restricted by its propagator to a set of area $O(h^2)$, every propagator is $O(h^{-1})$, and each derivative on a line costs $O(h^{-1})$ extra, with unchanged support bound. All arguments of old kernels are within $2h$ of their corners. By the product rule and (M6) the undifferentiated dimensional factor is
$$
 h^{2(I-v+1)} h^{-I} \prod_i h^{2-p_i/2}=h^{2-p/2}.
$$
A derivative of total order $j$ costs at most $C h^{-j}$. Consequently each resulting seminorm is bounded by $C_n\prod_i N_{p_i,2h}(W_i)$. The number of such contractions per step at the orders in question is bounded in terms of $n$. Differences of contractions are bounded by replacing one factor by the corresponding difference and summing the resulting product bounds.

At order $m$ the output with $p$ legs equals the direct restriction of $W_{p,2h}^{(m)}$ plus an increment. The increment uses only

* several vertices, each of strictly smaller order, or
* a single vertex of order $m$ with strictly more than $p$ legs.

For direct restriction the factor in each seminorm is at most $2^{-(p/2-2+j)}$. It is at most $1/2$ for $p\ge6$, for $p=4$ and $j\ge1$, and for $p=2$ and $j=2$. For the other seminorms it suffices to bound the local coordinates. In fact Taylor's formula along the segment to zero small momenta controls $N_{4,0,h}$ by the quartic coordinate and $N_{4,1,h}$, and controls $N_{2,0,h},N_{2,1,h}$ by the quadratic coordinate and $N_{2,2,h}$. The coordinates have restriction factor one.

It follows that if all starting seminorms are at most polynomial in $1+\log L$, the same holds after $O(\log L)$ steps. To see this, induct on $m$ and within that order descend in $p$. The increment is polynomially bounded by the preceding estimates. The contracting seminorms sum a geometric series and each local coordinate costs at most an additional factor $O(1+\log L)$. In particular this applies to (M1) starting at $h_0$, since only fixed-range vertices and a smooth high propagator occur there.

## 4. Starting bounds for the smeared reference

Take $h_R$ in the dyadic sequence with $(2R)^{-1}<h_R\le R^{-1}$. We need the starting bound for $cS_0+gV_R$ at $h_R$, assuming its coefficients are at most polynomial in $1+\log L$. This does require a check because the range of the reference grows. Use the original connected contractions with covariance $G_{>h_R}$, before any shell expansion.

First consider a term containing $s\ge1$ vertices $V_R$. Split each into two currents joined by a transfer line of momentum $q$ and weight $\phi(Rq)$. The transfer is between the **small** momenta, since the sum of the two corner labels in either current is $11$. It is restricted to $|q|\le1/R$. The two fields in a current have distinct corners. Each propagator connects equal corner labels whenever both endpoints are so localized.

For counting, suppress two-leg kinetic insertions. Along a contracted edge each extra kinetic insertion with a propagator gives a bounded factor $K G_{>h_R}=-(1-C_{h_R})$ up to sign. The same bound applies on a leg ending in an external field through such insertions. Each derivative of these factors costs at most $C R$. With the transfer lines temporarily removed the currents now form $p/2$ open chains and $b$ closed loops, with an isolated current having two external legs counted as a chain of length one. A one-current loop vanishes by disjoint corner supports. The graph on the $d=p/2+b$ components joined by the $s$ transfers is connected. Momentum conservation on each component is a signed incidence constraint on the transfers, with the external small momenta as inhomogeneous terms. Hence there are $s-d+1$ free transfers, by solving on a spanning tree. There is additionally one free fermion momentum for every closed loop. These changes of integration variables have unit Jacobian in absolute value. Equivalently one routes the momentum along each chain or loop, solves the transfer constraints, and leaves one starting momentum for each loop. In particular, upon orienting a closed loop, each outgoing momentum equals the previous one shifted by a signed transfer. Closing the loop constrains only the sum of shifts and leaves its starting momentum free. The same counting holds modulo $2\pi$ since the tree equations have coefficients $\pm1$ on the eliminated variables.

A chain of $r$ currents costs at most $C_n R^{r-1}$. A loop of $r\ge2$ currents costs at most $C_n R^{r-2}(1+\log R)$ after integrating its fermion momentum. Indeed each line is bounded by $C/(h_R+\operatorname{dist}(k,\pi\{0,1\}^2))$. Apply Hölder's inequality with $r$ equal exponents to the translates or reflections of this function. The integral of its $r$th power is bounded by $C_n R^{r-2}(1+\log R)$. The same proof works after differentiating by external momenta, with a cost $C_n R$ per derivative on any factor, including the constrained transfer weights. The cutoff on the free transfers gives area $O(R^{-2})$ per transfer. Since there are $2s$ current vertices, the resulting power before derivatives is
$$
 R^{2s-p/2-2b} R^{-2(s-d+1)}=R^{p/2-2}.                         \tag{M7}
$$
If there are only kinetic insertions, the sole connected term with external legs is a chain with $p=2$. Its kernel is $K$ times bounded factors of the type above, so it is $O(h_R)$ on the external set, with derivatives costing $O(1/h_R)$ per order relative to that bound. We conclude that (M6) at $h_R$ has the required polynomial logarithmic bound for the reference as well. No estimate here requires an infrared limit for a massless plane vacuum integral.

## 5. Matching by adjusting the bare coefficients

Set $\delta=\epsilon/(16(n+1))$ and take a dyadic $h_*$ with
$$
 \tfrac12 L^{-1+\delta}<h_*\le L^{-1+\delta}.
$$
For large $L$ we have $h_*<h_R$. Choose the coefficients of $g,c$ successively in increasing order $m$. After the lower orders are set, temporarily put $g_m=c_m=0$, where subscripts denote Taylor coefficients. The two coordinates of both models at $h_*$ are polynomially bounded in $1+\log L$ by Sections 3 and 4. Changing the coefficient of order $m$ adds just the high-mode Wick average of the new bare vertex at that order, since another vertex would raise the order. A change $g_m V_R$ adds $g_m$ to the quartic coordinate and no quadratic term, since no two of its four corner labels agree. A change $c_m S_0$ adds $c_m$ to the quadratic coordinate and no quartic term. This determines polynomially bounded coefficients making both coordinates identical at $h_*$. The procedure leaves all lower orders unchanged.

As a check, $g_1=-32$ in these conventions. The two orientations in (M1) give $2\psi_x\psi_{x+e_1}\psi_{x+e_2}\psi_{x+e_1+e_2}$ per square. Its value in the quartic coordinate is twice the determinant of the sign matrix $((-1)^{a\cdot u})$ with row offsets $u$ ordered as $00,10,01,11$ and columns $a$ as $00,11,01,10$. That determinant is $-16$. Single-vertex contractions cannot change the four-leg part.

Write $\Delta W$ for the difference of the two plane effective kernels. We claim at every dyadic $h_*\le h\le h_R$ that
$$
 N_{p,h}(\Delta W_{p,h}^{(m)})
    \le C(1+\log L)^C(Rh)^{1/2},\qquad p\ge2,\quad m\le n.        \tag{M8}
$$
Again induct on $m$ and, at that order, descend in $p$. By Section 3 the difference of increments in a step from $2h$ to $h$ obeys (M8) from the previously controlled kernels. In a product use (M8) for the one difference and the polynomial logarithmic bounds for the rest. At $h_R$ the bound itself holds by those logarithmic bounds and $Rh_R>1/2$. For the contracting seminorms iterate forward from $h_R$. The resulting geometric series converges since $2^{1/2}/2<1$. For the quartic and quadratic coordinates sum the differences of increments **backward** from their matched values at $h_*$. Their increments obey the same bound because their dimensions in (M6) are zero. The sum over $h_*\le t\le h$ of $(Rt)^{1/2}$ is at most $C(Rh)^{1/2}$. Taylor's formula now gives the remaining seminorms, proving (M8).

This two-sided argument allows the coefficients at the starting scale to differ by logarithmic factors. In particular it does not assume that a quartic coupling has a limiting value along a trajectory.

## 6. Recovering the finite-size terms

We explain why the plane matching suffices despite the absence of quarter-turn symmetry on a long cylinder. On either cylinder split $G=G_{>h_*}+C_{h_*}G$. Expand the high part first. For the effective kernels at $h_*$, including the vacuum per site, replacing the high contractions by the plane contractions at the same external momenta costs $O(L^{-A})$ for any fixed $A$. Here are details of this replacement.

Go back to the fixed-order diagrams in the bare vertices. After solving momentum conservation on a spanning tree of each connected diagram, independent loop momenta on the cylinder have the antiperiodic horizontal grid. Every dependent line has the correct grid. Cutting its tree edge, count the external legs on one side plus the non-tree lines crossing the cut. This number is odd since all original valences are even and exactly one tree edge crosses. Thus the solved momentum is a signed sum of an odd number of antiperiodic momenta. All vertex factors are smooth periodic functions of their arguments, with derivatives of order $j$ bounded by $C_{n,j}(1+\log L)^C(1+R)^j$. In particular the projection onto corners and the transfer weight in (M2) use the restrictions of the same periodic functions as on the plane. The full delta at that vertex is ordinary momentum conservation since the four corner shifts sum to zero modulo $2\pi$. Each high propagator has derivative bounds $C_j h_*^{-1-j}$. These give integrand bounds after $j$ derivatives in a free horizontal momentum of
$$
 C_{n,j}(1+\log L)^C h_*^{-2n-j},
$$
since $R h_*\le1$ and the number of internal lines is at most $2n$. Replace grids by integrals one at a time. The Fourier series bound on the error for one grid, by integrating by parts $j\ge2$ times, is at most
$$
 C_{n,j}(1+\log L)^C h_*^{-2n}(B h_*)^{-j}.
$$
It is uniform in all other momenta, including external ones. Since $B=L$ or $2L$ and $B h_*\ge L^\delta/2$, $j$ can be chosen to give the claimed arbitrary power. Diagrams without loops require no replacement.

The resulting high vacuum term of each model is independent of $B$ and cancels in $\mathcal D_L$. All remaining connected vacuum diagrams use low propagators and vertices with at least two legs. Replacing the vertices by the plane ones costs an arbitrarily small inverse power even after these contractions, since there are at most $2n$ lines of size at most $CL$ on either antiperiodic grid. We can therefore use (M8) for the difference of their values.

In a low vacuum contraction with $v$ vertices and $I\le2n$ lines, each of the $I-v+1$ independent momenta has measure $O(h_*^2)$ on the support of its line. Indeed the horizontal grid has $O(B h_*)$ points there. Each line costs $CL$ since the grid misses both horizontal zeros by at least $\pi/B$. With $\sum p_i=2I$, the product of the vertex dimensions in (M6) is $h_*^{2v-I}$. Use (M8) on one vertex of a telescoped difference of products. The sum of differences at order $m$ is bounded by
$$
 C(1+\log L)^C h_*^2 (L h_*)^{2n}(R h_*)^{1/2}
 \le C'(1+\log L)^C L^{-2-\epsilon/2+(2n+5/2)\delta}.          \tag{M9}
$$
This is $O(L^{-2-\epsilon/8})$ with the chosen $\delta$. Applying this estimate to both circumferences gives (M3).

The proof uses only finite-order power counting, symmetry and smooth Fourier estimates. A separate uniform analyticity argument is needed to deduce a statement at fixed nonzero coupling.
