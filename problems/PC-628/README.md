# PC-628 · A dilute obstruction on connected shells of a smooth square-box gas

**Partial result, on the obstruction side.** I give a family in which a whole range of intermediate energies fails to be ergodic, even for observables symmetric under particle permutations. The energy shells are connected. Arbitrarily close encounters and the noncircular parts of the walls are energetically accessible. The perturbative region is a set of well-separated annuli inside the box, while the pair force need not be small near encounters.

Fix any $\alpha>0$, $N\ge2$. There is $R_0(N,\alpha)$ such that for every $R\ge R_0$ and every
$$
 E\in [N,2N],\qquad {\rm dist}(E,\mathbb Z)\ge 1/4,
$$
the following system has at least $N+1$ disjoint, permutation-invariant, flow-invariant sets of normalized Liouville measure at least $c(N,\alpha)>0$ each. In particular this holds on $[N+1/3,N+2/3]$. The constants are uniform over the indicated energies and sufficiently large boxes at fixed $N,\alpha$. No claim is made about fixed density as $N$ grows or about ergodicity for other walls.

## 1. Potentials

Take unit masses in $(-R,R)^2$, with
$$
 H=\sum_{i=1}^N\left(\tfrac12|p_i|^2+W_\delta(q_i/R)\right)
   +\sum_{i<j} V(|q_i-q_j|),\qquad
 V(s)=(1+s^2)^{-\alpha}.
$$
The pair strength and range parameter are fixed. This smooth soft core has strictly outward force at every positive separation. Write $r=|y|$ and set
$$
\begin{aligned}
 B(t)&=\begin{cases}\exp(-1/t)&t>0,\\0&t\le0,\end{cases}\\
 \chi(r)&=\frac{B(r-1/3)}{B(r-1/3)+B(1/2-r)},\\
 W_\delta(y)&=\chi(r)\big(4r^4+\delta y_1^4\big)
       +\sum_{j=1}^2\frac{B(|y_j|-7/10)}{1-y_j^2}.
\end{aligned}
$$
One explicit choice is $\delta=R^{-2}$. In fact all $0<\delta\le\delta_0(N,\alpha)$ work with a sufficiently small fixed $\delta_0$. The wall is smooth, flat in the central disk, increases strictly along every ray outside that disk, and diverges at the square's sides. The anisotropy acts also on the annuli used below. The construction does not rely on a conserved angular momentum of the gas.

[Rom-Kedar and Turaev](https://arxiv.org/pdf/2208.14993) obtain stable motions including in a high-energy rectangular-box regime under separability and other assumptions in Section 2.6. Here the wall is nonseparable, the energy per particle stays between one and two times the pair contact energy, and the limit used to construct the examples is dilution. The test below includes connectedness and fixed-energy measure estimates.

## 2. Regularity, connectedness and access to collisions

Write $U$ for the total potential. Consider any sequence of its critical configurations with $R\to\infty$, $0\le\delta\le1$, $U\le2N$. The scaled coordinates remain in a compact subset of the open square by divergence at the sides. Pass to subsequences on which all pair distances either tend to infinity or have finite limits. Bounded separation partitions the particles into clusters. Within each cluster, translate to one of its members and extract limiting relative positions. The wall forces are $O(1/R)$, and forces from other clusters vanish. Consequently these limiting positions are stationary for just the pair interaction in the cluster. Taking the scalar product of the stationarity equations with the positions and summing gives $\sum_{i<j}s_{ij}V'(s_{ij})=0$ there. Every summand is strictly negative at positive distance. Thus all positions in each cluster coincide in the limit.

The global virial identity at a critical point reads
$$
 \sum_i y_i\cdot\nabla W_\delta(y_i)=-\sum_{i<j}s_{ij}V'(s_{ij}),\qquad y_i=q_i/R .
$$
The right side tends to zero both at zero and at infinite separation, by the preceding classification. On the left each term is nonnegative and is positive outside $r\le1/3$. Compactness, including in $\delta$, forces the wall energies to tend to zero. Thus all limiting critical values in this energy range are integers, counting pairs internal to clusters. It follows by contradiction that the stated shells are regular for all sufficiently large $R$.

For a local minimum there cannot even be a limiting cluster of two or more particles. The Hessian of $V(|q|)$ at zero is $-2\alpha I$, all intercluster Hessians vanish in the limit, and the wall Hessians in physical coordinates are $O(R^{-2})$. Moving one particle in a nonsingleton cluster would give a negative second derivative. Therefore all local minima below $2N$ have pair separations diverging uniformly and scaled radii at most $1/3+o(1)$.

Every component of $\{U<E\}$ contains a local minimum, by compactness of its closure and the boundary value $E$. The minima are connected to a single reference configuration through paths of energy $o(1)$ in potential. Indeed first contract each minimum about the origin by a factor $1/2$ along straight rays. The wall energy stays small, and all distances still diverge. Inside the resulting disk of scaled radius less than $1/5$, choose a direction such that every separation projected on it has magnitude at least $c_N$ times that separation. Such a direction exists by excluding short arcs about the finitely many perpendiculars, taking $c_N$ small. Preserve these projected coordinates while moving the perpendicular coordinates linearly onto distinct prescribed rows equally spaced within $[-1/10,1/10]$ in scaled units, assigned by label. Now set the original projected coordinates to zero by linear interpolation. During these two moves all points stay inside $r<1/3$ and separations diverge, by the protected projections first and distinct rows second. Rotate the resulting array to a common reference orientation. This proves connectedness of $\{U<E\}$.

Over the strict sublevel the momentum fibers of the energy shell are spheres of dimension $2N-1$, parametrized by scaling the unit sphere by $\sqrt{2(E-U)}$. The $p=0$ points are in the closure by regularity. Thus the full shell is connected. Placing two particles at the same central point with the others at distinct, separated scaled points in the flat disk costs $1+o(1)$, less than $E$. Nearby configurations allow strong interactions. With one particle at $y=(0.73,0)$ and the others separated inside the disk the cost is below two for large $R$ and $0\le\delta\le1$. Both regions have open subsets on the same shell. Connectivity alone says nothing about whether trajectories travel between them.

## 3. The one-particle twist

Scale position by $R$ and use time $t/R$ so that $(y,p)$ are canonical for the rescaled equations. In $1/2<r<7/10$ the limiting one-particle Hamiltonian at $\delta=0$ is
$$
 h=\tfrac12 p_r^2+F(r),\qquad F(r)=J^2/(2r^2)+4r^4
$$
in polar coordinates with signed angular momentum $J$. At a circular orbit of radius $a$,
$$
 |J|=4a^3,\quad h_0=12a^4,\quad
 \omega^2=F''(a)=96a^2,\quad F'''(a)=-96a,\quad F''''(a)=1056 .
$$
Let $I=(2\pi)^{-1}\oint p_r\,dr$ be radial action. In actions $(I,J)$ the Hessian of $h$ at $I=0$ from the positive side is
$$
 \nabla^2 h=\frac1{a^2}
 \begin{pmatrix}
  7/6&\operatorname{sgn}(J)\sqrt6/3\\
  \operatorname{sgn}(J)\sqrt6/3&1/3
 \end{pmatrix},\qquad \det\nabla^2 h=-\frac5{18a^4}.
 \tag{1}
$$
Here is a derivation. Write $b=F'''(a), c=F''''(a)$ and introduce the signed coordinate $z$ by $F(r)-F(a)=\omega^2 z^2/2$, with $dr/dz=1$ at zero. Analytic inversion gives
$$
 r=a+z-\frac{b}{6\omega^2}z^2+
 \left(\frac{5b^2}{72\omega^4}-\frac{c}{24\omega^2}\right)z^3+O(z^4).
$$
For $e=h-h_0$ the radial action is the integral of $\sqrt{2e-\omega^2 z^2}\,(dr/dz)/\pi$ over the symmetric allowed interval. The odd terms in $dr/dz$ integrate to zero and the weighted mean of $z^2$ is $e/(2\omega^2)$. Invert the resulting analytic series in $e$ to get
$$
 h_I=\omega,\qquad h_{II}=\frac{c}{8\omega^2}-\frac{5b^2}{24\omega^4}
$$
at $I=0$. Differentiating $\omega$ and $h_0$ in $J$ gives the other entries of (1). We will only use regular tori at small **positive** $I$. The polar problem has analytic action-angle coordinates on a neighborhood of each such torus by the action-angle theorem, since the independent integrals $h,J$ have compact regular joint tori there.

One direct chart construction uses the two branches of the generating function
$$
 S=J\vartheta+\int_{r_-}^{r}p_r\,dr,\qquad
 p_r=\pm\sqrt{2(h(I,J)-F(r))},
$$
with the integral continued along the radial oval and $\vartheta$ the polar angle. The periods of the generating function are $2\pi I$ and $2\pi J$, so the action derivatives give angles modulo $2\pi$. Away from turning points these are local analytic canonical charts by differentiation, with $\partial_I p_r=h_I/p_r\ne0$. At a simple turning point replace $S$ by $S-p_r r$ as a function of $p_r$ using the analytic implicit equation for $r$ there. This continuation is regular since $\partial_I r=h_I/F'(r)\ne0$ at the turn. The radial angle advances once around the oval and the second angle is $\vartheta$ plus a radial shift. Thus these charts give the required analytic torus coordinates.

## 4. Fixed-energy persistence

Choose distinct energies $e_i$ in $(0.95,2.05)$ with sum $E$, for instance by adding to $E/N$ equally spaced offsets between $-1/25$ and $1/25$. Their circular radii $a_i=(e_i/12)^{1/4}$ are distinct and strictly inside $(1/2,7/10)$. Pick disjoint open annuli about those radii within the interval. For any chosen signs of the $J_i$, take sufficiently small positive radial actions and adjust $J_i$ to keep the respective $e_i$ fixed. This is possible since $(h_0)_J\ne0$. Each projected torus stays in the corresponding annulus with strictly positive distance from its boundary.

The product Hamiltonian $H_0=\sum h_i$ has invertible action Hessian by (1). The fixed-energy test also holds. Simultaneous scaling of $y,p$ by $\lambda,\lambda^2$ scales both actions by $\lambda^3$ and energy by $\lambda^4$, locally in these annuli. Thus for the full action vector $A$,
$$
 (\nabla^2 H_0)A=\tfrac13\nabla H_0,\qquad
 (\nabla H_0)^\top(\nabla^2 H_0)^{-1}\nabla H_0=4H_0\ne0 .
$$
This is precisely invertibility of the bordered Hessian. The individual circular frequency ratios need not satisfy any Diophantine condition at the chosen centers. The isoenergetic theorem uses a positive-measure subset in a neighborhood.

Use the [Broer–Huitema isoenergetic KAM theorem, Section 3, pp. 57–58](https://pure.rug.nl/ws/portalfiles/portal/3336258/1991JDiffEqBroer.pdf). In a sufficiently small analytic action-angle neighborhood with the above nondegeneracy, analytic perturbations small on a fixed complex neighborhood retain a positive-measure family of tori on the **specified energy level**. In particular a fixed positive lower bound in that chart follows by fixing a sufficiently small Diophantine constant in their measure estimate and then taking the perturbation sufficiently small.

The hypotheses are local. On our product chart the wall is polynomial and the annuli have disjoint closures after shrinking. Choose a fixed complex neighborhood so every complexified squared pair distance $\sum_k(y_{i,k}-y_{j,k})^2$ has real part bounded below by a positive constant. Thus each pair potential is analytic there with norm $O(R^{-2\alpha})$ using the right half-plane branch. The wall perturbation has norm $O(\delta)$. The flow on persistent tori is consequently confined within the original annuli, with the chosen signs of the individual angular momenta preserved for all time. Only the signs are used. The perturbation is allowed to change the angular momenta.

For uniformity near any given $E$, apply the same theorem and chart to $H+(E-E')$ at $E$ for close $E'$. This adds only a small constant to the perturbation and recovers the shell $H=E'$. Taking a finite cover of the compact energy set and the finitely many sign choices gives simultaneous thresholds. In scaled coordinates the full microcanonical mass is bounded above by a constant depending only on $N$, since integration over momenta gives a fixed multiple of $\int (E-U)_+^{N-1}dy$ on the bounded scaled box. On each compact chart the regular surface measure lower bound gives a microcanonical lower bound by the bounded Hamiltonian gradient there. The physical volume factor $R^{2N}$ cancels in normalization.

For each $m=0,\ldots,N$ take the set of trajectories on which exactly $m$ of the signed angular momenta are positive and the other $N-m$ negative at all times, with every absolute value in scaled coordinates bounded below by a small common positive constant. These are invariant measurable sets, using continuity and rational times with closed sign bounds. They are permutation-invariant, disjoint and contain the respective persistent families. This proves the claim, also after identifying particle labels.

## Reproduction and scope

Run `python -B -I -X utf8 check.py` with SymPy and mpmath. The [output](check_output.txt) includes a symbolic twist check, an independent numerical action integral, and direct tests of the finite annulus assignments and bordered Hessian. These checks do not bound the KAM smallness threshold.

The calculation excludes a family of smooth, genuinely interacting gases in the dilute regime. It gives no example of an ergodic gas, and leaves the requested existence question open.
