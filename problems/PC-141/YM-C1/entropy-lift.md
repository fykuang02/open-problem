# Full-link logarithmic Sobolev inequality through Wilson coupling 0.7264

Consider the rectangular periodic four-dimensional lattice with all periods even and at least four. On the positive links take $SU(2)$ variables, using the inverse on reversal. Multiply product Haar probability by the normalized exponential of
$$
 S=\sum_p a_p\,\operatorname{Re}\operatorname{Tr}U_p/2,\qquad |a_p|\le a=.7264,
$$
counting each elementary plaquette once without orientation. The real coefficients may vary independently. Write $\mu$ for the law. For every smooth real function of all links, the proposed estimate is
$$
 \operatorname{Ent}_\mu(f^2)\le 2D_{\rm HS}\sum_e\mu|\nabla_e^{\rm HS} f|^2,
 \qquad D_{\rm HS}=4\cdot10^{10}.
$$
Here $\operatorname{Ent}_\lambda u=\lambda(u\log u)-(\lambda u)\log(\lambda u)$ with $0\log0=0$, and the metric is $\operatorname{Re}\operatorname{Tr}(X^*Y)$. In the isotropic convention $\beta_W=4\beta$ this covers $|\beta|\le .1816$. The result concerns fixed lattice spacing. Its constant is chosen for a short, uniform verification.

We use the analytic inputs and geometry of [Shen, #15961](https://github.com/Brandon3555-ops/pc141-ym-c1/tree/94bf321d3dd0b0d0fab01d7a8373ddd51778ff37) and [Chen, #14808](https://github.com/Greninja933/pc-141-ym-c1-entropy/blob/553ebe61fcfafae130ece9eaa5eef243c762686f/proof.md) as specified below. The [review of Chen §6](https://github.com/OpenRSI-Foundation/physics-commons/issues/14808#issuecomment-8219423178) identified a Cauchy–Schwarz loss and a matrix-index problem. Here an arbitrary fixed order already gives a finite bound. We sharpen it by counting first visits under one fixed walk before averaging over orders. The two path weights enter different factors of Cauchy–Schwarz. We use none of Chen (17)–(20).

## 1. Alternating conditionals and the score estimate

Use the unit round metric on $SU(2)=S^3$ until the last conversion. Split the links into base and fiber as in [Shen's setup](https://github.com/Brandon3555-ops/pc141-ym-c1/blob/94bf321d3dd0b0d0fab01d7a8373ddd51778ff37/setup.md). At a fixed base and with arbitrary fiber pins, write $\lambda$ for the remaining conditional fiber law. On each free color $A$ the conditional law given its complement is a product of linearly tilted spheres. Let $\mathsf E_A$ integrate that color. For $g$ smooth on the product of free balls, with $\mathcal L_j(g)$ as in [the conditional proof](pinned.md), we use a refinement of Chen (16),
$$
 \frac{|\lambda[f^2(g-\mathsf E_A g)]|}{2\sqrt{\lambda f^2}}
 \ \le\ \frac1{\sqrt3}\sum_{j\in A}\mathcal L_j(g)\sqrt{\lambda|\nabla_j f|^2}.   \tag{1}
$$
We take $f$ strictly positive throughout, then use $\sqrt{f^2+\varepsilon}$ and pass to zero. To see (1), keep the other color fixed and telescope the commuting one-site averages acting on $g$. Each difference is $u-\mathsf E_j u$ with oscillation in $j$ at most $2\mathcal L_j(g)$ by the chord bound. Center $u$ at the midpoint of its range. With $m=\sqrt{\mathsf E_j f^2}$ and $r=\mathsf E_j f$, Cauchy–Schwarz gives
$$
 \mathsf E_j|f^2-m^2|\le
 \sqrt{(2m^2-2mr)(2m^2+2mr)}
 =2m\sqrt{\operatorname{Var}_j f}.
$$
Use the round tilted-sphere Poincaré constant $1/3$ from Shen's setup and integrate by Cauchy–Schwarz.

Suppose $g$ depends on a single color, and set $g_0=g$, $g_{n+1}=\mathsf E_{A_n}g_n$ with alternating colors, integrating the initial color first. Then
$$
 \mathcal L(g_n)\le C y^n\mathcal L(g),\qquad y=.99965,
 \quad \mathcal L(g)^2=\sum_j \mathcal L_j(g)^2                              \tag{2}
$$
by [the conditional proof, (7)](pinned.md), with $C=1.57$ for pins and $C=1.5$ without pins. In every fixed finite volume, (2) implies that the oscillation tends to zero by summing coordinatewise chord bounds. Conditional updates preserve $\lambda g$. Thus $\operatorname{Cov}_\lambda(f^2,g)$ is the sum over $n\ge0$ of $\lambda[f^2(g_n-g_{n+1})]$.

## 2. Separate the two walks in the entropy chain rule

Expose the fiber spins in any fixed order. At the step exposing $i$, freeze the spins through $i$, let $\lambda$ be the law of the remaining spins, and put $F_i=(\lambda f^2)^{1/2}$. For any unit tangent at $i$, differentiate under the integral to bound the absolute derivative of $F_i$ by
$$
 \sqrt{\lambda|\nabla_i f|^2}
  +\frac{|\operatorname{Cov}_\lambda(f^2,g)|}{2\sqrt{\lambda f^2}},
 \qquad g=\partial_i S .
$$
The constant part of $g$ drops out. Its variable part is linear in at most six free neighbors of $i$, all of one color, and $\mathcal L(g)\le\sqrt6 a$.

Let $A$ now denote the simple random walk on the **original** six-regular fiber graph. Its transition matrix does not depend on any pins or couplings. Put $e_j=\lambda|\nabla_j f|^2$ for the current conditional energies. Insert (6) of [the conditional proof](pinned.md) into (1). For each $n$ the sum over paths from $j$ to $l\in N(i)$ is bounded after removing $C y^n/\sqrt3$ by
$$
 \sum_{\omega}\sqrt{p(\omega)}\,\mathcal L_l(g)\sqrt{6^{-n}e_j}
 \le
 \left(\sum_\omega p(\omega)\mathcal L_l(g)^2\right)^{1/2}
 \left(\sum_\omega 6^{-n}e_j\right)^{1/2}.
$$
All vertices of the paths, including $j,l$, must be free. The first factor is at most $\sqrt6 a$ by summing the reverse row probabilities at each $l$. In the second factor append one edge from $l$ to $i$, now using only the fixed walk. If $\mathcal U_i$ is the set of sites later than $i$, we obtain
$$
 |\nabla_i F_i|\le
 \sqrt{\lambda|\nabla_i f|^2}
   +6a C/\sqrt3\sum_{n\ge0} y^n
    \left(\sum_j e_j\,\Pr_j\{X_0,\ldots,X_n\in\mathcal U_i,\ X_{n+1}=i\}\right)^{1/2}. \tag{3}
$$
Here $X$ follows $A$ from $j$. Allowing all edges, even those of zero coupling, in this last probability is an upper bound. All estimates hold uniformly in the exposing direction. There is no use of a column sum for the pinned walk.

Write $\nu$ for the fiber law given the base and $\mathcal E_F=\sum_j\nu|\nabla_j f|^2$. Sum the integrated squares of the square roots in (3) over $i$. At fixed order, conditional expectation removes $\lambda$ by the tower property. Dropping the free-set restriction leaves a total at most $\mathcal E_F$ for each $n$ because the walk has only one endpoint. Thus even a fixed exposure order would cost at most $(1-y)^{-1}$ in the geometric sum after the $L^2$ triangle inequality.

For a better bound average the squared norms over an independent uniform permutation of the exposure order. For each walk let $R_m$ be the number of distinct vertices through step $m$ including $X_0$. Given the walk, its endpoint $i$ must be new and the earliest in the permutation among all visited vertices. Thus the summed, averaged square at time $n$ equals
$$
 \sum_j \nu|\nabla_j f|^2 z_{n,j},\qquad
 z_{n,j}=E_j\frac{\mathbf 1_{\{X_{n+1}\notin\{X_0,\ldots,X_n\}\}}}{R_{n+1}} .
$$
On each path the $k$-th distinct vertex cannot appear before step $k-1$, so
$$
 \sum_{n\ge0} y^n z_{n,j}\le\sum_{k\ge2}y^{k-2}/k
 =[-\log(1-y)-y]/y^2<8.
$$
Apply the triangle inequality in $L^2$ over the site, order and configuration, followed by Cauchy–Schwarz over $n$ with weights $y^n$. Writing $\mathbb E_{\rm ord}$ for permutation averaging gives
$$
 \left(\mathbb E_{\rm ord}\sum_i\nu|\nabla_i F_i|^2\right)^{1/2}
 \le\left[1+\frac{6a C}{\sqrt3}\sqrt{\frac8{1-y}}\right]\sqrt{\mathcal E_F}.  \tag{4}
$$

For the distribution of spin $i$ given earlier spins, its density relative to Haar has max/min ratio at most $e^{12a}$. Indeed, changing only $i$ changes at most six terms of magnitude at most $a$ before integrating out later spins. The round Haar logarithmic Sobolev constant is at most $1/2$ by Ricci curvature 2, in the convention $\operatorname{Ent}(f^2)\le2D\,E|\nabla f|^2$. Density comparison increases it by at most the ratio, by the infimum representation of entropy using $u\log(u/c)-u+c\ge0$ over $c>0$. The entropy chain rule telescopes the expectations of $F_i^2\log F_i^2$, with each increment bounded by the conditional inequality for $F_i$. The chain rule holds in each order, so average its upper bound. By (4), since $e^{12a}<6200$, $1/\sqrt3<.58$ and $\sqrt{8/(1-y)}<152$, we may use
$$
 D_F=3100(1+6a\cdot1.57\cdot.58\cdot152)^2.                            \tag{5}
$$

## 3. Entropy on the base

Let $Z=\int e^S\,d\sigma_F$ for fiber product Haar measure, and $\bar\mu$ the base marginal proportional to $Z\,d\sigma_B$. We need the two estimates
$$
 \operatorname{osc}_e\log Z\le4A,\qquad
 \|\operatorname{Hess}\log Z\|_{\rm op}\le H,\qquad A=.05851,\quad H=5.128 .
$$
These are the expansion bounds of [Shen's base argument §1](https://github.com/Brandon3555-ops/pc141-ym-c1/blob/94bf321d3dd0b0d0fab01d7a8373ddd51778ff37/base.md) at $t=.18442$, rounding the upper bounds outward. This is an analytic input, including the marked cluster comparison from Chen §7 and Appendix A. Shen's improved three-cut Poincaré argument uses a weight fixed in advance. For entropy we use the pointwise estimate and evolving-weight calculation in Chen §8, summarized here.

For a gauge-invariant $g$, at each base edge $e$ one has
$$
 \sum_{l\ne e}\|\nabla^2_{el}g\|^2\ge \frac{13}{15}
  (\|\nabla^2_{ee}g\|^2+2|\nabla_e g|^2).                                \tag{6}
$$
Indeed differentiate the three infinitesimal gauge identities at each vertex in the directions of $e$. At an endpoint the $e$ term in its own left or right quaternionic frame has symmetric part the diagonal Hessian and skew part the matrix of cross product by $\nabla_e g$ up to sign, of squared norm $2|\nabla_e g|^2$. Denote the full norm by $D_e$. The sum of mixed block norms on the other six incident edges is at least $2D_e$. At their six distinct far endpoints the gauge identities give a sum over the 18 continuing edges, with multiplicity, at least as large. These two lists are disjoint. By simplicity and bipartiteness a repetition in the second list gives a four-cycle through $e$. There is no base plaquette, so such a cycle winds around a period four and there is at most one. The sum of squared multiplicities is at most 20. Use Cauchy–Schwarz on the weighted sum of the two lists with weights $10/13$ and $3/13$ to get (6).

For a smooth real $g$ on one round sphere,
$$
 \int e^g|\nabla^2g|^2\,d\sigma\ge \int e^g|\nabla g|^2\,d\sigma .          \tag{7}
$$
To verify this, denote the integrals with weight $e^g$ of $|\nabla^2g|^2,|\nabla g|^2,(\Delta g)^2,|\nabla g|^4,\nabla^2g(\nabla g,\nabla g),(\Delta g)|\nabla g|^2$ by $H_0,I,D_0,B_0,A_0,C_0$. Divergence and Bochner give $C_0=-B_0-2A_0$ and $H_0+2I=D_0+C_0-A_0$. Cauchy–Schwarz on the trace-free parts of the Hessian and $dg\otimes dg$ gives $(H_0-D_0/3)(2B_0/3)\ge(A_0-C_0/3)^2$. For $B_0>0$ this implies $2(H_0-I)\ge (25A_0^2+16A_0 B_0+3B_0^2)/(2B_0)\ge0$. Otherwise $g$ is constant.

Apply (7) with $g=\log u$ for a smooth positive invariant density $u$ along each edge, then compare $Z$ in that edge. The integrated diagonal Hessian sum with weight $u\,d\bar\mu$ dominates $e^{-4A}$ times the corresponding gradient energy of $g$. Adding both orders of mixed blocks via (6), the Ricci term and the lower bound $-H$ for the drift curvature gives
$$
 \bar\mu\!\left[u\left(\|\nabla^2g\|^2+(2I-\nabla^2\log Z)[\nabla g,\nabla g]\right)\right]
 \ge G\bar\mu[u|\nabla g|^2],
 \qquad G=\frac{28}{15}(3-z+z^2/2-z^3/6)-H>.08,\quad z=4A,
$$
where $I$ here denotes the identity tensor. The generator $\Delta+\nabla\log Z\cdot\nabla$ preserves invariance by gauge isometry and the gauge invariance of $Z$ under change of fiber variables. Along its heat flow entropy differentiates to minus Fisher information, whose derivative is minus twice the displayed left side by Bochner. Convergence to the mean on the compact connected base and integration give invariant logarithmic Sobolev constant $1/G$.

Average over vertex Haar gauge transformations. Entropy splits into entropy of the gauge average of $f^2$ plus averaged orbit entropy. The square root of the gauge average has gradient energy bounded by the original one by Cauchy–Schwarz and isometry. For orbit entropy apply product Haar constant $1/2$. Each vertex gradient sums four rotated edge gradients with signs and each edge has two ends. This adds at most $4$ to the logarithmic Sobolev constant. Thus $D_B=17$ suffices for arbitrary base functions.

## 4. Lifting

Write $F=(\nu f^2)^{1/2}$ on the base. As in §2 the derivative in a unit direction has a covariance term with $g=\dot S$. On the fiber balls $\mathcal L(g)\le12a$ because the matrix from the base speeds to fiber Lipschitz bounds has both row and column sums at most $12a$, using two labels per plaquette and six plaquettes per link. The first update integrates one color. The retained-color derivative of $\mathsf E_A g$ has a direct term and a kernel term. Their Euclidean norms over coordinates are bounded by $\mathcal L_{A^c}(g)$ and $(3a/2)\mathcal L_A(g)$, respectively, by the single-step squared derivative bound of Shen and degree six. Here $\mathcal L_A$ uses only the sites of $A$ in the sum of squares. Thus $\mathcal L(\mathsf E_Ag)\le\sqrt{1+(3a/2)^2}\mathcal L(g)\le(3/2)\mathcal L(g)$.

Apply (1) once to the original $g$ and then use (1)–(2) on the resulting single-color function. At each step use Cauchy–Schwarz over all fiber sites. Since $1/\sqrt3<.58$, this gives
$$
 |\nabla_B F|\le \sqrt{\nu|\nabla_B f|^2} + R_*\sqrt{\nu|\nabla_F f|^2},\qquad
 R_*=12a\cdot.58\left(1+\frac{2.25}{1-y}\right).
$$
The entropy chain rule given the base and Cauchy–Schwarz now give the round constant $D_F+D_B(1+R_*^2)$. The Hilbert–Schmidt metric is twice the unit round one. Hence the doubled constant suffices. The rational comparisons in [the check](check_pins.py) give $2[D_F+D_B(1+R_*^2)]<4\cdot10^{10}$.
