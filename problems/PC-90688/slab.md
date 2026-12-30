# A transverse average in a reflection-positive slab

We give a sufficient condition for the angular estimate in [PC-90688](https://github.com/OpenRSI-Foundation/physics-commons/issues/4789). The condition concerns prediction from an exterior. Its verification is separate from the operator argument. Let $\phi_i$ be either the spin or the centered six-bond energy, and $z_i(R)=\langle\phi_i(0)\phi_i(R e_1)\rangle^{1/2}$. Write $Q_s(x)$ for a cube of radius $s$ in maximum norm.

**Hypothesis P.** On a specified unbounded set of integer radii $R$, there is $K_R\ge1$ with $\log K_R=o(\log R)$ such that for $i=\sigma,\varepsilon$ and every integer $2\le s\le R$,
$$
 \left\| \mathbb E\left[\phi_i(0)\mid\sigma_{Q_s(0)^c}\right]\right\|_\infty
 \ \le\ K_R z_i(R) (R/s)^{D},\qquad D=12/5 .                 \tag{P}
$$
At different radii the denominators are always the actual lattice pairs. No rate of approach to a power law is required. The [rotation argument](rotation.md) uses (P). This file proves the operator estimate which makes the value $D>2$ admissible. We also explain which recent preprint assertions would suffice for (P).

## 1. Slab estimate

Use the site reflection space at height $0$ with normal $v\in\{\pm e_j,\pm e_j\pm e_l:j\ne l\}$ perpendicular to $e_3$, and transfer $T$ for translation by $v$, as in [W, Lemma 2.3](https://github.com/wwwbxy123/physics-commons-solutions/blob/fb54f634ea744f66d525a4c361557495300e6956/pc-90688/proof.md). For an observable $A$ supported at positive heights the class $[A]$ has squared norm $\langle(\Theta A)A\rangle$, with $\Theta$ reflection and complex conjugation. Here height is measured by $x\cdot v$. Fix real weights $|w(j)|\le R^{-1}{\bf1}_{|j|\le R/8}$ and a transverse vector $y\in\mathbb Z^3$, $y\cdot v=0$. Set
$$
 O(x)=\sum_j w(j)\,\phi_i(x+j e_3),\qquad
 W_{a,y}[A]=[O(av+y)\,\tau_{2av} A].
$$
For every integer $64\le a\le R$, hypothesis (P) implies that this map descends to a bounded self-adjoint operator and
$$
 \boxed{\quad \|W_{a,y}\| \le C K_R z_i(R)\,(R/a)^{19/10} . \quad}         \tag{S}
$$
The constant is uniform in the weights, transverse shift and slab. For complex powers with $\Re t\ge64$ it also follows that
$$
 \|T^{t-2}[O(2v+y)]\|\le C K_R z_i(R)
           \max\{1,(R/\Re t)^{19/10}\}.
$$
Indeed, take $a=\min(R,\lfloor \Re t\rfloor)$, use $[O(av+y)]=W_{a,y}[1]$ and contract the remaining power, with the convention $T^0=I$. At a purely imaginary power one may use the bounded Borel functional calculus with value zero at the spectral point zero when its real part vanishes, or take the norm directly using the spectral measure of $[O(2v+y)]$.

### Proof

Symmetry on the space of local observables follows by reflection about the midplane through $av$, since both fields are scalar under this reflection. In particular $\|W_{a,y} A\|^2=(A,W_{a,y}^2 A)$ in the positive semidefinite form, so null vectors are preserved. Write $W=W_{a,y}$. For any positive integer $k$, the moment $([A],W^k[A])$ is
$$
 \left\langle (\Theta A)(\tau_{2kav} A)
 \prod_{i'=1}^k O((2i'-1)av+y)\right\rangle .
$$
The index $i'$ now labels times, with the same field and weights at each time. Expand the averages using displacements $j_b\in[-R/8,R/8]\cap\mathbb Z$ for $1\le b\le k$. Their absolute weights are bounded by the product measure $\prod_b R^{-1}$ of mass at most one.

Call a time internal if its center is at maximum-norm distance at least $2R$ from both end planes. There are at most $C(1+R/a)$ other times. To internal times assign radii
$$
 s_b=\left\lfloor \frac18\min\{R,\min_{c\ne b}d_{bc}\}\right\rfloor,\qquad
 d_{bc}=\max\{2a|b-c|,|j_b-j_c|\}.
$$
The minimum over no other times is infinity. The displayed distance is exactly the maximum-norm separation. These cubes are mutually nonadjacent, contain their own fields and miss both outside factors and all other fields. Conditional on their complement they are independent by the finite-range Gibbs property. By (P), each internal factor costs at most
$$
 C K_R z_i(R)(R/a)^D\,q_b,\qquad
 q_b=\max\!\left\{(a/R)^D,\ \max_{c\ne b}(a/d_{bc})^D\right\}.
$$
Each remaining factor costs at most $12$, and the outside factors cost $\|A\|_\infty^2$. These latter costs concern at most a fixed number of times for fixed $R,a$ as $k\to\infty$.

If $I$ is the set of internal times, then
$$
 \int\prod_{b\in I}q_b\ \prod_{b=1}^k\frac{d\#(j_b)}{R}
 \ \le\ C^k (a/R)^{|I|/2}.                                    \tag{F}
$$
Here $d\#$ denotes counting on the displacement interval. To prove (F), each time chooses either the constant term or a maximizing neighbour, using a fixed tie rule. Draw an arrow from each neighbour-choosing time to its selected neighbour. Each weak component has at most one directed cycle since the outdegree is at most one. Drop one edge from every cycle, which can only increase the product. Cycles have length at least two, including two opposite arrows between a pair of vertices. If $l$ times chose the constant and $f$ edges remain, then $f\ge (|I|-l)/2$. We now sum over possible constant sets, remaining tail sets and oriented forests, ignoring every choice of discarded arrows. This is an upper bound because at any displacement the product is dominated by at least one of those forest products.

For an arrow $b\to c$ at a leaf with no incoming edge, the one-coordinate sum, uniformly in the target displacement, satisfies
$$
 \frac1R\sum_{j_b}(a/d_{bc})^D\ \le\ C_D (a/R)\, |b-c|^{1-D}.
$$
Split the sum at $|j_b-j_c|=2a|b-c|$. Successive removal of leaves integrates the forest with these costs. After integration, bound the sums over the targets by independent choices for each remaining tail. The row sums of $|b-c|^{1-D}$ are uniformly bounded since $D>2$. The sets of tails and constants cost at most $3^k$. Finally $Dl+f\ge |I|/2$, proving (F).

Take powers $k=2^j$. By iterated Cauchy–Schwarz and symmetry,
$$
 \|W[A]\|\le \|[A]\|^{1-2/k}\,([A],W^k[A])^{1/k}.
$$
Use (F), then take $j\to\infty$ at fixed $R,a,A$. The end costs disappear and $D-1/2=19/10$. This proves (S) and boundedness on the completion. Symmetry now gives self-adjointness. Translation in the transverse plane conjugates $W_{a,y}$ to the corresponding translate, and $W_{a+\ell,y}=T^\ell W_{a,y}T^\ell$ for nonnegative integer $\ell$ by definition.

The same proof works for $2<D<5/2$, giving a growth exponent $D-1/2<2$. Uniform control for arbitrary powers comes directly from conditional independence and (P). No limit theorem for moments of high or growing order is required.

## 2. Routes to the hypothesis

**All scales, conditional on preprint inputs.** The following three statements suffice.

1. The critical spin pair is $g(r)=r^{-p+o(1)}$ for $1<p<3/2$, and every individual pair of distant bonds has covariance $r^{-2E+o(1)}$ at separation $r$, with the same $E$. See [Goel 2612.03280v2, Theorem 1.1 and Proposition 3.6](https://hexagonmath.org/pdf/2612.03280v2#page=10). In particular $z_\varepsilon(r)=r^{-E+o(1)}$. The [bubble bound](bubble.md) then gives $E\le 3-p$, and even $E\le2$ suffices here.
2. The $L^2$ norm of the exterior prediction of any centered local spin-even function of fixed bounded support and norm is at most $C_\eta s^{-E+\eta}$ for all $\eta>0$. This is the critical case of [Goel, Corollary 3.3](https://hexagonmath.org/pdf/2612.03280v2#page=9).
3. For separated sets of sites, the inner assignment density given the exterior is uniformly bounded relative to its marginal when the inner diameter is comparable to or smaller than the gap. For a singleton at the center and exterior at distance $s$, the absolute log density ratio is $O(\sqrt{g(s)})$. These are special cases of [Huang 2612.02399v2, Corollary 14.10, (14.21)](https://hexagonmath.org/pdf/2612.02399v2#page=78), using [(3.9)](https://hexagonmath.org/pdf/2612.02399v2#page=21) to compare the cube average to the axial spin pair.

For the spin, statement 3 gives a uniform prediction bound $C\sqrt{g(s)}$ since its two marginal probabilities equal $1/2$. For the energy use an intermediate site shell of radius $\lfloor s/2\rfloor$. Its conditional expectation given the shell equals its prediction from the exterior starting there, by the finite-volume Gibbs property. By statement 2 the latter has $L^2$ norm at most $C_\eta s^{-E+\eta}$. By statement 3 the law of the shell given the outer exterior has bounded density with respect to its original law. Integrating the absolute value of the shell prediction gives the same bound up to a constant in $L^\infty$. Bounded $s$ cause no difficulty. In both cases, writing the field dimension as $d_i\le2$, we have $z_i(R)=R^{-d_i+o(1)}$ and a uniform bound $C_\eta s^{-d_i+\eta}$ on the left of (P). Their ratio after multiplication by $(s/R)^D$ is at most $C_\eta R^{\eta+o(1)}$, uniformly in $s\le R$. Taking the supremum gives a valid $K_R$ since $\eta>0$ was arbitrary.

**Other scale sets.** A bound by $s^{o(1)} z_i(s)$ for both prediction norms would also suffice on radii where
$\max_{4\le s\le R}s^{24/5}h(s)\le R^{24/5+o(1)} h(R)$.
The spin comparison follows from (2) of the bubble bound. For the energy, the bounded-$s$ cases follow from (1). A set of such radii of lower logarithmic density at least $4/19$ can be extracted by (8). Indeed apply (8) for $\tau=1/j$ and choose increasing thresholds after which the corresponding density up to every endpoint exceeds $4/19-1/j$. Use $\tau=1/j$ between successive thresholds. The earlier intervals have weaker requirements, so the same lower bound holds throughout each interval.

We have checked the statements and normalization needed from the cited preprints, without certifying their full proofs. Neither route above verifies (P) from established lattice estimates alone.
