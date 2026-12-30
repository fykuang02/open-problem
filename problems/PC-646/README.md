# A two-copy patch comparison for an Ising interface

[3D Ising block C1](https://openrsi.foundation/openrsi-physics/ising-3d/C1/) · [PC-646](https://openrsi.foundation/openrsi-physics/commons/p/PC-000646/) · Research note, 30 December 2026.

**Result.** In the zero-field nearest-neighbour ferromagnet on the cubic lattice with unit couplings, a Gibbs state breaking translation symmetry exists for every
$$
 \beta\ge b=\frac{136337}{312500}=0.4362784 .
$$
We obtain a uniform positive magnetization jump across the horizontal Dobrushin interface. The same local comparison extends the positive step free energy and the existence of a (001) facet to this range, using the strip and surface-tension results specified below. This gives an upper bound on the proposed roughening point **if it exists**. Neither existence of a sharp transition nor invariance of all states close to the bulk critical point follows.

**Prior results.** We use Xinyi Bai's [#8404](https://github.com/OpenRSI-Foundation/physics-commons/issues/8404) ([fixed proof and data](https://github.com/wwwbxy123/physics-commons-solutions/tree/60de687e474c616cc0d6d96372c62b27e7dae640/pc-646), denoted B) for the slab reduction, hyperedges, diamond geometry and collar. We use Y. Sultan Abylkairov's [#12729](https://github.com/OpenRSI-Foundation/physics-commons/issues/12729) ([fixed proof](https://github.com/sultan11th/physics-commons-research/tree/bf23002cf4d0170e26b36e0da57ba909ed25521a/pc-646-c1), denoted A) for the boundary-ratio argument and its consequences. They cover all $\beta\ge0.4366$ for the respective conclusions. We need only the closed interval $[b,0.4366]$.

**New step.** A comparison of normalized expectations can be tested *before* summing out the other patches. The exterior still has nonnegative spin-product couplings. An exact sign test then uses one product of two boundary weights at a time. The former mixed-difference hypothesis fails strictly for our two weights. We also provide a separate arithmetic derivation of the rectangular estimates on the extended interval. No simulation or conformal bootstrap inputs enter the bound.

The underlying two-copy method is related to the Ginibre and Wells comparison framework discussed by [Madrid, Simon and Wells, §2](https://arxiv.org/abs/2201.10128). For fixed $t$ the product of $(s_i+t_i s_i')$ once on $S$ and twice off $S$ isolates $s'=st$ and gives a positive multiple of the character $s_S$. Our sign condition retains just the sector needed by the normalized expectation difference. We use this test explicitly for the two 12-spin boundary weights and the sequential replacement argument.

## 1. Local replacement

For a spin vector $s$ put $s_T=\prod_{i\in T}s_i$, with empty product one. Let $W,V$ be strictly positive and even on a finite set of boundary spins $B$. For every vector $t\in\{\pm1\}^B$ impose
$$
 F(t,S)=\sum_s s_S W(s)V(st)\ \ge0
 \qquad (|S|\ {\rm even},\ t_S=-1).                              \tag{1}
$$
Here $st$ is the coordinatewise product. Attach any other spins and set $E(\sigma)=\sum_T J_T\sigma_T$ on the resulting set $L\supset B$, with nonnegative nonconstant coefficients. Use the weight $e^E$ times the indicated boundary weight. Then for **every** $A\subset L$,
$$
 \langle\sigma_A\rangle_W\ \ge\ \langle\sigma_A\rangle_V .         \tag{2}
$$

Indeed multiply the difference by both partition functions and use the bijection $(\sigma,\sigma')=(\sigma,\sigma t)$ now with $t$ on $L$. The summand is
$$
 (1-t_A)\sigma_A W(\sigma_B)V((\sigma t)_B)
 \exp\!\left(\sum_T J_T(1+t_T)\sigma_T\right).
$$
Subscripts on the weight arguments denote restrictions. For fixed $t$, expand the exponential using $\cosh u+\sigma_T\sinh u$ for each monomial. Each resulting coefficient is nonnegative and its monomial $\sigma_R$ has $t_R=1$ by multiplication. Summing spins off $B$ gives zero unless $S=A\triangle R\subset B$. Only $t_A=-1$ matters, so $t_S=-1$. For odd $|S|$ the remaining sum is zero by evenness and otherwise (1) applies. This proves (2).

The exterior may contain other patches as long as their original spins and nonnegative couplings are kept. After each replacement restore the interior of the new patch. A sign assumption on the logarithm of any *decimated* exterior weight would be an additional restriction. We never make it.

## 2. From the slab to the comparison

Use B §3 and A §§2–4. In a finite base $U$ with a one-site exterior ring, the three free layers give the midplane potential
$$
 \beta\sum_{\{x,y\}}s_xs_y+M_U(s),\quad
 M_U(s)=\log Z_U(s)+\log Z_U(-s).
$$
The bonds include ring contacts. The auxiliary single-layer partition function $Z_U(s)$ has plus exterior, coupling $\beta$, and site fields $\beta(1+s_x)$. The all-plus midplane ring gives a lower bound on the Dobrushin mean (B Proposition 3.1, A Lemma 3.3). For a step in the ring, A Lemmas 3.1–3.2 reduce the ratio to slab ratios. In a slab ratio identify the two classes of ring sites with two ghost spins $p,q$. For an even weight on all spins the ratio of opposite to equal fixed ghosts is
$$
 R=\frac{1-\langle\sigma_p\sigma_q\rangle}{1+\langle\sigma_p\sigma_q\rangle}
$$
when both ghosts are free in the expectation. For means with all-plus ring use one free ghost $p$ and observable $\sigma_x\sigma_p$.

Take diamonds $D_c=\{x:\|x-c\|_1\le3\}$ at centres $(3,0)+\mathbb Z(3,3)+\mathbb Z(3,-3)$. Write $H_c$ for the 13 interior sites. The other 12 sites form the boundary. The coordinates $(x_1+x_2,x_1-x_2)$ turn the diamonds into a square tiling of side six. Every bond is in exactly one diamond. Distinct diamonds meet along a side of four sites, in one corner, or not at all. The origin lies on the grid and is never eliminated.

Choose a finite set of diamonds with union $\Omega$ with $\Omega+[-9,9]^2\subset U$ (lattice points), as in B Lemma 5.2 for a square, or take all diamonds at maximum-norm distance at least 13 from $U^c$ for ratios. This covers every bond at distance at least 20, since the diamond diameter is six. From the first interval of B's numerical data take the 48 shapes with translation and square symmetries and weights $c_Q=2^{-32}c_{\rm int}$. Include each distinct image once. Let $\phi_Q$ indicate unanimity. Take $G=\sum_{|Q\cap\Omega|\ge2}c_Q\phi_Q$. All shapes fit a $4\times4$ square.

For $D_{xy}f=f(++)+f(--)-f(+-)-f(-+)$ the [rectangular calculation](arithmetic.md) gives, for each displacement in the shapes, a box $P$ satisfying
$$
 D_{xy} M_P(s)\ \ge\ \sum_{Q\ni x,y} c_Q D_{xy}\phi_Q(s)
 \quad (0.43627\le\beta\le0.4366).                              \tag{3}
$$
The rectangle extends at most six sites beyond the pair, so it fits inside $U$ for pairs in the selected hyperedges. Localization uses the double integral of the spin covariance as the two fields vary from zero to $2\beta$. FKG makes it nonnegative and GHS makes it decrease when the other fields are raised. Pinning outside $P$ gives a lower bound, for both terms of $M_U$. Thus $M_U-G$ is even and supermodular. A Lemma 2.1 applies to a nonnegative combination of unanimity terms, including the pair couplings up to constants. It lets us replace $M_U$ by $G$ for a lower bound on the mean and an upper bound on $R$.

Prune each hyperedge to patches as in B §5 and A Proposition 4.3(b). For $T\subset Q$ write $p_Q(T)=2^{|T|-|Q|}\phi_T$ when $|T|\ge2$ and zero otherwise. Use
$$
 h_{Q,D}=p_Q(Q\cap D)-\tfrac12\sum_{\Sigma\ {\rm side\ of}\ D}p_Q(Q\cap\Sigma).
$$
Each even monomial of degree at least two in $\phi_Q$ has coefficient $2^{1-|Q|}$. Its fraction in one patch is zero, one half on a side, or one for other contained supports. A support of size at least two lies on at most one side, shared by at most two selected patches. Thus every patch separately has nonnegative nonconstant coefficients and summing the patches takes at most the available coefficient. GKS permits the pruning and the decrease to $b$ on all patch bonds.

## 3. New patch and infinite volume

Order the six bond orbits under the eight square symmetries about the centre by the representatives
$$
\begin{array}{cc|cc|cc}
(-3,0)&(-2,0)&(-2,-1)&(-1,-1)&(-2,-1)&(-2,0)\\
(-2,0)&(-1,0)&(-1,-1)&(-1,0)&(-1,0)&(0,0)
\end{array}
$$
in row-major order, one pair per orbit. Their sizes are $4,8,8,4,8,4$. Choose
$$
 10^8 K=(44001964,44003844,43978335,44260155,44212754,43966805).
$$
At a fixed boundary let $W$ be the interior sum of the exponential of $b\sum_{e\in D}\sigma_e+\sum_Q c_Qh_{Q,D}$ and $V$ the analogous sum with only $\sum_{e\in D}K_e\sigma_e$. Here $\sigma_e$ is the product at the two ends.

The [integer calculation](arithmetic.md) proves (1) in all 304,128 reduced tests, and also proves a negative mixed difference of $\log W-\log V$. Apply (2) successively to the selected diamonds. Every other factor is still a ferromagnetic spin-product interaction, and the mean at the origin and both ghost observables avoid every interior. Thus the original mean dominates and the original ratio is bounded above by their planar counterparts, with periodic $K$ on the selected bonds and $\beta$ elsewhere.

On the 18-site period torus let $Z_{uv}$ twist the two period directions by signs $(-1)^u,(-1)^v$. The same calculation gives $Z_{00}>Z_{01}+Z_{10}+Z_{11}$. The high-temperature expansion gives twice the nontrivial minus the trivial homology weight up to a positive factor. By the [Cimasoni–Duminil-Copin criterion](https://arxiv.org/abs/1209.0951) as used in B Proposition 6.1 and A Proposition 4.4 the periodic model has positive plus magnetization $m_K(0)$ and the dual exponential estimate (EXP) of A.

For clarity, in $U=[-n,n]^2$, $n\ge18$, choose B's centres $(3p,3q)$ with $|p|,|q|\le 2\lfloor(n-12)/6\rfloor$ in the stated coset. B Lemma 5.2 gives all bonds of $\Omega$ and disjoint outward rays to the plus ring of length at most 18, one per inner boundary vertex. Delete all other exterior bonds by GKS. Summing a ray gives a field at least $(\tanh b)^{18}$. There are at most three missing neighbours per boundary vertex. Thus the fields dominate $\alpha$ times the fields of a periodic plus exterior, where $\alpha=\min(1,(\tanh b)^{18}/(3\max K_e))>0$. GHS concavity on this nonnegative field ray and zero mean at zero field give a lower bound $\alpha m_K(0)>0$ by volume monotonicity. Spin flip and reflection across the split give the opposite bound in the adjacent layer of the symmetric Dobrushin box. Any subsequential limit is Gibbs by finite range and has distinct means on the two adjacent levels. For larger $\beta$ use B Theorem 1.1.

For the step conclusion, take exactly the diamonds of A Proposition 4.3. Its ratio conclusion now holds for this $K$, with the same collar of width 20 and strictly positive bounds on all its couplings. The strip estimate and passage to the step and surface-tension limits in A §§5–7 therefore apply without any change of those hypotheses. For the reduced step cost of A (including the inverse temperature, taking the liminf in its specified box order) this gives $\tau^{\rm step}(e_1)\ge \tau_K(e_1)>0$ and the (001) facet. Above the new interval use A Theorem B. This last implication relies on the cited strip and surface-tension results, independently of the magnetization proof.

## Reproduction

See [arithmetic.md](arithmetic.md) for the data link, checks, interval proof and arithmetic budgets. The model, shape data, six couplings and trial threshold fix every numerical input. They specify a sufficient inequality. There is no extrapolation to a numerical roughening temperature.

The [independent audit](REFEREE.md) and [second implementation](check_referee.py) use a separate patch expansion and a different torus basis. [Recorded checks](checks.txt) include the nine integer rectangles, the weakest sign and the negative controls.

## Research record

[Work log](log.md) · [Redacted trajectory](trace/README.md) · [Dated excerpts](trace/events.jsonl)

First obtain the pinned input as described in [arithmetic.md](arithmetic.md). The complete integer pass is the slow step. See [checks.txt](checks.txt).

~~~text
python -I -B -OO verify.py certificate.json
python -I -B -OO integer_boxes.py certificate.json
python -I -B -OO check_referee.py . certificate.json
~~~
