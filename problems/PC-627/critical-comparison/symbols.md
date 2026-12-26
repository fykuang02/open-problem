# Strict comparison for finite-range scalar Fourier symbols

Let $d\ge2$. On $\mathbb Z^d$ let $A(z),B(z)$ be symmetric nonnegative finite-range coupling functions, zero at $z=0$, each with support generating $\mathbb Z^d$. Use one term $\beta J(y-x)\sigma_x\sigma_y$ per unordered pair. The Laplacian symbol is
$$
 \ell_J(p)=\sum_z J(z)(1-\cos(p\cdot z)),\qquad p\in\mathbb T^d .
$$
Suppose
$$
 D(p)=\ell_B(p)-\ell_A(p)\ge0\quad\text{everywhere},\qquad
 D\not\equiv0 .
$$
Then
$$
 \boxed{\quad \beta_c(B)<\beta_c(A).\quad}                         \tag{1}
$$
There is no restriction on additional zeros of $D$. This concerns two translation-invariant models on the **same** lattice. The two regroupings in [Strict comparison](strict.md) give matrix symbols in cell coordinates and have separate proofs there. With two ordinary nearest-neighbour vectors in the same coordinates, testing one frequency axis at a time already forces coordinatewise order.

For example on the first axis let $A$ have couplings $a,b,c$ at displacements of lengths $1,2,4$, and let $B$ have $a,b+4v,c-v$ with $a,b>0$, $0<v<c$. Take identical positive nearest-neighbour couplings on the other axes and no other bonds. The difference is $4v(1-\cos(2p_1))^2$, with zeros also at $p_1=\pi$. The conclusion rules out this order between distinct interactions both normalized to $\beta_c=1$. It does not determine their exponents.

## 1. A two-sided perturbation on one bond

On the torus $(\mathbb Z/N)^d$ use $n=N^d$ and periodize the couplings. Take $N$ larger than twice their range. Set $J_s=(1-s)A+sB$, $K=\beta J_s$, $T=\sum_i\sigma_i$, $\chi=\langle T^2\rangle/n$ and $r_{ij}=\operatorname{Cov}(\sigma_i\sigma_j,T^2)$. By [Strict comparison §1](strict.md) the numbers $r_{ij}$ are squared distances $\|v_i-v_j\|^2$. In particular, for $W=\sum_i w_i\sigma_i$ with $\sum_i w_i=0$,
$$
 -\operatorname{Cov}(W^2,T^2)=2\left\|\sum_i w_i v_i\right\|^2 .       \tag{2}
$$

Fix a bond $xy$ with $K_{xy}\ge K_0>0$. Denote $U=\sigma_x\sigma_y$ and $g=\langle U\rangle$. Assume $w$ is antisymmetric under $i\mapsto x+y-i$. This inversion preserves every scalar symmetric translation-invariant coupling and the bond $xy$, so $\langle WT\rangle=0$ even when that bond alone is changed.

For $\alpha=\tfrac14\tanh K_0$ change the measure separately by each of the densities
$$
 1+\lambda(U-g),\qquad \lambda\in\{\alpha,-\alpha\}.
$$
Indeed this density equals $(1+tU)/(1+tg)$ with $t=\lambda/(1-\lambda g)$ and $|t|\le\alpha/(1-\alpha)<\tanh K_0$. Both changes are ferromagnetic bond perturbations by $\operatorname{arctanh}t$. The signed-field inequality [Ding, Song and Sun, Corollary 1.3](https://arxiv.org/pdf/2107.09243#page=2), applied as in [Strict comparison (2)](strict.md), gives $\operatorname{Cov}_\lambda(W^2,T^2)\le0$. Transitivity of the modified model is unnecessary. Every expectation is affine in $\lambda$, hence averaging the two covariances gives exactly
$$
 \operatorname{Cov}(W^2,T^2)
       -\alpha^2\operatorname{Cov}(W^2,U)\, r_{xy}\le0 .
$$
Consequently
$$
 2\left\|\sum_i w_i v_i\right\|^2
 \ge -\alpha^2\operatorname{Cov}(W^2,U)\,r_{xy}.                    \tag{3}
$$
For $W=\sigma_x-\sigma_y$ the last covariance equals $-2(1-g^2)<0$. We need this sign for a vector $w$ in the range of the difference of Laplacians.

## 2. A spectral property of the plus state

We prove the property needed for approximation. In the infinite-volume plus state $\nu$ of a translation-invariant finite-range ferromagnet, the spectral measure of every **centered** $L^2(\nu)$ function under translations is absolutely continuous with respect to Haar measure. We give the details because the possible extra zeros in (1) make an assumption about singular spectrum consequential.

For a set $S$ of sites, let $\mathcal F_S$ be its spin sigma field, and write $E_S$ for conditional expectation under $\nu$. For boxes $\Lambda\uparrow\mathbb Z^d$,
$$
 E_{S\cup\Lambda^c} f\longrightarrow E_S f \quad\text{in }L^2(\nu)
 \qquad\text{for every }S\text{ and every }f\in L^2(\nu).             \tag{4}
$$
First take a bounded increasing local $f$ with support inside $\Lambda$. Let $H_\Lambda$ be its expectation in $\Lambda\setminus S$ with the spins in $S\cap\Lambda$ fixed to their observed values and all spins outside $\Lambda$ fixed plus. This is increasing in the observed spins. By the Gibbs conditional law and monotonicity,
$$
 E_{S\cup\Lambda^c} f\le H_\Lambda,\qquad E_S f\le H_\Lambda .
$$
The plus-boundary law $\nu_\Lambda^+$ dominates $\nu$ on $\Lambda$. Its conditional law with $S\cap\Lambda$ fixed is the one defining $H_\Lambda$. Thus
$$
 \nu(f)\le\nu(H_\Lambda)\le\nu_\Lambda^+(H_\Lambda)
      =\nu_\Lambda^+(f)\longrightarrow \nu(f).
$$
Both nonnegative differences above therefore tend to zero in $L^1$ and by boundedness in $L^2$. Increasing local functions span all local functions, for instance by products of plus-spin indicators. Density and contraction prove (4).

Order $\mathbb Z^d$ lexicographically. The differences
$$
 P_i=E_{\{j:j\le_{\rm lex} i\}}-E_{\{j:j<_{\rm lex} i\}}
$$
are pairwise orthogonal projections, carried into each other by translations. On centered functions their sum is the identity. To see completeness, first telescope the projections for the slabs $\{j:j_1\le k\}$ over $k\in\mathbb Z$. The upper limit is the full projection by exhaustion, the lower limit is expectation by (4) with $S=\varnothing$. Within a slab increment keep $S=\{j:j_1<k\}$ and telescope the sets $S\cup\{j:j_1=k,\ j_2\le l\}$ over $l\in\mathbb Z$. The lower projection tends strongly to $E_S$, since for any fixed $\Lambda$ these sets eventually lie between $S$ and $S\cup\Lambda^c$. For nested projections the squared norm of their difference applied to a vector is the difference of the squared norms. Equation (4) therefore gives the asserted strong convergence. The upper projection again follows by exhaustion. Repeat inside each fixed coordinate prefix through the last coordinate. These are orthogonal decompositions at each step, giving $\sum_i\|P_i f\|_2^2=\|f\|_2^2$ for centered $f$.

Let $\tau_i$ translate the spin at the origin to site $i$. Then $P_i=\tau_i P_0\tau_{-i}$. The isometry
$$
 f\longmapsto(\tau_{-i}P_i f)_{i\in\mathbb Z^d}
   \in\ell^2(\mathbb Z^d;\operatorname{ran}P_0)
$$
intertwines translations with ordinary shifts. Fourier transformation gives the asserted absolute continuity, with density the squared Hilbert-space norm of the Fourier transform of this sequence. In particular this applies to $\sigma_0-\nu(\sigma_0)$ without any quantitative decay hypothesis.

## 3. Local approximation in an arbitrary torus limit

Consider a sequence $N\to\infty$ with $s\in[1/3,2/3]$ and $\beta$ in a compact subinterval of $(0,\infty)$. Pass to a subsequence along which $s,\beta$ converge and all local spin laws converge to a law $\mu$ on $\mathbb Z^d$. Such subsequences exist by compactness and diagonal extraction. For every finite region, its conditional kernel depends continuously on the couplings and only on a fixed finite neighbourhood. For large $N$ that neighbourhood embeds without identifications. The conditional-expectation identities tested against local functions outside the region pass to the limit, so $\mu$ is Gibbs at the limiting couplings. It is translation invariant and spin-flip invariant.

Apply [Raoufi, Theorem 1](https://arxiv.org/pdf/1710.07608#page=3) on the locally finite amenable nearest-neighbour graph of $\mathbb Z^d$ with transitive group the translations. The interaction can extend beyond the graph edges. It is nonnegative, translation invariant, irreducible since the support generates the lattice, and summable since it is finite-range. Thus $\mu$ is a mixture of the limiting plus state $\nu$ and its spin flip. In particular all even moments of $\mu$ agree with those of $\nu$. The argument permits the limiting parameters to be ordered or critical.

Write $D$ also for the convolution operator $L_B-L_A$ and its periodizations. For every fixed displacement $y-x$ we can find real finitely supported $h_m$, antisymmetric under $i\mapsto x+y-i$, such that
$$
 W_m=\sum_i (D h_m)_i\sigma_i\longrightarrow\sigma_x-\sigma_y
       \qquad\text{in }L^2(\mu).                                  \tag{5}
$$
Indeed let $M=\max_p D(p)>0$, $b=\mathbf1_x-\mathbf1_y$ in coefficient space, and take
$$
 h_m=\frac1M\sum_{j=0}^{m-1}(I-D/M)^j b,\qquad
 b-Dh_m=(I-D/M)^m b .
$$
The support is finite for fixed $m$, and convolution by the symmetric kernel preserves antisymmetry. The error has coefficient sum zero, so one can replace each spin by its centered version under $\nu$. By §2 its squared norm is the integral of
$$
 |1-D(p)/M|^{2m}|e^{ip\cdot x}-e^{ip\cdot y}|^2
$$
against the absolutely continuous spectral measure of the centered spin. The zero set of a nonzero trigonometric polynomial is Haar-null. This follows by induction and Fubini, using any nonzero coefficient polynomial in the last variable to bound the exceptional set of earlier variables, then the finitely many roots in one variable. Dominated convergence gives (5) for $\nu$ and hence for $\mu$ by evenness.

In particular $W_m^2\to(\sigma_x-\sigma_y)^2$ in $L^1(\mu)$ by Cauchy–Schwarz. For $x\ne y$, finite energy gives $|\mu(U)|<1$, by conditioning on all spins except one endpoint and bounding its conditional mean by the hyperbolic tangent of the finite row sum. Thus
$$
 \operatorname{Cov}_\mu(W_m^2,U)\longrightarrow -2(1-\mu(U)^2)<0 .
$$
Choose **one fixed** $m$ for which this covariance is negative. Local weak convergence makes the corresponding torus covariance bounded above by a negative constant for all sufficiently large members of this subsequence. There is no passage to the limit of $T$ or of a derivative of the susceptibility here.

## 4. A uniform derivative gap

For the finite torus put
$$
 E_D=\frac1n\sum_{i,j}D_{ij}\langle v_i,v_j\rangle
     =\frac1n\sum_{\{i,j\}}(B(j-i)-A(j-i))r_{ij}\ge0 ,
$$
where the second sum is over unordered pairs. Positivity follows by Fourier diagonalization on the periodized graph. Differentiation gives $\partial_s\chi=\beta E_D$ at every $s$. We claim that on the compact parameter set of §3 there are constants $\varepsilon>0$ and $N_0$ such that
$$
 E_D\ge\varepsilon\,\partial_\beta\chi\qquad (N\ge N_0).            \tag{6}
$$

For any real, fixed, finitely supported $h$ periodized on the torus, translations and $D^2\preceq M D$ give
$$
 \left\|\sum_i (Dh)_i v_i\right\|^2\le \|h\|_1^2 M E_D .             \tag{7}
$$
Indeed $\|\sum_i D_{ji}v_i\|^2$ is independent of $j$, since the row sums vanish and these norms are determined by translation-invariant squared distances via (2). Its average is the form for $D^2$ divided by $n$, bounded by $M E_D$. Take the triangle inequality for the $h$-weighted sum of the rows.

If (6) failed we could take a sequence as in §3 with $E_D/\partial_\beta\chi\to0$. All responses are nonnegative and those of actual bonds are strictly positive by GKS and the variance term in $T^2$. Choose a displacement maximizing $r_{0y}$ among the union of the two supports and pass to a subsequence with the same choice. Set $x=0$. Since
$$
 \partial_\beta\chi=\tfrac12\sum_z J_s(z)r_{0z}
 \le \tfrac12\max\{\textstyle\sum_z A(z),\sum_z B(z)\}\,r_{xy},
$$
we have $E_D/r_{xy}\to0$. This bond has a uniform positive lower bound $K_0$ throughout the parameter set. Take the further subsequence and fixed $h_m$ of §3. Equations (3) and (7) imply
$$
 2\|h_m\|_1^2 M\,E_D/r_{xy}
 \ge -\alpha^2\operatorname{Cov}(W_m^2,U).
$$
The right side stays bounded below by a positive constant and the left tends to zero, a contradiction. This proves (6) with a possibly nonexplicit constant. In particular no compactness assumption on the normalized response matrices was needed.

## 5. Endpoint limits

For either endpoint model the transition lies in $(0,\infty)$. The high-temperature simple-path bound gives a positive lower bound. Two linearly independent displacements with positive coupling generate a square sublattice, on which the usual Peierls argument gives ordering at low temperature, and additional bonds only increase the plus magnetization. We use subcritical susceptibility finiteness and exponential decay from [Duminil-Copin and Tassion, Theorem 2.1](https://arxiv.org/pdf/1502.03050#page=9).

For clarity, the susceptibility diverges as the transition is approached from below. In the finite-set characterization in [the same proof](https://arxiv.org/pdf/1502.03050#page=10), the free exit sum
$$
 \Phi_l=\sum_{i\in C_l,\ j\notin C_l}
   G^{\rm free}_{C_l}(0,i)\tanh(\beta J(j-i)),
 \qquad C_l=[-l,l]^d\cap\mathbb Z^d ,
$$
is at least one for every $l$ at criticality. Otherwise continuity on that finite set would raise the threshold. If the range in sup norm is $R$, each $i$ contributes for at most $R$ radii, with a bounded sum of outgoing weights at any radius. Hence the infinite-volume free critical row has infinite sum by domain monotonicity. Taking first the limit from below in each finite free box and then increasing the box proves the divergence needed here.

At any fixed subcritical temperature, the torus susceptibility converges to its infinite-volume value. The plus and minus states agree since the spontaneous magnetization vanishes, so local convergence follows by the Gibbs argument of §3. Choose $l$ with $\Phi_l<1$ using exponential decay. The [first-exit inequality](../fixed-ratios/current.md) uses only a first edge out of the set and applies with these finite-range jumps. On sufficiently large tori it bounds the total row sum by the free row sum in $C_l$ divided by $1-\Phi_l$. The tail at periodic sup distance at least $k>l+R$ is at most $\Phi_l$ times the tail at distance at least $k-l-R$. Iteration gives uniform summability, proving convergence.

Finally put $\beta_*=\beta_c(A)$, use the compact interval $[\beta_*/2,\beta_*]$ in (6), and take $\eta=\min(\beta_*/2,\beta_*\varepsilon/2)>0$. As in [Strict comparison §4](strict.md), begin at $\beta_0\in[3\beta_*/4,\beta_*)$, decrease $\beta$ at speed $\eta$ only for $1/3\le s\le2/3$, and hold it fixed elsewhere. Along the path $\chi$ is nondecreasing by (6) and $\partial_s\chi=\beta E_D\ge0$. Thus $\chi_{B,N}(\beta_0-\eta/3)\ge\chi_{A,N}(\beta_0)$ for all sufficiently large $N$. If $\beta_c(B)>\beta_*-\eta/3$, both endpoints are subcritical at each fixed $\beta_0$. Passing first to infinite volume and then increasing $\beta_0$ to $\beta_*$ contradicts divergence on the right and boundedness on the left. This proves (1).
