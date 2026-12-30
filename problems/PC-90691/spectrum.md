# Spectral inputs and the pair collision criterion

References to Bai are to [the proof in #8668](https://github.com/wwwbxy123/physics-commons-solutions/blob/587d86d031fe69d92e23f7e29b370c3ae7f7bd1e/pc-90691/proof.md). We use its results proved from (C) alone, and specify the adaptations of its §6. Reflections $\rho_i$ flip coordinate $i$, $\rho_{ij}$ interchanges coordinates $i,j$, and $P=-I$ denotes spatial inversion. Radial inversion is $\iota(x)=x/|x|^2$.

## 1. Inherited spectral bounds

This part concerns the non-Wick branch of [the dichotomy](bubble.md). Here (L) applies. In the general formulation of Bai the double-reflection cutoff is $\min(\Delta+2,3)$.

Use the radial vectors $|X\rangle$ of configurations strictly in the punctured unit ball, with
$$
 \langle X|Y\rangle=
 \prod_{y\in Y}|y|^{-p}\ S_{|X|+|Y|}(X,\iota Y),\qquad
 t^D|X\rangle=t^{|X|\Delta}|tX\rangle,\quad 0<t\le1 .
$$
The vacuum is $\Omega=|\varnothing\rangle$. Write $\mathcal H_z$ for internal parity $z=\pm$, and $\mathcal H_+^0=\mathcal H_+\ominus\mathbb R\Omega$. We use the following consequences of (C) from Bai Proposition 5.1, Lemma 5.2 and Theorems 5.3–5.4.

* The inner product is positive semidefinite. Its quotient completion carries $D\ge0$ and the orthogonal action of $O(3)$, commuting with $D$. The lower bounds on $D$ in $\mathcal H_-,\mathcal H_+^0$ are $\Delta,p$, respectively. Here $\Delta\ge1/2$. At angular spin $\ell\ge1$ the respective bounds are $\min(\Delta+\ell,\ell+1)$ and $\ell+1$.
* The one-spin map extends smoothly to 0 with Gram kernel $c(1-2z\cdot w+|z|^2|w|^2)^{-\Delta}$. Put $\sigma=|0\rangle$ and $\psi=\partial_1\partial_2|z\rangle|_{z=0}$. Their dimensions are $\Delta,\lambda=\Delta+2$, and their squared norms are $c,4\Delta(\Delta+1)c$. The mixed derivative has signs $--++$ in the order $\rho_1,\rho_2,\rho_3,\rho_{12}$.
* The $--$ sector for the first two reflections has spectral floors $\lambda$ in the internally odd sector and $3$ in the internally even sector. In particular the even sector of spin $1$ and spatial parity $+$ has floor $3$, by rotation. With $v=|e_1/2,-e_1/2\rangle-c\Omega$, Bai (5.14) gives $\langle v,t^D v\rangle\ge c_1t^{p+1}$ for some $c_1>0$. Indeed the same lower bound holds on the scalar projection.
* On the dense smoothed vector domain of Bai Lemma 5.2, $P_i$ is the infinitesimal translation, and $K_i$ the infinitesimal special conformal operator, in Bai's notation. We use the shifted adjointness formula
  $$
  \langle P_i u, E_D(J) w\rangle=\langle u,E_D(J-1) K_i w\rangle
  $$
  for bounded Borel sets $J$, and the divergence inequality (5.7) there. In particular in an angular spin $\ell\ge1$ multiplet, if the projection at $\mu-1$ of every $K_i$ image vanishes, the projection at $\mu<\ell+1$ of the multiplet vanishes. These are spectral projection statements independent of spectral type.

## 2. Low scalar pair projections

Put $J=[p,3)$ and $\nu(L)=\|E_D(L)v\|^2$. The vectors $|h,-h\rangle$ are $P$-even. Below 3 their nonvacuum components are scalars of spatial parity $+$ by §1. In fact for any $x,y$ distinct in the punctured unit ball, the positive-parity scalar projection $Q$ satisfies
$$
 Q E_D(J)|x,y\rangle= |x-y|^{D-p} E_D(J)v .                    \tag{1}
$$
To see this, for each smooth scalar test $w$ the vector $K_iw$ has spin 1 in the internally even sector. Its projection on $J-1$ vanishes since that interval is strictly below 2. Thus $\langle P_i u,E_D(J)w\rangle=0$ for all smoothed $u$. Density after scalar averaging extends this to all $w$ in the scalar sector. Apply it to two-spin test functions. It says that translating both spin positions together differentiates (the left of) (1) to zero in distributions. Differences fixed, the allowed midpoints range over an intersection of two open balls with at most two points removed, hence connected. Distributional constancy along the midpoint, first on product neighborhoods and then by continuity in both variables, gives (1) at the centered pair. Rotations and dilation of the centered pair give the right side. For distances greater than one use inverse dilation restricted to the bounded spectral interval.

## 3. From a single collision to absence of an atom

The radial formula gives
$$
 t^{-p}\langle v,t^D v\rangle =
 2^{2p}\left[S_4(-te_1/2,te_1/2,-2e_1,2e_1)-
 S_2(-te_1/2,te_1/2)S_2(-2e_1,2e_1)\right].
$$
Dilating all positions by $1/2$ absorbs $2^{2p}$ and gives the expression in (N) with $a=t/4$. By the spectral theorem the limit on the left is $\nu(\{p\})$. Therefore (N) is equivalent to $E_D(\{p\})v=0$, and by (1) it eliminates the $p$ projection of every two-spin state. Here even the spin-1 sector lies strictly above $p$.

For completeness the reduction from two spins to arbitrary even lists is given next. It follows the argument in [Huang v1, Lemma 2.3, (2.15)](https://hexagonmath.org/pdf/2612.02399v1#page=17) used in [Goel §A, pp. 27–28](https://hexagonmath.org/pdf/2612.03280v2#page=27). We need only vanishing after division by $t^p$. On a finite graph let $S(A)$ be a spin moment and $W(A)$ the Wick sum of products of two-point functions. For disjoint even lists $A,B$ of distinct sites,
$$
 0\le S(AB)-S(A)S(B)
 \le 2^{|A|+|B|}
 \sum_{a\ne c\in A,\ b\ne d\in B}
 W((A\setminus\{a,c\})(B\setminus\{b,d\}))
 \operatorname{Cov}(\sigma_a\sigma_c,\sigma_b\sigma_d).       \tag{2}
$$

Here are details of the bound. Give a current $n$ on edges weight $\prod_e K_e^{n_e}/n_e!$, sources the odd degree vertices, and normalize by the sourceless partition sum. The exponential series identifies the mass at sources $A$ with $S(A)$. In a pair of currents, holding edge totals fixed and labeling the copies makes each allocation equiprobable. Switching colors along paths exchanges any source subset with even cardinality in each component of the sum. This gives (i) the common Wick upper bound, by choosing the partner of one source in its component in the $(A,\varnothing)$ ensemble and summing over possible partners, then iterating, (ii) Griffiths monotonicity by the same switch for two lists, and (iii) the covariance on the left of (2) as the mass at $(AB,\varnothing)$ where some component contains an odd number of $B$ labels.

Sum over possible intersections $I$ of one such component with $AB$. Both $I$ and its complement in $AB$ contain odd numbers from each list. Switch $I$ to the second current. Expose the selected component with both currents and vacant cut. On its complement the partition factor is the square of the sourceless partition sum there times the remaining spin moment, before division by the fixed full normalization. Expand the latter by Wick domination, retaining one cross pair $c,d$ in each matching and bounding all other pair factors by their full-graph values. The retained two-point factor represents the remaining sources $cd$ on that complement. Sum back, dropping every restriction except that the component of $c,d$ misses $I$. Now expose this latter component and repeat the Wick reduction on its complement for $I$, retaining a cross pair $a,b$. Summing again gives at most the mass at $(cd,ab)$ with these two pairs disconnected. Switching the second pair to the first shows this is at most the covariance on the right of (2). Each discarded matching belongs to the displayed Wick sum, and the choice of $I$ costs at most the prefactor. This proves (2).

Pass to infinite volume, then to the separated-point limit. For a fixed even list $X$ in the ball, put $A=tX$, $B=\iota X$. Each pair covariance across the two lists is $o(1)$ by the radial formula, the spectral floor $p$ and absence of the pair atom. The Wick sum in (2) costs $O(t^{-(|X|-2)\Delta})$ by counting inner pairs, and the radial prefactor gives $t^{|X|\Delta}$. Thus
$$
 \langle X^\circ,t^D X^\circ\rangle=o(t^p),\qquad
 X^\circ=|X\rangle-\langle\Omega|X\rangle\Omega.
$$
Consequently $E_D(\{p\})\mathcal H_+^0=0$ by density. Conversely this implies (N). This argument allows accumulation at $p$.

## 4. Uniqueness of the odd bottom and the invariant threshold direction

Use Bai (5.16) on two replicas in the case of odd numbers of both the sum and the difference fields. Their monomial $A$ splits into $A_\pm$ under the first replica flip. At identity rotation the inequality reads
$$
 \langle A_-,(t^D\otimes t^D) A_-\rangle
 \le \langle A_+,(t^D\otimes t^D) A_+\rangle .
$$
The plus vector belongs to the even-even sector orthogonal to the double vacuum. The right side is $o(t^p)$ by §3 and the spectral theorem. The minus vectors linearly span a dense subspace of $\bigwedge^2\mathcal H_-$, by inverting the replica sum and difference basis at distinct points and projecting. Their spectral projection at $p$ vanishes. Two independent eigenvectors at $\Delta$ would have a nonzero wedge at $p$. Hence $\ker(D-\Delta)\cap\mathcal H_-=\mathbb R\sigma$.

Set $V=\ker(D-\lambda)\cap\mathcal H_-^{--}$ and let $P_G$ average over $G_0=\{1,\rho_3,\rho_{12},\rho_3\rho_{12}\}$. Then
$$
 P_G V=\mathbb R\psi.                                         \tag{3}
$$
This is the representation argument of Bai Theorem 6.1, Step 1, with the preceding uniqueness in place of a strict gap. To detail the multiplicity point, the level $\Delta+1<2$ in odd spin-1 polar multiplets has multiplicity at most one. Indeed $E_D(\{\Delta\})K_i$ on their smoothed multiplets takes values in a single scalar, and its equivariant coefficient is a multiple of $\delta_{ij}$. The kernel of this coefficient is killed by the projection at $\Delta+1$ by §1. Density after rotation averaging gives the claim. At $\lambda<3$ spin-2 positive-parity multiplets, $E_D(\{\lambda-1\})K_i$ lands in that same polar spin-1 copy, because coupling a vector with spin 2 gives only spins $1,2,3$ and the higher floors apply. The map from vector times spin 2 to spin 1 has multiplicity one. The same kernel argument gives at most one spin-2 copy. Signs $--++$ force spatial parity $+$, forbid spins 0 and 1, and at spin 2 select only the $12$ component. Higher spins have floor above $\lambda$. The explicit nonzero one-spin derivative $\psi$ proves (3). No finite dimension for $V$ has been used.

## 5. Four-point smoothness from the radial representation

We give details to avoid an extra regularity assumption. Four distinct points can be put in a plane by a Möbius map of their generalized sphere. Choose a complex cross-ratio $z$ with the first two and last two points paired, permuting the points locally if necessary to ensure $z\notin[1,\infty)$. Use $\zeta=z/(1+\sqrt{1-z})^2$ with the square root of positive real part. Then $0<r=|\zeta|<1$. The pairing-normalized correlator is a function of the two cross ratios $u=|z|^2$ and $v'=|1-z|^2$, using the standard ratio $z=(z_1-z_2)(z_3-z_4)/((z_1-z_3)(z_2-z_4))$. Indeed a complex fractional linear transformation sends any three distinct points in the extended plane to any other three and fixes the fourth by $z$, with reflection allowed for conjugates. Such maps extend to Möbius maps of the ambient space. This also applies to collinear quadruples.

The configuration $(-\sqrt r\,n,\sqrt r\,n,m/\sqrt r,-m/\sqrt r)$ with $n\cdot m=\operatorname{Re}\zeta/r$ realizes these ratios since $z=4\zeta/(1+\zeta)^2$ up to conjugation. Fix $\sqrt r<a<1$ locally. For
$B_a(n)=|an,-an\rangle/S_2(an,-an)$,
the normalized four-point function is
$$
 \langle B_a(n),(r/a^2)^D B_a(m)\rangle .
$$
Decompose in angular spin $\ell$. The zonal matrix coefficient on each copy is the Legendre polynomial $P_\ell(n\cdot m)$ because $B_a(n)$ is invariant under rotations fixing $n$. This follows by the spherical harmonic addition formula. Thus the coefficient of $P_\ell$ is the integral of $(r/a^2)^d$ against a positive measure of mass $\|\Pi_\ell B_a(n)\|^2$ supported on $d\ge\ell$. The mass sum is finite. Derivatives in $r$ of fixed order cost a polynomial in $d$ on compact subintervals of $(0,a^2)$, and derivatives of $P_\ell$ on $[-1,1]$ cost $O_j((1+\ell)^{2j})$ by the polynomial Markov inequality. The exponential factor absorbs both. This gives smoothness through the endpoints in the angular variable, with derivatives from the allowed side.

For clarity $r$ and $\operatorname{Re}\zeta/r$ are smooth functions of the distance ratios also at collinearity. Away from the real line choose a branch of the nonzero imaginary part. At a real value, $\operatorname{Re}z=(1+u-v')/2$ and $(\operatorname{Im}z)^2=u-(\operatorname{Re}z)^2$. The analytic map $z\mapsto\zeta$ commutes with conjugation locally there, so $\operatorname{Re}\zeta$ and $|\zeta|^2$ are real analytic in these two real variables. The angular series can be composed term by term with the smooth configuration variables using the same uniform derivative bounds on their actual range. This proves $C^\infty$ smoothness of $S_4$ away from diagonals.
