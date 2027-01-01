# A lower temperature from paired entropy corrections

This note concerns [PC-4354, H6](https://openrsi.foundation/openrsi-physics/hubbard-2d/H6/). The starting data are Xiao Huang's [#9451](https://github.com/OpenRSI-Foundation/physics-commons/issues/9451), pinned at [a9416299d5095362c8142459847914a8b165cf0d](https://github.com/xiaohuang-6/pc-4354-h6-l5-dressed-0245/tree/a9416299d5095362c8142459847914a8b165cf0d). The proofs of the undressed rotation, dressed rotation and temperature interpolation are due respectively to [#5393](https://github.com/OpenRSI-Foundation/physics-commons/issues/5393), Jiewen Wang's [#6249](https://github.com/OpenRSI-Foundation/physics-commons/issues/6249) and [#6492](https://github.com/OpenRSI-Foundation/physics-commons/issues/6492). We use only the two-field data in folders c and d of #9451. We give an independent certificate for the change in its energy–entropy terms under cooling.

## 1. Inputs and scope

Take hopping one on an even periodic square and onsite repulsion eight. With $e$ running over nearest-neighbor directions, $\eta_{\pm e_1}=1$, $\eta_{\pm e_2}=-1$, put
$$
H=-\sum_{\langle ij\rangle,\sigma}(c^\dagger_{i\sigma}c_{j\sigma}+\mathrm{h.c.})+8D,\qquad
D=\sum_i n_{i\uparrow}n_{i\downarrow},
\qquad
\Delta_i=\frac1{4\sqrt2}\sum_e\eta_e
(c_{i\uparrow}c_{i+e,\downarrow}-c_{i\downarrow}c_{i+e,\uparrow}).
$$
Use the nearest-image distance $r$. The exact finite bounds in this directory enter the written proof of
$$
|\langle \Delta_i^\dagger\Delta_j\rangle|\le C(1+r)^{-\lambda/4}
$$
in every fixed pair of spin counts. Convex mixtures give the same bound at fixed total count or with either one or two chemical potentials. The parameters $T_0,\lambda$ and numerical verdict are in [the summary](README.md). The constant is uniform in side length, spin counts and $T\ge T_0$. Its value is nonconstructive.

Here is the analytic input, specifying how the earlier proofs are used. Write $F_j=\sum_\sigma c^\dagger_{0\sigma}c_{e_j,\sigma}$, $K_j=F_j+F_j^\dagger$, $J_j=F_j-F_j^\dagger$, $B_j=-[D,J_j]$, $\widehat B_j=\sum_v\tau_v B_j$, $\delta=[H,\cdot]$. In local commutators the sum is finite. Take $a=-176/4096$ and define
$$
Q=\sum_{j=1}^2(K_j-2a[\widehat B_j,J_j]+a^2[\widehat B_j,\delta B_j]).
$$
Fix $t=245/1000$ and $u=319/1000$. On $[T_0,u]$ it suffices to show
$$
\omega(Q)<b(T):=\frac{16T}{\pi\lambda} \tag{1}
$$
for all translation-, square-symmetry-, and conjugation-invariant infinite-volume states satisfying the two-field tests below. At unequal fields there is no spin-interchange symmetry within a state.

For precision, the [rotation proof](https://github.com/fykuang02/PC-4354-H6/blob/v3/spin-window/review/ROTATION.md) §§1–5 applies with this amplitude and $q=\lambda/8$. All estimates use only a fixed positive lower temperature and $|a|,q\le1$. The logarithmic profile gives $W=\sum_i w_i=4\pi\log(r/(4a_0))+O(1)$, $\sum_i|w_{i+v}-w_i|=O_v(1)$ and $\sum_i w_i\|[H_s-H,\tau_i A]\|=O_A(1)$ for the interpolating Hamiltonian $H_s$, $0\le s\le1$. A bond crossing a cutoff is included in the last estimate using $w_i+q^{-2}\sum_j(\phi_{i+e_j}-\phi_i)^2$. The [angular argument](https://github.com/fykuang02/PC-4354-H6/blob/v3/spin-window/review/ANGULAR.md) applies because the rechecked norm sum $N$ of #9451 satisfies $N<128T_0/(\pi\lambda^2)$. [The envelope checker](verify.py) verifies this strict inequality. A bound $\langle\sum_iw_i\tau_i Q\rangle_{H_s}\le b(T)W+O(1)$ therefore yields exponent
$4q-\pi q^2 b(T)/T=\lambda/4$.
To see the precise margin in the rectangular partition version of that proof, the independent [four-site angular check](../../spin-window/review/verify_angular.py) gives componentwise row sums $(12,8,8,12)$ and $(224,208,208,224)$, before insertion of the amplitude. Thus $N\le 2+80|a|+864a^2$. The envelope checker verifies $\lambda^2(2+80|a|+864a^2)/(128T_0)<(99/100)^2/4$. This permits the heat kernel estimate with exponent at most $1/4$ even after paying for discarded boundaries. Only the componentwise row sums are reused from the four-site check. Its final printed scalar norm is at a different amplitude.
At $T\ge u$, §6 of the rotation proof gives $u\pi/4>\lambda/4$ with zero dressing. These are comparisons in the target spin sector.

For the reduction to (1) one may use [the two-field derivation](../REDUCTION.md), §§1–4 and the endpoint argument of §5, with $a,q,[T_0,u]$ as above. We recall the ingredients to make the dependence on the parameters clear.

* Violation with unbounded excess forces $W\to\infty$. Normalized weighted states along a convergent subsequence give translation invariance, $\omega(Q)\ge b(T)$, and the neutral thermal tests by the preceding weighted commutator bound. Both spin counts are preserved by all neutral test operators.
* For $[N_\sigma,P]=-h_\sigma P$, let $p(P)=\omega(P^\dagger P)$ and $r(P)=\omega(PP^\dagger)$. The tests are $\omega(P^\dagger\delta P)+(\mu\cdot h)p(P)\ge T\Lambda_x(P;Z)$ with a real left hand side. Use the scalar bracket $(1+x)p(P)-e^x r(P)$ or the seven-vector bracket of §2 below. Initially $h=0$. In a finite-volume Gibbs eigenbasis the scalar bracket follows from $-\log z\ge1-z$ for $z=e^x p_{\rm final}/p_{\rm initial}$. The auxiliary bracket follows by completing squares for each transition and using the checked logarithm inequality.
* Take an extreme maximizing state of these affine neutral tests. Spatial averages of neutral operators converge strongly to central operators in its cyclic representation. Their commutators with $H$ converge strongly to zero by applying the scalar test at $x=0$ to sums of two self-adjoint averages with a complex coefficient. Weighting the tests by polynomials of these central averages and using extremality gives factorization of spatial means. This step requires no pointwise clustering.
* For each spin separately, apply the scalar test to $X(\tau_vY)^\dagger$ and spatially average $v$ for $X,Y$ lowering that spin by one. Write $d(Y)=\omega(Y^\dagger\delta Y)$ and $e(Y)=\omega(Y\delta(Y^\dagger))$. Then $l(X)\le u_*(Y)$ where $l(Y)=-d(Y)/p(Y)+T\log(p(Y)/r(Y))$ and $u_*(Y)=e(Y)/r(Y)+T\log(p(Y)/r(Y))$ whenever both masses are positive. At interior spin densities, a local annihilator has both masses positive. For its polynomials in $\delta$, direct and reverse spectral measures exist by finite compressions, with exponential moments from $\|\delta^k c_{0\sigma}\|\le80^k k!$. Polynomial approximation of a common interval indicator in the two measures weighted by $1+\omega_{\rm freq}^2$ makes $u_*(Y)-l(Y)$ arbitrarily small, as detailed in §4 of the derivation. Hence $\mu_\sigma=\sup l=\inf u_*$ is finite. Attaching a translated reference adjoint to all the tested vectors and shifting $x$ by $\log(r(Y)/p(Y))$ gives the charged tests after averaging and taking the infimum. Use $u_*(Y^\dagger)=-l(Y)$ for negative charges. These two numbers $\mu_\sigma$ work simultaneously for all the tested operators. Only unit charges are required. Now average the state over lattice symmetries and conjugation. At an endpoint spin density the dressed terms vanish and $\omega(Q)\le8/\pi^2<b(T)$ by the single-species band estimate.

Consequently a strict bound (1) contradicts failure of the radial estimate. The compactness argument is why strict margins suffice without a rate of convergence.

## 2. Positive identities at two temperatures

Fix a field cell and a finite vertex $\mu=(\mu_\uparrow,\mu_\downarrow)$. The pinned energy–entropy data use $h$ equal to a signed unit coordinate. The checker implements direct and reverse products of character-projected operators, divided by the order of the character group. For example, the direct entry is
$\sum_g\chi(g)\omega(O_i^\dagger g O_j)$ by symmetry. The reverse entry has $(g O_j) O_i^\dagger$ in that order. The direct commutator entry replaces $g O_j$ by $\delta(g O_j)$. Thus the maps $G,R,C$ used below give exactly these expectation values on Gram matrices.

For the auxiliary bracket take $\epsilon=10^{-9},w_0=1/64$ and the seven dyadic pairs $w_j,s_j$ of #9451. With
$$
\Lambda_x=(x-\epsilon+w_0)p(P)-w_0e^x r(P)
+\sum_jw_j[p(Z_j)-e^x r(Z_j)-p(P-Z_j)/s_j],
$$
the test is the nonnegativity in expectation of
$$
E(T,\mu)=P^\dagger\delta P+(\mu\cdot h)P^\dagger P-T\Lambda_x.
$$
In expressions for operators, read $p,r$ as the corresponding direct and reverse products. For the single-column data subtract $\epsilon p(P)$ from the scalar bracket. The exact quadrature check is
$$
-\log z+\epsilon\ge w_0(1-z)+\sum_j w_j (1-z)/(1-s_j+s_j z),\quad z>0 .
$$
The [finite proof](https://github.com/fykuang02/PC-4354-H6/blob/v3/spin-window/review/FINITE.md) §§1–2 explains the integer polynomial sign tests and completion of squares. The same calculation runs before the contractions here.

For $T=t,u$ we round the coefficient of each product upward separately, enclosing $e^x$ first and then taking a ceiling in units of $1/D_*$ where $D_*=1000\cdot2^{43}$. The chemical term is exact at all vertices. This yields $\overline E_T\ge E(T,\mu)$ in the positive-square order. Use the original vectors divided by $2^{34}$. The common scale is $\mathcal D=2^{68}D_*$. In particular the signed stationary multipliers have integer scale $2^{34}D_*$. Recompute the identity
$$
-Q=\mathcal S_T+\overline E_T+\mathcal C_T+r_T \tag{2}
$$
modulo the specified projection and spatial symmetries. Here the bar includes the sum over all energy–entropy rows, $\mathcal S_T$ is a sum of squares, $\mathcal C_T$ is a stationary commutator combination and $r_T$ is the recomputed remainder. Write $k_T$ for an upper bound on the negative projected remainder, computed in §4.

For clarity, the spin projection $\mathcal P$ on zero spin-projection operators averages conjugation by rotations, with normalized Haar weight $1+3\cos\theta$ for the polar Euler angle $\theta$. On the zero magnetic component of rank $j$, the angle dependence is the Legendre polynomial of degree $j$, so integration retains exactly ranks zero and one. The positive and negative masses are $4/3$ and $1/3$. The checker tests purity of the spin representations. A spinor gives only ranks zero and one in each product, as does its energy test since $H$ is invariant. For spin-one highest weight $X$, writing $X_0=[S^-,X]/\sqrt2$, the combination $4X^\dagger X+2 X_0^\dagger X_0$ has weights $(4,2,0)$, with vanishing rank-two part. The lowest-weight case follows by spin exchange. Stationary commutators project to stationary commutators because $H$ commutes with rotations and the projected operator is neutral. The twice-raised rows used to reduce the residual have no component of rank below two. Thus only $r_T$ in (2) needs a signed projection estimate. No spin invariance of the state at unequal fields is used.

## 3. Cooling by paired Gram matrices

Hold all test vectors fixed within a cell. Let $E_0$ be their formal sum omitting all entropy terms, including the chemical term in the remaining energy. Set
$$
L=\frac{E_0-\overline E_t}{t}.
$$
The symbol $E_0$ is algebraic. No thermal inequality is invoked at temperature zero. At $T=t-\delta>0$,
$$
\overline E_t+\delta L
= E(T,\mu)+(T/t)(\overline E_t-E(t,\mu)).
$$
The right side is nonnegative in the tested state at $T$. Consequently (2) at $t$ implies
$$
\omega(Q)\le k_t+\delta\,\gamma,\qquad \omega(L)\le\gamma . \tag{3}
$$
Here $L$ is independent of $\mu$ because the two chemical terms cancel exactly.

The gain over coefficientwise estimation comes from pairing rows built from annihilators and their adjoints. In a block of odd operators $O$, write the two aggregate coefficient matrices of $L$ as $A,B$ for the direct and reverse products, incorporating adjoint rows with their roles exchanged. Choose positive additions $U^\top U,V^\top V$ so that
$$
A+U^\top U\ \simeq\ B+V^\top V .
$$
If these were equal, their common matrix would multiply the anticommutator. Disjoint odd contributions would cancel outright. For the present rows each monomial before character summation lives on one site or a nearest-neighbor bond. A pair of overlapping bonds fits into a star of five sites. This observation guides the construction and entails no exact equality assumption.

To propose the additions, form a positive weight matrix $W$ from anticommutators in a product state with probabilities per spin $0.35$ and double occupancy $0.022$. Let $F=W^{1/2}(A-B)W^{1/2}$. Use the positive and negative parts of $F$ conjugated by $W^{-1/2}$, putting the negative part on the direct side and the positive part on the reverse side. Clip small eigenvalues of $W$ for this proposal and round square factors in units of $2^{-28}$. The verifier then contracts **the original signed terms** of $L$ and the proposed positive additions, all separately in integers. It does not require any accuracy from the proposal, nor any identity matching the two operator lists. Both additions use the direct and reverse maps of a tested spinor block. They are positive in expectation and unchanged by $\mathcal P$.

For the resulting operator, lift each canonical word and its Hermitian part by averaging over translations and square symmetries that fit it into $\{0,\pm e_1,\pm e_2\}$. This preserves its expectation. The number of such placements, counting repeated rotations, divides 80 for the retained words, as explicitly checked. Charge the full absolute coefficient of every omitted word and the absolute rounding error of every retained coefficient in units $2^{-37}$. The resulting Hermitian matrix has denominator $160\cdot2^{37}$. Its upper eigenvalue in each spin-count block is verified as in §4. The sum of that upper bound and all errors is the value $\gamma$ in (3).

## 4. Remainders and integer eigenvalue checks

The canonical word for two increasing lists $P,Q$ is $M=c_P^\dagger c_Q$ with the annihilators also in increasing order. For $P=Q$ of length $m$, subtract $(-1)^{m(m-1)/2}I/2$ from every nonconstant word. This centers a signed occupation projection. For $P\ne Q$, $M$ is a partial isometry with orthogonal initial and final spaces, so $(M+M^\dagger)/2$ already has norm at most $1/2$. Thus for $r=\sum r_M M$ the basic bound is
$$
k=-r_I-\frac12\sum_{P=Q\ne\emptyset}(-1)^{m(m-1)/2}r_M
+\frac56\sum_{M\ne I}|r_M| . \tag{4}
$$
This uses the mass $5/3$ of the absolute spin weight. It is applied after spin elimination, taking the Hermitian part since the state is real on real operators.

For two corners we also bound the negative residual in groups. Put all terms fitting a $3\times2$ rectangle there, then all remaining terms fitting a line of six sites on that line. Group the others by their support up to translation and the square symmetries. Each group of at most five sites and both initial groups are lifted separately, averaging over all fitting placements for each word. The residual terms inside each group are taken before the projection $\mathcal P$. For a lifted Hermitian operator $A$ with $\lambda_{\max}(A)\le h$ and $\lambda_{\max}(-A)\le l$,
$$
\omega(\mathcal P A)\le (4h+l)/3 .
$$
Take the better of this and (4) termwise summed within the group. All other groups use (4). For these clusters both placements of the Hermitian part are rounded in units $2^{-51}$ and their total absolute coefficient error is included.

Here are implementation details for verification. For a sorted word with $|P|=|Q|=m$, each admissible input occupation set is $Q\cup S$ with $S$ disjoint from $P\cup Q$. Its output is $P\cup S$. The sign is
$$
(-1)^{m(m-1)/2+\sum_{i\in P\triangle Q}\#\{s\in S:s<i\}}
$$
times the two sorting signs after remapping sites. This follows by applying the annihilators and creators from right to left. The star routine instead applies one mode at a time. Each full matrix is checked symmetric and block diagonal in the two spin counts.

The spectral checker for a rational block $M$ proposes an integer matrix $Y$ approximating a multiple $V$ of a square root of $hI-M$. Since $YY^\top/V^2\ge0$,
$$
\lambda_{\max}(M)\le \max_i\left[B_{ii}+\sum_{j\ne i}|B_{ij}|\right],
\qquad B=M+YY^\top/V^2 .
$$
The proposed $h$ has no role in acceptance. $V$ is $2^{24}$ on the star and $2^{27}$ on the residual clusters. Some small terms use the same bound with $Y=0$. All actual comparisons, coefficient errors and row bounds are integer or rational. The code asserts bounds on every signed 64-bit product sum before use. The inherited Gram computation splits inputs into a high and low part at 17 bits, with at most 400 rows and absolute original entries below $2^{42}$. A difference of two entries gives high part at most $2^{26}$, hence $400\cdot2^{52}<2^{61}$. Sparse contractions use signed 30-bit pieces with total absolute table coefficients below $2^{31}$. Recombination and the final projection use Python integers.

## 5. Cover and inference

For $T\in[t,u]$ use ordinary interpolation of the two positive identities (2) with the fixed tests and separate squared and stationary terms at either end. For $T\in[T_0,t]$ use (3). Interpolate the finite vertices at the selected $T$ before applying the energy–entropy test. This works because all vectors within a cell coincide and its chemical terms are affine. Along an unbounded ray the checker verifies the signs of the charge coefficients so that the vertex expression exceeds the actual one by positive squares. For the symmetric strip cells the two sets of tests are identical under spin exchange, allowing the convex hull with the reflected vertices. This means applying spin exchange to all terms of a vertex identity and averaging the identities, without assuming equal spin densities. For other cells the reflected region is covered separately. The particle–hole transformation maps the two fields to $(8-\mu_\uparrow,8-\mu_\downarrow)$ and fixes $Q$. Exact polygon clipping therefore proves the global cover by considering $\mu_\uparrow\ge\mu_\downarrow$ and $\mu_\uparrow+\mu_\downarrow\le8$. The checker's box of size 100 contains every finite vertex strictly inside. For a point outside the box in this wedge, simultaneous coordinate clamping to the box stays inside the wedge. Any cell covering a clamped point on a face extends along the corresponding outward coordinate rays, by the construction of its clipped hull including the reflected rays.

The resulting endpoint bounds are affine on each temperature interval. Strict inequalities against $16T/(\pi\lambda)$ at the three knots suffice. This proves (1) and gives the stated decay. The finite computation verifies the algebraic bounds. The infinite-volume argument is a written proof for expert review.

## 6. A limitation of fixed-coefficient extrapolation

At the first vertex of f_s4, retain all energy–entropy vectors, positive squares and stationary terms from (2) at $t$, with the rounding used here. For a method bounding the residual plus the temperature correction by an operator upper bound in all translation-invariant stationary states, the vacuum gives a necessary lower bound. The constant part of $-r_t$ is above $1.24615$ and $\langle L\rangle_{\rm vac}>-0.598$. At $T=0.20$ any such uniform estimate must therefore exceed
$$
1.24615-0.045\cdot0.598>1.2192>16\cdot0.20/\pi.
$$
Positive additions to $L$ or stationary commutators cannot escape this test. The obstruction also applies to a joint operator bound on $-r_t+(t-T)L$ under the same restriction. The vacuum serves only as a test of that operator bound. It does not have to satisfy the thermal tests at the vertex fields. New thermal constraints, altered energy–entropy weights, a different cover, and other rotations remain possible.

