# A local test for unperturbed ground states

Use the operators and exact spin counts of [the main note](README.md). Here $R$ is a positive integer length. Write $C_R=\{0,\ldots,R-1\}^2$ and
$$
 B_{x,R}=R^{-2}\sum_{u\in C_R}\Delta_{x+u},\qquad
 T_{x,R}=B_{x,R}^\dagger B_{x,R},\qquad
 A_R=V^{-1}\sum_x T_{x,R}.
$$
Use the torus for $A_R$ and either geometry for $T_{x,R}$. Each $T_{x,R}$ is a positive contraction, commutes with both total spin counts, and has support in $x+\{-1,\ldots,R\}^2$. In Sections 1–5, $R$ stays fixed when taking $L\to\infty$. Section 6 treats simultaneous limits.

Let $\mathcal S$ be the translation-invariant even states on the infinite lattice with both spin densities $5/12$. For the local energy term $h_0$ of [RECOVERY.md](RECOVERY.md), write
$$
 u(\omega)=\omega(h_0),\qquad a_R(\omega)=\omega(T_{0,R}),\qquad
 \mathcal G=\{\omega\in\mathcal S:u(\omega)=e\}.
$$
Compactness here means compactness of consistent finite-set marginals. Given periodic states at the prescribed means with convergent energy and pair averages, average over translations and parity and take a subsequential local limit in $\mathcal S$. Conversely, restricting a state in $\mathcal S$ to a square and adding periodic seams preserves both spin means and changes the energy and pair averages by $O(1/L)$. Thus $e=\min_{\mathcal S}u$ and $m=\max_{\mathcal G}|\omega(\Delta_0)|$ by the fixed-means variational identity. We allow mixtures, including mixtures of states with different densities. Define
$$
 a_R^-=\min_{\mathcal G} a_R(\omega),\qquad
 a_R^+=\max_{\mathcal G} a_R(\omega),\qquad J_R=a_R^+-a_R^- .
$$
An optimizing state for $m$ has $a_R(\omega)\ge|\omega(B_{0,R})|^2=m^2$ at every $R$. In particular $a_R^+\ge m^2$.

## 1. Fixed-range recovery with exact counts

For each $\omega\in\mathcal S$, $6\mid L$ and $L\ge R+2$ we construct an exact-count state $\rho_L$ such that
$$
 \big|\rho_L(H/V)-u(\omega)\big|\le 1000/L,\qquad
 \big|\rho_L(A_R)-a_R(\omega)\big|\le 324(R+1)/L. \tag{1}
$$
The construction specializes the rectangle argument in [RECOVERY.md](RECOVERY.md). Here one can measure counts **exactly** at every step, since the additional local terms conserve both counts.

On each rectangle $S$ retain its open Hamiltonian $H_S$ and the sum $G_S$ of $T_{x,R}$ over translates whose entire supporting square $x+\{-1,\ldots,R\}^2$ lies in $S$. Start with the marginal of $\omega$ on a single $L$-square. The initial errors, measured in totals relative to $V u(\omega)$ and $V a_R(\omega)$, are at most $4L$ and $2(R+1)L$. At most $2L$ forward bonds are missing, each of norm at most two, and at most $L^2-(L-R-1)^2$ translates were omitted. The same bounds cover restoring the torus seams at the end.

At one depth of the recursion, project each active rectangle onto its two spin counts and keep the conditional states. With the outcome probabilities as weights this preserves the expectations of $H_S,G_S,N_{S,\uparrow},N_{S,\downarrow}$. Vary the weights subject to one normalization per rectangle and four equalities preserving the sums of these expectations over active rectangles. For $p$ active rectangles an extreme point exists and has at most $p+4$ positive weights. Otherwise the corresponding columns are linearly dependent and a small signed perturbation in either direction contradicts extremality. Thus at most four rectangles have several remaining outcomes.

Freeze each rectangle with one outcome and each remaining singleton. For each other rectangle split every nonsingleton side as evenly as possible into two, taking the child marginals of its mixture as the new inputs. Use independent products on the disjoint pieces. This is well defined for even fermionic states. Expectations of sums of terms contained in single children are preserved upon taking these products. For a split of longest side $s$, discarding the crossing terms costs at most $4s$ for $H$ and $2(R+1)s$ for $G$. Indeed the two cuts meet at most $2s$ bonds, and in the direction perpendicular to a cut at most $R+1$ choices of the translating coordinate can straddle it. Restoring the discarded terms in the final state costs at most the same bounds. These estimates do not require that any correlations across cuts survive.

At each depth after the first there are at most $16$ active rectangles. The sum $D$ of the longest sides over all active rectangles at all depths satisfies
$$
 D\le16\sum_{j=0}^{\lceil\log_2 L\rceil}\lceil L/2^j\rceil
 \le 64L\le80L.
$$
The unrounded geometric sum is at most $2L$ and there are at most $2L$ summands. All nonsingleton frozen rectangles have definite counts. The sum of the means over the frozen singletons is therefore an **integer for each spin**, since both global means were preserved and $5V/12$ is integral. Assign these two remaining counts on the singletons using occupation basis states. Each spin can be assigned independently, since double occupation is allowed. The extra cost is at most four per singleton for the on-site energy and zero for $G$, which has no retained term on a singleton. There are at most $D$ such sites.

The final product has the required counts. Including all deletions, restorations and singleton changes, the total errors are bounded by
$$
 8L+8D+4D\le968L,\qquad
 (4L+4D)(R+1)\le324(R+1)L.
$$
This proves (1) uniformly over the input state. The error in the local observable is allowed to depend on its range.

## 2. A spectral width and one-sided derivatives

Let $\Pi_L$ be the exact-count spectral projection of the **original** Hamiltonian onto $[E_0(L),E_0(L)+w_L]$ with $w_L/L\to\infty$ and $w_L/V\to0$. Denote by $\lambda_{L,R}^-$ and $\lambda_{L,R}^+$ the smallest and largest eigenvalues of $\Pi_L A_R\Pi_L$ restricted to $\operatorname{ran}\Pi_L$. Then
$$
 \lim_L\lambda_{L,R}^\pm=a_R^\pm,\qquad
 W_R:=\lim_L(\lambda_{L,R}^+-\lambda_{L,R}^-)=J_R. \tag{2}
$$
In fact any sequence in the window has energy density tending to $e$. On taking a translation average and passing to convergent local marginals, every cluster value of its $A_R$ expectation is $a_R(\omega)$ for some $\omega\in\mathcal G$. This bounds the limiting extrema from inside the interval $[a_R^-,a_R^+]$.

Conversely apply (1) to either optimizer in $\mathcal G$. The lower estimate $E_0(L)\ge eV-8L$ from [LOCALIZATION.md](LOCALIZATION.md) shows that the total expected excess is at most $1008L$. Projecting onto $\Pi_L$ discards probability at most $1008L/w_L=o(1)$. For discarded probability $\epsilon<1$, normalized projection changes the expectation of a contraction by at most $2\sqrt{\epsilon}$, by projecting a purification and using the trace distance of the two pure states. The projected density matrix gives a Rayleigh bound on the corresponding extreme eigenvalue. This proves (2) for every such window.

There is an equivalent derivative test involving an interaction of **fixed finite range**. For real $t$ put
$$
 e_R(t)=\lim_L V^{-1}\min\operatorname{spec}_{\rm exact}(H-tV A_R)
       =\min_{\omega\in\mathcal S}\big(u(\omega)-t a_R(\omega)\big).
$$
For the lower bound take local limits of translation-averaged minimizers. Equation (1) gives the upper bound. The concave function $e_R$ satisfies
$$
 e_R'(0-)=-a_R^-,\qquad e_R'(0+)=-a_R^+,\qquad
 e_R'(0-)-e_R'(0+)=W_R. \tag{3}
$$
For $t>0$ a minimizer $\omega_t$ satisfies $0\le u(\omega_t)-e\le t(a_R(\omega_t)-a_R^+)$ by comparison with the maximizing element of $\mathcal G$. Hence any cluster point as $t\downarrow0$ belongs to $\mathcal G$ and has $a_R=a_R^+$. The secant slope is between $-a_R(\omega_t)$ and $-a_R^+$. Applying the same argument to $-A_R$ proves the other identity. In particular the perturbation is dispensable for evaluating the width in (2).

## 3. The large-box limit and what must be ruled out

For each fixed $r\le R$, tile the $R$-square of pair centers by $\lfloor R/r\rfloor^2$ disjoint $r$-squares plus leftover individual centers of fraction at most $2r/R$. The average $B_{0,R}$ is a convex combination of the smaller averages and the individual leftover operators. Convexity of $X\mapsto\omega(X^\dagger X)$ and translation invariance give
$$
 a_R(\omega)\le a_r(\omega)+2r/R. \tag{4}
$$
No independence between boxes is needed. The same inequality holds for the maxima and for the minima, using a minimizer at $r$ for the latter. Consequently all three sequences have limits equal to their infima over positive integers $R$. Writing $a_\infty(\omega)=\lim_R a_R(\omega)$ gives
$$
 a_\infty^-=\inf_{\mathcal G}a_\infty(\omega),\qquad
 a_\infty^+=\max_{\mathcal G}a_\infty(\omega)\ge m^2,\qquad
 J_\infty=\lim_R J_R=a_\infty^+-a_\infty^- . \tag{5}
$$
For the lower endpoint interchange two infima. For the upper endpoint take a converging subsequence of maximizing states as $R\to\infty$ and apply (4) for every fixed $r$. The limiting state's $a_r$ is at least $a_\infty^+$ for every $r$, which proves attainment.

Thus $J_\infty=0$ is equivalent to equality of the large-square Cesàro pair weights in all states in $\mathcal G$. Differentiability in (3) along an unbounded sequence of ranges suffices. Another sufficient condition is equality of the pair two-point functions on $\mathcal G$, even if the states differ on other observables. The weaker inequality $a_\infty^-\ge m^2$ already provides the desired local lower bound.

For any sequence of exact unperturbed ground states, at each fixed $R$,
$$
 \liminf_L\langle A_R\rangle\ge a_R^-\ge m^2-J_R .
$$
The separate issue is whether the weight in these averages stays at exactly zero momentum. Indeed Fourier inversion gives
$$
 \langle A_R\rangle-P=
 \sum_{j\bmod L,\ j\ne0}
 \left|R^{-2}\sum_{u\in C_R}e^{2\pi i j\cdot u/L}\right|^2 P_L(j)\ge0 .
$$
If the right side vanishes in the order $\lim_{R\to\infty}\limsup_{L\to\infty}$, then
$$
 a_\infty^-\le\liminf_L P\le\limsup_L P\le m^2
$$
by [the localization bound](LOCALIZATION.md). A deficit of at least $\delta>0$ along a subsequence under this momentum hypothesis forces $J_\infty\ge\delta$. The local analysis alone cannot remove the momentum hypothesis.

## 4. Finite tests for the local obstruction

At each fixed $R$ there is also a convergent sequence of outer bounds on $J_R$ using only finite local density matrices. Choose rational bounds $\bar e_n\ge e$ decreasing to $e$. For example take running minima of rational upper bounds on $E_0(L)/V+8/L$ with rounding errors tending to zero as the admissible sizes increase. On an $n$-square containing the supports of $h_0,T_{0,R}$, impose positivity, trace one, even parity of the state, the two spin means, equality of the reduced states of all translated subregions fitting in the square, and $\langle h_0\rangle\le\bar e_n$. Here even parity of the state means invariance under the parity automorphism, permitting both parity sectors. Translations of fermion operators are taken in the CAR algebra. Use nested squares exhausting the lattice.

The minimum and maximum of $\langle T_{0,R}\rangle$ in these relaxations bound $a_R^-$ from below and $a_R^+$ from above. They converge to the respective endpoints. Indeed restrictions remain feasible at every smaller level, while diagonal limits of feasible states give translation-invariant states in $\mathcal S$ with energy at most $e$ and therefore in $\mathcal G$. A certified bound at any finite level follows, for example, by writing the desired nonnegative operator difference as a positive semidefinite matrix plus a linear combination of equality constraints and a nonnegative multiple of $\bar e_n I-h_0$. One may average with entrywise complex conjugation in the occupation basis. All constraints and the target then admit real rational coefficients, since $T_{0,R}$ contains two pair coefficients. Rational multiplier candidates can be checked after clearing denominators by exact matrix arithmetic.

## 5. A local spectral formula for the response itself

The upper endpoint $a_\infty^+$ in (5) can depend on density coexistence, as [the infinite-state formula](INFINITE.md) explains. A different **local observable** gives $m$ exactly even in that case. Set $|B|=(B^\dagger B)^{1/2}$ and write
$$
 M_{x,R}=\tfrac12\big(|B_{x,R}|+|B_{x,R}^\dagger|\big),\qquad
 M_R=V^{-1}\sum_x M_{x,R},\qquad z_R(\omega)=\omega(M_{0,R}).
$$
These positive contractions are supported on the same squares and conserve both counts. Equations (1)–(3) apply with $M_{x,R}$ in place of $T_{x,R}$, including the same constants. Define $\nu_{L,R}^\pm$ to be the extreme eigenvalues of $\Pi_L M_R\Pi_L$ on $\operatorname{ran}\Pi_L$. Then
$$
 \lim_{R\to\infty}\lim_{L\to\infty}\nu_{L,R}^+=m,\qquad
 \lim_{R\to\infty}\lim_{L\to\infty}\nu_{L,R}^-=
 \inf_{\omega\in\mathcal G}A_\infty(\omega). \tag{6}
$$
Here $A_\infty(\omega)$ denotes the infinite-state modulus in [INFINITE.md](INFINITE.md). By the strong limits there, $z_R(\omega)\to A_\infty(\omega)$ since the limiting pair operator is normal. That note maximizes the modulus over states at the specified **total** density. Averaging over spin rotations preserves the energy, the modulus and the squared pair weights, and supplies both prescribed spin means. Hence the same maximum $m$ holds on $\mathcal G$, and $a_\infty(\omega)\ge A_\infty(\omega)^2$.

To justify exchanging extrema and limits in (6), fix $r$ and $\epsilon>0$ and form the contraction
$$
 V_R=B_{0,R}(B_{0,R}^\dagger B_{0,R}+\epsilon^2 I)^{-1/2}.
$$
Scalar functional calculus gives $V_R^\dagger B_{0,R}\ge |B_{0,R}|-\epsilon I$. For each fixed local operator $C$, the commutator of $V_R$ with any translate of $C$ tends to zero in norm, uniformly in the translate. Indeed $B_{0,R}$ and its adjoint have this property by counting overlapping supports. Approximate $(s+\epsilon^2)^{-1/2}$ uniformly on $[0,1]$ by polynomials for this fixed $\epsilon$.

For $D=B_{x,r}$ write $D=U_D|D|$. The identity $V_R^\dagger D=(|D^\dagger|^{1/2}V_R)^\dagger U_D|D|^{1/2}$ and Cauchy–Schwarz give
$$
 2|\omega(V_R^\dagger D)|
 \le \omega(V_R^\dagger |D^\dagger|V_R)+\omega(|D|)
 \le 2z_r(\omega)+o(1).
$$
For the last bound commute $|D^\dagger|^{1/2}$ past $V_R$ on the two sides and use $V_R^\dagger V_R\le I$. The error is uniform over $x$ and over states in $\mathcal G$. Tile the large square of centers as in (4) and apply this bound to each small square, bounding leftovers by their fraction. Repeating with $B_{0,R}^\dagger$ in place of $B_{0,R}$ and averaging gives
$$
 z_R(\omega)\le z_r(\omega)+\epsilon+2r/R+o_{r,\epsilon}(1).
$$
Thus for either extremum the limit superior as $R\to\infty$ is at most the corresponding extremum at every fixed $r$, after sending $\epsilon$ to zero. Each limit equals the infimum over $r$. For the upper endpoint take maximizing states along a convergent subsequence and apply this inequality at every fixed $r$ to the limiting state, exactly as in (5). For the lower endpoint interchange infima. This proves (6).

In particular, vanishing limiting width for the **moduli** implies $A_\infty(\omega)=m$ throughout $\mathcal G$ and hence $a_\infty^-\ge m^2$. This supplies the local part of the zero-field test even when the second moments vary. The separate momentum condition in Section 3 remains necessary for that argument.

For rational local tests of the square roots, let $b_j=\binom{2j}{j}/4^j$ and set
$$
 q_N(s)=1-\sum_{j=1}^N (b_{j-1}-b_j)(1-s)^j .
$$
The binomial expansion and telescoping of the positive tail yield $0\le q_N(s)-\sqrt{s}\le b_N$ on $[0,1]$, including the endpoints by continuity. In fact $b_N^2\le1/(N+1)$ by induction using $b_{j+1}/b_j=(2j+1)/(2j+2)$ and
$$
 4(j+1)^3-(2j+1)^2(j+2)=3j+2 .
$$
Thus replacing each square root by $q_N$ in the local tests of Section 4 incurs an explicit one-sided error at most the rational $b_N$.

## 6. Boxes growing with the torus

In this section alone take a diagonal sequence $R=R_L\to\infty$, $R_L/L\to0$, with the same energy windows as in Section 2. The **upper** endpoints still obey
$$
 \lim_L \lambda_{L,R_L}^+=a_\infty^+,\qquad
 \lim_L \nu_{L,R_L}^+=m . \tag{7}
$$
For the lower bounds on these maxima, apply (1) separately to the infinite-state maximizers in (5) and (6), now using the chosen $R_L$ on each torus. The energy cost in (1) is independent of $R_L$, and the observable error after normalized projection is bounded by
$$
 324(R_L+1)/L+2\sqrt{1008L/w_L}=o(1).
$$
For the reverse bounds take maximizing window vectors on a subsequence, translation average, and take a further local limit $\omega\in\mathcal G$. At each fixed small $r$, (4) applies verbatim in the torus states, with the same leftover fraction. The corresponding bound for $M_{x,R_L}$ in Section 5 also holds uniformly on the tori. For fixed $r,\epsilon$ the number of terms in any large box meeting a translate of a fixed $r$-box support is bounded independently of $L$, and the same polynomial approximation works for all $L$. Thus the limiting upper endpoints are bounded by $a_r(\omega)$ and $z_r(\omega)+\epsilon$, respectively, using the appropriate local limit for each. Send $\epsilon$ to zero and $r$ to infinity. This proves (7).

The lower endpoints can behave quite differently. If in addition $R_L\sqrt{w_L}/L\to\infty$, then
$$
 \lim_L\lambda_{L,R_L}^-=\lim_L\nu_{L,R_L}^-=0. \tag{8}
$$
Choose integers $J$ with $JR_L/L\to\infty$ and $J/\sqrt{w_L}\to0$, for instance by rounding the geometric mean of $L/R_L$ and $\sqrt{w_L}$. Then $J/L\to0$. Take any unit exact canonical ground vector $\psi$ and, for $|j|_\infty\le J$, put
$$
 q=2\pi j/L,\qquad U_j=\exp\left(i\sum_x(q\cdot x)n_{x\uparrow}\right),\qquad
 \psi_j=U_j\psi .
$$
Each excess energy is nonnegative by the exact-count variational principle. The sum of the excess energies at $j$ and $-j$ is bounded above by $V(q_1^2+q_2^2)\le8\pi^2 J^2$. Indeed the two twists cancel the odd part of each hopping phase, and a spin-up hopping term of norm one acquires the combined difference factor $2(\cos q_i-1)$ on a bond in direction $i$. There are $V$ such bonds in each direction. The remaining terms are unchanged. Hence each individual excess is $o(w_L)$, uniformly over these twists.

Under conjugation by $U_j^\dagger$ on the left and $U_j$ on the right, $\Delta_x$ becomes $e^{iq\cdot x}\Delta_x$ up to a norm error $O(J/L)$. Only terms with the spin-up operator at a neighbor acquire an additional single-bond phase. Replacing the transformed box average by the one with center phases alone costs $O(J/L)$ in its squared weight, uniformly in $R_L$. Write
$$
 s_R(l)=R^{-2}\sum_{u\in C_R}e^{2\pi i l\cdot u/L}.
$$
Fourier inversion gives
$$
 \langle A_R\rangle_{\psi_j}
   =\sum_{l\bmod L}|s_R(l-j)|^2P_{L,\psi}(l)+O(J/L).
$$
Since $\sum_l |s_R(l)|^2=V/R^2$ and $\sum_lP_{L,\psi}(l)\le1$, the mean of the left side over the $(2J+1)^2$ distinct twists is bounded by
$$
 \frac{V}{R^2(2J+1)^2}+O(J/L)=o(1).
$$
Choose a twist with vanishing expectation and project its vector onto the energy window. The discarded probability is at most $8\pi^2 J^2/w_L=o(1)$, so $\langle A_R\rangle=o(1)$ persists after normalization.

For the reversed order, $\|[B_{x,R},B_{x,R}^\dagger]\|\le26/R^2$. For each of the $R^2$ pair centers there are at most $13$ centers within graph distance two, including itself. All commutators outside that radius vanish, and each remaining commutator has norm at most two. Cauchy–Schwarz on the state and the spatial average therefore gives
$$
 0\le\langle M_R\rangle\le
 \tfrac12\big(\sqrt{\langle A_R\rangle}+
              \sqrt{\langle A_R\rangle+26/R^2}\big)=o(1)
$$
on the same projected vectors. This proves (8). Consequently the simultaneous limiting widths under this scale condition are $a_\infty^+$ and $m$, respectively. Their lower endpoints cannot in general be identified by the arguments for the iterated limits in (2) and (6). The twisted and projected vectors used in (8) need not be eigenvectors.

[verify_box.py](verify_box.py) checks spin charges, the cut identities, the singleton assignment, the square-root tail identity and the constants in the recovery and projection bounds. It does not certify that either iterated width vanishes or that $e_R$ has a two-sided derivative at zero for the Hubbard parameters.
