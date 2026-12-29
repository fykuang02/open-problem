# A uniform thermalization bound at polarized product Gibbs means

Feng-Yuan Kuang, Huazhong University of Science and Technology

Partial result for [Physics Commons PC-5668](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5668). For fundamental SU($d$) spins at matched means of a product generalized Gibbs state, the uniform energy-block ETH below implies $O(1/N)$ local discrepancy at **arbitrary polarization**, including a fixed nonzero density of noncommuting charges. There is no smoothness assumption across representation labels, no regularity assumption on charge eigenvalue gaps and no diagonalization of the initial magnetic state.

[Qian and Yu, #4296](https://github.com/OpenRSI-Foundation/physics-commons/issues/4296), [proof §6](https://github.com/QingyunQian/OpenProblemHunter/blob/40a9a3deef85339a3c3280952b722c022dc76b6c/problems/PC-005668-multiplet-eth/proof.md), prove the tracial result by a small-Casimir estimate. With macroscopic polarization, the normalized quadratic Casimir can stay of order one. We use the same permutation conditional expectation and a conditional fourth moment, replacing the small-Casimir step with concentration of bounded-degree **ordered polynomials about the matched vector**. A residual energy variance replaces the full tracial variance.

## 1. Statement

Take fixed $d\ge3$, fundamental sites and a Hamiltonian $H$ which is a sum of $O(N)$ invariant terms of uniformly bounded norm, support size and incidence per site. Let $t_a$ be a basis of traceless Hermitian one-site matrices, $Q_a=\sum_i t_a^{(i)}$, $q_a=Q_a/N$. Let $p$ be any full-rank one-site density matrix and put
$$
 \sigma=p^{\otimes N},\qquad m_a=\operatorname{Tr}p t_a,\qquad
 e=\langle H\rangle_\sigma/N.
$$
Here $\langle X\rangle_\omega=\operatorname{Tr}\omega X$. This is the generalized Gibbs family at zero energy multiplier and possibly nonzero charge multipliers, since $\log p$ is a scalar plus a real linear combination of $t_a$. It commutes with $H$. At the matched means it uniquely maximizes entropy by relative entropy positivity.

Let $\mathcal P$ average over all site permutations and define
$$
 E=\mathcal P H,\qquad Y=H-E,\qquad
 v_*=\langle Y^2\rangle_\sigma/N .
$$
Assume $v_*\ge c>0$. An exchange-chain example is given below. Let the initial state $\rho$ have exactly the same means of $H,Q_a$ as $\sigma$ and variances of each of these observables $O(N)$.

**Uniform block hypothesis for a bounded fixed-support observable $A$.** In the Schur–Weyl decomposition $\bigoplus_\lambda V_\lambda\otimes M_\lambda$, $H$ acts on multiplicities $M_\lambda$. In a fixed density neighborhood of $e$ assume the infinite-time average $\bar A=\sum_z P_z A P_z$ (energy projections) differs in operator norm by at most $C/N$ from a block response which, at energy $z$ in type $\lambda$, acts by $B_\lambda(z/N)$ on $V_\lambda$ and by identity on the corresponding energy multiplicity. Assume $B_\lambda$ Hermitian with norm and first two density derivatives uniformly bounded there, using smooth extensions to the neighborhood. This includes control of possible equal-energy inter-type couplings in that error. We take $A$ Hermitian, sufficient by linearity. This is a strong uniform version of representation-resolved ETH. It leaves the magnetic operator and all tensor multiplicities unrestricted.

**Claim.**
$$
 \big|\langle\bar A\rangle_\rho-\langle A\rangle_\sigma\big|=O(1/N).
 \tag{1}
$$
The constants are uniform for varying $p$ subject to the bounds above. There is no assumption on the rate of concentration of the individual irreducible representations.

## 2. Three conditional polynomials

By Schur–Weyl duality, $\mathcal P$ traces out each $M_\lambda$ with normalized trace and reinserts its identity, killing the off-block terms. In particular $E=E_\lambda I$ on each type, and $E$ commutes with $H$ and every $q_a$. The same scalar property holds for $v=\mathcal P(Y^2)/N$. Put $\Gamma=\mathcal P(AY)$. Then
$$
 \mathcal P A,\qquad E/N,\qquad v,\qquad \Gamma
 \tag{2}
$$
are each bounded-degree ordered polynomials in $q$ with uniformly bounded coefficients plus operator-norm error $O(1/N)$. The polynomials may vary with $N$.

To verify this for a local word, expand site factors in $I,t_a$. Averaging over distinct sites is sampling without replacement. Sampling with replacement gives an ordered product of $q_a$, with identical operator order even for collisions. The collision probability is $O(1/N)$ for fixed support, proving the assertion for $\mathcal PA$ and $E/N$.

For a local $A$ and invariant term $h$, consider $\mathcal P(Ah)-(\mathcal P A)(\mathcal P h)$. With actual overlapping supports this has the polynomial approximation just proved. For disjoint supports, the product of the averages is the expectation under independent injective placements of each support. Condition on their coincidence pattern. The no-collision term is the original disjoint average. Each of the finitely many other patterns has probability $O(1/N)$ and gives an average of an ordered word on a bounded union. Consequently the disjoint covariance is a sum of those probabilities times the **difference** of the disjoint and collided averages. It admits a polynomial with coefficients $O(1/N)$ and norm error $O(1/N^2)$. No factorization of the polarized state's one-site overlaps was used.

Sum over $h$ to get $\Gamma$ since $\mathcal P(AE)=(\mathcal PA)E$. There are $O(1)$ actual overlaps. Similarly sum over ordered pairs of Hamiltonian terms and divide by $N$ to get $v$, with $O(N)$ overlapping pairs. This proves (2). In particular the conditional covariance polynomials include the leading collision correction at finite polarization.

For either $\omega=\rho,\sigma$ write $\|F\|_{\omega,2}^2=\langle F^\dagger F\rangle_\omega$. For any of the operators $F$ in (2) with polynomial $f$,
$$
 \|F-f(m)I\|_{\omega,2}=O(N^{-1/2}),\qquad
 \langle F\rangle_\omega=f(m)+O(N^{-1}).
 \tag{3}
$$
Indeed expand in $q_a-m_a$. A nonconstant word has weighted norm $O(N^{-1/2})$ by its rightmost centered factor and boundedness of the others. For its expectation the linear terms vanish and words of degree at least two cost $O(1/N)$ by Cauchy–Schwarz at the **two outside factors**. This works without moving any generators through one another. Since $\sigma$ is permutation invariant, (3) applies in particular with the scalar targets
$$
 E/N\mapsto e,\quad v\mapsto v_*,\quad
 \Gamma\mapsto\gamma_*=\langle\Gamma\rangle_\sigma,
 \quad \mathcal PA\mapsto\langle A\rangle_\sigma
$$
to the same accuracy. Also $\|Y/N\|_{\rho,2}=O(N^{-1/2})$ and $\langle Y/N\rangle_\rho=O(1/N)$.

## 3. Conditional energy moments and the slope

We include the fourth-moment argument to specify the uniformity needed from the earlier tracial proof. On every type,
$$
 \mathcal P(Y^4)=O(N^2)
 \tag{4}
$$
in operator norm. Center each local term by subtracting its conditional scalar on that type. Expand the fourth power and group each ordered tuple into $j$ connected components of the graph of intersecting supports, including $l$ singleton components. Disjoint components commute. Bounded incidence gives $O(N^j)$ tuples at each fixed overlap pattern. Place the components independently and injectively within each component, then condition on no collisions between different components. The conditioning probability tends to one uniformly. Expand its indicator by inclusion-exclusion over cross-component site equalities. A singleton component untouched by equalities gives zero after independent placement, since its average vanishes on this type and every other invariant word preserves the type. A surviving equality graph touches all $l$ singletons, so a spanning forest has at least $\lceil l/2\rceil$ edges. Each tree constraint costs $O(1/N)$ by successively exposing a new independently placed component. All word norms are bounded. As $2j-l\le4$, summation gives (4).

Call a type good if $|E_\lambda/N-e|$ is smaller than half the ETH neighborhood radius. By (3) the other types have total $\rho$-weight $O(1/N)$. On a good type expand at its own conditional mean,
$$
 \bar A=B_0+B_1 Y/N+R,\qquad
 \|R(z)\|\le C\big(N^{-1}+(z-E_\lambda)^2/N^2\big).
$$
Here and below this is the compression to that type. Distant energies satisfy the same remainder bound by boundedness. Inter-type terms inside the neighborhood cost $O(1/N)$ by hypothesis. Outside it their total expectation costs $O(1/N)$ by the actual energy variance, since they are energy diagonal.

For $k=0,1$ one has $\mathcal P(\bar A Y^k)=\mathcal P(A Y^k)$ by the multiplicity trace in the energy basis. Conditional averaging therefore gives on good types
$$
 B_0=\mathcal PA+O(N^{-1}),\qquad
 v B_1=\Gamma+O(N^{-1/2}).
 \tag{5}
$$
Indeed $v$ is bounded by (2) and the third absolute energy moment is $O(N^{3/2})$ by (4). Thus the conditional expectation of the remainder times $Y$ costs $O(N^{-1/2})$. These norm estimates follow by summing positive scalar spectral weights times the stated block norms.

Extend $B_1$ as zero on other types. Its norm is bounded. The second identity in (5) holds in $\rho$-weighted norm to $O(N^{-1/2})$ globally by the small omitted weight. Since $v$ is central on each type, (3) now gives
$$
 \|v_* B_1-\gamma_* I\|_{\rho,2}=O(N^{-1/2}).
$$
This step divides only by the **average** residual variance $v_*$ to determine the slope. Rare individual sectors could have very small conditional variance. Replacing $B_1$ by $\gamma_*/v_*$ in the expectation of $B_1Y/N$ costs $O(1/N)$ by Cauchy–Schwarz, and the scalar-slope term is $O(1/N)$ by the mean of $Y/N$. The remainder is $O(1/N)$ by its second moment bound. Finally (5) and (3) give (1).

## 4. A nonzero-polarization example

On a periodic chain with $N\ge5$ take swaps $P_{ij}$ and
$$
 H=\sum_i(J_1P_{i,i+1}+J_2P_{i,i+2}).
$$
The argument concerns the static condition, without asserting ETH for this Hamiltonian. If $a_{ij}$ are the unordered edge coefficients, then $Y$ has coefficients $b_{ij}=a_{ij}-2(J_1+J_2)/(N-1)$ with zero sum through each site. Put $u=\operatorname{Tr}p^2$, $w=\operatorname{Tr}p^3$. Two swaps have product expectation $1,w,u^2$ according as they coincide, share one endpoint, or are disjoint, by contraction along permutation cycles. Summing with the zero row sums yields
$$
 v_*=(1+u^2-2w)\left[J_1^2+J_2^2-
       \frac{2(J_1+J_2)^2}{N-1}\right].
$$
In particular $p=\operatorname{diag}(1/2,1/3,1/6)$ and nonzero fixed exchange strengths give a strictly positive large-size limit. This reference has genuinely extensive Cartan means. The theorem allows arbitrary admissible preparations with these means, including magnetic coherences.

For background see [Murthy et al.](https://arxiv.org/abs/2206.05310), [Jindal and Hosur](https://arxiv.org/abs/2605.30798) and the [face issue #2978](https://github.com/OpenRSI-Foundation/physics-commons/issues/2978). The argument does not cover general finite energy multipliers, arbitrary on-site representations, unbounded block errors or a vanishing residual variance. It does not prove ETH.

Run **python -B -I -X utf8 check.py** with the standard library. The [exact tests](check.py) use independent permutation contractions and disjoint/overlapping sampling. [Output](check_output.txt) · [Research record](log.md).
