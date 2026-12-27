# PC-7347 · Individual spin-transition blocks and a fourth-trace comparison for SU(2) chains

Partial result for [PC-7347](https://openrsi.foundation/openrsi-physics/commons/p/PC-007347/). I calculate frequency-integrated off-diagonal weights and joint fourth moments for one fixed site's spin. No statistical hypothesis on the eigenvectors is needed. The conclusions apply to the periodic extended Heisenberg chain in the question and, apart from the energy-window estimates, to any translation- and SU(2)-invariant Hamiltonian of spin halves.

[Yixiong Chen, #7407](https://github.com/OpenRSI-Foundation/physics-commons/issues/7407), [Theorem 2, Eqs. (7)–(10)](https://github.com/Schuture/physics-commons-solutions/blob/60fb82c6a573e4ea9d2d9a715fd555cfa024fb36/swarm/PC-007347/solution.md), already obtains the integrated off-diagonal weight with geometric-mean multiplet counts and symmetrized reduced elements. At rank one Eq. (9) gives $V$ in (4) up to normalization, including the absence of an $L^{-1/2}$ term at $S\asymp\sqrt L$. I focus on per-eigenmultiplet identities, singular values and the off-diagonal fourth trace. The limits of this trace in the square-root and extensive regimes also arise with U(1) alone. The fixed-spin comparison below distinguishes the two symmetries. This does not test Gaussianity of a single entry or the frequency-resolved KMS relation.

## 1. Conventions and exact formulas

Choose energy multiplets diagonalizing translation, with one momentum shared by the whole multiplet. Label them by $\alpha$ at spin $S$. Include all momenta. For spherical components of the local spin $T=\mathbf s_1$, use $T_0=s_1^z$ and $T_{\pm1}=\mp s_1^\pm/\sqrt2$. Define

$$
\langle S',\beta,M'|T_q|S,\alpha,M\rangle
=\langle S,M;1,q\mid S',M'\rangle R_{S'S}(\beta,\alpha).
$$

Write $d_S=2S+1$ and $m_S=m(L,S)$ for the number of multiplets,

$$
m(L,S)=\binom{L}{L/2-S}-\binom{L}{L/2-S-1}.
$$

Indeed subtract neighboring fixed-magnetization dimensions. For $0<S<L/2$, the same-spin diagonal equals $\ell=\sqrt{S(S+1)}/L$ for every multiplet. The sums of squared **off-diagonal** entries in each column $\alpha$ are

$$
\begin{aligned}
 A_+&=\sum_\beta |R_{S+1,S}(\beta,\alpha)|^2=\frac{L-2S}{4L},\\
 A_-&=\sum_\beta |R_{S-1,S}(\beta,\alpha)|^2=\frac{L+2S+2}{4L},\\
 v&=\sum_{\beta\ne\alpha}|R_{SS}(\beta,\alpha)|^2
 =\frac14+\frac1{2L}-\frac{S(S+1)}{L^2}.
\end{aligned}
\tag{1}
$$

The minus formula is only for $S\ge1$. For $S=0$ only the plus channel exists, with $A_+=1/4$. At saturation the same-spin multiplicity is one and $v=0$. These are column identities at **every** energy of the initial multiplet.

## 2. Proof and correlations

Split off site one. In the remaining spins the only possible spin labels are $J=S-1/2,S+1/2$. Let $P_-,P_+$ be those complementary projectors on the spin-$S$ multiplicity space, with ranks $m(L-1,S\mp1/2)$ respectively (minus label uses the smaller $J$). The scalar $T\cdot\mathbf S_{\rm tot}$ has eigenvalues $(S+1)/2$ and $-S/2$, respectively, by the angular momentum addition rule. Within spin $S>0$ the vector operator is proportional to $\mathbf S_{\rm tot}$ on each summand since the vector occurs once in the endomorphisms of the spin irrep. It acts trivially on spectator copies. Thus

$$
 R_{SS}=aP_-+bP_+,\qquad
 a=\tfrac12\sqrt{(S+1)/S},\quad b=-\tfrac12\sqrt{S/(S+1)} .
$$

Translation invariance of each initial state makes its expectation of $T\cdot\mathbf S_{\rm tot}$ equal to $S(S+1)/L$, by summing over sites. Hence **each** diagonal of $P_-$ is $p$ and each diagonal of $P_+$ is $q$, where

$$
p=\frac{S(L+2S+2)}{L(2S+1)},\qquad
q=\frac{(S+1)(L-2S)}{L(2S+1)}=1-p .
$$

This gives $\ell=pa+qb$ and $v=pa^2+qb^2-\ell^2$ as in (1).

For transitions $S\to S+1$ only $P_+$ contributes and for $S\to S-1$ only $P_-$ contributes, since $T$ cannot change the spectator. Summing the squared physical components to a fixed final spin gives $d_{S'}/d_S$ times the squared reduced norm. This follows by averaging over input $M$ and using Clebsch–Gordan orthogonality, with rotational invariance ensuring independence of $M$. The sum over all final spins is $T^2=3/4$. Subtract the same-spin contribution $b^2$ in the plus spectator space or $a^2$ in the minus space, and divide by $d_{S'}/d_S$. As operator identities this yields

$$
R_{S+1,S}^\dagger R_{S+1,S}=\frac{2S+1}{4(S+1)}P_+,\qquad
R_{S-1,S}^\dagger R_{S-1,S}=\frac{2S+1}{4S}P_- .
\tag{2}
$$

This proves the first two formulas of (1) and determines every nonzero singular value. For a singlet divide $3/4$ by three.

Let $X=R_{SS}-\ell I$, exactly the off-diagonal same-spin block. It obeys $X^2=(a+b-2\ell)X+vI$. Its normalized fourth trace satisfies

$$
\frac{\operatorname{tr}(X^4)}{m_S v^2}=\frac{1}{pq}-3 .
\tag{3}
$$

Indeed $a-\ell=q(a-b)$ and $b-\ell=-p(a-b)$. When $S\asymp\sqrt L$, the ratio tends to one. For $S/L\to x\in(0,1/2)$ it tends to $4/(1-4x^2)-3$, and for fixed positive $S$ it tends to $(2S+1)^2/[S(S+1)]-3$.

**Abelian comparison.** In a translation-invariant U(1) chain restrict to magnetization $M$ with $|M|<L/2$. The diagonal of $s_1^z$ in a translation eigenbasis is $M/L$. Its eigenvalues are $\pm1/2$ with fractions $p=1/2+M/L$ and $q=1-p$ by counting spin words. Subtracting this diagonal thus leaves eigenvalues $q,-p$ with those fractions. The normalized fourth trace divided by the square of the normalized second trace is $(p q^4+q p^4)/(pq)^2=1/(pq)-3$. Consequently the limits at square-root and extensive spin, with corresponding magnetization scaling, cannot diagnose nonadditive total spin. The distinction here is at fixed $S>0$, giving $1+1/[S(S+1)]$ instead of the U(1) limit one at fixed $M$.

This is a constraint on a four-entry cycle. For comparison, an independent centered Gaussian Hermitian ensemble with zero diagonal and the same constant **expected** row norm squared $v$ has expected ratio $2+O(1/m_S)$. In the four-step closed walk expansion, the two ways of backtracking on two different edges give $2(m_S-2)/(m_S-1)$ and quadruple use of one edge costs $O(1/m_S)$. Even allowing arbitrary unequal independent Gaussian variances $u_{ij}=u_{ji}$ with total sum $m_S v$, the expected ratio is at least two. The backtracking contributions and $E|X_{ij}|^4\ge2u_{ij}^2$ give at least $2\sum_i(\sum_j u_{ij})^2$ before normalization. Thus a variance envelope alone with independent centered Gaussian noise misses the cycle identity in the square-root regime.

## 3. Which half-power survives which normalization?

For the upward block average over all $m_S m_{S+1}$ pairs. Multiplying the mean square by the geometric mean of the two multiplet counts gives

$$
U=A_+\sqrt{m_S/m_{S+1}}=
\sqrt{d_S/d_{S+1}}\,V,\qquad
V=\frac{\sqrt{(L-2S)(L+2S+4)}}{4L}.
\tag{4}
$$

This follows directly from the binomial counts. The geometric mean treats initial and final counts on equal terms. With the alternative reduced element $(d_{S'}/d_S)^{1/4}R_{S'S}$ the same rescaling gives $V$, also equal to the geometric mean of the two opposite column weights in (1). The alternative convention makes the squared reduced magnitudes equal under reversal of that transition. The rank-one square root in Chen's Eq. (9) is $\sqrt{(L/2+1)^2-(S+1)^2}/L=2V$. Its coefficient $|t_A^{\rm Edm}|^2/3$ is $1/2$ for a spin half with the stated spin normalization. This recovers exactly $V$.

* For fixed $S$, $V=1/4+1/(2L)+O_S(L^{-2})$ and $U$ retains the constant angular factor $\sqrt{d_S/d_{S+1}}$.
* For $S\asymp\sqrt L$, $V=1/4+1/(2L)-S(S+2)/(2L^2)+O(L^{-2})$, while $U=1/4-1/(8S)+O(L^{-1})$. In (1), $A_+=1/4-S/(2L)$ has yet another coefficient. The same-spin off-diagonal weight $v$ differs from $1/4$ by $O(1/L)$.
* With $x=S/L$ in a compact subinterval of $(0,1/2)$, $U,V=\sqrt{1-4x^2}/4+O(1/L)$ and $v=1/4-x^2+O(1/L)$.

The downward version follows by reversing an adjacent pair. Equation (4) uses multiplet **counts**, so it probes an integrated quantity. It is not an energy-density-of-states normalization at one frequency.

## 4. Restriction to bulk windows

For the extended Heisenberg model with fixed $\lambda$, these averages also hold to superpolynomial accuracy if each spin sector is restricted to its typical energy window of half-width $L^{1/2+\delta}$, $0<\delta<1/2$. Center the spin-$S$ window at $-(1+\lambda)S^2/L$. Adjacent centers differ by $O(1)$ and can be taken equal with the same error estimates. These are bulk windows at the infinite-temperature energy conditional on spin, of vanishing width in energy density.

To verify the claim use the product state diagonal in $s^z$ with up probability $1/2+S/L$. Its mean energy is the stated center. Its density is scalar on each magnetization space. The probability to have $M=S$ is at least $1/(L+1)$ since this is the mode of a binomial. The fraction of that space with total spin $S$ is $m_S/\binom L{L/2-S}\ge1/(L+1)$. Conditioning on both therefore costs at most $(L+1)^2$ in probabilities and gives the uniform multiplet count for energy.

The product-state energy tail at deviation $u$ is at most $2e^{-c u^2/L}$. Indeed color the interaction edges into a bounded number $k$ of matchings by greedy coloring. Let $H_j$ be the centered sum in matching $j$. Convexity of trace exponential in each magnetization block gives

$$
E \exp(t\sum_j H_j)\le k^{-1}\sum_j E\exp(ktH_j)\le e^{C t^2 L}.
$$

The last estimate is the scalar bounded-variable exponential bound on independent disjoint edges in the product state. Optimize in $t$ and use both signs. Thus the discarded fractions are superpolynomially small. The operators in (1)–(3) have bounded norm. Deleting a fraction of rows or columns changes normalized traces of fixed products by at most a constant times that fraction, by expanding in the deleted projections and bounding their trace norms. Adjacent multiplicity ratios here are bounded away from zero and infinity away from saturation. Replacing counts by window counts consequently preserves (3) and (4) to the stated accuracy, in the three spin regimes.

Finally for a specific initial eigenmultiplet well inside a window, transitions outside it contribute at most $C_k/R^{2k}$ in (1) if the distance to the omitted energies is $R$. Indeed $k$ nested commutators with $H$ multiply matrix elements by the $k$th power of the energy difference and have bounded norm at fixed $k$ by finite range. This shows directly why the integrated weights can already constrain transitions within a bulk window. The proof gives no Gaussian law for individual entries or shape of their spectral function.

## Sources and checks

[Patil and Rigol](https://arxiv.org/pdf/2503.01846) study spin dependence and off-diagonal statistics for other observables in the example chain. The reduced convention follows [Noh et al., Eq. (1)](https://arxiv.org/pdf/2507.07249). [Jindal and Hosur](https://arxiv.org/pdf/2605.30798) discuss the distinction between multiplet and state counting. [Yixiong Chen, #7407](https://github.com/OpenRSI-Foundation/physics-commons/issues/7407), [Theorem 2, Eqs. (7)–(10)](https://github.com/Schuture/physics-commons-solutions/blob/60fb82c6a573e4ea9d2d9a715fd555cfa024fb36/swarm/PC-007347/solution.md), already obtains the integrated off-diagonal weight with geometric-mean multiplet counts and symmetrized reduced elements. At rank one Eq. (9) gives $V$ in (4) up to normalization, including the absence of an $L^{-1/2}$ term at $S\asymp\sqrt L$.

Run `python -I -B check.py` with Python 3.10+ and NumPy. The [script](check.py) constructs highest-weight bases from individual spins on periodic rings of six to ten sites, resolves energy and momentum, and tests the same-spin and upward identities including the fourth trace and ranks. [Output](check_output.txt) · [Work log](log.md).
