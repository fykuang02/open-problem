# PC-2685 · Testing a Rydberg string against a frozen initial state

**Partial theoretical result.** For attractive exchange on every real-space bond I obtain a finite-size energy penalty for spreading over more than three consecutive synthetic sites when the microwave hopping is zero. It decays at most algebraically in a dipolar chain. Separately, at nonzero hopping I certify ground-state distance histograms, gap bounds and energy thresholds excluding mixtures of disconnected clusters in three- and four-atom chains. These give targets for preparation and a test against localized quenches. I have no experimental data or proof of a thermodynamic phase at fixed nonzero hopping.

## What is assumed

Take $N\ge2$ distinguishable sites with one atom each, $M\ge3$ internal states in an open synthetic chain and $m_i\in\{1,\ldots,M\}$. Let $R_{i,a}=|a+1\rangle_i\langle a|$, with $a=1,\ldots,M-1$. Use

$$
H=H_0-w\sum_{i,a}(R_{i,a}+R_{i,a}^\dagger),\qquad
H_0=-\sum_{i<j}J_{ij}\sum_a(R_{i,a}R_{j,a}^\dagger+R_{i,a}^\dagger R_{j,a}).
$$

Here $J_{ij}=J_{ji}>0$ **for every pair**, with no dependence on $a$. In the calculations $J_{ij}=J/|i-j|^3$ on an open chain. The hopping sign can be changed by alternating synthetic phases, so take $w\ge0$. That transformation leaves exchange invariant. For physical exchange coefficients of the opposite sign on all bonds the results apply to the **upper** spectral edge by negating the Hamiltonian and adjusting the hopping convention. They do not predict the repulsive ground state.

The [review posing the problem, p. 54](https://arxiv.org/pdf/2503.01465) motivates uniform synthetic hopping. The [pumping experiment](https://arxiv.org/html/2512.12364v1) describes five-level implementations and access to both interaction signs in potassium. [Krebs et al., Eq. 1 and Fig. 2](https://arxiv.org/html/2612.15348v1) study freezing and thermalization following a centered quench, including $w/h\simeq0.48$ MHz and $V_0/h\simeq+2.89$ MHz. I borrow the approximate **magnitude ratio** $1/6$ and level count for a chain benchmark. Neither the geometry nor the sign of the ground-state problem is being fitted to those data.

## A width penalty from the dipolar tail

The [original proposal](https://arxiv.org/pdf/1708.02112), [strong-coupling analysis, especially Appendix A](https://arxiv.org/pdf/1812.02229) and [Monte Carlo study](https://scalettar.physics.ucdavis.edu/publications/PhysRevA.105.063320.pdf) already motivate narrow strings or membranes. In particular the nearest-neighbor chain has width-two and width-three ground strings at zero hopping, with an exponentially small energy cost discussed for a width-four construction. The following comparison uses all physical bonds and gives an explicit lower bound even for the least costly wide sector.

Write $n_a$ for the number of atoms on level $a$, $k=\sum_{a\ {\rm odd}} n_a$ and $W=1+\max_i m_i-\min_i m_i$. Count missing opposite-parity exchanges by

$$
c=\sum_{\substack{a\ {\rm odd},\,b\ {\rm even}\\ |a-b|>1}} n_a n_b,\qquad
D=c+\mathbf 1_{\{k=0\ {\rm or}\ k=N\}}.
$$

Treat these functions as diagonal observables. Define the binary adjacency matrix $A_k$ for $k$ ones on $N$ sites, with amplitude $J_{ij}$ to exchange unequal bits. Set

$$
\Lambda=\max_{0\le k\le N}\lambda_{\max}(A_k),\quad
j=\min_{i<j}J_{ij},\quad S=\max_i\sum_{l\ne i}J_{il},\quad
\delta=\frac{j^2}{\sqrt{S^2+j^2}+S}.
$$

Then $E_0(H_0)=-\Lambda$ and

$$
H_0+\Lambda I \ \succeq\ \delta D\ \succeq\ \delta\,\mathbf 1_{\{W\ge4\}}. \tag{1}
$$

For the chain $j=J/(N-1)^3$ and $S\le 2\zeta(3)J<2.5J$, so $\delta>J/[6(N-1)^6]$. This is a cost relative to the ground energy for states supported entirely on wide configurations. It need not bound low excitations inside a narrow sector. A missing physical bond would set $j=0$ and remove this guarantee.

### Proof

At $w=0$ all $n_a$ are conserved. In any fixed sector assign a separate tag to each copy of each level. On the $N!$ arrangements of the tags the adjacency $C$ swaps a pair of tags if their levels are adjacent, with weight $J_{ij}$ determined by their current sites. Lifting a wavefunction by assigning equal amplitudes to all arrangements with the same physical word intertwines $-H_0$ with $C$, up to the constant normalization of the lift. Indeed every allowed site swap projects to precisely its physical swap. Thus $\lambda_{\max}(C)$ bounds the physical maximum from above.

Now add the $c$ incompatible odd-even **tag pairs**, one at a time. At an intermediate step let $C$ denote the current adjacency, $\psi$ a nonnegative unit top eigenvector and $\lambda$ its eigenvalue. For the next missing tag pair, $T$ interchanges those two tag names, a self-adjoint permutation. The added weighted swap $U$ satisfies $U\ge jT$ entry by entry. In any row, conjugation by $T$ only changes the allowed site swaps incident on the two sites currently hosting the tags. Each changed coefficient differs by at most the relevant $J_{ij}$. Symmetry and the absolute row-sum bound give

$$
\|TCT-C\|\le 2S,\qquad \langle T\psi,C T\psi\rangle\ge\lambda-2S.
$$

For $s=\langle\psi,T\psi\rangle\ge0$ and $\phi=\psi+tT\psi$, $t\ge0$, the Rayleigh quotient gain is bounded by

$$
\frac{\langle\phi,(C+U)\phi\rangle}{\|\phi\|^2}-\lambda
\ \ge\ \frac{j[2t+(1+t^2)s]-2St^2}{1+t^2+2ts}
\ \ge\ \frac{2jt-2St^2}{1+t^2}.
$$

The second inequality follows by cross multiplication from $j(1-t^2)^2+4St^3\ge0$. Choosing $t=j/(\sqrt{S^2+j^2}+S)$ gives the gain $\delta$. This works even when the initial graph is reducible.

After all additions, only parity matters. A strictly positive top eigenvector of $A_k$ lifts to a strictly positive eigenvector on the tags, so the final top eigenvalue is exactly $\lambda_{\max}(A_k)$. Thus the initial physical top eigenvalue is at most $\Lambda-c\delta$. Any $k$ is realizable using the two levels 1 and 2, proving attainability of $\Lambda$. A pure-parity sector has zero adjacency and $\Lambda\ge\max J_{ij}\ge\delta$ by a two-configuration trial state. Finally for mixed parity and $c=0$, every odd label must be adjacent to every even label. Either the extrema have opposite parity and are adjacent, or they share an intervening neighbor and differ by at most two. This proves (1).

For a direct check, place one tag at each of levels 1 through 4 on four atoms. The only absent opposite-parity tag swap is $(1,4)$. Comparing the two 24-dimensional matrices before and after this addition gives a Perron increase of at least $0.218167846J$. The code checks that this exceeds $\delta$ using $j=J/27$ and $S=17J/8$.

### What this says about distance

For any zero-hopping ground state, $|m_i-m_l|\le2$ with probability one at **all** separations, irrespective of synthetic chain length. There is a sharper prediction for a fixed compatible ground multiset. Let $p_{il}^{\rm diff}$ be the probability of unlike bits in the normalized squared Perron vector of $A_k$. Then $\Pr(|m_i-m_l|=1)=p_{il}^{\rm diff}$. For width three let $n_L,n_R$ count the two outer levels, $b=n_L+n_R$, and $p_{il}^{\rm out}$ the binary probability that both sites have the outer parity. Then

$$
\Pr(|m_i-m_l|=2)=p_{il}^{\rm out}\frac{2n_Ln_R}{b(b-1)}.
$$

For width two the last probability is zero. To see this, the mixed-parity tagged swaps in a compatible multiset generate every permutation, since transpositions on a connected graph generate the symmetric group. The lifted positive binary eigenvector is therefore unique up to normalization and uniform over assignments at fixed parity pattern. The last factor is sampling without replacement. Diagonal correlations of superpositions of distinct multisets are mixtures of these laws.

For a state of energy $E$ at finite hopping, a ground multiset at zero hopping is still a trial state of expectation $-\Lambda$, since a single hop changes its counts. The one-site adjacency norm is $2\cos[\pi/(M+1)]$. Consequently

$$
\Pr(W\ge4)\le\langle D\rangle
\le\frac{E-E_0(H)+2Nw\cos[\pi/(M+1)]}{\delta}. \tag{2}
$$

This controls vanishing hopping, for example $N^7 w/J\to0$ in chain ground states. It is too weak at the ratios below. I use separate finite-system certificates there.

## Nonzero hopping and an energy test for collective binding

For $M=5$ let $P_d(r)$ average $\Pr(|m_i-m_{i+d}|=r)$ over the $N-d$ site pairs. The table gives the ground-state mean square $\sum_r r^2P_d(r)$ and a separate whole-chain width probability. All displayed predictions are rounded. The gap column is a conservative lower bound on $(E_1-E_0)/J$. Every biseparable state has $E/J\ge e_{\rm cut}$, including arbitrary mixtures of products across different nontrivial bipartitions.

| $N$ | $w/J$ | $E_0/J$ | gap bound | $e_{\rm cut}$ | $\Pr(W\ge4)$ | $d=1$ | $d=2$ | $d=3$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|3|1/6|−2.10309719|0.06143|−2.096647|0.021580|1.135656|1.219573| |
|4|1/6|−3.02153980|0.07015|−3.015227|0.049593|1.123713|1.194932|1.257328|
|4|1/3|−4.02631828|0.17215|−4.018400|0.108080|1.294194|1.421874|1.532059|

For example, the four-atom end-pair tail $P_3(3)+P_3(4)$ rises from 0.016107 to 0.034945 as $w/J$ doubles. For comparison the independent $J=0$ product ground state has one-site probabilities $(1,3,4,3,1)/12$ and mean square difference 2.333333 at every separation. A perfectly frozen centered product has zero difference, so narrow populations alone are ambiguous.

### How to verify the numbers

Run [check.py](check.py) with standard Python 3.14 and compare [check_output.txt](check_output.txt). Only reported decimals use floating point. The program builds the integer matrix $K=-sH/J$ with scale $s=24$ or $216$. Shifted power iteration rounded back to positive integers constructs a trial vector $v$. The final component ratios give exact rational bounds

$$
l=\min_i (Kv)_i/v_i\le\lambda_1(K)\le u=\max_i (Kv)_i/v_i.
$$

Strictly positive hopping connects all words. To certify $\lambda_2(K)<z<l$, the program counts negative directions of $zI-K$, at $z/s$ equal respectively to $49/24$, $425/144$, $185/48$. It decomposes by commuting real-space and synthetic reversals. In each sign sector sum the distinct words in a reversal orbit with their character signs, omitting inconsistent stabilizers. The four bases together span the space. Congruence by these vectors and positive denominator clearing preserve total inertia. Fraction-free symmetric elimination gives successive leading minors, beginning with the empty minor 1. All are nonzero, and the sign changes count negative pivots because each diagonal pivot is the ratio of consecutive minors. There is exactly one negative pivot overall.

Write $g=(l-z)/s$ and let $F$ denote population in the exact ground vector. For any density matrix,

$$
1-F\le\frac{E/J+u/s}{g}.
$$

For the normalized trial vector the right hand side is at most $(u-l)/(l-z)<10^{-20}$. Its trace distance from the ground state is below $10^{-10}$, bounding the error of each probability by that amount and of each mean square by $16$ times that amount before decimal rounding.

For a product across cut $A$, the squared overlap with the trial vector is at most the largest eigenvalue of its reduced density matrix $\rho_A$, hence at most $\sqrt{\operatorname{tr}\rho_A^2}$. The program forms every such purity by integer Gram products and rounds the largest square root upward to a multiple of 0.001. Adding $10^{-10}$ gives a bound $b_*$ on exact ground population of any biseparable mixture by linearity. Rounding $-u/s+g(1-b_*)$ **down** gives $e_{\rm cut}$. This is a sufficient witness, with no claim of optimality.

### A thermal target and a quench exclusion

In the four-atom example at $1/6$ the first excitation energy is above $0.07J$. For a Gibbs state with $k_B T/J\le0.007$ the function $x\exp[-x/(k_B T)]$ decreases above this gap bound. Keeping just the ground term in the denominator gives

$$
\frac{E_T-E_0}{J}\le624\times0.07\exp(-10)<0.002.
$$

Thus this conservative temperature range suffices to pass the energy witness in the ideal model. This is neither a critical temperature nor a necessary condition. In contrast, any sudden preparation diagonal in the level-word basis has energy zero, which stays fixed under isolated evolution at the final Hamiltonian. Since $-H$ is nonnegative entrywise, its spectral radius is $-E_0$ and every excited energy is at most $-E_0$. The zero-energy ensemble then has $F\le1/2$ for all times.

## Proposed measurement and failure modes

1. For the attractive model start with the single-atom hopping ground orbitals and ramp the interaction ratio at strictly positive hopping. For finite chains the ground vector stays unique by connectivity and Perron positivity, so any continuous path of this form has a positive minimum gap on a compact interval. The endpoint bounds do not set a safe ramp time. Vary the ramp duration and hold time, then compare with a sudden preparation of all atoms at the central level under the same final Hamiltonian.
2. On repeated preparations measure level pairs and compute $P_d$. Full $W$ needs joint level readout on the whole chain. One central-level fluorescence image alone cannot provide these observables. Measure energy on additional copies by resolving the two-level operators $X=R+R^\dagger$ and $Y=-i(R-R^\dagger)$ for each link, assigning zero outside its doublet. The exchange term for the link is $-J_{ij}(X_iX_j+Y_iY_j)/2$. This requires phase-calibrated rotations and readout with exchange negligible or compensated during analysis.
3. Require an **upper** confidence bound on the ideal energy below the indicated threshold. For four atoms at $1/6$, the allowance above the ground energy is only about $0.00631J$. For example, $E/J\le-3.020$ certifies $F>0.978$ and excludes all biseparable mixtures. For an isolated sudden centered quench the energy stays exactly zero, even if populations appear stationary. The test certifies ground proximity independently of the preparation route. It does not prove thermal equilibration.
4. Include leakage, calibration and statistical errors. If measuring a perturbed Hamiltonian $H'$ with $\|H'-H\|\le\epsilon J$, add $\epsilon$ to the measured upper bound in units of $J$ before applying the witness. This only compares a state to the ideal model in its specified Hilbert space. Unbounded leakage, level-dependent interactions or uncompensated detunings can invalidate the inference. The example precision may be prohibitive. No experiment or large-array scaling test has been performed here.
