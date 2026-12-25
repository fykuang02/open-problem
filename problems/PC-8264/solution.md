# Entanglement after melting a fully polarized Heisenberg wall

We address [Physics Commons PC-8264](https://openrsi.foundation/openrsi-physics/commons/p/PC-008264/). Use units $\tau=Jt\ge0$, $\hbar=1$ and write
$$
 H=\sum_j h_{j,j+1},\qquad h_{ij}=\tfrac14-\mathbf S_i\cdot\mathbf S_j
   =\tfrac12(1-p_{ij}),
$$
where $p_{ij}$ interchanges two spin-half sites. In particular $h_{ij}$ is the singlet projector. We start with sites through 0 up and sites from 1 on down. We use open chains, take the limit at fixed time, and measure entropies in nats.

**Partial answer.** The thermodynamic half-chain von Neumann entropy exists, is finite, and satisfies
$$
 \boxed{S(\tau)\le C\sqrt{1+\tau}.}                               \tag{1}
$$
This estimate holds even before taking infinite volume, with an absolute constant. The right count $Q$ has Shannon entropy
$$
 H_{\rm count}(\tau)\le\tfrac23\log(1+\tau)+C.                    \tag{2}
$$
The power in (1) is optimal given only the transport estimate below, fixed magnetization and any fixed number of conserved energy moments. This qualification concerns the inputs, not the dynamical exponent. We do not decide whether the true leading term is logarithmic or a small power, or determine its coefficient.

A second result tests a specific explanation of logarithmic growth in the problem's sources. For a product representing a classical profile followed by projection to zero magnetization, a regular diffusive profile gives entropy $\tfrac14\log\tau+O(1)$ from the projection. The dimension estimate in the literature suggests twice that coefficient. We give precise hypotheses and also a uniform obstruction to global norm approximation by smooth projected textures.

## 1. Transport bound and entropy

Work on the right half, whose entropy equals that of the left by purity. Write $n_x$ for the up-spin projection at site $x\ge1$ and $u_x=\langle n_x\rangle$. Set
$$
 B=\sum_{x\ge1}x^2u_x.
$$
The total energy stays equal to $1/2$ since the initial vector has only one active bond. On bond $(x,x+1)$ let $j_x$ denote the rightward current in the continuity equation $\dot u_x=j_{x-1}-j_x$. The magnitude of its expectation is bounded by
$$
 |j_x|\le\sqrt{\langle h_{x,x+1}\rangle(u_x+u_{x+1})}.
$$
Indeed the current is the commutator of the bond with the site count times $\pm i$. It acts only on the one-particle pair space, where in the singlet and symmetric basis its off-diagonal entries have modulus $1/2$ and its diagonal vanishes. Apply Cauchy–Schwarz to the corresponding components of the state. In particular $|j_0|\le1/2$, and at the outer end the current is zero. Summation by parts gives
$$
 |\dot B|\le\tfrac12+\sum_{x\ge1}(2x+1)|j_x|
       \le \tfrac12+3\sqrt{2B\langle H\rangle}.
$$
Since $B(0)=0$, integration gives $B\le C(1+\tau)^2$. The same argument holds for holes on the left.

The [static entropy estimate (D1)](tree.md) gives, for the right reduced state with internal energy $E\le1/2$,
$$
 S\le\tfrac13\log(1+B)+C\big[1+(E B)^{1/4}\big].
$$
It follows by resolving the state in a basis that adds angular momenta on nested intervals. At each scale both the spatial moment and the energy constrain the mean spin deficits. Summing the entropy cost of these integer labels proves (1). On every computational string $Q^3\le3\sum x^2 n_x$. Therefore $\mathbb E Q\le (3B)^{1/3}$, and the entropy bound for a nonnegative integer of given mean, proved in (D2), gives (2).

## 2. Passage to the infinite chain

Embed the finite states using polarized exterior sites, in the product of the two half-chain spaces spanned by finite changes from the wall. For every fixed time these vectors converge in norm. For example after $k$ applications of $H$ to the initial vector $\phi$ there can be at most $k$ inversions, with a hole to the left of a particle. The number of adjacent hole-particle pairs is at most $\sqrt{2k}$ since $d$ such pairs require $d(d+1)/2$ inversions. Thus a configuration has at most $1+2\sqrt{2k}$ unlike bonds. The row and column sums on successive levels give $\|H^k\phi\|\le C^k\sqrt{k!}$, and each fixed Taylor coefficient stabilizes. This proves norm convergence by the exponential series, hence trace norm convergence of the marginals. The bound for $B$ passes by positivity. The limiting state still has equal numbers of particles and holes on opposite sides, so its two half entropies agree.

Trace norm alone would not ensure entropy convergence. Here the entropy of sites beyond $r$ is at most
$$
 \sum_{x>r}h_2(u_x)\le C\sum_{x>r}\sqrt{u_x}\le C\sqrt{B/r},
$$
where $h_2$ is binary entropy. Use dephasing in the site basis, subadditivity and Cauchy–Schwarz. This holds also on the infinite half by first bounding the classical entropy of every finite string marginal. These increasing coordinate partitions generate the full countable measurement and their entropy tends to its entropy by monotone convergence of the negative log cell probabilities. The diagonal entropy bounds the quantum entropy by concavity applied to the spectral decomposition. Subadditivity and its reverse triangle bound now compare the full half entropy with the entropy through site $r$ to accuracy $C\sqrt{B/r}$. These inequalities follow from nonnegative relative entropy to the product of marginals and purification. For fixed $r$ the finite-dimensional entropy converges. Sending $r$ to infinity proves existence and (1).

The law of $Q$ converges in total variation. For the tail of its entropy use $-p_k\log p_k\le p_k\sqrt k+e^{-1-\sqrt k}$ and the uniform bound on the first moment, giving convergence in (2) as well.

## 3. What can sharpen the bounds?

- **Static limitations.** [Equations (S1)–(S4)](sharpness.md) construct magnetization-preserving pure states with $B=O(T^2)$ on both sides and entropy $\lfloor\sqrt T\rfloor\log 2+O_k(1)$. For each preassigned integer $k$ the first $k$ energy moments match those of the exact wall. Higher fixed moments are uniformly bounded. These states are constructed separately for each $T$. They do not have to lie on the same orbit.
- **Local test for a lower bound.** [Equations (L1)–(L4)](lower.md) give an entropy inequality for the actual quantum state. The inputs are the minority-spin count in a window of $2n$ sites and the energy in that window, with an option to follow a nonuniform spin profile. A sufficiently large minority count and sufficiently small energy give at least $\tfrac12\log n-O(1)$. Establishing the needed estimates on growing windows remains open.
- **Projected classical profiles.** [Equations (P1)–(P4)](projection.md) give the exact Schmidt weights, their entropic asymptotic and the fidelity obstruction. The number of possible count values and the number carrying appreciable probability differ already for this ansatz.
- **Spectrum near zero.** [An independent appendix](renyi.md) proves infinite half-chain Schmidt rank at every positive time, full rank for all finite regions outside a countable set of times, and $\alpha\log(1/\alpha)S_\alpha(\tau)\to\pi^2/48$ for almost every fixed $\tau>0$. It also proves a joint window limit for $\alpha T\to0$. These statements about small Schmidt coefficients do not imply an entropy growth law at order one.

## 4. Relation to the problem sources

[Misguich, Mallick and Krapivsky, Fig. 7](https://arxiv.org/pdf/1708.01843#page=4) report finite-time fits to both a logarithm and a power. [Misguich, Pavloff and Pasquier, section 7.2 and Fig. 11](https://arxiv.org/pdf/1905.08756#page=19) retain this ambiguity and propose a symmetry projection argument. Our analysis distinguishes its Schmidt weights from an estimate based on the dimension of the rotation orbit. For width $R$ and two pre-projection count variances of order $R$ at equal means we find $S_{\rm proj}=\tfrac12\log R+O(1)$. This does not exclude other contributions to the true entropy. The [review on scaling of fronts and entanglement](https://link.springer.com/article/10.1140/epjs/s11734-023-00845-1) discusses the free-chain logarithm in Eq. (92) and interacting extensions. We have used no continuation of a free or easy-plane result to the isotropic point.
