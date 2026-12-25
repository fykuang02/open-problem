# The graded gas at a fixed nonzero measured fraction

The conclusions (G3), (G15), (G16) and the absence of a spin Drude atom in the [two-color gas](gas.md) extend to every fixed $0<\alpha\le1$ in [the collision prescription](kinetic.md). In those variables the statement reads
$$
   \mathcal F_{\lambda,\alpha}(y\mapsto e^{ipy})\longrightarrow1,
       \qquad
   0\le m_\alpha(\lambda)\longrightarrow0
                      \qquad(\lambda\to\infty).                    \tag{E1}
$$
It also holds against smooth compactly supported test functions with limit evaluation at zero. Indeed multiplying the spatial and temporal coordinates in (K1) by $\lambda>0$ gives unit Poisson intensity and time $T=\lambda$, with the same random marks and gates. The tagged position variable there is $y=x/T$. Here we justify all changes to the gas argument for the extra color. No uniformity as $\alpha\downarrow0$ is used.

## 1. Graded line labels

Use the parities of (K2), with odd colors $+,-$ of weights $\alpha/2,\alpha/2$ and an even color $0$ of weight $1-\alpha$. Write $S^a$ for the spin matrices on the doublet extended by zero and $s=S^3$. The one-line state has diagonal density $\rho$ given by these weights. We may take $0<\alpha<1$ since at $\alpha=1$ the dynamics restricts to the doublet. In (G2) replace the spin trace by the product expectation $\omega_\rho$ conditional on the lines and set $\chi=\alpha/4$. The normalization is still exactly the difference of the two tagged experiments by conditioning the initial color on the marked line. In particular it incorporates the probability of the marked line being in the measured doublet in the stationary gas.

Relabel spin factors from spatial to straight-line order by graded permutations. On a finite sample each interchange in this relabeling contributes the graded transposition $P^g_{ij}$ of the two lines. It interchanges the local graded algebras by conjugation, and permutations of many factors are represented consistently by the adjacent graded swaps. For separated labels use the graded matrix units of (1) of the [width argument](lower.md), so that $P^g_{ij}=\sum_{a,b}\epsilon_b E_i^{ab}E_j^{ba}$. Replacing the physical final spatial order by this labeling also conjugates the final measured operator, simply moving each $s$ to its line. Thus the response is unchanged.

Using $d=u_i-u_j$ as in (G4), the gate in fixed labels is
$$
   P^g_{ij} R(k_i,k_j)=-\frac{P^g_{ij}+id}{1-id}
                \quad\text{with }R\text{ from (K2)}.              \tag{E2}
$$
For conjugations we can replace this by $(P^g_{ij}+id)/(1+id)$ since the difference is a scalar phase. This is the rational gate of the two-color proof with a graded swap and the argument $-d$. All braid and cancellation identities used there apply because the graded transpositions obey the ordinary permutation relations. These gates are even and conserve every total color population, hence preserve the product state in a finite sample. Graded locality keeps the speed bound two. Indeed a gate on two lines commutes with the algebra of every other line, and the line relabelings only transport supports. This is also a construction of the local evolution on the infinite graded product by restriction to finite causal cones.

## 2. Area and the large-rapidity estimate

On a finite sample set
$$
  B_{ij}=\tfrac i2(s_i-s_j)P^g_{ij},\qquad
  Z=\sum_{x_i<x_j} B_{ij},\qquad
  Y=Z-\sum_i u_i s_i .                                             \tag{E3}
$$
For a crossing pair $i,j$, the terms involving a third line are invariant in sum. Conjugating them by the pair transposition merely exchanges their two labels, so the sum commutes with (E2). On the pair the identity after (G4) applies with the rapidities negated. This proves exact conservation of $Y$.

For the sweep estimate (G5), the partial expectation of $P^g_{ij}$ over $j$ is $\operatorname{diag}(\epsilon_a p_a)$ on $i$, where $p_a=\rho_{aa}$. It commutes with $s_i$, so the cross terms in the conjugation of $s_i$ again have zero partial expectation in sum. Also $P^g_{ij}s_iP^g_{ij}=s_j$ has zero partial expectation over $j$. Thus the multiplier remains $d^2/(1+d^2)$. A fresh partner can be eliminated in reverse order because the earlier gates in the sweep do not touch its algebra and are even. Equivalently permute that partner to the end by graded swaps before taking its partial expectation. The product-state norm is preserved by every gate, and single-line spins are mutually orthogonal initially and at any common final time. This proves (G5) with $\chi=\alpha/4$. The same proof of (G11) now applies to (E3). The conditional fourth norm bound for the spin sums follows from independence at equal times. All operators in the conditional pairing commute with the finite-sample product density, so the state restricts to a trace on the algebra used in this estimate.

## 3. The fiber and the area pairing

For (G6) take the cell Hilbert space with its product-state inner product and a homogeneous orthonormal basis, as in Section 2 of the width argument. The basis can also be chosen of definite charge under the simultaneous phase rotation multiplying both doublet colors by $e^{i\theta}$. Ordered products on distinct cells are orthonormal by the matching parity argument there. The dynamics and its inverse are even, preserve the product state and have the same cell propagation bound, so the unitary group, the finite Laurent fibers and (G7)–(G10) follow unchanged. The doublet rotations commute with the gates, and all the initial spin fields are invariant under the simultaneous phase rotation. Thus the profiles in (G12) can be approximated by words of total charge zero. To see this, project the finite-word approximants onto charge zero by phase averaging, which is a contraction preserving the support and the anchor. Such words are even, and in any finite collection of cells they commute with the product density since this density is a function of the total doublet count at fixed line configuration. Consequently all trace Hölder estimates used in (G12)–(G13) hold on the restricted algebra of approximants and fields. The area is also in this algebra.

There is one sign in the replacement for (G13). Write $s_a$ for the eigenvalue of $s$ on color $a$. Then
$$
     B_{ij}=\tfrac i2\sum_{a,b}\epsilon_b(s_a-s_b)
                              E_i^{ab}E_j^{ba}.
$$
Every nonzero summand is centered on both lines. The part with both colors in the doublet is exactly $-(\mathbf S_i\times\mathbf S_j)^3$, since both colors are odd. All remaining terms have one odd factor at each of the two lines. In particular the fourth moment of the area conditional on $m$ lines is still $O((1+m)^4)$. Expanding into the displayed products, a line occurring only once contributes zero after putting the factors in line order with the graded signs. The same-cell terms can be discarded at the same cost as in (G13).

For lines in distinct cells the odd terms of this display cannot contribute to the limiting pairing against two even words. A connected quadruple costs $O(N^{-1})$ as before, since cells have finite count moments and the two words have fixed support. In a two-pair configuration, an odd cell factor paired with an even word is odd and has zero expectation. The even part of the area gives the negative of the right side of (G13). This same sign occurs on both sides of the limiting invariance identity (G11), and cancels. Thus (G14) again forces $\mu=\delta_0$. Finally (G15)–(G16) use only stationarity, the Poisson insertion identity and conservation of spin, all valid with the conditional state and $\chi$ above. This proves (E1).
