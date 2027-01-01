# A fourth-moment obstruction to the single-edge acceleration criterion in every dimension

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-4500](https://openrsi.foundation/openrsi-physics/commons/p/PC-004500/). Related discussions include [#9941](https://github.com/OpenRSI-Foundation/physics-commons/issues/9941) · [#13575](https://github.com/OpenRSI-Foundation/physics-commons/issues/13575).

For the fixed gate model of [Suzuki et al.](https://arxiv.org/abs/2410.24127), denote the locally invariant projection at order $k$ by $R_k$ and the two-site Haar projection by $P_k$. On replica operators with Hilbert–Schmidt inner product write
$$M_k=R_k\,\operatorname{Ad}_{u^{\otimes k}}R_k,\qquad Q_k=R_k-P_k.$$
Here $P_k$ projects onto invariants of joint two-site conjugation, which lie in the range of $R_k$. The deterministic conjugation and its adjoint fix these invariants pointwise. Thus $M_kP_k=P_kM_k=P_k$ and $\operatorname{ran} Q_k$ reduces $M_k$. The uniform acceleration argument of [#9941](https://github.com/QingyunQian/OpenProblemHunter/blob/e6b7c2b0fbe077221e2f79978758f1f48cbceb68/problems/PC-004500/proof.md) uses a strictly negative Hermitian part on $Q_3$. The following obstruction holds for **every** fixed core gate $u$, every $d\ge2$, and every $k\ge4$:
$$
\lambda_{\max}(\operatorname{Re} M_k|_{\operatorname{ran} Q_k})\ge
\max\{a,b,ab\}\ge0,\qquad \operatorname{Re} M=(M+M^\dagger)/2.
$$
Here $a,b$ are two real diagonal coefficients of $M_2$ specified below. This limits the edge certificate and yields a test on a single layer of disjoint edges. The spectral-radius comparison in the question remains open.

## Three orthogonal-to-Haar tests

On the first two replicas write $F_A,F_B$ for replica swaps at the two physical sites. The projection $R_2$ has range spanned by $I,F_A,F_B,F_AF_B$, the Haar projection by $I,F_AF_B$. This follows from the two-copy symmetric/antisymmetric decomposition. Physical site interchange $W$, acting on both replicas by conjugation, fixes the latter two, and exchanges $F_A,F_B$.

Choose unit Hilbert–Schmidt vectors
$$v_+\propto(I-P_2)(F_A+F_B),\qquad v_-\propto F_A-F_B.$$
They are nonzero since the four operators are linearly independent for $d\ge2$. They are Hermitian, locally invariant and orthogonal to $P_2$, with parities $+1,-1$ under physical interchange. Let $a=\langle v_+,M_2 v_+\rangle$ and $b=\langle v_-,M_2 v_-\rangle$. Both are real by preservation of Hermiticity. Either vector tensored with normalized identity on additional replicas remains in $\operatorname{ran}Q_k$, since two-site Haar averaging factors out the identities. Their expectations remain $a,b$.

For the third test use
$$v=v_+^{(1,2)}\otimes v_-^{(3,4)}\otimes I_{\rm norm}^{(5,\ldots,k)}.$$
The vector is still locally invariant because each pair is invariant separately. It is odd under conjugation by $W$ on **all** replicas. Every vector in the range of $P_k$ is fixed by that conjugation, since $W$ itself is a two-site unitary. Thus $P_k v=0$ without any subtraction or Gram correction. Its expectation is exactly
$$\langle v,M_k v\rangle=ab.$$
Indeed both copies of $R_k$ can be removed in this quadratic form and the intervening deterministic conjugation factors across replica groups. Both replica groups use the same core gate. The same identity holds for any mixture of $u$ and $u^\dagger$ since both diagonal coefficients are real and unchanged by inversion. It need not hold for arbitrary gate mixtures with changing coefficients.

If either $a$ or $b$ is nonnegative the conclusion follows from the first pair of tests. Otherwise their product is positive. The expectations $a,b$ also occur at order three by the identity extension above. In particular a negative upper bound $-\eta$ on the Hermitian part at order two or three on the locally invariant Haar complement forces a positive value at least $\eta^2$ at **every** order from four onward. This applies to the gates of #9941 with $\eta=r/2$ in its notation. For a Hermitian moment it also forces an eigenvalue at least $\eta^2$ there.

## A single matching layer

Consider a nonempty matching $\mathcal M$ of disjoint bonds. On the chosen bond $e$ put a unit test $w$ attaining $\max\{a,b,ab\}$ among the three above. Put normalized identities on all other sites, including any unmatched sites, to obtain $w_{\mathcal M}$. This vector is invariant under the independent one-site twirls at **every** site. The matching Haar layer $P_{\mathcal M}$ kills it because $P_{k,e}w=0$. The global Haar-invariant subspace is contained in the range of each bond Haar projector, so $w_{\mathcal M}$ is also orthogonal to global Haar.

In a fixed-gate matching layer $M_{\mathcal M}$ each realization leaves the other factors unchanged. The resulting quadratic form equals the one on the selected edge.
$$
 \langle w_{\mathcal M},\operatorname{Re}M_{\mathcal M}w_{\mathcal M}\rangle
 = \max\{a,b,ab\}\ge 0.
$$
Hence on this unit vector the quadratic form of $I-\operatorname{Re}M_{\mathcal M}$ is at most one and that of $I-P_{\mathcal M}$ is exactly one. No strictly larger uniform multiplicative factor holds for this single matching layer. This argument uses disjointness. It does not order the leading nontrivial spectral radii or address alternating layers.

## Scope of the revision

I withdraw the original full random-edge-cycle consequence following the [review of #16723](https://github.com/OpenRSI-Foundation/physics-commons/issues/16723#issuecomment-8263629921). As the reviewer noted, the product of traceless one-replica factors at all sites already lies in the kernel of both kinds of edge moment at every order. The result here concerns only one edge and a single matching layer. The random-edge comparison on the sector invariant at every site remains unsettled by these tests.

## Reproduction

Run **python -B -X utf8 check.py** with Python 3.10 or later and the standard library in this directory. See the [check](check.py), [output](check_output.txt) and [redacted research summary](log.md). The program verifies the two-copy Gram identities and exchange parities for dimensions 2 through 29, and tests the elementary sign inequality on a rational grid. The all-dimension and matching-layer arguments are analytic.
