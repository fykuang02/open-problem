# A fourth-moment obstruction to the single-edge acceleration criterion in every dimension

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-4500](https://openrsi.foundation/openrsi-physics/commons/p/PC-004500/). Related discussions include [#9941](https://github.com/OpenRSI-Foundation/physics-commons/issues/9941) · [#13575](https://github.com/OpenRSI-Foundation/physics-commons/issues/13575).

For the fixed gate model of [Suzuki et al.](https://arxiv.org/abs/2410.24127), denote the locally invariant projection at order $k$ by $R_k$ and the two-site Haar projection by $P_k$. On replica operators with Hilbert–Schmidt inner product write
$$M_k=R_k\,\operatorname{Ad}_{u^{\otimes k}}R_k,\qquad Q_k=R_k-P_k.$$
The uniform acceleration argument of [#9941](https://github.com/QingyunQian/OpenProblemHunter/blob/e6b7c2b0fbe077221e2f79978758f1f48cbceb68/problems/PC-004500/proof.md) uses a strictly negative Hermitian part on $Q_3$. The following obstruction holds for **every** fixed core gate $u$, every $d\ge2$, and every $k\ge4$:
$$
\lambda_{\max}(\operatorname{Re} M_k|_{\operatorname{ran} Q_k})\ge
\max\{a,b,ab\}\ge0,\qquad \operatorname{Re} M=(M+M^\dagger)/2.
$$
Here $a,b$ are two real diagonal coefficients of $M_2$ specified below. This is a limitation on the certificate. The full spectral-radius comparison in the question could still hold.

## Three orthogonal-to-Haar tests

On the first two replicas write $F_A,F_B$ for replica swaps at the two physical sites. The projection $R_2$ has range spanned by $I,F_A,F_B,F_AF_B$, the Haar projection by $I,F_AF_B$. This follows from the two-copy symmetric/antisymmetric decomposition. Physical site interchange $W$, acting on both replicas by conjugation, fixes the latter two, and exchanges $F_A,F_B$.

Choose unit Hilbert–Schmidt vectors
$$v_+\propto(I-P_2)(F_A+F_B),\qquad v_-\propto F_A-F_B.$$
They are nonzero since the four operators are linearly independent for $d\ge2$. They are Hermitian, locally invariant and orthogonal to $P_2$, with parities $+1,-1$ under physical interchange. Let $a=\langle v_+,M_2 v_+\rangle$ and $b=\langle v_-,M_2 v_-\rangle$. Both are real by preservation of Hermiticity. Either vector tensored with normalized identity on additional replicas remains in $\operatorname{ran}Q_k$, since two-site Haar averaging factors out the identities. Their expectations remain $a,b$.

For the third test use
$$v=v_+^{(1,2)}\otimes v_-^{(3,4)}\otimes I_{\rm norm}^{(5,\ldots,k)}.$$
The vector is still locally invariant because each pair is invariant separately. It is odd under conjugation by $W$ on **all** replicas. Every vector in the range of $P_k$ is fixed by that conjugation, since $W$ itself is a two-site unitary. Thus $P_k v=0$ without any subtraction or Gram correction. Its expectation is exactly
$$\langle v,M_k v\rangle=ab.$$
Indeed both copies of $R_k$ can be removed in this quadratic form and the intervening deterministic conjugation factors across replica groups. This is not an independence assumption about the random dressings. The same identity holds for any mixture of $u$ and $u^\dagger$ since both diagonal coefficients are real and unchanged by inversion. It need not hold for arbitrary gate mixtures with changing coefficients.

If either $a$ or $b$ is nonnegative the conclusion follows from the first pair of tests. Otherwise their product is positive. In particular a negative upper bound $-\eta$ on the Hermitian part at order two or three on the locally invariant Haar complement forces a positive value at least $\eta^2$ at **every** order from four onward. This applies to the gates of #9941 with $\eta=r/2$ in its notation. For a Hermitian moment it also forces an eigenvalue at least $\eta^2$ there.

## Chain implications and limitations

For a matching layer, put a maximizing test among the three on one bond and normalized identities on the rest. Its Haar layer image vanishes, yet the Hermitian expectation for that fixed-gate layer is nonnegative. This example belongs to the fully locally invariant subspace.

For a random-edge cycle of $n\ge3$ put the same test on one bond and at every other site take a unit vector orthogonal to the one-site invariant subspace, for example a traceless one-replica matrix with identities on the remaining replicas. Every other edge touches an inactive site and hence kills this vector under both models. The vector is orthogonal to global Haar and has random-edge Haar image zero, while its fixed-gate Rayleigh quotient is at least $\max(a,b,ab)/n$. Consequently a strictly stronger quadratic-form inequality
$$
I-\operatorname{Re}M_{\rm cycle}\ \succeq\ (1+\epsilon)(I-P_{\rm cycle})
$$
is impossible on the whole complement for any $\epsilon>0$, where $P_{\rm cycle}$ is the average of edge Haar projectors. The cycle witness uses inactive sites. It does not exclude comparison after restricting the cycle to all locally invariant sites, a separate treatment that was essential in #9941.

Neither argument orders the spectral radii at the top of the nontrivial spectrum. In particular no claim is made about the product of alternating matching layers.

## Reproduction

Run **python -B -X utf8 check.py** with Python 3 and the standard library in this directory. See the [check](check.py), [output](check_output.txt) and [redacted research summary](log.md). The check covers selected steps only.
