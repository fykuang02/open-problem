# An error witness from commutator eigenspaces, sharp on two local chains

[PC-3400](https://openrsi.foundation/openrsi-physics/commons/p/PC-003400/). The same bounded nearest-neighbor Hamiltonian at the same time can have errors $0.2$ and $0.8$ for full-rank isospectral ancillas with **every proper marginal identical**. A second construction gives a sharp spatial Schmidt-number bound approaching unit error for separable ancillas while allowing perfect transfer with an entangled ancilla. I give error bounds at a specified evolution. They do not claim a lower bound on runtime after optimizing over arbitrary control protocols.

## Eigenspace test

Let $\varepsilon$ be half the diamond distance specified in the question. Set
$$
 A=\Xi_T^\dagger(X_f),\quad C=\tfrac{\mathrm i}{2}[A,Z_i],
 \quad W(V)=\langle +y|V|+y\rangle_i .
$$
Both $A,C$ are Hermitian contractions by unital positivity and the commutator bound. For every ancilla state $\sigma$,
$$
               \varepsilon\ge \frac{1-\operatorname{Tr}(\sigma W(C))}{2}.       \tag{1}
$$
Indeed the $X$ expectations at the output for inputs $|\pm x\rangle$ differ from $\pm1$ by at most $2\varepsilon$. Half their signed difference is $\operatorname{Tr}(\sigma W(C))$, as seen by expanding $A$ on the input Pauli basis. In particular $W(C)$ is the $X_i$ coefficient of $A$.

For $-1\le a<1$ let $P$ be the spectral projector of $C$ onto $(a,1]$. Then $C\le a I+(1-a)P$. Across any specified spatial partition of the ancillas, let $\sigma$ have Schmidt number at most $s$, meaning it is a convex combination of pure states of Schmidt rank at most $s$. For a possibly unnormalized bipartite vector $v$ write $d_j(v)$ for its decreasing Schmidt coefficients. We obtain
$$
 \varepsilon\ge\frac{1-a}{2}
 \left(1-\sup_{\psi\in\operatorname{ran}P,\ \|\psi\|=1}
       \sum_{j=1}^s d_j(\langle+y|_i\psi\rangle)^2\right).                    \tag{2}
$$
The supremum is zero for an empty range. For a pure ancilla $\phi$, its projector weight equals the maximum of $|\langle\psi|+y,\phi\rangle|^2$ over that range. Maximizing over $\phi$ of rank at most $s$ gives the sum in (2) by singular value decomposition. Mixtures follow by linearity. This tests the entire subspace, so arbitrary eigenbasis choices at degeneracies have no effect. With an approximation $C'$ of norm error at most $\delta$, applying (1) with $C'$ and subtracting $\delta/2$ remains valid.

## Static example with no information in proper marginals

Use $L=4b+1$, sender 1, receiver $L$ and
$$
 H=\sum_{j=1}^{L-1}\frac{\sqrt{j(L-j)}}{2L}
                  (X_jX_{j+1}+Y_jY_{j+1}),\qquad T=\pi L/2 .
$$
The bond norms are at most $1/2$. This is a standard spin mirror, see [Spin Chains as Perfect Quantum State Mirrors](https://arxiv.org/abs/quant-ph/0501007) and [initialization issues in spin-chain transfer](https://arxiv.org/abs/1102.1685). Here are the needed identities. Use creation operators $c_j^\dagger=Z_1\cdots Z_{j-1}|1\rangle\langle0|_j$. The strings give the canonical anticommutators and the Hamiltonian is number-preserving hopping with one-particle matrix $(2/L)S_x$ in spin $(L-1)/2$. A rotation by $\pi$ mirrors that basis with phase $(-\mathrm i)^{L-1}=1$, as follows by taking the symmetric power of the spin-half rotation. Thus $c_L^\dagger(T)=c_1^\dagger$. The total parity is conserved and $Z_L(T)=Z_1$. Undoing the string gives
$$
 X_L(T)=X_1 P_{\rm anc},\qquad Y_L(T)=Y_1P_{\rm anc},\qquad
 P_{\rm anc}=\prod_{j=2}^L Z_j .
$$
In particular $C=Y_1P_{\rm anc}$. The channel is a random $Z$ flip with probability $(1-\operatorname{Tr}(\sigma P_{\rm anc}))/2$. This is exactly its error, by (1) and the convex mixture upper bound.

Take $\sigma_\pm=2^{1-L}(I\pm0.6P_{\rm anc})$. They are isospectral by a local bit flip. Tracing out any ancilla makes them identical. Nevertheless (1) gives $0.2$ and $0.8$, respectively. Any valid lower bound depending only on the Schatten norms and the eigenvalues of $\sigma$ can give at most $0.2$ on the second instance because the entire commutator is unchanged.

## Sharp spatial-entanglement separation

Now take $2r$ ancilla sites in two adjacent groups of $r$ and use
$$
 |b_r\rangle=2^{-r/2}\sum_{x\in\{0,1\}^r}|x\rangle|x\rangle,\qquad
 B=|b_r\rangle\langle b_r| .
$$
Apply $I_1\otimes B+Z_1\otimes(I-B)$ followed by successive nearest-neighbor swaps conveying site 1 to the last site. This gives $C=Y_1\otimes(2B-I)$ and the exact error $1-\operatorname{Tr}(\sigma B)$. In (2) take $a=-1$. The $+y$ slice of the upper eigenspace lies on the line spanned by $b_r$, and includes its unit vector. Hence
$$
                  \varepsilon\ge 1-s/2^r\qquad(1\le s\le2^r).
$$
This is attained by the normalized sum of any $s$ matched basis pairs. Pure inputs here are all isospectral. Mixed examples can be made by adding the same maximally mixed fraction to any of them. One may also tensor in spectator ancillas on the transfer path, using identity on those sites in the projector. The same bound follows by tracing the spectators out locally.

For explicit locality, use time-dependent bounded nearest-neighbor terms without initialized work qubits. Inverse Bell preparation maps $b_r$ to the all-zero word. Routing by adjacent swaps suffices. After this basis change, apply unconditional $Z$ on the sender and a rotation $\mathrm i Z$ controlled on all ancilla bits being zero, then undo the basis change. The extra phase $\mathrm i$ on the good subspace acts only on the ancillas and changes neither the channel nor the commutator.

To implement the multicontrol, every special-unitary qubit rotation is a group commutator of two such rotations. In a diagonal basis use
$$
   A_0=\mathrm i X,\quad B_0=e^{-\mathrm i\phi Z/2},\quad
   A_0B_0A_0^\dagger B_0^\dagger=e^{\mathrm i\phi Z}.
$$
Control $A_0$ on the first half of the conditions and $B_0$ on the other half. Their group commutator is identity unless all hold. Recursing in balanced halves gives $O(r^2)$ singly controlled gates, since the recursion has branching four and depth $\lceil\log_2(2r)\rceil$. Each takes $O(r)$ adjacent gates with routing and restoration. Every adjacent unitary has a Hermitian logarithm of norm at most $\pi$, giving piecewise constant bounded interactions in $O(r^3)$ time. None of these control steps depends on the initial ancilla state.

## Scope and verification

[Thermal Throttling of Quantum State Transfer](https://arxiv.org/pdf/2608.19315) obtains commutator growth bounds given spectral information about the ancillas. The extra information here is orientation relative to a fixed probe in (1), and a spatial subspace overlap in (2). The examples concern the requested error alternative. The static example resolves the distinction even without spatial entanglement, while the second tests entanglement across a growing cut.

Run `python -I -B -X utf8 check.py` with NumPy and SciPy. [The checks](output.txt) verify both chains' three adjoint Pauli identities at five sites and the control recursion.
