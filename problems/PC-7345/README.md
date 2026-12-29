# A lower bound for an irreducible pair of gates at opposite ends of a Haar chain

Feng-Yuan Kuang, Huazhong University of Science and Technology

Partial result for [Physics Commons PC-7345](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7345). For every fixed OTOC order $k\ge2$ there is a system-scale depth at which two specific gates separated by the length of the system have a **pure two-gate variance** at least $c_k n^{-4}$. Removing both singleton terms is essential in this statement. At nearby depths a family of disjoint collections of higher-order interactions has explicit lower bounds. There is no assumption on the location or regularity of the higher-order front.

## 1. Positions and conventions

Take even $n\ge4$ and odd depth $d=2j+1$. Number layers in the direction in which the Pauli $B$ at site 1 is propagated. Odd layers act on $(1,2),(3,4),\ldots,(n-1,n)$ and even layers on $(2,3),\ldots,(n-2,n-1)$. All gates are independent Haar in $U(4)$. $M$ is a Pauli at site $n$. Use
$$
 F=2^{-n}\operatorname{Tr}[(U^\dagger B U M)^{2k}],
 \qquad \mu_j=\mathbb E F .
$$
For a gate set $S$, let $f_S$ be its irreducible conditional mean, i.e. the result of applying $\prod_{g\in S}(I-E_g)\prod_{g\notin S}E_g$ to $F$ where $E_g$ integrates gate $g$. Put $v_S=\mathbb E|f_S|^2$. Different $f_S$ are orthogonal by integrating one gate in their symmetric difference.

Define $L_i$ to be the gate on $(1,2)$ at layer $2i-1$, and $R_h$ the gate on $(n-1,n)$ at layer $d-2h+2$. These lists start at opposite spacetime corners. Put
$$
 D_k=\binom{15+2k}{2k}^2,\qquad
 \Delta\mu_j=\mu_j-\mu_{j-1},\qquad
 \Delta^2\mu_j=\mu_j-2\mu_{j-1}+\mu_{j-2}.
$$
The pointwise inequalities at any $j\ge2$ are
$$
 v_{\{L_1\}},\,v_{\{R_1\}}\ \ge\ \frac{|\Delta\mu_j|^2}{D_k-1},
 \qquad
 \boxed{v_{\{L_1,R_1\}}\ge\frac{|\Delta^2\mu_j|^2}{(D_k-1)^2}.}
 \tag{1}
$$
The second inequality concerns the projection onto the **centered-by-both** subspace. A sum of functions of individual gates cannot account for it.

More generally define
$$
 A_{r,s}=\{L_1,\ldots,L_r,R_1,\ldots,R_s\},\quad
 \mathcal C_{r,s}=\{S\subseteq A_{r,s}:\ L_r,R_s\in S\}.
$$
For $r,s\ge1$, $r+s\le j$,
$$
 \boxed{\displaystyle
 \sum_{S\in\mathcal C_{r,s}}v_S
 \ \ge\
 \frac{|\Delta^2\mu_{j-r-s+2}|^2}
 {(D_k-1)^2 D_k^{r+s-2}}.}                                      \tag{2}
$$
The collections are disjoint as $(r,s)$ varies, since the maximal selected indices on each end determine the collection. Thus (2) can be added over all such pairs. No claim about which particular superset contributes is needed.

## 2. Mixed differences with identity gates

For each gate the allowed functions lie in the span $\mathcal V$ of monomials homogeneous of degrees $2k,2k$ in the 16 matrix entries and their conjugates. This space has dimension at most $D_k$, contains constants by unitarity and is invariant under left multiplication of the gate. With Haar inner product, the sum of squared absolute evaluations of an orthonormal basis is constant by this invariance, and its integral is the dimension. Thus squared evaluation norm at the identity on $\mathcal V\ominus\mathbb C$ is at most $D_k-1$. All functions here have canonical continuous versions. Evaluation uses no probability assigned to a Haar-null conditioning event.

Let $H(r,s)$ be the conditional mean given $A_{r,s}$ evaluated with every listed gate set to identity. Then
$$
 H(r,s)=\mu_{j-r-s}\qquad (0\le r+s\le j).
 \tag{3}
$$
Indeed $B$ does not move through the initial $2r$ layers since the gates touching its site were removed. Move the final $2s$ layers cyclically to the opposite probe. They do not move $M$ either. The remaining interval has the original parity and independent gate law. The same argument holds sample by sample if the middle gates are coupled to the shortened circuit.

Take $H(r,s)-H(r-1,s)-H(r,s-1)+H(r-1,s-1)$. By orthogonal expansion of the conditional means this equals the sum of $f_S(I)$ over precisely $\mathcal C_{r,s}$. By (3) it is $\Delta^2\mu_{j-r-s+2}$. On the direct sum of those function spaces the squared norm of evaluation is bounded by
$$
 \sum_{S\in\mathcal C_{r,s}} (D_k-1)^{|S|}
 =(D_k-1)^2D_k^{r+s-2}
$$
by tensor products and the binomial formula. Cauchy–Schwarz proves (2). First differences with one gate give the singleton bounds in (1).

## 3. There is a nonnegligible pure pair at linear depth

For $n$ large, $\mu_j=1$ as long as $2j+1<n-1$ by the strict circuit cone. At some $J=O_k(n)$ one has $|\mu_J|\le1/2$. We give details of the second input to specify the needed mixing accuracy.

Set $p=2k$ and $D=2^n$. The expectation can be evaluated by the $p$-copy averaged conjugation on $B^{\otimes p}$ followed by contraction against $M^{\otimes p}$ and a cycle permutation, divided by $D$. The two tensors have unnormalized Hilbert–Schmidt norms $D^{p/2}$. By [Haferkamp, Theorem 2, brickwork bound](https://arxiv.org/pdf/2203.16571), at fixed $p$ the two-layer moment differs from global Haar projection by an operator with norm at most $q_p<1$ uniformly for sufficiently large even $n$. Reversing the order takes the adjoint. Both layers fix the global invariant space and preserve its orthogonal complement. Thus the contraction error after $2J+1$ layers is at most $D^{p-1}q_p^J$, less than $1/4$ for a suitable linear $J$.

The global Haar contraction is $O_p(D^{-1})$. By Schur–Weyl duality the Haar projection on $p$ copies is projection onto the permutation operators. Their trace Gram matrix has entries $D^{\#\text{cycles}(\sigma^{-1}\pi)}$, hence equals $D^p(I+O_p(D^{-1}))$ at fixed $p$. Inner products with $B^{\otimes p}$ vanish on any permutation with a fixed point, and otherwise have absolute value at most $D^{p/2}$ by the cycle trace formula. The same estimate holds for the output tensor with $M$, after shifting the permutation by the contraction cycle. Inverting the finite Gram matrix and including the normalization $1/D$ proves the claim.

Let $j_0$ be the last index with $2j_0+1<n-1$ and $W=J-j_0$. Since $\Delta\mu_{j_0}=0$, telescoping twice gives
$$
 1/2\le|\mu_J-\mu_{j_0}|
 \le\sum_{i=1}^W(W+1-i)|\Delta^2\mu_{j_0+i}|.
$$
Consequently some $j_*\in(j_0,J]$ satisfies $|\Delta^2\mu_{j_*}|\ge1/[W(W+1)]$. The pair bound (1) is then $\Omega_k(n^{-4})$ at $d_*=2j_*+1=\Theta_k(n)$. This itself guarantees inverse-polynomial total variance there. Likewise some possibly different linear depth has both endpoint singleton variances $\Omega_k(n^{-2})$. Using Cauchy–Schwarz in the same sum yields a cumulative pair variance over these depths of at least
$$
 \frac{1}{4(D_k-1)^2\sum_{i=1}^W i^2}.
$$

At depth $d_*+2a$ for integer $0\le a\le C\log n$, all $a+1$ collections with $r+s=a+2$ simultaneously have mass at least
$$
 \frac{1}{W^2(W+1)^2(D_k-1)^2D_k^a}.
$$
For fixed $C,k$ this is still inverse polynomial. Each collection needs gates from both ends. Omitting either prescribed last gate of a collection loses its whole mass in the conditional-mean approximation.

## Scope and relation to earlier work

[Mele et al.](https://arxiv.org/abs/2609.37890) derive a slope-to-variance mechanism and forward persistence, and analyze individual gates at first order. [Qian #7722](https://github.com/OpenRSI-Foundation/physics-commons/issues/7722) gives a strip upper bound near the ballistic meeting depth and a tensor formula for all sets, detailed in the [proof](https://github.com/QingyunQian/OpenProblemHunter/blob/3d39256b579dc536a213dcad501847e9155f1d53/problems/PC-007345-result/proof.md). Here mixed differences and endpoint delays isolate a pure distant pair and disjoint groups of multi-gate interactions with lower bounds. The two gates can both lie inside a moving strip. Their polynomial weights need not be a constant fraction of total variance. We do not determine the optimal strip width, typical interior contributions, or the precise location of the higher-order depth transition.

Run **python -B -I -X utf8 check.py** with NumPy. [Checks](check.py) verify two-sided gate deletion on exact circuit instances to numerical precision, subset selection by inclusion-exclusion and the curvature bound on test profiles. [Output](check_output.txt) · [Research record](log.md).
