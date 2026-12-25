# A bilocal crossing perturbation in a homogeneous two-layer qubit circuit

For [PC-9127](https://openrsi.foundation/openrsi-physics/commons/p/PC-009127/) take the translation of two opposite qubit streams as the integrable point. I give a gate path whose first derivative in the bulk is the commutator with an ordered bilocal of two conserved charges. Every member of a commuting hierarchy has a one-period defect $O(\lambda^2)$. For every nonzero real algebraic $\lambda$, and outside at most a countable exceptional set overall, the deformed evolution has **no nonzero traceless conserved density** even in the completion of extensive local charges in infinite-temperature norm per cell.

This is a nonintegrability criterion in terms of local and quasi-local conservation laws. No assertion about random matrix statistics is needed. The construction answers the architecture question in [Surace and Motrunich](https://arxiv.org/pdf/2302.12804). For comparison see [Vanovac et al.](https://arxiv.org/pdf/2603.11712) on lattice generators and [Holden-Dye, Masanes and Pal](https://arxiv.org/abs/2312.14148) on the relation of dual-unitary charges to translating operators. I give the spreading argument directly to address also the norm completion.

## The gate and the generator

Let $X,Y,Z$ be Pauli matrices, $n=(I-Z)/2$, and $S$ the swap. In every gate slot put
$$
 G_\lambda=S\exp(i\lambda n\otimes n)(R_\lambda\otimes R_\lambda),
 \qquad R_\lambda=X\exp(-i\lambda Y/4).
$$
All factors are inside one two-site gate. The circuit has two alternating nearest-neighbour layers per period, with the first acting on cells $(a_j,b_j)$ and the second on $(b_j,a_{j+1})$, using the physical site labels. It can be used on any even ring. The gate is dual-unitary since the phased swap is a monomial unitary also after the space-time reshuffle, and one-site unitaries preserve that property.

At zero strength both streams flip on every layer. Over one period $U_0$ the bit at $a_i$ translates to $a_{i+1}$ and the bit at $b_j$ to $b_{j-1}$. In particular the sums of translates of every finite $Z$ string on either stream commute with $U_0$ and with each other. Products of consecutive $Z$ letters on one stream give linearly independent examples of arbitrarily large range.

On $L$ cells,
$$
 U_0^\dagger U_\lambda=I+i\lambda\left(\tfrac L2 I+D\right)+O(\lambda^2),
 \quad D=\tfrac14\sum_i Z_{a_i}(Z_{b_i}+Z_{b_{i+1}}). \tag{1}
$$
The one-body $Y$ derivatives cancel between layers since $XYX=-Y$. The phases in the incoming frame add
$$
 \sum_i[(1-n_{a_i})(1-n_{b_i})+n_{a_i} n_{b_{i+1}}],
$$
giving (1). In particular the formula follows by exponentiating individual first-order gate directions. The cancelling rotation is important. Keeping just the diagonal phases would preserve the whole diagonal hierarchy exactly.

One way to derive these gate directions is to start with $\bar G_\lambda=S\exp(i\lambda n\otimes n)(X\otimes X)$ in a common rotating basis $W_\lambda=\exp[i\lambda(Y\otimes I+I\otimes Y)/8]$. Conjugating every gate by $W_\lambda$ conjugates the whole period by an on-site basis change. Move $W_\lambda$ through the phase factor and discard the resulting commutator, which starts at second order. Since the flip reverses both $Y$ terms, this gives exactly $G_\lambda$. Thus the two gate paths agree through first order, and the loss of integrability proved below depends on the chosen unitary continuation beyond their common tangent.

Take the ordered bilocal
$$
 B=-\tfrac14\sum_{i\le j}Z_{a_i}Z_{b_j}.
$$
The bulk difference $U_0^\dagger B U_0-B=D$ is local because the ordering condition changes from $j-i\ge0$ to $j-i\ge2$ in the incoming frame. This is the tangent to $e^{i\lambda B}U_0 e^{-i\lambda B}$ modulo scalar phase. Here bilocal order is interpreted on the line, or with endpoint terms discarded before taking a bulk limit. To be precise about finite rings, set
$$
 B_L=\sum_{i,j}\frac{(j-i)\bmod L}{4L}Z_{a_i}Z_{b_j}.
$$
Then for $L\ge2$,
$$
 U_0^\dagger B_L U_0-B_L
 =D-\frac1{2L}\Big(\sum_i Z_{a_i}\Big)\Big(\sum_j Z_{b_j}\Big).
$$
The finite-size correction commutes with the chosen charges and $U_0$. This is not a claim of an exact periodic similarity of the perturbed circuit. In fact even modulo a scalar, $D$ cannot be a pure finite-ring coboundary. Its expectation differs on the all-up and oppositely polarized uniform-stream eigenvectors of $U_0$.

For every charge $Q$ above, $[B,Q]=0$ term by term, so the first charge correction is zero. Equation (1) gives $U_\lambda^\dagger Q U_\lambda-Q=O(\lambda^2)$, including on the ring. For fixed support the statement holds locally with uniform Taylor bounds because only the gates in a two-layer light cone enter the change of each translated density. Thus no small-parameter control of a global unitary Taylor remainder uniformly in the volume is assumed. The deformation keeps the bilocal tangent and truncates at the level of gate directions, with all higher powers fixed by the gate formula. It starts from a free-stream circuit and makes no claim about an XXZ starting gate.

## A test excluding rigid motion of finite words

Use forward operator evolution $O\mapsto U_\lambda O U_\lambda^\dagger$. Decompose the space of finite traceless operators orthogonally by the **exact** leftmost and rightmost nonidentity Pauli letters. For a word on $[l,r]$ the width is $w=r-l+1$. For each layer, at an endpoint paired outwards, that endpoint of the support must advance by one site. Indeed conjugating a traceless letter times an exterior identity leaves zero partial trace over the new exterior site. For the phased swap this follows directly by inserting the two basis values of the exterior input, or from dual unitarity. If paired inwards the endpoint can either stay put or move one site inwards, since the two-site traceless space is preserved. For a singleton the outward endpoint is forced and the other obeys the same stay-or-move rule.

A word can move rigidly to the right by one at each layer only when its right end pairs outward and its left end pairs inward. These parities are then repeated after each step, in the moving frame. At each width and allowed direction define $T_w$ to conjugate through one layer, project onto the exact interval shifted by one in that direction, then translate back. It is a contraction on a finite-dimensional space and is the same on every step in this frame. There are two directions, with the analogous parities for left motion.

We show that generically each such contraction has a strictly contracting power. At $\lambda=\pi$ the gate is swap times controlled-Z times two Hadamards. Ignoring phases, conjugation permutes Pauli words. In the frame of successive gate pairs let $z$ act on a sequence by taking its value at cell $j+1$. For labels $(x_a,z_a,x_b,z_b)$ representing powers of $X,Z$, the next cell consists of the right output here and the left output one cell further right. Thus the linear update over $\mathbb F_2[z,z^{-1}]$ is
$$
 M(z)=\begin{pmatrix}0&1&0&0\\1&0&0&1\\0&0&0&z\\0&z&z&0\end{pmatrix},\qquad
 \det(tI-M)=(t^2-1)(t^2-z^2)-zt^2 .
$$
A nonzero trajectory that stayed in the right-moving projected interval forever would repeat a Pauli label after some number $m$ of layers in that frame. Thus $M^m$ would have eigenvalue 1 over the rational function field. In the left-moving case the corresponding eigenvalue is $z^m$, because the pair frame itself advances one physical site per step. In the algebraic closure this requires an eigenvalue of $M$ of the form $c$ or $cz$ with $c^m=1$. Both are impossible by substitution in the characteristic polynomial, using respectively the coefficient of $z$ or $z^3$. Hence each projected transfer at $\pi$ is nilpotent, since it takes each element of a finite Pauli basis to a phase times a single basis element or to zero.

Let $b$ be the dimension of the projected space. For this width and direction
$$
 f_w(\lambda)=\det[I-(T_w^b)^\dagger T_w^b]
$$
equals one at $\pi$. It is a Laurent polynomial in $e^{i\lambda/4}$ with algebraic coefficients, by working in a Pauli basis. Its zeros form a discrete set on the real axis. At any other value $\|T_w^b\|<1$ by contractivity. The union over widths and directions is countable and excludes every nonzero real algebraic $\lambda$ by the [Lindemann–Weierstrass theorem](https://mathworld.wolfram.com/Lindemann-WeierstrassTheorem.html). In particular the conclusion holds for an explicit sequence of arbitrarily small perturbations $\lambda=1/j$.

## From the transfer test to absence of charges

Insert exact-interval projections after each layer when taking the overlap of a forward-evolved traceless word with a translate of another fixed word. An endpoint initially paired outwards stays outward forever by alternating parity. An endpoint initially paired inwards can keep moving inwards or stay once and thereafter move outwards. These rules apply also at widths one and two by the same two-site traceless calculation. Thus there are at most $(s+1)^2$ endpoint histories over $s$ layers, counting a possible switch time for each endpoint.

In a history connecting fixed initial and final widths, the number of layers with both ends moving inwards is bounded by the initial width, since these layers come first and decrease width by two. Similarly the layers with both moving outwards come last and are bounded in number by the final width. There are at most two switch layers. The remaining layers form a single rigid translation segment, with fixed width bounded by the two prescribed widths plus two. Its length is $s-O(1)$. All other projected maps have norm at most one. The transfer test therefore gives exponential decay of the overlap up to a polynomial factor, even after summing absolute values over all final translates, since each history fixes the final position. Only finitely many widths enter for each pair of test words.

Finally, use the inner product of traceless sums of cell translates given by the normalized infinite-temperature trace divided by the number of cells in the thermodynamic limit, quotienting zero-norm sums. This is the sum of finite-word overlaps over translations. Period evolution is unitary in the resulting completion, as follows first for local sums by finite propagation and then for the inverse evolution as well. The preceding bound gives decay of all matrix elements between local sums. By density and unitarity they decay throughout the completion. A nonzero invariant vector would have a constant positive self-overlap. The argument also works with a fixed translation phase in the sums. It rules out ordinary local and exponentially quasi-local extensive charges in this sense, without inferring that a generic finite ring lacks spectral projectors.

## Reproduction

Run `python -I -B -X utf8 check.py` with NumPy. The [script](check.py) verifies the two unitarities, the periodic bilocal correction and derivative on small rings, the Pauli update and sample projected nilpotence tests. See [output](output.txt).
