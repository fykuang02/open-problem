# H11 · Joint edge positivity and simultaneous transfers

## Result

For the nearest-neighbor Hubbard Hamiltonian with hopping one, $U=8$ and open boundary on the 8 by 8 square, we obtain
$$
 \boxed{E_0(28,28)/64>-0.809500.}
$$
The proof uses [the grand-canonical step of the H13 proof](AFFINE.md), with
$$
 A=162613/200000,\qquad \mu=1041466727786596844/576460752303423488,\qquad \rho=7/8.
$$
Only the following input is used for other rectangles, in the ordinary energy convention of [the first proof](BASELINE.md).
$$
 H_R-\mu N_R\ge -|R|(A+\mu\rho)I. \tag{J0}
$$
It holds for any finite open rectangle. There is no assertion of a stronger bulk bound on the infinite lattice. [The integer certificate](verify_joint.py) uses only Python's standard library. The analytic steps and the reference to H13 require separate mathematical review.

In fact we can take $E$ below to be the lowest eigenvalue of $H-\mu(N-56)$ in the full 8 by 8 Fock space. Bounding this $E$ suffices for every spin sector with 56 electrons. Average a real minimizing density matrix of definite spin counts over square symmetries and spin interchange. Denote it by $\omega$. It commutes with both spin counts and is supported at $E$ for the shifted Hamiltonian. All following statements also work starting in the balanced sector, in which case $E=E_0(28,28)$.

Set $t=0.003565$. Suppose for contradiction $E/64\le -A+t$.

## 1. Boundary energy and two adjacent sides

Use one complete outer column indexed by $i=1,\ldots,8$. Write $c_i$ for spin-up annihilation there, $y(i)$ for the neighboring site one step into the box, and $A_8$ for the eight-site path adjacency. Use the real edge matrix $P_{ij}=\omega(c_i^\dagger c_j)$ and set
$$
 D=P-P^2,\quad S=\operatorname{Tr} D,\quad
 p_i=P_{ii},\quad q_i=p_i(1-p_i),\quad
 h_i=8(p_i^2-\omega(n_{i\uparrow}n_{i\downarrow})),\quad
 v_i=\omega(c_i^\dagger c_{y(i)}),\quad u=\sum_i h_i,\quad v=\sum_i v_i .
$$
Here $D$ is a matrix of one-body occupation deficits. CAR give $0\le P\le I$, so $D\succeq0$. Remove the two opposite edge columns. On the middle 6 by 8 rectangle apply (J0) to its marginal, including all number sectors. Each column contributes equally. The column hopping is $-2\operatorname{Tr}(A_8P)$ and the inward hopping is $-4v$. Consequently
$$
 g=8A+7\mu-32t-2\operatorname{Tr}(A_8P)
      +\sum_i (8p_i^2-2\mu p_i) \ \le\ u+4v . \tag{J1}
$$

Let $X_i=(n_{i\downarrow}-p_i)c_i$. Use the Gram matrix of the operators $c_i$, $X_i/\sqrt{q_i}$ (when $q_i>0$), and $c_y$ for **all** spin-up sites off the column, in the form $\omega(B_j^\dagger B_k)$. The expectation of their anticommutator matrix is the identity. This uses commutation of down-spin occupations with all the spin-up fields and $\omega(n_{i\downarrow})=p_i$. For the conditional fields the off-site anticommutators vanish because all the down-spin multipliers commute with each other and with every up-spin field. At a given site the mixed anticommutator with the ordinary field has expectation zero by centering, and the conditional diagonal has expectation one by normalization. The complementary matrix has entries $(I-M)_{jk}=\omega(B_k B_j^\dagger)$, the transpose of a positive Gram matrix. Thus $0\preceq M\preceq I$. Let $H_i$ be the edge-to-$X_i/\sqrt{q_i}$ column of $M$ and $V_y$ its edge-to-$c_y$ column. If $q_i=0$, set $H_i=0$, since the unnormalized field has zero squared norm in both orderings. Compressing $M-M^2\succeq0$ gives
$$
 D\succeq\sum_i H_iH_i^T+\sum_{y\ {\rm off\ edge}}V_yV_y^T,
 \qquad h_i=-8\sqrt{q_i}(H_i)_i,\qquad v_i=(V_{y(i)})_i . \tag{J2}
$$
At an endpoint $i$ of the column the seven other sites on the perpendicular boundary have by reflection exactly the same correlation squares with $i$ as the other seven sites of this column. They are all off the column. Their sum is $q_i-D_{ii}$. Hence at each of the two corners
$$
 2D_{ii}\ge q_i+(H_i)_i^2,\qquad v_1=P_{12},\quad v_8=P_{78}. \tag{J3}
$$
The corner and matrix inequalities will be combined with separate nonnegative weights. In particular the two corner columns counted in the inward transfer are also part of the perpendicular correlations. We split the coefficient of $D$ before using (J2) and (J3), so the same positive matrix is never charged twice in full.

## 2. Rational matrix bound

We prove
$$
 aS-(u+v)>K,\qquad a=59/2,\quad K=677/100 .\tag{J4}
$$

Let $l=29/20$, $\alpha=103/100$, $w=9/4$, $\eta=-39/50$. Let $e_i$ denote coordinate vectors and $m_i$ equal one for a corner and zero otherwise. Put $b_i=27m_i$. Form $J$ from $A_8$ by adding $w/(4l)$ to both symmetric entries of each end bond and setting $J_{ii}=\eta m_i$. Write $G,Y$ for the symmetric rational matrices in the checker. Define
$$
 R=J-\alpha I+G-GY-YG,\quad F=2\left(\operatorname{Tr}(GY^2)+\sum_{ij}|R_{ij}|\right),\quad
 T=aI+2lG-\operatorname{diag}(b).
$$
Both $G$ and $T$ have strictly positive elimination pivots. Because $\operatorname{Tr}(G(P-Y)^2)\ge0$ and $|P_{ij}|\le1$,
$$
 2\operatorname{Tr}(JP)\le2\alpha\operatorname{Tr}P+F-2\operatorname{Tr}(GD).
$$
Indeed, expand the square and use trace cyclicity. There is no commutativity assumption on $G,P,Y$.

Add the nonpositive term $l(g-u-4v)$ to the left side of (J4). Use (J3) to replace the end-bond correction in $J$ by $w(v_1+v_8)$. Applying the trace inequality yields the lower bound
$$
\begin{aligned}
 &l(8A+7\mu-F-32t)+\operatorname{Tr}(TD)+\sum_i b_i D_{ii}\\
 &\quad+\sum_i\left[8l p_i^2-2l(\mu+\alpha-J_{ii})p_i
    -(1+l)h_i-(1+4l-wm_i)v_i\right].
\end{aligned}
$$
Use (J2) in $\operatorname{Tr}(TD)$, keeping the eight inward sites and all $H_i$. Use (J3) in the $b_i D_{ii}$ sum. The cost for each $H_i$ is its quadratic form in $T+b_i e_i e_i^T/2$ and the cost for $V_{y(i)}$ is its form in $T$. For $r_i=(T^{-1})_{ii}$ the corresponding inverse diagonal entries are $r_i/(1+b_i r_i/2)$ and $r_i$. This follows by multiplying the rank-one update by $T^{-1}e_i$. Completing both squares leaves
$$
 H_i^{\rm sc}=\frac{16(1+l)^2 r_i}{1+b_i r_i/2}-b_i/2,\qquad
 C_i=(1+4l-w m_i)^2 r_i/4,
$$
with the lower contribution $-H_i^{\rm sc}q_i-C_i$ from these terms. Completing the remaining scalar squares in $p_i$ gives
$$
 aS-(u+v)\ \ge
 l(8A+7\mu-F-32t)-\sum_i\left[
 C_i+\frac{(2l(\mu+\alpha-J_{ii})+H_i^{\rm sc})^2}{4(8l+H_i^{\rm sc})}\right]>6.77 . \tag{J5}
$$
The checker proves positivity of each denominator and the strict comparison by exact fractions. In particular $S>0$, since $S=0$ would force all $h_i=v_i=0$ by (J2).

## 3. A trial containing second and higher orders

Use an open $k$ by $k$ array of these boxes with product state $\Omega$. Let $H_0$ be the sum of the shifted box Hamiltonians, $W_e$ the physical hopping across a seam $e$ (eight bonds with both spins), and $W=\sum_e W_e$. The array graph on boxes is a finite square grid. Write
$$
 f=\Omega(W_e^2)=4S,\qquad d=\Omega(W_e(H_0-k^2E)W_e)=4(u+v).
$$
See [the single-seam moment derivation](BASELINE.md) and [the audit](AUDIT.md). In particular the scalar chemical potential cancels in $d$. One can group each seam with the matching terms supported on the same pair. All factors that are then separated by the product state are even and supported on disjoint sets of boxes.

Consider a family of matchings closed under deletion of edges, where the vertices covered by each allowed matching induce a graph with **exactly one perfect matching**. This condition says the pairing of all its covered vertices is forced by their positions. We use the full family of these matchings or the subfamily of induced matchings, where the only edges between covered vertices are the matched edges. For $z>0$ take the Hermitian filter
$$
 \mathcal F=\sum_{M}(-z)^{|M|}\prod_{e\in M} W_e .
$$
Disjoint seam factors within each product commute. The second-order term is $z^2$ times a sum of products of two disjoint seam hoppings. In the full family this excludes opposite edges of a unit square, which would allow a different pairing. Higher orders obey the same uniqueness condition. Use the normalized state proportional to $\mathcal F\Omega\mathcal F$.

Let $x=z^2 f$ and $Z=\sum_M x^{|M|}$. Each seam changes the particle-number parity of its two boxes. Distinct allowed matchings have distinct covered vertex sets, so no off-diagonal term between them survives in the norm or in $H_0$. This uses invariance of $\Omega$ and $H_0$ under each box parity, including for a mixed state. The norm is exactly $Z$. In the diagonal energy term for $M$, each matched seam gives $d f^{|M|-1}$ above the unperturbed energy. All unmatched boxes are at their original energy.

In a matrix element of $W_e$ the two covered sets must differ by toggling precisely the endpoints of $e$. The sizes of the two matchings must have opposite parity. This follows by changing signs on all modes of every other box on the bipartite grid. Hence the two sets cannot have equal size. One is obtained from the other by adding the two endpoints. The smaller matching together with $e$ is then a perfect matching of the larger set, so uniqueness forces it to be the larger matching. Conversely all such pairs contribute. Each pair contributes $-2z f x^{|M|}$ including both directions, where $M$ is the smaller matching.

Write $Z_e$ for the weight sum over matchings to which $e$ can be added. Deleting $e$ gives a bijection from matchings containing $e$ to these matchings. The filtered energy is exactly
$$
 k^2 E-\big(2zf-z^2d\big)\sum_e Z_e/Z .\tag{J6}
$$

## 4. Counting permissible insertions

Both families are closed under deletion. For uniqueness, a second perfect matching after deletion could be extended back by restoring the removed edges.

**Induced matchings.** At most 23 grid edges conflict with $e$, counting itself. The union of the two endpoint neighborhoods including the endpoints has eight vertices in the full grid and nine internal edges. Hence $4\cdot8-9=23$ edges meet this union. The finite grid has no more. Delete all conflicting edges of a matching. The residual belongs to $Z_e$ and the deleted subset has total generating function bounded by $(1+x)^{23}$. Therefore $Z_e/Z\ge (1+x)^{-23}$.

**Unique perfect matching on the covered set.** Restrict initially to the sum $Z_0$ avoiding the two endpoints of $e$. Removing the edges touching those endpoints gives $Z\le(1+7x+9x^2)Z_0$. There are at most seven single choices and at most $3\cdot3$ double choices. For an endpoint-free matching, adding $e$ fails exactly if an alternating simple cycle through $e$ would appear, by taking the symmetric difference with a distinct perfect matching. Such a cycle must use $e$ since the old pairing was unique.

There are at most two length-four cycles through $e$. For length $2j\ge6$ orient $e$ in advance. The next $2j-2$ steps have at most three choices per step and the closing step is forced. Each such alternating cycle requires $j-1$ prescribed matched edges. Their joint weight in $Z_0$ is at most $x^{j-1}Z_0$ by deleting those edges injectively for this fixed cycle. The union bound, valid also at a boundary, now gives
$$
 Z_e/Z\ge p(x)=\frac{1-2x-81x^2/(1-9x)}{1+7x+9x^2}
 \quad(0<x<1/9,\ \text{positive numerator}).\tag{J7}
$$

## 5. Final comparison

Choose $x=7/1000$ and $z=\sqrt{x/(4S)}$. This is an allowed variational choice since $S>0$. By (J4),
$$
 2zf-z^2d > 4\sqrt{xS}+xK/S-xa
 \ge (108 x^2 K)^{1/3}-xa .
$$
The last step is AM–GM on two equal terms $2\sqrt{xS}$ and one term $xK/S$. The checker verifies
$$
 108 x^2 K > \big(32t\cdot200/(199p(x))+xa\big)^3 .
$$
Thus the energy gain per seam in (J6) exceeds $32t\cdot200/199$. At $k=200$ there are $2k(k-1)$ seams and $64k^2$ sites, giving a per-site gain strictly greater than $t$. This contradicts (J0) on that finite rectangle because the starting shifted energy per site was assumed at most $-A+t$. This proves the result and, in fact, the shifted operator inequality on the original open box.

For the weaker goal $-0.810000$ one may instead assume $E/64\le -A+0.003065$, use (J5) at the larger $t$ as a relaxation, and use the induced family with $p=(1+x)^{-23}$. The checker also verifies the cubic comparison for that choice. The argument concerns a certified lower bound, without providing an energy estimate with statistical error bars.
