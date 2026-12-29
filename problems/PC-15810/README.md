# From the open PEPS gap to exponentially local boundary logarithms for circuit-diagonal Gram matrices

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons, PC-15810](https://openrsi.foundation/openrsi-physics/commons/p/PC-015810/) · Partial result for review

## Hypotheses and conclusion

On each open rectangular patch let $M$ be the PEPS map, $G=M^\dagger M>0$, and $P$ the projector onto its image. Assume that the open parent Hamiltonian $H$ has exactly this ground space at energy zero, with gap at least $\Delta>0$, uniformly bounded finite-range interactions and bounded coordination. Assume that for any boundary operator $X$ of norm at most one on an interval of fixed size there is a physical lift
$$
 T_X M=M X,\qquad \|T_X\|\le K
$$
supported within a fixed distance of that interval. The constants can depend on the fixed interval size. This is automatic for one-site injective tensors with uniformly bounded condition numbers. On each involved site conjugate the joint virtual operation tensored with identity on unused legs by the product of site maps and use their left inverses on their images, extended by zero on the orthogonal complements. This acts before the map only on exposed legs.

First, at physical separation $r$ of lifted supports, the following holds **for unrestricted positive Grams**:
$$
 \left\|[G^{1/2}XG^{-1/2},G^{-1/2}Y^\dagger G^{1/2}]\right\|
 \le C e^{-\mu r}. \tag{1}
$$
Second, suppose $D=U^\dagger G U$ is diagonal in a product basis, where $U$ is a circuit of uniformly bounded depth and range along the virtual perimeter. Then on rectangles of aspect ratio bounded above and below,
$$
 -\log (G/\operatorname{Tr}G)=\sum_{I}\Phi_I,\qquad
 \sup_x\sum_{I\ni x} e^{a|I|}\|\Phi_I\|\le C'
$$
for some uniform $a>0$, with $I$ boundary intervals, allowing the whole cycle. One example has arbitrary strictly positive, uniformly bounded above and below, diagonal **site** Grams in the virtual bond bases. Distinct exposed configurations are then orthogonal by local contraction. The weights may couple all four legs of a vertex. The claim still requires the open-gap hypothesis.

## Filtering inside a degenerate ground space

Write $J=M G^{-1/2}$, an isometry. Then $J^\dagger T_X J=G^{1/2}XG^{-1/2}$. For $A=T_X$, $B=T_Y^\dagger$, filter $A$ by averaging $e^{itH} A e^{-itH}$ with a centered normal time of variance $r$ to get $A_f$, for $r\ge1$. The finite-range Lieb–Robinson bound gives $\|[A_f,B]\|\le C e^{-\mu r}$ by splitting at $|t|=r/(2v)$ for any positive admissible velocity $v$ and using the Gaussian tail and trivial bound outside. Moreover
$$
 P A_f P=P A P,\quad
 \|P A_f(1-P)\|,\ \|(1-P) A_f P\|
 \le K e^{-r\Delta^2/2}.
$$
This uses functional calculus on the excited side and a scalar zero ground energy on the other. Thus $P[A_f,B]P$ differs from $[PAP,PBP]$ by at most $2K^2 e^{-r\Delta^2/2}$. Conjugation by the isometry yields (1). Small distances are covered by boundedness of the two compressions. Neither the number of ground states nor the condition number of the regional map multiplies the error.

## From flips to logarithmic mixed differences

Use the lifts of $UXU^\dagger, UYU^\dagger$ to get (1) with $D$ in place of $G$. A bounded-size enlargement of both supports costs only a constant. On bounded-aspect rectangles physical separation is at least a positive constant times shorter arc distance minus a constant. For opposite sides this follows from the shorter side length versus half perimeter, for adjacent sides by the path through their common corner. Thus (1) decays exponentially with arc distance $l$.

Let $D_s$ be a diagonal entry. Take transpositions $X,Y$ at different sites $x,y$ and denote the changed configurations by superscripts. Each nonzero amplitude of $D^{1/2}X D^{-1/2}$ lies in $[K^{-1},K]$ by boundedness of the compression and the reverse flip. The same holds for the opposite conjugation of $Y$. The matrix element of (1) from $s$ to $s^{xy}$ equals
$$
 \sqrt{D_sD_{s^{xy}}}/D_{s^y}-D_{s^x}/\sqrt{D_sD_{s^{xy}}}.
$$
Both terms lie in $[K^{-2},K^2]$. Taking the difference of their logarithms therefore gives
$$
 |F(s^{xy})+F(s)-F(s^x)-F(s^y)|\le C_1 e^{-a_1 l},
 \qquad F(s)=-\log(D_s/\operatorname{Tr}D).
$$
Single flips also change $F$ by at most $2\log K$. These bounds hold even at exponentially unlikely configurations.

## Intervals on a cycle

Starting from a reference string, write $F$ as its reference value plus successive increments changing sites to their target values in any fixed order. For the increment at $x$, let $b_R$ be that increment with earlier changes retained only inside the cyclic ball of radius $R$ about $x$. The initial $b_0$ is bounded by $2\log K$ and supported at $x$. Passing from $R-1$ to $R$ restores at most two earlier changes, each bounded in its effect on the increment by the mixed-difference estimate. Thus $b_R-b_{R-1}$ has norm at most $2 C_1 e^{-a_1 R}$ and is supported on an interval of length at most $2R+1$. Stop at the cycle diameter. The reference value can be distributed evenly over all sites since its absolute value is bounded by the perimeter times $\log D_{\max}+2\log K$, where $D_{\max}$ bounds leg dimension, by normalization and the single-flip bound. At most $2R+1$ centers cover any given site at radius $R$. Finally conjugate by $U$, enlarging intervals by a fixed amount, and sum with any exponential rate $0<a<a_1/2$. This proves the asserted bound after grouping like intervals.

## Scope, comparisons and reproduction

This is the necessity direction with open-region gaps, exact ground images and bounded local lifts. It includes uniformly conditioned single-site injective tensors with diagonal local Grams. General entangled boundary eigenbases, topological restrictions and a gap only on a closed surface remain open here.

The elongated rectangles of [#8543](https://github.com/OpenRSI-Foundation/physics-commons/issues/8543) and the shape correction [#10186](https://github.com/OpenRSI-Foundation/physics-commons/issues/10186) motivate the aspect-ratio assumption. This argument uses it to convert physical decay into decay in the boundary metric, including for genuinely coupled positive vertex weights.

I use the finite-range [Lieb–Robinson estimate](https://arxiv.org/abs/math-ph/0506030). For the complementary implication via approximate factorization see [Kastoryano, Lucia and Pérez-García](https://arxiv.org/abs/1709.07691), [Pérez-García and Pérez-Hernández](https://arxiv.org/abs/2004.10516) and [a boundary response criterion](https://arxiv.org/abs/2609.27993).

Run `python -B -X utf8 check.py` in this folder using Python 3 with NumPy. Compare with [check_output.txt](check_output.txt). The enumeration checks the exact mixed-difference identity and the cyclic telescoping on a coupled vertex model. It does not test a thermodynamic gap.
