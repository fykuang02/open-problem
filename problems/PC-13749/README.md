# An exponential preparation obstruction from packed prism exchanges

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-13749](https://openrsi.foundation/openrsi-physics/commons/p/PC-013749/) · Research extension · Not independently refereed

## Statement

Use Huai-Ming Yu's transparent lineon state [#3850](https://github.com/OpenRSI-Foundation/physics-commons/issues/3850), [pinned construction](https://github.com/hmyuuu/OP/blob/a7c970c4dfe834d0f3209e5f3735d56c22d0b1ff/problems/PC-013749-transparent-fermionic-lineon-obstruction/proof.md), on the periodic Fibonacci prism of side $L$ a power of two. The framing background is [Shirley](https://arxiv.org/abs/2002.12026). We also use the three-arm collar strategy of Qingyun Qian [#3154](https://github.com/OpenRSI-Foundation/physics-commons/issues/3154), [Theorem 4.6 for a different target](https://github.com/QingyunQian/OpenProblemHunter/blob/44bfcb368ec15ad222c04324663f43b53c73ad3d/problems/PC-013749-intrinsically-mixed-fracton-order/proof.md). Our additions are explicit finite prism cleaners, a one-patch bound using failed-projection **amplitudes**, and amplification stable under small local noise.

Let $\mathcal C_R$ be the convex hull of local circuit outputs on product inputs, allowing local ancillas and discards, with unitary dilations of forward and backward light-cone radius at most $R$ in cell sup norm. Shared classical mixture labels are unrestricted. For the dephased state $\rho$ of #3850, and sufficiently large $L/(R+1)$, every $\sigma\in\mathcal C_R$ obeys
$$
\tfrac12\|\sigma-\rho\|_1\ge 1-(1-1/360)^N,\qquad
N\ge c(L/(R+1))^3.
$$
In particular an approximation with distance bounded away from one requires linear radius. There is no dimension-dependent gate estimate. This is a **preparation** test. It does not strengthen every two-way comparison against arbitrary pure input states.

## Local checks

Work over binary Laurent polynomials. Put $g=1+x,\ f=1+y+y^2+z$, $H=(g,f)$ and $k=(f,g)^t$. For an edge pair $a$ let $P(a)$ denote the Hermitian Pauli move with binary labels $(a,Ta)$, with the fixed local framing of the construction. We use only the following facts. The framing has radius at most a constant $b\ge2$, the commutation parity of moves is $(Ha)\cdot(Ha')$, and cycles $kt$ have consistently signed commuting representatives $C(kt)$ fixing $\rho$ on its support. These follow from $T+T^t=H^tH$ and the signed cycle projector in #3850.

Choose $w=R+b+1$ (round $R$ upward) and the first power of two $s\ge128w$. Use
$$
p_+=\sum_{i=0}^{s-1}x^i,\quad p_-=\sum_{i=-s}^{-1}x^i,\quad q=f^{s-1}
$$
and three arms $a_+=(p_+,0),\ a_0=(0,q),\ a_-=(p_-,0)$. The boundaries are $1+x^{\pm s}$ and $f^s=1+y^s+y^{2s}+z^s$. Each pair meets in exactly the origin, giving pairwise anticommutation. The two cleaners are $S_\pm=C(kp_\pm q)$, and the third is their product. Indeed
$$
a_\pm+a_0+kp_\pm q=(p_\pm(1+f^s),\,x^{\pm s}q).
$$
The right hand side misses the open radius-$s$ cube. Adding these two identities handles the third pair. Thus each pair product multiplied by its signed cleaner avoids radius $s-b-1$ regardless of phase. All checks fit within radius $3s$. Let $Q$ project onto the joint $+1$ space of $S_+,S_-$. The third is automatically satisfied there.

## One patch

Fix one mixture component. Purify on site and write its input as a product vector $o$, its dilation as $U$. Let $\eta$ be the component's probability of failing $Q$. Every pair cleaner $S$ has $\|(I-S)Uo\|\le 2\sqrt{\eta}$, with identities on discarded outputs implicit. Write $A_i=U^\dagger P(a_i)U$ and $\phi_i=A_i o$. Each involution is supported in a $w$-thickened arm and has conjugation radius at most $2R$.

Take concentric cubes $C,D$ of radii $8w,20w$. Outside $C$ the three thickened arms are disjoint. For any two arms let $M=U^\dagger P(a_i)P(a_j) S U$. Then
$$
\|\phi_j-A_i M A_i\phi_i\|\le 2\sqrt{\eta}.
$$
The unitary $A_i M A_i$ misses $D$ by cleaning and the radius bounds. Consequently for **each projection** supported inside $D$, the norms of its actions on $\phi_i,\phi_j$ differ by at most $2\sqrt\eta$. In particular in $\phi_i$ the collar $D\setminus C$ fails the input product projection with probability at most $4\eta$. To see this, test only its part intersecting arm $i$ thickened by $w$, which is exactly untouched on $\phi_j$. The remaining collar cells are untouched on $\phi_i$.

In $\phi_i$ the joint marginal on $C,D^c$ factors by the $2R$ cone radius and product input. By purity its largest eigenvalue equals that of the collar, hence is at least $1-4\eta$. Therefore the same holds for $C$. Choose a leading central vector in $\phi_+$. The norm comparison for its orthogonal complement gives failure probability at most $16\eta$ on every arm. Projecting simultaneously onto this common vector and the input collar costs at most $20\eta$ in failure probability. We may assume $\eta<1/360$ for a contradiction. Normalizing the projected vectors gives
$$
\|\phi_i-V V_i o\|\le e=\sqrt{40\eta},
$$
since vector distance squared is at most twice projection failure. Here $V$ is one central unitary, and $V_i$ acts only on the thickened arm outside $D$. Indeed the rest of the exterior is untouched product even after projection. Phases are absorbed in $V_i$.

Write $A,B,C'$ for $A_+,A_0,A_-$. The relation for $B$ implies $\|BV o-V'_0 o\|\le e$ with $V'_0=B V_0^\dagger B$. It is supported in the $2R$ enlargement of the exterior middle arm, disjoint from the center and both other arms thickened by $w$. Commuting only these separated operators shows
$$
C' B A o\ \simeq\ V_+ V'_0 V V_- o\ \simeq\ A B C'o ,
$$
each comparison costing at most $3e$ by substituting first the rightmost arm, then $BV o$, then the remaining arm. The two outer vectors are negatives by anticommutation, so $2\le6\sqrt{40\eta}$, as claimed.

## Packing and noise

For $L\ge 32s$ pack centers on a periodic grid of spacing $8s$ (which divides $L$). The $N=(L/(8s))^3$ patches have disjoint backward cones. In each component the acceptances of their $Q$ tests are independent, so the all-pass probability is at most $(1-1/360)^N$. The bound survives mixing by linearity, while $\rho$ passes surely.

For a noisy target obtained by independent on-cell faults of probability at most $p$ (arbitrary on-cell channels when faulty), set $u=p(6s+1)^3$. A failed patch requires a fault in its cube, so the count is dominated by a sum of independent Bernoulli variables of means at most $u$, even if the quantum test results are correlated. When $u<1/360$, accept at failure fraction at most $(u+1/360)/2$. Hoeffding on the fault indicators and separately within each preparation component gives trace distance at least
$$
1-2\exp[-N(1/360-u)^2/2].
$$
This is a nonzero noise interval at fixed circuit radius. It shrinks with increasing radius.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. See the [output](check_output.txt) and [research record](log.md). The checks verify the binary boundary intersections, cycle identities and exclusion radii through s=64. The signed stabilizer input is inherited from the construction. Development, checks and writing used OpenAI Codex. The grades of earlier contributions do not apply to this note.
