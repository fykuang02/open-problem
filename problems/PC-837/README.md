# A shrinking-frequency test for derivative jumps in the square-lattice J1-J3 antiferromagnet

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-837](https://openrsi.foundation/openrsi-physics/commons/p/PC-000837/) · [Research summary](log.md) · [Check](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with derivation, comparison, writing and verification. Partial result for expert review.

For [#38](https://github.com/OpenRSI-Foundation/physics-commons/issues/38) let $V=L^2$, $H=A+gB$ and $e_L=E_0/V$. The energy and slope certificates of [#3683](https://github.com/OpenRSI-Foundation/physics-commons/issues/3683) and [#14785](https://github.com/OpenRSI-Foundation/physics-commons/issues/14785) bound static jumps. Here is a spectral criterion in the original finite tori. It uses **only** exact ground-branch switches and the low-frequency response in the symmetry channel coupled by $B$.

Fix $x\in(0.65,0.90)$ and $0<h<\min(x-0.65,0.90-x)$. Set $w(g)=(1-|g-x|/h)_+$. At a switch $z$ write $P$ for the entire ground projection and
$$
 d_L(z)=\frac{\lambda_{\max}(PBP|_{\mathrm{ran}P})-\lambda_{\min}(PBP|_{\mathrm{ran}P})}{V}.
$$
Away from switches take a normalized ground vector $\psi$ on a regular interval and let $\Pi_\epsilon$ be the full excitation projector at energy difference $\epsilon$. Define
$$
 M_L(x,h,b)=\sum_z w(z)d_L(z)+
 \frac2V\int w(g)\sum_{0<\epsilon\le b}
    \frac{\|\Pi_\epsilon B\psi\|^2}{\epsilon}\,dg .
$$
For any frequency bound $b>0$ one has
$$
 \left|M_L(x,h,b)-\frac{2e(x)-e(x-h)-e(x+h)}{h}\right|
 \le\frac{8(1+2x)}{Lh}+\frac{44\sqrt3\, h}{b^2}. \tag{1}
$$
Consequently for any $h\downarrow0$ with $Lh\to\infty$, and $b\downarrow0$ with $h/b^2\to0$, the test converges to the full derivative jump at $x$. For example $h=(\log L)/L$, $b=(\log L)/\sqrt L$ suffice. The test includes no contribution from near-degenerate multiplets invisible to $B$ unless an actual ground switch occurs. It does not assume uniform convergence of derivatives.

## Proof

In comparing a large multiple of $L$ to independent periodic $L$ tiles, replace every exchange by half the swap, discarding equal constants. Each tile has $2L$ nearest and $4L$ third-neighbor outgoing bonds crossing seams. Replacing each costs at most one times its coupling by the triangle inequality. Taking the large multiple to infinity gives $|e_L-e|\le 2(1+2g)/L$. Applying this at three arguments gives the first error in (1).

A finite Hermitian linear pencil has constant eigenvalue multiplicities off finitely many points of the interval. For instance remove repeated factors of its characteristic polynomial over the field of rational functions of $g$ and exclude poles and discriminant zeros. On each remaining interval the ground projection is analytic. Differentiating the ground equation gives $PBP=E_0'P$. Differentiating again and resolving the first derivative of the ground vector in excited spaces gives
$$
 -e_L''=\frac2V\sum_{\epsilon>0}\epsilon^{-1}\|\Pi_\epsilon B\psi\|^2 .
$$
This equality holds for any ground vector since at the point one can extend it locally by an analytic normalized ground section. One may choose a measurable basis on each regular interval. At exceptional points the right and left derivatives are respectively the smallest and largest ground-block eigenvalues of $B/V$, by the variational principle and compactness of minimizing vectors. Integrating the curvature measure $-e_L''$ against the tent gives the exact symmetric second difference divided by $h$, including the atoms $d_L$. The formulas apply also to permanent degeneracy.

For the high frequencies the sum rule reads
$$
 2\sum_{\epsilon>0}\epsilon\|\Pi_\epsilon B\psi\|^2
 =\langle[B,[A,B]]\rangle\le44\sqrt3\,V .
$$
Indeed each of $2V$ terms of $A$ overlaps eight terms of $B$ on a single site. Their commutator is one quarter the difference of a three-cycle and its inverse, with norm at most $\sqrt3/4$ by the cube roots of unity. Among the three sites only the original length-two pair is a $B$ bond, since the other two pairs join opposite checkerboard colors. Thus at most $3\cdot4-1=11$ outer $B$ bonds matter. Commuting with half a swap multiplies the norm bound by at most one. Cutting above $b$ now costs at most $44\sqrt3/b^2$ per coupling, and $\int w=h$. This proves (1). Since $B$ commutes with global spin rotations and translations, the test can be made within the same total-spin and momentum sector as a symmetry-eigenstate ground vector.

## What a nonzero jump would force at every large size

If the jump is $d>0$, take $h=K/L$ with $K=32(1+2x)/d$ and $b=\sqrt{176\sqrt3 K/(dL)}$. Each error term is then $d/4$. Concavity makes the thermodynamic symmetric quotient at least $d$ even before taking the limit. Thus $M_L\ge d/2$ for **every** sufficiently large even $L$. Either the weighted switches contribute at least $d/4$, or at some regular coupling in this $K/L$ interval the truncated response density (including $2/V$) is at least $dL/(4K)$. The latter requires a coupled excitation at separation $O_d(L^{-1/2})$. A small gap alone is insufficient. I do not establish which alternative, if either, occurs.

## Reproduction

Run `python -B -X utf8 check.py` here with Python 3.11 or later (standard library). The script checks the local incidence count and the orientation and weight of a crossing atom.
