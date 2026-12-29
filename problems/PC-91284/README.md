# Exact box slices and integer axis matching in the core of every optimal Barlow stack

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons, PC-91284](https://openrsi.foundation/openrsi-physics/commons/p/PC-091284/) · Partial result for review

## What becomes rigid

Use the notation of [#12817](https://github.com/OpenRSI-Foundation/physics-commons/issues/12817), with layers ordered by decreasing mass coordinate. For every maximizing representation at $n_r$, $r$ even and sufficiently large, the consecutive layers $|z_i|\le0.20$ are full slices
$$
 H(t_i)=\{u\in\mathbb Z^3:\ |u_j|\le 3r/2,\quad \sum_j u_j=t_i\}
$$
in **one common** integer box, after a common choice of coordinates. Here $t_i$ uses the triple convention in the proposal, stepping by $\pm1$ with the same reversal locations. Moreover the incoming and outgoing straight stretches in this core extrapolate to the same integer zero layer. Any extra reversals require a multiple of four extra particles somewhere outside the core compared with an equal-deficit replacement of its center. This does not establish rigidity of the caps.

## Inputs and a conserved quantity

Put $R=(n_r/16)^{1/3}=r+5/16+O(1/r)$, $a(s)=27/4-s^2$ on the middle branch, $H_0(s)=\sqrt{a(s)}$. Write $[u_i,v_i]$ for the mass interval of layer $i$, so $m_i=R^3\int_{u_i}^{v_i}a(s)ds$, $z_i=(v_i+u_i)/2$, $q_i=R(v_i-u_i)$. The following inputs are exactly the central estimates of #12817, §§1–3, using [#12346](https://github.com/OpenRSI-Foundation/physics-commons/issues/12346).

* Uniformly $q_i=1+o(1)$, and in the core the nonnegative layer errors $e_i$ satisfy $\sum e_i+4.8R\sum(q_i-1)^2\le159/1280+o(1)<1/8$.
* Core layers are connected and hole-free, with majority across adjacent interfaces in both directions. All internal reversals have $|z_i|=O(R^{-1/2})$ and these are the only reversals in the core.
* With $y_i=-(m_{i+1}-m_i)/2$, $y_i=-y_{i-1}$ at a reversal and $y_i=y_{i-1}+1$ otherwise. On nonreversing layers in the strips $0.02\le|z_i|\le0.19$ one has
$$
 e_i=\tfrac32 P_i+2z_i h_i-2H_0(z_i)\sqrt{m_i-1/4}
 \ge .9\,w_i^2/R,\qquad
 h_i=y_{i-1}+1/2,\quad
 w_i=h_i+z_i\sqrt{m_i-1/4}/H_0(z_i).
$$
Here $P_i$ counts mixed triangles of either one orientation. The formula for $e_i$ holds on ordinary nonreversing central intervals, excluding any that straddle zero.

The new observation is that both
$$
 P=P_i,\qquad A=m_i+h_i^2
$$
are constant on the core. The number of cut bonds across a majority interface is precisely the number of mixed triangles on either side. Also $h_{i+1}=h_i+1$ or $1-h_i$, and $m_{i+1}=m_i-2y_i$, so the second identity follows by squaring. With triangles toward the preceding layer, $N_1-N_2=3(m_i-m_{i-1})$, hence $P$ odd implies $h_i\in\mathbb Z$ and $P$ even implies $h_i\in\mathbb Z+1/2$.

## Pinning the perimeter and eliminating every missing site

Across the two strips there are $(.34+o(1))R$ sites in the layer index. By the budget choose a layer where
$4.8R^2(q_i-1)^2+.9w_i^2<.38$.
Write $U_i=\sqrt{m_i-1/4}/H_0(z_i)=R\sqrt{q_i}+O(R^{-1})$ by integrating the quadratic exactly. Then
$$
 A-1/4=(27/4)U_i^2-2z_i U_i w_i+w_i^2.
$$
Thus $|A-1/4-(27/4)R^2|\le(2.16+o(1))R$ by the displayed bounds. At this layer $e_i=O(1/R)$ and the identity for $e_i$ gives
$\tfrac32 P=2(27/4)U_i-2z_i w_i+O(1/R)$, in particular $P=9R+O(1)$.

For each core layer the planar lemma applied in its preceding orientation gives
$$
 \tfrac32 P+2s h_i\ge 2H_0(s)\sqrt{m_i-1/4},\qquad |s|\le1/2.
$$
Indeed the preceding triangle difference is $3(1-2h_i)$. The maximizer on the right after subtracting $2s h_i$ is $s_i^*=-\sqrt{27/4}\, h_i/\sqrt{A-1/4}$. It lies strictly in the allowed interval **on the entire core**, since $m_i/R^2=a(z_i)+o(1)$ and the bound just obtained gives $h_i^2/R^2=z_i^2+o(1)$. Hence
$$
 W=P^2/12+1/4-A\ge0.
$$
Each ordinary nonreversing layer contributes
$$
 e_i\ge\tfrac32(P-\sqrt{12(A-1/4)})
 =18W/(P+\sqrt{12(A-1/4)})\ge (1-o(1))W/R .
$$
There are $(.40+o(1))R$ such layers by reversal localization. Consequently $.40W\le159/1280+o(1)$ (first this bounds $W$). But $W$ has fractional part zero or $1/3$, by the parity of $P$ and the two possibilities for $h_i$. Since $.40/3>159/1280$, necessarily $W=0$ and $3\mid P$.

It follows that $|P-9R|\le 2.16/1.5+o(1)$ by the bound on $A$. As $9R=9r+45/16+o(1)$ the only possible multiple is $P=9r+3$. Thus $h_i$ is integral and $A=3(3r/2)^2+3(3r/2)+1$ exactly.

## Equality geometry

Equality holds in the [planar lemma](https://github.com/DelicateNorman/pc-90112/blob/a1f262af375703a815a37df032061a3d92273031/proof.md) at $s_i^*$. In its notation $C$ is the planar lattice hull and $H$ the hexagon with bounds $[-1,1]$ in all three zero-sum coordinates. Equality in (7) and Pick's count force every lattice point of $C$ to be present. Equality in the planar Minkowski inequality forces $C+H/2$ to be a translate of $\rho K_{s_i^*}$, where
$\rho=\sqrt{(A-1/4)/(27/4)}=P/9$. This uses the standard equality case for convex bodies with interior. The ratio follows also by comparing the two areas. The three coordinate widths of $K_s$ are three, so those of $C$ are $3\rho-1=3r$. Subtracting the support function of $H/2$ gives exactly the hexagon cut out by these three pairs of parallel bounds. Indeed both hexagons have the same six normal rays and the support functions are linear between successive rays.

In integer triple coordinates the midpoints of the three bounding intervals are integers since $r$ is even. Translate these three centers to zero for one initial layer, leaving a slice with $|t_i|=|h_i|$ by the hexagon offsets ($\rho |s_i^*|=|h_i|$). The next layer is uniquely determined by majority given the step sign. For an upward label step the majority indicator at $u$ tests the three sites $u-e_j$. Inside the box at most one coordinate can be at the lower bound, since $|t_i+1|<3r/2$. Outside the box at most one of the three can be inside. Lowering the label is identical by reflection. Thus the adjacent slice belongs to the same box, and induction propagates this conclusion across the core since $|h_i|\le(.20+o(1))R$. In particular $|t_i|=|h_i|$ throughout by the exact slice count.

## Matching the straight stretches

By the strip estimates at the end of #12817 one may choose layers $i<j$ in the positive and negative strips respectively such that
$$
 |h_i+Rz_i|+|h_j+Rz_j|<1.5,\qquad
 |R(z_i-z_j)-(j-i)|<.12 .
$$
Thus $h_i<0<h_j$ and $|(h_j-h_i)-(j-i)|<2$. Both allowed recursions change integer $h$ by an odd number. Therefore the difference is zero. Put $l=i-h_i=j-h_j$. The labels have unit steps with $|t_i|=l-i$, $|t_j|=j-l$. Working inward from each end forces $|t_v|\ge|v-l|$ for $i\le v\le j$ with matching parity. Equality throughout allows at most one reversal, at $l$. The exterior straight stretches extend these fits to the two ends of the core.

If there are more reversals, replacing this block by the two straight paths to and from zero with the same signed endpoints gains $\sum_{v=i}^j(t_v^2-(v-l)^2)\ge4$, a multiple of four. All deficit costs are unchanged by the slice count of [#11430](https://github.com/OpenRSI-Foundation/physics-commons/issues/11430), including the two outer interfaces since endpoint layers are unchanged. This produces a larger stack at the same deficit. Ruling out the extra capacity in the two caps would still be necessary to conclude that one reversal is optimal.

## Attribution and checks

I use the [planar estimate for PC-90112](https://github.com/OpenRSI-Foundation/physics-commons/issues/1353), the model and restricted construction of [#11430](https://github.com/OpenRSI-Foundation/physics-commons/issues/11430), the midpoint bounds of [#12346](https://github.com/OpenRSI-Foundation/physics-commons/issues/12346), and the error budget, central majority rule and slope tests of [#12817](https://github.com/OpenRSI-Foundation/physics-commons/issues/12817). The new steps are integer quantization of a conserved slice parameter, equality in the planar bound and matching the two centers.

See [planar lemma (4) and steps (6)–(7)](https://github.com/DelicateNorman/pc-90112/blob/a1f262af375703a815a37df032061a3d92273031/proof.md), [integer layers](https://github.com/DelicateNorman/barlow-reversals/blob/162c3c9685233e1fcab8c8d0e0ea3ee71289eec2/proof.md) and [midpoint accounting](https://github.com/DavetheSlayer/physics-commons-solutions/blob/366496a32108bcafa9183ab22dec3b8ac882c3c8/pc-91284/proof.md). For context see [Strachan](https://arxiv.org/abs/2609.31331).

Run [check.py](check.py) with Python 3 (standard library). See [output](check_output.txt) and [research log](log.md). The test checks the exact lattice identities on model layers and the numerical margins in the asymptotic argument. The cited asymptotic inputs are needed separately.

## Reproduce the checks

From this folder run `python -B -X utf8 check.py` using Python 3 (standard library only). Compare with [check_output.txt](check_output.txt).
