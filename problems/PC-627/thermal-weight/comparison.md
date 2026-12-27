# What unequal widths would force at a common susceptibility

Fix two positive shapes $A,B$, each tuned separately. Subscripts on $A_J(w)$ denote the shape. The symbol $\mathcal A_J(s)$ includes the coupling weights, as in [Domination](domination.md). We suppress $s$ on the spatial probabilities. Define
$$
 R_J(w)=\sum_i J_i P_{w,J}(e_i),\qquad
 T_J=\sum_{w\ne0}R_J(w),\qquad
 L_J(w)=\partial_sG_{b_J(s)}(w)=A_J(w)R_J(w)/\mathcal A_J .
$$
The law $L_J$ can be sampled by choosing an axis with probabilities proportional to $J_i$, running the forward two-current experiment with that nearest-neighbour root pair, and conditioning the **whole** experiment on disconnection. Then take the displacement in random order. In contrast $R_J(w)$ tests nearest-neighbour returns starting with the roots at displacement $w$. All these quantities are positive off zero by [Kernel §1](../signed-drift/kernel.md).

Take $f_M(s)=s^2/(M^2+s^2)$ and
$$
 W_J=\int_0^{\beta_c(J)} f_M(\chi_J)\,d\beta,\qquad
 d\pi_J(s)=\frac{ds}{2 W_J(M^2+s^2)\mathcal A_J(s)}\quad(s>1).
$$
Here $W_J=W_J(M)$ and the normalizing identity is [Thermal scales (1)](../critical-comparison/thermal-scales.md). Write $W_J^{\rm rev}$ for the width with $T_J$ in place of $\mathcal A_J$. With $m_J=\mathbb E_{\pi_J}(1-f_M)$, the signed average in [#9446](https://github.com/OpenRSI-Foundation/physics-commons/issues/9446) is
$$
 D_n=\frac1{n\log2}\int_2^{2^{n+1}}(m_B-m_A)\,\frac{dM}{M}.
$$
At $M=2^{n+1}$, by [Law (2)](../critical-comparison/law.md) and [Domination §4](domination.md),
$$
 2n\log2\,D_n=\log(W_A/W_B)+O_{A,B}(1)
             =\log(W_A^{\rm rev}/W_B^{\rm rev})+O_{A,B}(1).       \tag{1}
$$
Thus the normalized error in the signed mean from changing **both** widths is $O_{A,B}(1/n)$ with no assumed critical powers.

## 1. A test using one forward displacement

Sample $s$ under the original thermal law of shape $A$, then $w$ at the same susceptibility from the forward law of shape $B$. Denote this joint law by $\mu_{AB}=\pi_A L_B$. For every real $z$,
$$
 \boxed{\quad
 \mu_{AB}\{\log(R_B(w)/R_A(w))\le z\}
     \le C_A e^z W_B/W_A .
 \quad}                                                        \tag{2}
$$
In fact the mean of $R_A/R_B$ at fixed $s$ is
$$
 \frac{\sum_{w\ne0} A_B(w) R_A(w)}{\mathcal A_B}
 \le\frac{T_A}{\mathcal A_B}\le C_A\frac{\mathcal A_A}{\mathcal A_B}.
$$
Integrating cancels the original density factor $1/\mathcal A_A$ exactly. Markov's inequality proves (2). The shapes in this sampling rule are deliberately **different**.

It would suffice to prove, for some nonnegative $z_M=o(\log M)$, the two lower bounds
$$
 \mu_{AB}\{\log(R_B/R_A)\le z_M\}\ge e^{-o(\log M)},\qquad
 \mu_{BA}\{\log(R_A/R_B)\le z_M\}\ge e^{-o(\log M)} .           \tag{3}
$$
Indeed (2) and its reverse would force $D_n\to0$. A common positive probability is more than necessary. If one susceptibility exponent exists, [Thermal scales §1](../critical-comparison/thermal-scales.md) would then transfer existence and value to the other shape. We do not have (3) for general fixed ratios.

## 2. Many starting displacements at each typical level

Let $Z_J=\max_i\xi_{J,i}$ and $\mathcal B_J=\sum_w G_{b_J(s)}(w)^2$. At every level the following estimates hold for the mixed forward law $L_J$, uniformly over the sets and their locations,
$$
 L_J(E)\le \frac{2\sqrt{|E|\mathcal B_J}}s\le C_J\sqrt{\frac{|E|}{s Z_J}},
 \qquad
 L_J\{w_i\in H\}\le \frac{2 |H|}{\xi_{J,i}} .                    \tag{4}
$$
Here $E$ is any finite set of displacements and $H$ any finite set of coordinate values. Indeed the two product measures of [Domination (3)](domination.md) individually give translates or reflections of a full row after fixing the other sink. Apply Cauchy–Schwarz to the row on $E$ and the plane maximum to $H$. Use [Thermal (1)](../fixed-ratios/thermal.md) and [Planes (1)–(2)](../fixed-ratios/planes.md), enlarging constants at bounded levels. In particular $s Z_J\ge c_J s^{3/2}$ for large $s$. Neither isotropy nor comparability of the lengths is required.

There are constants $c>0,C<\infty$ for which both forward laws give probability at least $3/4$ at all large $s$ to the common finite region
$$
 \mathcal R_s=\{w:\ c\sqrt{s}\le |w_i|\le C s^{93/98}\log s
                           \text{ for all }i\}.                  \tag{5}
$$
For the inner cutoff use (4) and $\xi_{J,i}\ge c_J\sqrt s$. For the outer cutoff, without conditioning, the displacement is the difference of two independent sinks up to a unit shift and a random sign. Each centered coordinate has tail at distance $v\xi_{J,i}$ at most $(1+1/\xi_{J,i})e^{-v}$ by [Growth (G2)](../layer-comparison/growth.md). Conditioning the axis mixture costs at most $C_J\sqrt s$ because $\mathcal A_J\ge c_J/\sqrt s$. Take $v=3\log s$ and use the length bound in [Growth (G1)](../layer-comparison/growth.md). Choose $c$ small and $C$ large for the two shapes. The numerical exponent $93/98$ only serves to keep the outer scale sublinear.

Suppose along a sequence of scales $W_A/W_B\ge M^\delta$ with $\delta>0$. For every $0<\epsilon<\delta$, except on levels of $\pi_A$ probability $O_{A,B}(M^{-\epsilon/2}+M^{-1})$, the set
$$
 E_s=\{w\in\mathcal R_s:\ R_B(w)>M^{\delta-\epsilon} R_A(w)\}
$$
obeys
$$
 L_B(E_s)\ge 1/2,\qquad
 \boxed{\quad |E_s|\ge c_{A,B}\, s^2/\mathcal B_B
                  \ge c'_{A,B}\,s Z_B\ge c''_{A,B}\,s^{3/2} .\quad}       \tag{6}
$$
Moreover its projection on each axis $i$ contains at least $\xi_{B,i}/4$ distinct coordinates. For the proof, set $z=(\delta-\epsilon)\log M$ in (2). The conditional probability of failure at $s$ is at most $M^{-\epsilon/2}$ except on a set of $\pi_A$ measure $O(M^{-\epsilon/2})$. Any fixed bounded interval of levels starting at one has $\pi_A$ measure $O(M^{-1})$ since its width contribution is $O(M^{-2})$ and $W_A\ge c_A/M$. Intersect with (5), then use (4). This proves the assertion. A failure of cancellation in (1) would give such a sequence after interchanging the two shapes if necessary.

## 3. Stability under deleting displacements

One can replace $T_J$ by the sum of $R_J$ over $\mathcal R_s$ after arbitrary measurable deletions of $o(s^{3/2})$ sites and of $o(\sqrt s)$ coordinate layers in each direction, for all sufficiently high levels. Keep $T_J$ unchanged below a sufficiently large fixed cutoff. The truncated sum still lies between $\mathcal A_J/2$ and $C_J\mathcal A_J$. Indeed (4) bounds the removed forward mass by $o(1)$ and $R_J(w)\ge\mathcal A_J L_J(w)$. The upper bound follows from [Domination §4](domination.md). Therefore (1) still holds with those truncated sums in the reverse widths.

For example (3) would follow if, outside such deletions, the log return ratios on the common region were uniformly $o(\log s)$ in absolute value. In applying that statement it suffices to keep $s\le M^4$, since the omitted upper tail has $\pi_J$ mass at most $(\beta_c(J)-b_J(M^4))/W_J=O_J(M^{-1})$ by the thermal bounds. This comparison on the retained region is an additional hypothesis. A large ratio could in principle occur on a large set, including through a difference of typical spatial scales between the two shapes.

## 4. Scope of the exclusion

The exceptional sets of [Kernel (8)](../signed-drift/kernel.md) are empty for large $M$ because of the pointwise bound on $T_J/\mathcal A_J$. This says nothing by itself about arbitrary thin level sets selected using $1/\mathcal A_J$ alone. In particular, for $\omega_M$ proportional to $ds/(M^2+s^2)$, the density $d\pi_J/d\omega_M$ is proportional to $1/\mathcal A_J$, whereas the ratio of the original and normalized reverse densities is $(W_J^{\rm rev}/W_J)T_J/\mathcal A_J$. Only the latter has both uniform bounds here. Neither that fact nor (6) excludes a coherent discrepancy across many displacements and levels.
