# PC-90970 · A quadratic bound on the weak-damping power gain from additional bath changes

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090970/) · [Zhang and Cui, proposal #8670](https://github.com/OpenRSI-Foundation/physics-commons/issues/8670) · [Their proof](https://github.com/DelicateNorman/brownian-bath-switches/blob/96969b30a891ebdc1fe4be7c77ba64b80b9ebfe9/proof.pdf) · [Source](https://github.com/DelicateNorman/brownian-bath-switches/blob/96969b30a891ebdc1fe4be7c77ba64b80b9ebfe9/proof.tex)

**Partial result for review.** For the exact periodic covariance equations with both controls in $[1,4]$, using the frozen action of Zhang and Cui, I obtain
$$
 P_i(\gamma)=\gamma/4-B\gamma^{5/3}+O(\gamma^2),\quad i\in\{*,2\},\quad\gamma\downarrow0.
$$
Hence $0\le P_*-P_2\le C\gamma^2$ for sufficiently small positive damping. I do not identify a next coefficient or settle equality at fixed damping.

The proposers give $B$ and an $o(\gamma^{5/3})$ remainder. The proof below uses their frozen inputs from Sections 4–6 including the numerical action gap, whose interval arithmetic I have not independently certified. I adapt their virial test, hysteresis argument, scalar dual and cycle architecture from Sections 7–13. My changes are a signed bulk deduction preserving a residual crossing cost, quantitative control of almost frozen passages and one simultaneous choice of all regularization scales. [#9481](https://github.com/OpenRSI-Foundation/physics-commons/issues/9481) studies the opposite limit.

## 1. Variables and inputs

Use period averages $\langle\cdot\rangle$, $a=\sqrt X$, $v=Y/a$, $J=\sqrt{XZ-Y^2}$, $r=J^2/a^2$, $j=3/2$, $\epsilon=\gamma^{1/3}$ and $z=\epsilon^{-1}\log(J/j)$. Write $(R_c,R_h)=(j,3)$, $(K_c,K_h)=(1,4)$, $(s_c,s_h)=(1,-1)$ and $(T_c,T_h)=(1,4)$. Direct substitution gives
$$
 \dot a=v,\quad \dot v=r/a-ka-\gamma v,\quad
 \dot r=2\gamma(T-r)-2rv/a,\quad
 \dot z=\epsilon^2 w,\quad w=T/r-1 .
$$
The inverse is $X=a^2,Y=av,Z=r+v^2$. Since $\langle w\rangle=0$ and $P=\gamma\langle T-Z\rangle$,
$$
 D=\tfrac14-P/\gamma=\langle v^2+V(r,T)\rangle,\quad
 V=r+j^2T/r-T-2 .
$$
The potential interpolates linearly between $V_i=(r-R_i)^2/r$. Put $V_0=\min_i V_i$.

Use $a_i=j/\sqrt{R_i}$, $r_0=j^2/a^2$, $b=r_0+a^2$, $V_f=V_0(r_0)$ and $h_0=b+V_f$. Here are the frozen inputs of #8670. On $[a_h,a_c]$, $h_*$ equals $h_0$ except on $[l,u]\subset[.94,1.01]$, straddling 1, where it equals $H_*$. Write
$$
 G(a,h)=\sqrt{h-b}+V_f/\sqrt{h-b},\quad
 A=\int_{a_h}^{a_c}G(a,h_*)\,da,\quad
 0<A-\int_{a_h}^{a_c}2\sqrt{V_f}\,da<2\cdot10^{-6}.
$$
On $[l,u]$, clipping $h>b$ to the fixed interval $[H_-,H_+]$ of Section 4 can only decrease $G$, which is convex on that interval. The primitive of $G_h(a,H_*)$ from $l$ is nonnegative and vanishes at $u$. The speed $U=\sqrt{h_*-b}$ is positive inside and vanishes linearly at the endpoints. Its frozen stiffness equals 1 on the flat part and $(2r_0^2-R_i^2)/j^2$ on the outer pieces. It lies in $[1,4]$. Put
$$
 S_0=\sqrt{4/3}+\sqrt{2/3},\qquad B=(A/(2S_0))^{2/3},\qquad
 W(z)=\tfrac34(z_+)^2+\tfrac32((-z)_+)^2 .
$$

## 2. A signed bulk deduction

For the universal bound it suffices to consider $D\le(B+1)\epsilon^2$. Use fixed smooth disjoint cutoffs $0\le\chi_i\le1$ in small neighborhoods of $R_i$, equal to one near those wells, with $V_i$ minimal throughout each support. Choose them narrow enough to avoid the frozen central traversal. Then
$$
 \langle v^2+\sum_i\chi_i(r-R_i)^2\rangle=O(\epsilon^2),\qquad
 \langle(1-\sum_i\chi_i)(1+|w|)\rangle=O(\epsilon^2),\qquad
 \langle\chi_i|w+s_i/3|\rangle=O(\epsilon).
$$
Indeed the loss controls the fraction of the other bath on each support by its positive cost gap. Away from both wells $1+|w|$ is controlled by $V_0$. Periodicity gives $\langle F(z)w\rangle=0$, hence $\langle\chi_i F(z)\rangle=\tfrac12\langle F(z)\rangle+O(\epsilon)$ for each fixed bounded continuous test.

Fix large $M$, put $f_i=\min((s_i z)_+,M)$ and deduct
$$
 S=\sum_i\chi_i[2\epsilon f_i s_i(r-R_i)-\epsilon^2 r f_i^2],\qquad V_{\rm rem}=V-S .
$$
On a support $V_{\rm rem}$ dominates the convex combination, with weights $1-\chi_i,\chi_i$, of $V_i$ and $((r-R_i)/\sqrt r-\epsilon s_i f_i\sqrt r)^2$. Thus the residual is nonnegative. For bounded $z$ and $a_h\le a\le a_c$,
$$
 \sqrt{V_{\rm rem}}\ge(\sqrt{V_f}-C\epsilon)_+. \tag{1}
$$
Indeed $r=r_0 e^{2\epsilon z}$ and the minimum of the two absolute-value square roots is Lipschitz on that compact positive range.

Averaging the derivative of $v a(1+a^2)^{-1}\chi_i f_i$ gives
$\langle\chi_i f_i(r-ka^2)/(1+a^2)\rangle=O(\epsilon^2)$.
The differentiated test terms are bounded in average by a constant times $\langle v^2+(\gamma+\epsilon^2)|v|\rangle$, since $a|\dot r|/(1+a^2)\le C(\gamma+|v|)$ on the support. Use $s_i(k-K_i)\ge0$ and, where $f_i>0$, replace $z$ in $a^2=j^2 e^{2\epsilon z}/r$ by $s_i f_i$. Both changes increase the expression with prefactor $s_i$. Taylor expansion of the unsigned fraction gives
$$
 \frac{2}{1+j^2/R_i}(r-R_i-\epsilon R_i s_i f_i)
       +O((r-R_i)^2+\epsilon^2).
$$
It follows that $\langle\chi_i f_i s_i(r-R_i)\rangle\ge\epsilon R_i\langle\chi_i f_i^2\rangle-O(\epsilon^2)$. With the half-mass estimate this yields
$$
 \langle S\rangle/\epsilon^2\ge\langle W_M(z)\rangle-C\epsilon,
 \qquad W_M=\tfrac34 f_c^2+\tfrac32 f_h^2. \tag{2}
$$
The entire kinetic cost and $V_{\rm rem}$ are still available to pay for crossings.

## 3. A charge uniform in the protocol

Set $\eta=\sqrt\epsilon$, $I=[a_h+\eta,a_c-\eta]$. The sign $q$ is $+1$ after a visit at or below the left endpoint and $-1$ after a visit at or above the right one, retaining the latest value around the time circle. Use either constant sign if neither occurs. Finite variation implies finitely many jumps per cycle. For a fixed compactly supported $C^1$ function $|\phi|\le1$, supported inside $(-R,R)$, integration by parts gives
$$
 \frac2\tau\sum_b|\phi(z(t_b))|
 \ge\epsilon^2\langle q\phi'(z)w\rangle
 =\epsilon^2(\tfrac13\langle\phi'(z)\rangle+O(\epsilon)) . \tag{3}
$$
Here $t_b$ are jump times and $\tau$ is the period. For $|z|\le R$ on each well support, a wrong sign requires $|r-R_i|\ge c\eta$ by $a=J/\sqrt r$. Its weight is $O(\epsilon^2/\eta^2)=O(\epsilon)$, with bounded $w$ there. Section 2 controls the other errors.

For each counted jump take the final crossing from last contact with the opposite endpoint. These crossings have disjoint interiors. Charge $v^2+V_{\rm rem}$ tracing backwards from the jump while $|z|\le R+1$. The charge is at least $A-C\epsilon$, as follows.

* We can assume cost at most $A$. By (1), the residual on $I$ is at least $c\eta^2$, since $\sqrt{V_f}$ vanishes linearly at the two wells. Thus elapsed time is $O(1/\epsilon)$. Here $|\dot z|=O(\epsilon^2)$, so the enlarged window cannot be exited and the entire crossing is charged.
* Put $g=(\sqrt{V_f}-C\epsilon)_+$. The cost dominates $2g|v|+(|v|-g)^2$. The first term integrates to at least $\int_{a_h}^{a_c}2\sqrt{V_f}\,da-O(\epsilon)$, including the $O(\eta^2)$ discarded ends. If $v$ vanishes in $[l,u]$, the next $.01$ time units stay in $[.90,1.04]$ with $|v|\le.05$ by the equation for $v$ and a first-exit bound $|\dot v|\le5$ there for $|v|\le.05$. No endpoint can be reached during this time. Since $\sqrt{V_f}\ge2/15$ there, the square contributes at least $.01(.13-.05)^2$ for small $\epsilon$, covering the certified excess.
* Otherwise select a full central traversal with nonzero speed and orient it towards increasing $a$, reversing time if needed. Its duration is bounded because $V_{\rm rem}\ge c>0$ there. Thus replacing the residual on this portion by $V_f$ for a lower estimate costs $O(\epsilon)$ by (1). Along it $h=v^2+b$ satisfies
$$
 dh/da=2a(1-k)+2(J^2-j^2)/a^3\ \pm 2\gamma|v|.
$$
The positive variation is $O(\epsilon)$ since $\int |v|\,da=\int v^2\,dt\le A$. Clipping does not increase this variation. The tangent inequality for $G$ gives a cost at least $\int_l^u G(a,H_*)\,da-O(\epsilon)$, since the linear term integrates by parts against the bounded nonnegative primitive of $G_h(a,H_*)$ and only positive variation can lower it. Outside this traversal integrate $2g|v|$ over the two remaining width ranges. This proves the charge also in the nonzero-speed case.

Use a **fixed** test with $W_M+A\phi'/6\ge B$. Take $\phi'=6(B-W)_+/A$ centrally (integral 2) and add two continuous negative unit-area bumps far to the left and right where $W$ is large. Integrate from $-\infty$ and choose $M$ beyond the support. Multiply (3) by $(A-C\epsilon)/2$, using the per-jump charge times $|\phi|$. Since $\phi'$ is bounded, (2) now gives $D/\epsilon^2\ge B-O(\epsilon)$. This does not multiply any uncontrolled number of jumps by an error.

## 4. An exactly closed two-bath cycle

The construction is that of Sections 11–13 of #8670 with variable parameters. Set $z_-=-\sqrt{B/(3/2)}$, $z_+=\sqrt{B/(3/4)}$, $L=z_+-z_-=S_0\sqrt B$. Choose smoothing width $\delta=\epsilon$, end trimming $d=\sqrt\epsilon$ and speed multiplier $\lambda=1-K\epsilon$, with a sufficiently large fixed $K$.

On $[z_--\delta,z_++\delta]$ choose smooth $F_c,F_h$ approximating $\max(z,0)$ and $\min(z,0)$ to $O(\delta)$, respectively. Require
$$
 F_c-z\ge\delta,\quad z-F_h\ge\delta,\quad
 |F_i'|\le C,\quad |F_i''|\le C/\delta .
$$
Also require $2z-F_i$ constant within $\delta/4$ of each turning value. To obtain these functions, mollify $\max(z,0)$ and $\min(z,0)$ at scale $\delta$, flatten $2z-F_i$ near each endpoint by a rescaled smooth cutoff over distance $\delta$, then shift the cold and hot approximants in opposite directions by a sufficiently large multiple of $\delta$. The flattened differences have size $O(\delta)$ before differentiation.

On each slow stroke use $T_i$, $J=j e^{\epsilon z}$, $r=R_i e^{\epsilon F_i}$, $a=J/\sqrt r$ and $\dot z=\epsilon^2(T_i/r-1)$. Recover
$$
 k=J^2/a^4-(\ddot a+\gamma\dot a)/a .
$$
Here $|\dot z|=\epsilon^2(1/3+O(\epsilon))$, $\dot a=O(\epsilon^3)$ and $\ddot a=O(\epsilon^5/\delta)$. Since $J^2/a^4=K_i e^{2\epsilon(F_i-z)}$, the margin at the active bound is at least $c\epsilon^2$, and the other bound stays separated. The width is constant near both turning values.

End the hot stroke at $z_+$, connect to the cold stroke, end that stroke at $z_-$ and connect back. Each connection starts with the corresponding exact turning value and joins the two constant endpoint widths at rest. Use the hot bath below $a=1$ and the cold bath above it. On $[a_h+d,a_c-d]$ prescribe $|v|=\lambda U$. At either end join the adjacent rest width by constant acceleration in time $2|\Delta a|/|v_{\rm join}|$. The distance and speed at the join are comparable to $d$, so each ramp has bounded duration and acceleration $O(d)$. Now integrate $\dot z=\epsilon^2(Ta^2/J^2-1)$ and use the displayed formula for $k$. Linear vanishing of $U$ gives connection duration $O(|\log\epsilon|)$ and displacement $O(\epsilon^2|\log\epsilon|)=o(\delta)$ in $z$, by a first-exit estimate on a fixed compact neighborhood. Thus the exit belongs to the exact receiving constant-width segment. Starting the receiving stroke there closes the periodic covariance, with just two bath changes.

Two uniform estimates are important.

1. **Feasibility.** The frozen stiffness on the central traversal is $(1-\lambda^2)j^2/a^4+\lambda^2 k_*$. On fixed small neighborhoods of the two ideal ends, $k_*'= -18/a^5$ on the adjacent outer piece. Its distance from the active bound after trimming is at least $c d$. On the remaining compact interval $j^2/a^4$ is separated from both bounds. Thus the mixture has margin at least $cK\epsilon$ there. The correction for actual $J$ and damping is $O(\epsilon)$ uniformly for $\lambda\ge1/2$. Choose $K$ first, then $\epsilon$ small. On the ramps compare with the connection's initial $J$. Moving away from the hot endpoint lowers the equilibrium stiffness, and the acceleration on that ramp is positive in either orientation. At the cold end both signs reverse. The opposite bound stays separated. Errors from $J$ drift and friction are $O(\epsilon^3|\log\epsilon|+\epsilon^3 d)=o(\epsilon^2)$, absorbed by the slow endpoint margins.
2. **Cost.** Ramp losses integrate to $O(d^2)$. On the central traversal, the frozen integrand per width is $\lambda U+V_f/(\lambda U)$. Trimming and slowing change its integral from $A$ by $O(d^2+1-\lambda)$. To replace $j$ by the actual $J$, compare the same selected bath branch at each width. With $\rho$ the distance to the nearest outer endpoint, the error in $V_i$ near that endpoint is $O(\epsilon\rho+\epsilon^2)$ by its quadratic zero. Since $dt\le C|da|/\rho$, the integrated error is $O(\epsilon+\epsilon^2|\log\epsilon|)$. The compact middle costs another $O(\epsilon)$ in error. Thus each connection costs $A+O(\epsilon)$.

On either slow stroke the loss rate is $\epsilon^2 R_i F_i^2+O(\epsilon^3)$ uniformly. Integration in $z$ gives scaled period $\epsilon^2\tau=6L+O(\epsilon)$ and total integrated loss $6\int_{z_-}^{z_+}W(z)\,dz+2A+O(\epsilon)$. Hence
$$
 D/\epsilon^2=\frac1L\int_{z_-}^{z_+} W(z)\,dz+\frac{A}{3L}+O(\epsilon)=B+O(\epsilon).
$$
Together with the universal estimate this proves the claimed two-sided remainder, since $\gamma\epsilon^3=\gamma^2$. Neither supremum needs to be attained.

## Scope and verification

The argument uses the exact measurable-control setting of the question. The new estimate bounds a possible advantage. It does not show that a nonzero advantage exists. See the [verification record](log.md) and the [algebra checks](check.py) with [output](check_output.txt).
