# Reverse return probabilities at prescribed separations

Fix the zero-field nearest-neighbour Ising ferromagnet on $\mathbb Z^3$, with one log-weight term $\beta J_i\sigma_z\sigma_{z+e_i}$ per bond and $J_i>0$. Use the conventions of [Comparison](../thermal-weight/comparison.md). At susceptibility $s>1$ write $G_s$ for the correlation row at inverse temperature $b_J(s)$ and $p_s=G_s/s$. Put
$$
 L_i(s)=\max(1,\xi_i(s)),\qquad
 V(s)=\prod_i L_i(s),\qquad D(w)=\prod_i(1+|w_i|),
$$
where $\xi_i$ are the three axial exponential lengths. Use $L_s(w)=\partial_sG_s(w)$ for the forward law. A subscript $i$ on a length denotes an axis, while the argument $w$ of a probability denotes a lattice displacement.

Write $A_s(x)$ for the disconnection probability at roots $0,x$ in the [two-current experiment](../thermal-weight/domination.md), and $P_{x,s}(w)$ for the conditional law of the randomly ordered sink displacement on disconnection. For $w\ne0$ let
$$
 R_s(w)=\sum_iJ_iP_{w,s}(e_i),\qquad
 T(s)=\sum_{w\ne0}R_s(w),\qquad \mathcal A(s)=\sum_iJ_i A_s(e_i).
$$
By [Kernel (2)](../signed-drift/kernel.md) and [Domination §4](../thermal-weight/domination.md),
$$
 L_s(w)=A_s(w) R_s(w)/\mathcal A(s),\qquad
 1\le T(s)/\mathcal A(s)\le C_J .
 \tag{1}
$$

## 1. Two profiles and a pointwise estimate

For $H=\mathcal A$ or $T$ set
$$
 W_H(M)=\int_1^\infty \frac{ds}{2(M^2+s^2)H(s)},\quad
 d\pi_{H,M}(s)=\frac{ds}{2W_H(M)(M^2+s^2)H(s)},\quad
 \mathscr R_{H,M}(w)=\int R_s(w)\,d\pi_{H,M}(s).
$$
Thus $W_{\mathcal A}=W_J$ and $W_T=W_J^{\rm rev}$. For both profiles,
$$
 \sum_{w\ne0}\mathscr R_{H,M}(w)\asymp_J\frac1{M W_H(M)},
 \qquad
 \mathscr R_{H,M}(w)\le \frac{C_J}{M W_H(M)D(w)}
 \quad (w\ne0,\ M\ge2).
 \tag{2}
$$
For all fixed $0<c<C<\infty$, at all sufficiently large $M$, every lattice point of
$$
 \mathcal D_M(c,C)=\{w:c L_i(M)\le |w_i|\le C L_i(M)\ \text{for all }i\}
$$
satisfies
$$
 \boxed{\quad
 \mathscr R_{H,M}(w)\asymp_{J,c,C}\frac1{M W_H(M)V(M)} .
 \quad}                                                        \tag{3}
$$
The two-sided estimate still holds if one inserts $\mathbf 1_{\{aM\le s\le M\}}$ in the profile integral for sufficiently small fixed $a=a(J,c,C)>0$, keeping the **original full normalization**. We need neither comparable axial lengths nor the existence of critical powers.

Here and below the symbol $\asymp$ bounds a ratio above and below by fixed positive constants. The first estimate in (2) follows by summing inside the integral, using (1) and $\int_1^\infty (M^2+s^2)^{-1}ds\asymp1/M$. The pointwise estimates use the correlation bounds of the next section.

## 2. Pointwise control of the correlation row

For every $w$ and $s$,
$$
 p_s(w)\le\frac1{D(w)},\qquad
 p_s(w)\le\frac1{L_i(s)\prod_{j\ne i}(1+|w_j|)}
 \quad (1\le i\le3).                                             \tag{4}
$$
Indeed sum over the full coordinate rectangle from zero to $w$, or over its slice with $i$th coordinate fixed at $w_i$. Each site has correlation at least $G_s(w)$ by coordinate monotonicity. A slice has mass at most $1/L_i$ by the [plane theorem](../fixed-ratios/planes.md), including the trivial bound when $\xi_i<1$.

We claim a complementary estimate. For each fixed $C>0$, at all sufficiently large $s$,
$$
 \boxed{\quad
 \inf_{\{|w_i|\le C L_i(s)\ \forall i\}}
      p_s(w)\ \ge\ c_{J,C}/V(s).
 \quad}                                                        \tag{5}
$$
We give details because the transverse displacement in this claim can be nonzero and the three length scales can differ.

**A small starting rectangle.** Suppress $s$. For $X\sim p_s$, [Growth (G2)](../layer-comparison/growth.md) gives $\Pr(|X_i|>vL_i)\le2e^{-v}$ at large levels, and $\Pr(|X_i|<aL_i)\le2a+1/L_i$ by the slice bound. All $L_i$ diverge by [Planes §5](../fixed-ratios/planes.md). Take, for example, $a=1/64$ and $v=6$. At least half the mass lies where $aL_i\le |X_i|\le6L_i$ for all $i$, for all sufficiently large levels. This set has at most $13^3 V$ sites. One has mass at least $1/(2\cdot13^3 V)$, and coordinate monotonicity propagates this lower bound to the entire rectangle $|w_i|\le aL_i$.

**Extending one coordinate.** Suppose $p_s(w)\ge b/V$ when $|w_j|\le a_j L_j$ for all $j$, where $a_j,b>0$ are fixed. For any $B>a_i$, we extend the $i$th cutoff to $B$ while replacing the other two cutoffs by $a_j/2$. All constants in this step can depend on $B$, the three $a_j$ and $b$.

Write $Q$ for the transverse rectangle of integers from $0$ to $m_j-1$ in each coordinate $j\ne i$, $m_j=\lfloor a_j L_j/8\rfloor\ge1$, with $i$th coordinate zero. For the desired transverse vector $w_\perp$, let $z_i=0$ and $z_j=|w_j|+m_j$ for $j\ne i$. If $|w_j|\le a_j L_j/2$, the transverse components of $z+v-u$ for $u,v\in Q$ lie between $|w_j|$ and $a_jL_j$. Define
$$
 f(n)=\frac1{|Q|^2}\sum_{u,v\in Q} G_s(n e_i+z+v-u),\qquad n\ge0 .
$$
This is nonnegative and nonincreasing. At $d=\lfloor a_i L_i\rfloor$ it satisfies $f(d)\ge b s/V$. For all $n$ we have $G_s(n e_i+w_\perp)\ge f(n)$.

For this step we use a signed moment representation
$$
 f(n)=\int_{[0,1]}t^n\,d\lambda(t),
 \qquad \|\lambda\|_{\rm TV}\le \frac{s}{L_i |Q|}\le K\,s/V .        \tag{6}
$$
Here the total variation means the mass of the variation measure. Let $U$ be the spin average on $Q$ and $U'$ its translate by $z$. For a real layer sum $Y$ of finite support let $Y_n$ denote its translate to layer $n$ and write $g_n=\langle Y Y_n\rangle$. Both Hankel forms $(g_{l+m+h})_{l,m\ge0}$, $h=0,1$, are positive semidefinite by site and bond reflection positivity. Consequently $g_n$ is the $n$th moment of a positive measure on $[0,1]$. To see this, on finite linear combinations of formal vectors $v_j$ take $\langle v_j,v_k\rangle=g_{j+k}$ and the shift $S v_j=v_{j+1}$. The second Hankel form makes the shift positive. It is symmetric, and $\|Su\|^2\le\|u\|\|S^2u\|$ implies contractivity by iteration since all translates of a fixed vector have bounded norms ($|g_j|\le g_0$). This works first with seminorms and then on the quotient and completion. Take the spectral measure of $S$ at $v_0$, as in [Modes §2](../thermal-weight/modes.md).

Apply this to $U+U'$ and $U-U'$. Their moment difference divided by four equals $f(n)$, since reflection in the $i$th coordinate and translation give equal mixed terms. Total variation is at most the sum of the two zeroth moments divided by four, namely $\langle U^2\rangle\le s/(L_i |Q|)$ by the plane bound. Since $|Q|\ge\prod_{j\ne i}(a_j L_j/16)$ at sufficiently large levels, this proves (6) with fixed $K$.

Choose an integer $N>2B/a_i$ so $Nd\ge B L_i$ eventually. The polynomial
$$
 q(t)=t[1-(1-t)^m]^{N-1}=\sum_{k=N}^{1+m(N-1)}q_k t^k
$$
satisfies $\sup_{[0,1]}|q(t)-t|\le(N-1)/(m+1)$ by $1-(1-u)^{N-1}\le(N-1)u$ and $t(1-t)^m\le1/(m+1)$. Fix $m\ge1$ large enough that $K(N-1)/(m+1)\le b/2$. Apply the approximation to $t^d$ in (6). It follows that
$$
 \frac{b s}{2V}\le \sum_{k\ge N}q_k f(kd)
 \le \left(\sum_{k\ge N}|q_k|\right) f(Nd).
$$
The last step uses monotonicity of $f$, even though the measure in (6) can have both signs. The resulting lower bound at $Nd$ proves the extension. Extend the three axes successively to $4\max(1,C)$. No earlier extended cutoff is halved more than twice, proving (5).

## 3. From a correlation row to the averaged returns

By (1),
$$
 2W_H(M)\mathscr R_{H,M}(w)
 =\int_1^\infty \frac{\mathcal A(s)}{H(s)}
        \frac{\partial_sG_s(w)}{(M^2+s^2)A_s(w)}\,ds .
 \tag{7}
$$
For any $w\ne0$ choose $i$ with $w_i\ne0$. The [connection estimate](../thermal-weight/domination.md#3-a-summable-bound-for-the-reciprocal-disconnection-probability) implies
$$
 \frac1{A_s(w)}\le 1+\frac{2L_i(s)}{|w_i|}.
$$
On $1<s\le M$ use the right side at $M$ by monotonicity of the length and the bound $(M^2+s^2)^{-1}\le M^{-2}$. As $\partial_s G_s\ge0$, this part of (7) costs at most
$$
 \frac1{M^2}\left(1+\frac{2L_i(M)}{|w_i|}\right)G_M(w)
       \le\frac5{M D(w)}
$$
by the two estimates (4) and $(1+|w_i|)/|w_i|\le2$. On $t\le s\le2t$, $t=2^k M$, $k\ge0$, take $L_i$ and $G$ at $2t$ and bound the denominator by $t^{-2}$ after inversion. This costs at most $10/(tD(w))$. Summation gives (2).

For $w\in\mathcal D_M(c,C)$, one has $D(w)\ge c^3 V(M)$, proving the upper bound in (3). By (5), $G_M(w)\ge b M/V(M)$ for some $b>0$. By (4), $G_{aM}(w)\le a M/(c^3 V(M))$. Choose $0<a<1$ with $a/c^3\le b/2$. On $[aM,M]$, use $(M^2+s^2)^{-1}\ge1/(2M^2)$, $1/A_s\ge1$ and $\mathcal A/H\ge1/C_J$ in (7). The contribution is at least $b/(4 C_J M V(M))$. This proves (3) including its restricted version. In particular for $s$ uniform on $[aM,M]$ and $Y\mid s\sim L_s$,
$$
 \Pr(Y=w)=\frac{G_M(w)-G_{aM}(w)}{(1-a)M}
       \asymp_{J,c,C}\frac1{V(M)}
       \qquad(w\in\mathcal D_M(c,C)).
$$

## 4. A bound for small sets of displacements at each level

For any finite set $E$ of lattice displacements, simultaneously for all $x\ne0$,
$$
 p_s(E),\ P_{x,s}(E),\ L_s(E)
        \ \le\ C\min\left(1,\left[\frac{|E|}{V(s)}\right]^{1/3}\right).
 \tag{8}
$$
Indeed choose $0<\epsilon\le1$ and discard sites where $1+|w_i|<\epsilon L_i$ for at least one $i$. The number of discarded coordinate values along axis $i$ is at most $2\epsilon L_i$. Their total $p_s$ mass costs at most $6\epsilon$. At the other sites (4) gives $p_s(w)\le1/(\epsilon^2 V)$. Use $\epsilon=(|E|/V)^{1/3}$ if $0<|E|\le V$. The empty set and larger sets are immediate. The same bound holds on any translate or reflection of $E$. Now [Domination (3)](../thermal-weight/domination.md) bounds the conditional sink law by two products, each retaining one full row. Fixing the other sink and summing gives (8) for $P_{x,s}$, and hence for their forward mixture $L_s$.

Thus the count in [Comparison (6)](../thermal-weight/comparison.md) can be strengthened to at least a constant times $V(s)$ whenever $L_s(E)\ge1/2$. In the [independent experiment](../thermal-weight/independent.md) with a uniform second level in $[M,2M]$ this yields at least a constant times $V(M)$ for that shape. Also, on $\mathcal D_M(c,C)$ a deletion of $o(V(M))$ arbitrary sites removes $o(1)$ of the total profile mass as a fraction, by (2)–(3).

## 5. What is still needed across two shapes

At each shape choose any $w_J\in\mathcal D_{J,M}(c,C)$, for example by rounding the three lengths if $c<1<C$. Then (3) at $H=T$ gives
$$
 \log\frac{W_A^{\rm rev}(M)}{W_B^{\rm rev}(M)}
 =
 \log\frac{V_B(M)\mathscr R_{B,T,M}(w_B)}
          {V_A(M)\mathscr R_{A,T,M}(w_A)}
 +O_{A,B,c,C}(1) .
$$
The profile uses a normalized integral. Consequently the volume and profile estimates control spatial variation within each shape. They do not bound the ratio of the two thermal normalizations. In particular, replacing the level average by a single temperature or proving subpower comparability of the two volume-adjusted profiles requires further information.
