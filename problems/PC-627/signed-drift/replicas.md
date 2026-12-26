# Revealing the overlap of two replicas

Fix positive nearest-neighbour couplings $K_i=\beta J_i$ on $\mathbb Z^3$ and work at zero field below the transition. Write $s=\chi(\beta)$, $G_{xy}=\langle\sigma_x\sigma_y\rangle$, $a=0$, $b=e_i$. The disconnection probability $A_{ab}$ with these roots is [Currents (7)](../fixed-ratios/current.md). The axis mixture $A_J(s)$ uses weights $J_i/\sum_j J_j$ at $\beta=b_J(s)$.

We construct decreasing upper bounds $U_S$ on $A_{ab}$ by revealing a set $S$ of overlap signs. The first two marks recover the zero-field scalar consequence of [Precision (3)](../critical-comparison/precision.md) at zero momentum. Arbitrarily many further marks can improve it strictly, uniformly up to the transition.

* With at most $n$ observations, even chosen adaptively at arbitrarily distant sites, the bound is at least $\exp(-C_J(n+1))$ near criticality. Replacing the true disconnection probabilities by such bounds using $o(\log s)$ observations forces the resulting smoothed thermal power to be one at every shape.
* For a fixed set of extra observations separated by sup distance at least two from each other and from the roots, their total weight in the two correlation rows replaces their number in the exponential bound. This applies even when the number of observations is much larger than $\log s$.
* For each fixed smoothing power $p\ge2$, revealing the overlap in two rectangular boxes with $O_{J,p}(s^{49/18}\log^3 s)$ sites in total gives an integrable error in the signed comparison. The actual cancellation for different shapes remains open.

## 1. A decreasing family of upper bounds

First work on a finite transitive torus. Take independent copies $\sigma,\tau$, their overlap $\epsilon_v=\sigma_v\tau_v$, and write $\mu$ for its law. Given the entire overlap, $\sigma$ consists of independent zero-field systems on the plus and minus sites with doubled couplings and free boundaries. Write $G^\epsilon$ for this conditional two-point function, zero between opposite signs, and $\chi^\epsilon_u=\sum_v G^\epsilon_{uv}$. Put
$$
 F=2\mathbf1_{\{\epsilon_a=+\}}\chi_a^\epsilon/s,\qquad
 H=2\mathbf1_{\{\epsilon_b=-\}}\chi_b^\epsilon/s,\qquad
 U_S=\mathbb E_\mu[\mathbb E_\mu(F\mid\epsilon_S)
                    \mathbb E_\mu(H\mid\epsilon_S)] .
$$
Here $s$ is the torus row sum. For $T_\sigma=\sum_v\sigma_v$ and $T_\tau$ defined likewise, $F,H$ are the conditional expectations given $\epsilon$ of
$$
 \sigma_a(T_\sigma+T_\tau)/s,\qquad
 \sigma_b(T_\sigma-T_\tau)/s
$$
respectively. Thus $\mathbb E F=\mathbb E H=1$. Also
$$
 \mathbb E[FH]=\frac{\operatorname{Cov}(\sigma_a\sigma_b,T_\sigma^2)}{2s^2}
 =A_{ab}.                                                        \tag{1}
$$
Indeed the expectation of $\sigma_a\sigma_b(T_\sigma^2-T_\tau^2)$ is the covariance. Conditionally it vanishes when the roots have the same sign and equals $4\chi_a^\epsilon\chi_b^\epsilon$ otherwise. The two orientations have equal expectation. The last equality is the switched covariance sum over the two sinks.

The overlap law satisfies the FKG lattice condition. If $D$ is the plus set, its weight is proportional to $Z(D)Z(D^c)$ with $Z$ the induced doubled-coupling partition function using normalized spin counting. To see log-supermodularity of $Z$, regard it as a function of the set of active edges. Adding an edge increases $\log Z$ by the integral of its spin pair, increasing in the other active edges by GKS. Inducing edges from a vertex set preserves intersections and the edges induced by a union contain the union of induced edges. This proves the claim, including the complementary factor. We use the standard [GKS and FKG inequalities](https://www.unige.ch/~velenik/smbook/Statistical_Mechanics_of_Lattice_Systems.pdf#page=116). Fixing any overlap signs preserves the lattice condition.

By GKS, $F$ is increasing in the overlap and $H$ is decreasing. The same FKG inequality applies to the unobserved coordinates with any fixed observations. Thus for $S\subset S'$,
$$
 1=U_\varnothing\ge U_S\ge U_{S'}\ge A_{ab}.                   \tag{2}
$$
Here is the exact decrement. At a node $\epsilon_S=\eta$, write $f,h$ for the conditional means of $F,H$. For a new site $x$ write $r$ for the conditional mean of $\epsilon_x$ and $p,w$ for the means after respectively reweighting the conditional law by $F/f,H/h$. When $fh>0$, FKG gives $p\ge r\ge w$. The new average product of conditional means at this node is
$$
 fh\left[1-\frac{(p-r)(r-w)}{1-r^2}\right].                     \tag{3}
$$
This follows by summing $fh(1\pm p)(1\pm w)/[2(1\pm r)]$ over the two signs. If $fh=0$ the product stays zero. This proves (2) one observation at a time, also for a decision tree whose next site and stopping rule use only the signs already revealed. Denote the expectation of the product at the leaves by $U_{\mathcal T}$.

The same formulas hold in infinite volume. One can take a free exhaustion, keeping the infinite $s$ in the normalizations. Individual row sums converge to $s$. The covariance sum converges by the switched pair-product majorant in [Currents §4](../fixed-ratios/current.md). Local spin moments converge, and the conditional first moments given finitely many overlap signs converge as well. Indeed expansion of the sign indicators reduces the terms containing a total spin to sums of even moments with one free index. Each such moment is bounded by the sum of $G$ from that index to the fixed marks, by pairing its source with one of the other sources and switching in a second sourceless current. Finite energy bounds the conditioning probabilities away from zero for each fixed set. All expressions involving a total spin in infinite volume denote these limits of expectations, with the sums taken after expectation. Section 4 verifies convergence of the full overlap observables with free boundary conditions. It also proves $U_S\downarrow A_{ab}$ on exhaustion.

## 2. Strict improvement with arbitrarily many marks

For $S=\{a,b\}$ only $\eta=(+,-)$ contributes. Write $g=G_{ab}$. This node has probability $(1-g^2)/4$ and $f=h=2/(1+g)$, giving
$$
 U_{\{a,b\}}=\frac{1-g}{1+g}.
$$
Indeed $\mathbb E[F\epsilon_y]=G_{ay}$ and $\mathbb E[H\epsilon_y]=-G_{by}$ by independence of the replicas. For a third site $x$ put $l=G_{ax}$, $k=G_{bx}$ and $q=\langle T_\sigma\sigma_a\sigma_b\sigma_x\rangle/s$. Expanding the same indicators gives
$$
 r=\frac{l^2-k^2}{1-g^2},\qquad
 p=\frac{l-kq}{1-g},\qquad w=\frac{lq-k}{1-g}.                  \tag{4}
$$
In particular (3) gives a correction involving just one summed four-spin moment.

**Strictness.** There is a sequence of fixed sites $x_1,x_2,\ldots$ such that, with $S_0=\{a,b\}$ and $S_j=S_{j-1}\cup\{x_j\}$,
$$
 \inf_{\beta_c/2\le\beta<\beta_c}
    (U_{S_{j-1}}-U_{S_j})>0 \qquad\text{for every fixed }j.          \tag{5}
$$
No uniformity in $j$ is asserted.

Choose the additional sites at sup distance at least four from both roots and from one another. Fix any previously chosen $S$ and any signs $\eta$ there with $\eta_a=+$ and $\eta_b=-$. For a prospective $x$ let $d_x=\max_{z\in S}G_{zx}$. The following estimates are uniform on the temperature interval in (5), with constants depending on $J,S$:
$$
\begin{aligned}
 \mathbb E[\epsilon_x\mid\eta]&=O_S(d_x^2),\\
 \mathbb E[F\epsilon_x\mid\eta]&=2\mathbb E[\sigma_a\sigma_x\mid\eta]+O_S(d_x^2),\\
 \mathbb E[H\epsilon_x\mid\eta]&=-2\mathbb E[\sigma_b\sigma_x\mid\eta]+O_S(d_x^2).
\end{aligned}                                                    \tag{6}
$$
To prove them condition further on $\sigma_S=\alpha$, so $\tau_S=\eta\alpha$ and the replicas are independent subject to their own spin assignments. For each assignment,
$$
 \mathbb E[\sigma_x\mid\alpha]=O_S(d_x),\qquad
 \mathbb E[\sigma_x T_\sigma\mid\alpha]/s=1+O_S(d_x).
$$
Expand the assignment indicator into spin products. For the first estimate switch from $x$ to a source in $S$. For the second use, for even $I\subset S$,
$$
 0\le\operatorname{Cov}(\sigma_x\sigma_y,\sigma_I)
 \le \sum_{z\in I}G_{xz}
        \sum_{v\in I\setminus\{z\}}G_{yv},\qquad
 \sigma_I=\prod_{z\in I}\sigma_z .
$$
In the switched covariance the component of $x$ is disjoint from that of $y$, so contains a mark $z$ from $I$. Switch $x,z$ and drop the event, then bound the remaining moment by pairing $y$ to a remaining mark. Repeated vertices are allowed by cancellation or a path of length zero. Sum over $y$ and use finite energy for the assignment denominator. In the expression for $F\epsilon_x$, the leading terms are therefore $\alpha_a$ times the sum of the two conditional means of the spin at $x$. After averaging over $\alpha$ they agree since $\sigma_a=\tau_a$. For $H$ the difference of the two means occurs in the order $\tau_x-\sigma_x$ and $\sigma_b=-\tau_b$. This proves (6).

For $u=a,b$ we have
$$
 \mathbb E[\sigma_u\sigma_x\mid\eta]\ge c_S G_{ux}\ge c'_S d_x.  \tag{7}
$$
Perform the following comparison in a finite free box $\Lambda$ containing the unit sup cubes around the marks and both sources. Delete all bonds incident to $S\setminus\{u\}$ in both replicas and write $D=\Lambda\setminus(S\setminus\{u\})$. The log weight changes by at most $C_J|S|$. Consequently the probabilities of each overlap configuration, also after conditioning on $\eta$, have ratios between $e^{-2C_J|S|}$ and $e^{2C_J|S|}$ by comparison of the two restricted partition sums. At fixed overlap the original $G^\epsilon_{ux}$ dominates the deleted one by GKS. In the deleted system the only effective sign constraint is at $u$, which leaves the average of the spin pair unchanged by overlap flip. Thus $\mathbb E_\Lambda[\sigma_u\sigma_x\mid\eta]\ge e^{-2C_J|S|}G_D(u,x)$.

To compare $G_D(u,x)$ with $G_\Lambda(u,x)$ expand each as the ratio of the two-source and even subgraph sums with weights $\prod_{e\ {\rm used}}\tanh K_e$. At each deleted site remove its incident edges. The number of removed occupied edges there is even since the site is neither $u$ nor $x$. Pair the affected neighbours and toggle fixed connecting paths modulo two in the surrounding unit sup shell. This shell is connected by nearest-neighbour edges. At most one root is deleted, so the unit cubes of **deleted** sites are disjoint by the imposed separation. The surviving root can lie on a shell. Even there the net parity change is zero, since a neighbour loses one edge and gains one path endpoint modulo two, and internal path visits change parity by zero.

At most $L=54(|S|-1)$ edges can change, since each such cube has 54 internal edges. Each image thus has at most $2^L$ preimages and weight at least $\lambda^L$ times that of any preimage, where $\lambda=\min_j\tanh(\beta_c J_j/2)>0$. The deleted two-source sum is at least $(\lambda/2)^L$ times the original one, and deletion can only decrease the even denominator. Passing to the limit proves the first inequality of (7). The second uses $G_{ux}\ge G_{uz}G_{zx}$ for every $z\in S$ by GKS and positivity along fixed paths.

For fixed $S$ the conditional means $f,h$ are bounded above by the reciprocal of the node probability. Equations (6)–(7) thus give conditional covariances of $F,H$ with $\epsilon_x$ of opposite signs and absolute values at least $c_S d_x$ for sufficiently small $d_x$. Such a fixed $x$ can be chosen uniformly by decay of the critical row, for example [Field counts (6)](../layer-comparison/field-counts.md). Its $d_x$ has a strictly positive lower bound by a fixed path at $\beta_c/2$. The decrement in (3) is the product of the absolute conditional covariances divided by $1-r^2$. The node probability is uniformly positive. This proves (5) inductively.

## 3. A lower bound for every decision tree of bounded depth

For $\beta_c/2\le\beta<\beta_c$ and every decision tree of depth at most $n$,
$$
 \boxed{\quad U_{\mathcal T}\ge \exp(-C_J(n+1)).\quad}          \tag{8}
$$
Only signs of the overlap are observed. The locations may depend on the parameters and on the previous observations.

First reveal the two roots as well, reducing the bound by (2) and increasing the depth by at most two. Follow the branch that answers plus on the half-space $v_i\le0$ and minus on $v_i\ge1$. Its probability is at least $\exp(-C_J(n+2))$ by single-site finite energy in both replicas. Let $D$ be the complement of the observed minus sites. In a finite free box $\Lambda$ containing the observations delete all bonds at the observed minus sites in both copies. As in (7), the change in conditional density costs at most $\exp(C_J(n+2))$ and the conditional spin correlations can only decrease at fixed overlap. In the deleted graph all effective observations are plus. Conditioning on them increases the mean of the increasing plus observable by FKG. The unconditioned mean of the deleted plus observable, still normalized by the infinite $s$, is exactly $\chi_{D\cap\Lambda}(a)/s$. Hence $f_\Lambda\ge\exp(-C_J(n+2))\,\chi_{D\cap\Lambda}(a)/s$ on this branch. The left side converges by the finite-mark argument of §1 and the row sum on the right increases to $\chi_D(a)$. This gives
$$
 f\ge \exp(-C_J(n+2))\,\chi_D(a)/s .
$$
The reflected statement holds for $h$ by deleting the observed plus sites instead. This uses no symmetry exchanging different axes.

To bound $\chi_D(a)$ choose the half-cube $\|v-a\|_\infty\le R$, $v_i\le0$. The Simon–Lieb cut at the missing vertices gives
$$
 s\le\chi_D(v)+s\sum_{\substack{u\in D,\ z\notin D\\u\sim z}} G_{vu}.
$$
Indeed [Currents (2)](../fixed-ratios/current.md) works for any inner set. Intersect with a large cube first and send the cube to infinity using summability. There are at most $6(n+2)$ boundary edges. For each $u$, summing $G_{vu}$ over this half-cube costs at most $C_J R^2$ by the weak cubic count [Field counts (6)–(7)](../layer-comparison/field-counts.md), or by summing the decreasing rearrangement $C_J j^{-1/3}$. The mean boundary sum is at most $C'_J(n+2)/R$. Choose $R=\lceil 2C'_J(n+2)\rceil$ large enough that some $v$ has $\chi_D(v)\ge s/2$. A path of length at most $3R$ to $a$ lies entirely inside the half-cube. By GKS,
$$
 \chi_D(a)\ge G_D(a,v)\chi_D(v)\ge (\min_j\tanh(\beta_c J_j/2))^{3R}s/2 .
$$
The same argument holds on the other side. Retaining this single leaf proves (8).

For the thermal consequence take measurable choices of trees at level $s$, with depth $o(\log s)$ as $s\to\infty$. Write $\widetilde A_J(s)$ for their axis mixture. Then $1\le 1/\widetilde A_J(s)\le s^{o(1)}$ by (2) and (8). Substitute $\widetilde A_J$ into the last integral of [Thermal scales (1)](../critical-comparison/thermal-scales.md) to define $\widetilde W_{J,p}$, $p\ge2$. For every $0<\delta<1$ one has
$$
 c_{J,p} M^{-1}\le \widetilde W_{J,p}(M)
 \le C_{J,p,\delta} M^{-1+\delta}.                              \tag{9}
$$
The lower bound retains $[M,2M]$. For the upper bound use $1/\widetilde A\le C_\delta s^\delta$ and scale $s$ by $M$. On bounded level intervals $\widetilde A\ge A$ suffices. Thus the corresponding means always have zero signed logarithmic drift between any two shapes by [Law (1)–(2)](../critical-comparison/law.md). If the true logarithmic power of $W$ is strictly less than one, these observations miss it. The restriction is on this specific upper bound and does not apply to other uses of local data.

### A weighted bound for separated observations

Let $D$ be any finite set of extra marks, at pairwise sup distances at least two and at sup distance at least two from both roots. For $\beta_c/2\le\beta<\beta_c$,
$$
 \boxed{\quad
 \frac{U_{\{a,b\}\cup D}}{U_{\{a,b\}}}
 \ \ge\ \exp\!\left[-C_J\sum_{x\in D}(G_{ax}+G_{bx})\right].
 \quad}                                                        \tag{9a}
$$
The constant is independent of the number and placement of the marks. In particular (9) also holds when the extra marks are predetermined at each level and their total weight is $o(\log s)$ for each axis. Here $U_{\{a,b\}}$ is bounded below near criticality by finite energy. This is a restriction on the total weight alone. For instance the total weight can tend to zero on arbitrarily large finite sets taken far enough away, since the critical row tends to zero at infinity.

Condition on the root event $E=\{\epsilon_a=+,\epsilon_b=-\}$ and write $\mathbb E_E$ for expectation under this condition. On the extra signs define the densities
$$
 f_D=\frac{\mathbb E_E[F\mid\epsilon_D]}{\mathbb E_E F},
 \qquad h_D=\frac{\mathbb E_E[H\mid\epsilon_D]}{\mathbb E_E H}.
$$
Both are positive and have mean one. The left side of (9a) is $\mathbb E_E[f_D h_D]$. Write $\Delta_x$ for the change on turning the sign at $x$ from minus to plus, keeping the other marks fixed. We claim
$$
 0\le\Delta_x\log f_D\le C_J,\qquad
 -C_J\le\Delta_x\log h_D\le0.                                   \tag{9b}
$$
The signs follow by conditional FKG at the node with the other extra marks and the roots fixed.

To bound the changes work in a finite free box containing the marks and their unit sup cubes. Fix the other observed signs. Map each configuration with $\epsilon_x=+$ to one with $\epsilon_x=-$ and all 26 sites of the surrounding unit sup shell plus. No other observations change. Each image has at most $2^{26}$ preimages. Overlap configurations differing only in this cube have probability ratios bounded by a constant depending only on $J$. Indeed realize the change by flipping the corresponding spins of $\tau$ and compare log weights on the bounded number of incident edges. The normalizers of the two conditional laws given the observed signs with $x$ plus and minus are also comparable, by flipping just $\tau_x$.

At fixed initial overlap, first making the shell plus can only increase the susceptibility of $a$ by GKS on its plus subgraph. Removing $x$ from this enlarged plus graph then preserves at least a fixed fraction of every pair correlation from $a$ to $y\ne x$ in it. Use the single-site detour of (7) with doubled couplings, since the entire shell now belongs to the plus graph. This also covers $y$ on the shell. The pair $y=a$ is identically one. The lost $y=x$ term is at most one, absorbed by the diagonal term. Thus the original $F$ is bounded by a fixed multiple of its value at the image. Summing over preimages, using the probability and normalizer bounds, gives the upper bound for $\Delta_x\log f_D$. For $H$ start with $x$ minus and force its shell minus while setting $x$ plus. Pass to the infinite volume at fixed $D$ as in §1. This proves (9b).

Let $N_D$ count plus signs in $D$. By (9b), $\log f_D-C_J N_D$ is decreasing and $\log h_D+C_J N_D$ is increasing. FKG under $E$ gives
$$
\begin{aligned}
 -\mathbb E_E\log f_D
 &\le \mathbb E_E[(f_D-1)\log f_D]
 \le C_J\mathbb E_E[(f_D-1)N_D],\\
 -\mathbb E_E\log h_D
 &\le \mathbb E_E[(h_D-1)\log h_D]
 \le C_J\mathbb E_E[(1-h_D)N_D].
\end{aligned}
$$
The first inequalities use nonnegativity of the mean of $f_D\log f_D$ and $h_D\log h_D$ by convexity. At each $x\in D$, denote the quantities in (4) by $p_x,w_x,q_x$. The difference of the two weighted means of the plus indicator is
$$
 \frac{p_x-w_x}{2}
 =\frac{(G_{ax}+G_{bx})(1-q_x)}{2(1-g)}
 \le\frac{G_{ax}+G_{bx}}2 ,
$$
since $q_x\ge g$ by GKS, pairing $\sigma_a\sigma_b$ with $\sigma_x\sigma_y$ and summing over $y$. Add the two inequalities and use $\log\mathbb E_E[f_D h_D]\ge\mathbb E_E\log(f_D h_D)$ to obtain (9a).

## 4. Accuracy when all signs in two boxes are observed

For $0<\beta<\beta_c$ let $\xi_i$ be the axial exponential lengths. Let the observed set $S$ contain the two translates, about the two roots, of $(\prod_{i=1}^3[-R_i,R_i])\cap\mathbb Z^3$ for positive integer radii $R_i$. Put
$$
 t=\min_i R_i/\xi_i,\qquad V=\prod_i(1+\xi_i),\qquad
 B=2\sum_i\prod_{j\ne i}(2R_j+1).
$$
Here $B$ counts boundary edges in one box. Then
$$
 0\le U_S-A_{ab}
 \le C B^2 V^2 (1+t)^6 e^{-t}/s^2 .                            \tag{10}
$$

For each root $u$ use its own box with free boundaries in the doubled graph to define the local observable $F_R$ or $H_R$. These are measurable with respect to the revealed signs and bounded above by the full observables. In a finite free exhaustion $\mathbb E G^\epsilon_{vy}=G_{\Lambda}(v,y)\le G_{vy}$ and $0\le G^\epsilon_{vy}\le1$. The axial bound of [Levels §5](../levels.md) gives
$$
 G_{uy}\le \exp(-d(u,y)),\qquad d(u,y)=\max_i |u_i-y_i|/\xi_i .
$$
Indeed coordinate reflection monotonicity bounds a pair by the axial pair for each coordinate and subadditivity gives the exponential bound on that axis. Since the number of $y$ with $d(u,y)\le r$ is at most $CV(1+r)^3$,
$$
 \|F\|_2,\|H\|_2\le(2/s)\sum_y G_{uy}^{1/2}\le C V/s
$$
using the respective roots.

Apply the Simon–Lieb cut in the doubled graph and bound all $\tanh$ factors by one. The excess susceptibility is at most the sum, over outgoing edges $v,w$ and sinks $y$, of $G^\epsilon_{uv}G^\epsilon_{wy}$. The squared $L^2$ norm of each product is bounded by $\min(G_{uv},G_{wy})$ since each factor is in $[0,1]$. The outgoing edge has $d(u,v)\ge t$. Thus
$$
 \sum_y\|G^\epsilon_{uv}G^\epsilon_{wy}\|_2
 \le\sum_y e^{-\max(t,d(w,y))/2}
 \le C V(1+t)^3 e^{-t/2}.
$$
For the last inequality count the sites up to $t$ and then in successive unit shells. Summing the $B$ edges gives
$$
 \|F-F_R\|_2,\|H-H_R\|_2
 \le C B V(1+t)^3 e^{-t/2}/s .
$$
These bounds are uniform in the exhausting free volume. At fixed $R$ the local observables depend on finitely many spins, so their moments converge. Under the limiting overlap law the local observables increase with the radii, and the same difference bound passes first to pairs of nested boxes by domination by the full finite observable, then to their increasing limit. This gives the $L^2$ approximation and justifies (1) and the finite-mark limits in §1.

For the orthogonal projection $P$ onto functions of $\epsilon_S$,
$$
 U_S-A_{ab}=-\langle (I-P)F,(I-P)H\rangle_{L^2(\mu)}
 \le \|F-F_R\|_2\,\|H-H_R\|_2.
$$
This proves (10), with the error of each root contributing a factor.

By [Plane growth (G1)](../layer-comparison/growth.md), $\xi_i\le C_J s^{93/98}$ and $\xi_i\xi_j^{5/49}\le C_J s$ for distinct axes near criticality. Multiplying the latter estimates over cyclic pairs gives $V\le C_J s^{49/18}$ since all three lengths diverge. Also $A_J(s)\ge c_J s^{-1/2}$ by [Thermal §2](../fixed-ratios/thermal.md). Let $\widetilde A_J$ be the axis mixture of the bounds from these observations. Two choices at large $s$ illustrate (10).

* Without length inputs, cubes of radius $\lceil s^{93/98}\log^2 s\rceil$ give $t\ge c_J\log^2 s$ and $0\le\widetilde A_J/A_J-1\le C_{J,N}s^{-N}$ for every $N>0$.
* Given the lengths, take $R_i=\lceil(p+12)\xi_i\log s\rceil$ for the fixed smoothing power $p\ge2$. There are at most $C_p V\log^3 s$ observed signs, hence $O_{J,p}(s^{49/18}\log^3 s)$. Here $B\le C_p V\log^2 s$ and $(p+12)\log s\le t\le(p+12)\log s+1$. Dividing (10) for the mixture by $A_J$ gives relative error at most $C_{J,p} s^{4(49/18)-3/2-(p+12)}\log^{10}s=O_{J,p}(s^{-p-2})$.

The observations are signs in the infinite-volume law. Conditional means at these signs still involve correlations outside the boxes. With either choice $0\le W-\widetilde W\le C_{J,p}M^{-p}$ by direct integration in [Thermal scales (1)](../critical-comparison/thermal-scales.md), using $A_J^{-1}\le C_J\sqrt s$ at large levels and (2) elsewhere. The same holds for the unnormalized integral defining the mean of $M^p/(M^p+s^p)$. As both normalizations are bounded below by $c_{J,p}/M$, the mean error is $O_{J,p}(M^{1-p})$, integrable in $dM/M$. This transfers the true signed average up to $O(1/U)$ over $2\le M\le2e^U$. The estimate does not compare the two large-set means to each other.
