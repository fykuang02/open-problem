# Local dependence gives a second moment and a Gaussian tail

Use [the random-field setting](disorder.md), including the spatial hypotheses of the main note. This appendix strengthens (13) there to $p=2$ and replaces $t^q$ in the crossover tail (2) by a quadratic exponent. We use the uniform local event (19), the path bound (12), and deterministic joining (14). The original logarithm of order eight suffices.

Write $R=|x-y|\ge1$ in maximum norm, $d_l=\epsilon^2 X_l$, and
$$
 D^*(x,y)=\max_\tau\log\frac{G(x-y)}{C_{\tau,h}(x,y)}
$$
on $V=Q_{2n}$ with $x,y\in Q_n$. Include free boundary among the allowed choices. Fields are independent and symmetric, with possibly distinct laws. If $\mathbb E h_z^2\le\epsilon^2$, then
$$
 \|D^*(x,y)\|_2\le C(1+R/s)
 \qquad(1\le s\le R,\ d_s\le1).                              \tag{20}
$$
Under the subgaussian assumption of the random-field note, for the same scales and $t>0$,
$$
 \mathbb P\{D^*(x,y)> C(1+R/s)+t\}
 \le 2\exp\!\left(-\frac{c\,t^2}{(1+R/s)d_s}\right).            \tag{21}
$$
For every fixed $0<\Lambda<\infty$ one also has
$$
 \|D^*(x,y)\|_2\le C_\Lambda
 \quad(d_R\le\Lambda),\qquad
 \mathbb P\{D^*(x,y)> C_\Lambda+t\}
 \le 2\exp(-c_\Lambda t^2/d_R)\quad(d_R\le\Lambda),            \tag{22}
$$
where the probability bound requires the subgaussian assumption. At zero noise the probability bounds are interpreted as zero for $t>0$. The maximum over exteriors remains **inside** the expectations and probabilities. The estimates are for a specified pair.

## 1. Local variables

Choose a fixed integer $A\ge 2$ sufficiently large for [the uniform local event, §5](disorder.md). For an ordered pair $a,b$ with $l=|a-b|\ge1$ and $Q_{2Al}(a)\subset V$, define $D_{\rm loc}(a,b)$ as $D^*$ but on this smaller cube, maximizing over fixed boundary spin assignments and free boundary **for this cube**. It depends only on the fields inside the cube.

* A pair deficit in any larger system with this cube strictly in its interior is at most $D_{\rm loc}(a,b)$. Condition on the exterior spins. The conditional covariance is at least the minimum over fixed boundary conditions. The two conditional means are increasing functions of the conditioned spins, so total covariance and FKG give the same lower bound after unconditioning. This holds for each fixed boundary of the larger system, including free boundary.
* For large $l$ the proof of (19) applies to the smaller cube. The event there gives the pair lower bound for every exterior assignment and free boundary, by (18) and joining. Thus, for sufficiently large $A_0$ and $H(a,b)=(D_{\rm loc}(a,b)-A_0)_+$,
$$
 \mathbb P\{H(a,b)>0\}\le C d_l,\qquad
 \mathbb P\{H(a,b)>0\}\le C e^{-c/d_l}                         \tag{23}
$$
in the second-moment and subgaussian cases respectively. We only need (23) at $d_l\le1$. Increasing $A_0$ does not increase the constants.

For a random variable $W$ write $\mathcal N(W)=\sup_{p\ge2}\|W\|_p/\sqrt p$. This is a norm on the space where it is finite. It gives a tail $\mathbb P(|W|>t)\le 2e^{-c t^2/\mathcal N(W)^2}$ by Markov with $p$ proportional to $t^2/\mathcal N(W)^2$ when that ratio is large. Conversely such a tail gives the norm bound up to a constant by integration. The subgaussian field hypothesis gives $\mathcal N(h_z)\le C\epsilon$. For an event $E$ of probability at most $C e^{-c/d}$ with $0<d\le1$, we have $\mathcal N({\bf1}_E)\le C'\sqrt d$ by bounding $e^{-c/(pd)}/\sqrt p$.

For independent $W_i$ we use
$$
 \mathcal N\Big(\sum_i(W_i-\mathbb E W_i)\Big)
 \le C\left(\sum_i \mathcal N(W_i)^2\right)^{1/2}.               \tag{24}
$$
For an independent copy $W'$ the centered moment-generating function is bounded by $\mathbb E\cosh(t(W-W'))$. The term of order $2j$ is at most $(8t^2\mathcal N(W)^2)^j/j!$ since $(2j)!\ge j!\,j^j$. Multiply the resulting exponential bounds, optimize, and integrate the Gaussian tail. If the variables split into at most $B$ groups with independence within groups, triangle and Cauchy–Schwarz give (24) with constant $C\sqrt B$. The analogous centered $L^2$ inequality follows by adding variances within groups.

## 2. A deterministic subdivision estimate

Let $m$ be dyadic, $m\ge128A$ and $w=l/m\ge64$. Subdivide the segment from $a$ to $b$ into $m$ equal pieces. Use singleton endpoint patches and, at each interior node, all lattice points at maximum-norm distance at most $w/16$ from that real node. Each interior patch contains at least $cw^3$ sites. Denote by $\mathbb E_P$ averaging over one independently and uniformly chosen site $p_i$ in each patch, with $p_0=a,p_m=b$. This is deterministic averaging independent of the fields.

For sites in patches $i,j$ the distance is in $[(|j-i|-1/8)w,(|j-i|+1/8)w]$ if $i\ne j$. At index distance $2^j$, $j\ge1$, all sites of the middle patch are admissible intermediates in (14) with a fixed distance comparison and $\nu\ge c2^{-3j}$. Fix one ambient system containing these patches. For the deficits $D$ in that system,
$$
 D(a,b)\le C m + C'\,\mathbb E_P\sum_{i=1}^m D(p_{i-1},p_i), \tag{25}
$$
with constants independent of $m,w,l$. Indeed at stage $j$ let $\eta_j=(j+1)^{-2}$. In (14) absorb the logarithm into $\eta_j D/(1+\eta_j)$ and a constant $C(1+|\log\eta_j|)$ by maximizing the difference on $[0,\infty)$. This gives additive cost at most $C(j+1)$ and multiplier $1+\eta_j$ on the average of the two child deficits. The product of all multipliers is at most $\exp(\sum_j\eta_j)<\infty$. There are $m/2^j$ nodes at stage $j$ and $\sum_{j\ge1}(j+1)2^{-j}<\infty$. Independent choices of the middle patches implement the successive averages, proving (25).

Whenever the consecutive pairs' local cubes fit strictly inside the ambient system, their $D$ in (25) are bounded by $D_{\rm loc}$ by §1. We can then maximize the left side over the ambient boundaries. In particular this works in the parent cube $Q_{2Al}(a)$ since the consecutive distances $l_i$ lie in $[w/2,2w]$ and
$$
 |p_{i-1}-a|+2A l_i\le l+w/16+4Aw<2Al .
$$
For fixed patch choices, two child cubes with index difference greater than $10A$ are disjoint. Their centers differ by at least $(|i-j|-1/8)w$ and the sum of their radii is at most $8Aw$. Consequently the child variables $H_i=H(p_{i-1},p_i)$ can be divided into $10A+1$ groups by residues, with independence **within** each group. No independence between the parent and children, or between different groups, is used.

## 3. A contraction at bounded noise

We prove with a constant $K$ independent of $l$ that
$$
 \mathcal M(H(a,b))\le K\sqrt{d_l}\qquad (d_l\le1),             \tag{26}
$$
where $\mathcal M=\|\cdot\|_2$ under just the second-moment hypothesis and $\mathcal M=\mathcal N$ in the subgaussian case. Let $q=3-p_+>1$ as in [the scale inequality (1)](disorder.md). Choose a sufficiently large **fixed** dyadic $m$ as specified below, then $l_0\ge64m$ sufficiently large for (23). For $l<l_0$, (12) on a shortest path inside the local cube bounds $D_{\rm loc}$ by $C(l+1)+C\sum_{z\in\mathrm{path}}|h_z|$. The path has at most $3l+1$ sites. Choose $A_0$ so large that at these finitely many distances
$$
 H(a,b)\le C\sum_{z\in\mathrm{path}}|h_z|,\qquad
 H(a,b)>0\ \Longrightarrow\,
 \sum_{z\in\mathrm{path}}|h_z|>(3l+1)/\sqrt{X_l}.
$$
The triangle inequality bounds the norm of this sum by $C'(3l+1)\epsilon$. This gives (26) for $l<l_0$ with a constant depending on $l_0$ since each $X_l>0$. The chosen threshold and Markov or the subgaussian tail also give (23) at these short distances with constants **independent of $m$**.

Now suppose $l\ge l_0$ and (26) holds at smaller distances. For each fixed patch choice, $l_i\le 2l/m$ and $d_{l_i}\le C m^{-q} d_l\le1$ by the two-scale inequality, taking $m$ large. By (23), Cauchy–Schwarz and the induction hypothesis,
$$
 \mathbb E H_i\le C K d_{l_i}.
$$
Use (24) or its $L^2$ analogue with the fixed number of groups of §2. For this patch choice,
$$
 \mathcal M\left(\sum_i H_i\right)
 \le C_A K\left(m^{(1-q)/2}\sqrt{d_l}+m^{1-q}d_l\right).
$$
By (25),
$$
 H(a,b)\le C_{m,A_0}{\bf1}_{H(a,b)>0}
             + C'\,\mathbb E_P\sum_i H_i.
$$
The first term has norm at most $C_{m,A_0}'\sqrt{d_l}$ by (23). Apply the triangle inequality to the finite patch average. The coefficient of $K\sqrt{d_l}$ in the second term is at most $C''_A(m^{(1-q)/2}+m^{1-q})$, independently of $l_0,A_0$. Choose $m$ sufficiently large to make this coefficient at most $1/2$. Then choose $K$ to cover the base distances and twice the first-term constant. This closes the induction.

## 4. Pairs throughout the inner cube

For (20)–(21) choose $B\ge128A$ sufficiently large and $m$ the least dyadic integer at least $BR/s$. If $s\ge256B$, then $R/m\ge64$. The patches lie within distance $R/(16m)$ of $Q_n$ and the child cube radii are at most $4AR/m$. Because $R\le2n$ they fit strictly inside $V$. Every child satisfies $d_{l_i}\le C(2/B)^q d_s\le1$. Use (25), bound each child by $A_0+H_i$ and maximize the left over exteriors. By (26) the sum of the means of the $H_i$ is at most $C m$. Its centered fluctuation, for each patch choice, has norm $\mathcal M$ bounded by $C_A\sqrt{m d_s}$ by the independent groups. Averaging over the patches preserves this bound by the triangle inequality. Thus $D^*$ is bounded above by a constant times $m$ plus a variable of norm at most $C_A\sqrt{m d_s}$. This proves both conclusions since $m\asymp R/s$.

If $s<256B$, apply (12) in $V$ on a fixed shortest path. Its deterministic cost plus the mean field cost is at most $C(R+1)(1+\epsilon)\le C_B(1+R/s)$ since $d_s\le1$ and $X_s$ has a positive lower bound. The centered path sum has norm at most $C\epsilon\sqrt{R}$ by independence, which is at most $C\sqrt{(R/s)d_s}$ because $X_s\ge c s^q$ by (1) of the random-field note. This finishes (20)–(21).

For (22) repeat the same argument with $s=R$ and a fixed $B=B(\Lambda)\ge128A$ sufficiently large to ensure $C(2/B)^q\Lambda\le1$. At small $R$ use the same path argument with $\epsilon\le C\sqrt\Lambda$. When all fields vanish, the deterministic pointwise lower bound of the main note suffices.

The order two in (20) is sharp under the stated assumptions on the field laws. For example take all fields zero except at $x$, where the symmetric law has finite second moment and infinite $p$-th moment for some $p>2$. Multiply by an arbitrarily small positive constant if necessary. For any exterior the one-site conditional mean at $x$ gives $\operatorname{Var}(\sigma_x)\le4\exp(12\beta_c-2|h_x|)$, since even after averaging the probability that the spin opposes the sign of $h_x$ is at most $\exp(12\beta_c-2|h_x|)$. Hence $C_h(x,y)\le2\exp(6\beta_c-|h_x|)$ by Cauchy–Schwarz. At any fixed pair the deficit has infinite $p$-th moment. The same example with a Gaussian endpoint field prevents any universal tail exponent strictly greater than two in (22).
