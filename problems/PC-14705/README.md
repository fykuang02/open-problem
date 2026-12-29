# A charge-averaged integrable bound for the original planar Yukawa coefficients

Feng-Yuan Kuang, Huazhong University of Science and Technology

Partial result for [PC-14705](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14705). Put $\gamma=\beta/(4\pi)$ and denote the Euclid's-hat lower scale cutoff by $\epsilon$. Use mass one, equal charge weights, and the full range of upper scales, as in the problem. Let $U_\epsilon(x)$ be the connected Boltzmann function **after averaging over all charge signs**, with $x_1=0$. The order of summation and absolute values matters here.

**Theorem.** Fix $n\ge2$, $0<\gamma<2$ with $2(n-1)>\gamma n$. There is a common integrable envelope for $|U_\epsilon|$, $0\le\epsilon\le1$, on $(\mathbb R^2)^{n-1}$. Writing $r_*=\min_{i\ne j}|x_i-x_j|$, the envelope remains integrable with weight $r_*^{-\eta}$ for
$$
 0<\eta<\min\{2-\gamma,\ 2(n-1)-\gamma n\}. \tag{1}
$$
In particular the original $b_n(\beta,\epsilon)$ converge, with error $O_{n,\beta,\eta}(\epsilon^\eta)$. This covers **every** $n>k$ in the requested window because $\gamma<2k/(k+1)$. The constants depend on the order. The comparison $n|\lim b_n|\le C_n(\infty)$ of the question remains open here.

## 1. Kernel and geometry

Write $v_\epsilon(r)=\int_\epsilon^\infty g(s)h(r/s)\,ds$ and $v_0(r)=K_0(r)/(2\pi)$. I use the positive mixture in [Kroschinsky and Marchetti, (1.4)–(1.6)](https://arxiv.org/pdf/1901.00819). The normalized disk-overlap function $h$ is zero on $[1,\infty)$ and has derivative $-4\sqrt{1-u^2}/\pi$ on $(0,1)$. The following estimates are uniform in the cutoff, with $\log^+ a=\max(\log a,0)$:
$$
 v_\epsilon(r)=\frac1{2\pi}\log^+\frac1{r\vee\epsilon}+O(1),
 \qquad |\nabla^j v_\epsilon(x)|\le C r^{-j} e^{-c r},\quad j=1,2,\quad r=|x|>0 . \tag{2}
$$
The second derivative estimate can be read in the weak sense away from the origin. Indeed the omitted and retained radial mixtures are both decreasing and convex. Their absolute first derivatives and positive second derivative measures are bounded by those of $v_0$. The Cartesian Hessian uses in addition the first radial derivative divided by $r$. To see the needed uncut bounds, use the usual integral $K_0(r)=\int_1^\infty e^{-ru}(u^2-1)^{-1/2}du$. Splitting at 2 bounds the differentiated tail by $C_j r^{-j}e^{-r}$ for $j\ge1$, and replacing $(u^2-1)^{-1/2}$ by $1/u$ there has bounded integrated error, giving the logarithm. For $r\ge\epsilon$ the cutoff changes nothing. For $0<r<\epsilon$ the variation of $v_\epsilon$ on $[0,\epsilon]$ is at most $C\epsilon\int_\epsilon^\infty g(s)\,ds/s\le C'\epsilon|v_0'(\epsilon/2)|=O(1)$ by the formula for $h'$. This proves (2).

For a distinct labeled configuration, join components one pair at a time by the shortest available intercomponent edge, with fixed tie breaking. Keep the resulting spanning tree and its binary merge hierarchy. Each internal node $S$ is a set of leaves, with children $L,R$ and joining length $r_S$. All distances between the two children lie in $[r_S,(n-1)r_S]$ by the construction and the tree path. Denote the root by $T$ and parent by $\widehat S$. For every proper internal node put $z_S=r_S/r_{\widehat S}\le1$.

## 2. Isolating the singular factors

For signs $\sigma_i=\pm1$ and a partition $\pi$ of the labels put
$$
 Q_C(B)=\sum_{i\in C\cap B}\sigma_i,\quad
 d_S=|S|-\sum_{B\in\pi}Q_S(B)^2,\quad
 \mu(\pi)=(-1)^{|\pi|-1}(|\pi|-1)! .
$$
With $E_\pi$ the sum of $\sigma_i\sigma_j v_\epsilon(|x_i-x_j|)$ over unordered pairs in the same block,
$$
 U_\epsilon=2^{-n}\sum_{\sigma,\pi}\mu(\pi)\exp(-\beta E_\pi),
 \qquad b_n=\frac1{n!}\int U_\epsilon\,dx_2\cdots dx_n .
$$
The partition formula follows by expanding the logarithm of the exponential generating series of Boltzmann weights, equivalently by inclusion-exclusion over connected components.

At a split $S=L\cup R$ subtract the constant
$u_S=(2\pi)^{-1}\log^+(1/(r_S\vee\epsilon))$ from each crossing potential. The resulting remainder is uniformly bounded by (2). The constant part of the exponential is exactly
$$
 \exp\left[\frac{\beta}2\sum_{S\ {\rm internal}}d_S(u_S-u_{\widehat S})\right],\qquad
 u_{\widehat T}=0, \tag{3}
$$
since $d_S-d_L-d_R=-2\sum_B Q_L(B)Q_R(B)$ and leaves have $d=0$. Group the signed sum by the exact set $\mathcal N$ of **proper internal nodes** with all $Q_S(B)=0$. For such nodes $d_S=|S|$. For the others $d_S\le |S|-1$. The root always has $d_T\le n$. Thus (3) is at most
$$
 (1\wedge r_T)^{-\gamma n}
 \prod_{S\ne T}z_S^{-\gamma (|S|-1+{\bf1}_{S\in\mathcal N})}. \tag{4}
$$
Products over nodes below refer only to internal nodes unless otherwise stated. To obtain (4), the cutoff truncates logarithmic increments to lie between zero and $\log(1/z_S)/(2\pi)$, and a negative $d_S$ gives a factor at most one.

## 3. A telescoping expansion using just two spatial derivatives

Fix a representative leaf $a_C$ for every subtree, including leaves. On the left of the split $S$, take the following evaluation functionals indexed by all subtrees $C\subseteq L$, including $L$ and singletons. Use evaluation at $x_{a_L}$ for $C=L$. For $C\subsetneq L$ use evaluation at $x_{a_C}$ minus evaluation at $x_{a_{\widehat C}}$. Use the corresponding rule on the right for $D\subseteq R$. Apply the two functionals to $v_\epsilon(|x-y|)-u_S$ and denote the resulting number by $K^S_{CD}$. Telescoping along each leaf's ancestor chain expresses the remainder of the energy at $S$ as
$$
 \sum_{C\subseteq L,D\subseteq R}
 K^S_{CD}\sum_{B\in\pi}Q_C(B)Q_D(B), \tag{5}
$$
where the indices in the sum are exactly those subtrees.

There are constants depending only on $n$ for which
$$
 |K^S_{CD}|\le C_n' e^{-c r_S}
 \prod_{C\subsetneq A\subsetneq S}z_A
 \prod_{D\subsetneq A\subsetneq S}z_A . \tag{6}
$$
Each product telescopes to $r_{\widehat C}/r_S$ or $r_{\widehat D}/r_S$, including the value one for an undifferenced endpoint. Each endpoint displacement is at most $(n-1)$ times its parent length. For displacements at most $r_S/4$ integrate first differences along the segment, or the mixed difference over the product of the two segments. Distances remain at least $r_S/2$, so (2) applies. For a larger displacement its ratio is bounded below by $1/[4(n-1)]$ and its difference can be bounded by two evaluations, still differencing the other endpoint if small. Undifferenced values satisfy (6) by the bounded remainder at $r_S\le1$ and exponential decay above one. This proves (6) even when several nested ratios are small. No high-order smoothness of the truncated hat is used.

## 4. Simultaneous cancellation at all neutral nodes

In a fixed group $\mathcal N$ insert a marker $t_A$ into each term of (5) for each $A\in\mathcal N$ strictly between its endpoint $C$ or $D$ and the split $S$, exactly as in (6). Also insert a marker $w$ on every term of (5) at $S=T$ when $r_T\ge1$. In that case $u_T=0$. Keep the constants (3) unchanged. The grouped expression is entire in these finitely many markers and recovers its original value when all equal one.

**Vanishing at $t_A=0$.** Keep all other markers arbitrary. Fix the signs and the two restrictions of the partition to $A$ and $A^c$. Because each inside block is neutral, all possible matchings of inside blocks to outside blocks preserve $\mathcal N$. Indeed subtrees are nested or disjoint, and at any ancestor each added inside block has charge zero. These matchings give exactly all partitions with the prescribed restrictions. The marked energy at zero depends only on those restrictions. Terms inside $A$ see only the inside partition. In higher splits an endpoint strictly inside $A$ carries $t_A$, the endpoint $A$ itself has zero charge, and a larger endpoint containing $A$ can ignore it block by block. The same independence holds for (3).

If the restrictions have $i,j>0$ blocks the sum of their coefficients is
$$
 \sum_m \binom{i}{m}\binom{j}{m}m!(-1)^{i+j-m-1}(i+j-m-1)!=0.
$$
After division by $i!j!$ this is the mixed coefficient of $x^iy^j$ in $\log(1+x+y+xy)$. Hence the entire group vanishes. When the root marker is used, setting $w=0$ also gives zero by matching the partitions on the root's two children. All proper subtrees lie on just one side and the root constant is zero, so no neutrality of the full configuration is needed.

**Evenness.** Reverse all signs in $A$. The group and (3) are preserved. Terms inside it are unchanged, while higher splits involving a strict descendant endpoint change sign. An endpoint containing $A$ sees no contribution from its neutral charge. This is exactly the substitution $t_A\mapsto-t_A$. Consequently each surviving monomial contains at least two powers of every $t_A$ and at least one power of $w$ when used. This conclusion is simultaneous because the identities hold with all other markers arbitrary.

Expand only the bounded remainders in the exponential. By (6) each occurrence of $t_A$ brings a factor $z_A$, and each root marker a factor $e^{-c r_T}$. After removing those factors per occurrence, the sum of absolute coefficients from the remainders is bounded by an exponential of a constant depending on $n,\beta$, since there are finitely many bounded terms. Apply this estimate only to the surviving monomials, using (4) before summing absolute values of their contributions. Each group thus has envelope
$$
 C_{n,\beta}''
 e^{-c r_T}(1\wedge r_T)^{-\gamma n}
 \prod_{S\ne T} z_S^{-\gamma(|S|-1)+(2-\gamma){\bf1}_{S\in\mathcal N}} . \tag{7}
$$
For $r_T<1$ the exponential is absorbed by changing the constant. Dropping the extra positive powers in (7) now gives one group-independent bound.

## 5. Integrability and cutoff rate

There are finitely many possible ordered trees. For a fixed one, use the planar edge vectors as coordinates anchored at leaf 1, a triangular linear change with absolute determinant one. After angular integration and enlarging the domain to retain only the parent inequalities, the measure is bounded by a constant times
$$
 r_T^{2(n-1)}\frac{dr_T}{r_T}
 \prod_{S\ne T} z_S^{2(|S|-1)}\frac{dz_S}{z_S}.
$$
Indeed logarithmic edge lengths change by a triangular matrix of determinant one and each subtree has $|S|-1$ internal edges. The minimum pair distance equals the smallest merge length. Its negative $\eta$ power is bounded by $r_T^{-\eta}\prod_{S\ne T}z_S^{-\eta}$. At the root the power left at zero is $2(n-1)-\gamma n-\eta$. At every proper node it is at least $(2-\gamma)(|S|-1)-\eta$. These are positive under (1), and the long-distance integral converges exponentially. Summing over trees gives the claimed envelope.

Off $\{r_*<\epsilon\}$ the potentials coincide exactly. On this set bound the difference by twice the envelope and use $1\le(\epsilon/r_*)^\eta$. This proves the rate and the asserted convergence without changing any coefficient.

## Scope and checks

The grouping controls the charge-averaged integrand. It gives neither a bound on the sum of absolute values before that average nor an order-uniform density majorant. [Meyer](https://arxiv.org/pdf/2607.20632) also treats multipole cancellations in a perturbative renormalization framework. The argument above works directly with the unmodified partition cumulant and the specified hat cutoff. [AIM 970](https://raw.githubusercontent.com/MColbrook/AIM/main/problems/970-uniform-sinegordon-mayer-bounds-below-the-collapse-threshold.md) poses a different uniform estimate on kernels with fixed charges.

Run `python -I -B check.py`. The [integer check](check.py) enumerates all six-sign assignments and all partitions for a hierarchy containing nested neutral subgroups. It checks sign reversal and zero-marker cancellation grouped by exact link coefficients. The [output](check_output.txt) is an auxiliary check of the algebra.
