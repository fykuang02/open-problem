# A two-replica overlap and the effective scale of a convolution

Use the [spatial assumptions (3)](README.md) throughout. Take a finite subgraph of the cubic lattice with nearest-neighbour couplings in $[0,\beta_c]$ and arbitrary site fields, including fixed spins by a limit. Denote its connected covariance by $C$. Fix $|a-b|=R\ge1$ and let $S$ be a set of sites contained in any cube of radius $AR$. Put
$$
 g_R=g(R),\quad X_R=R^3g_R,\quad
 w_R(s)=\frac{g(\max(1,\lfloor R/s^{1/3}\rfloor))}{g_R}
 \quad(s\ge1).
$$

**Theorem.** For $C(a,b)>0$ let $D=1+\log(G(a-b)/C(a,b))$. Then
$$
 \boxed{\displaystyle\sum_{z\in S}C(a,z)C(b,z)
       \le K_A C(a,b) X_R w_R(D)
       \le K'_A C(a,b) X_R \min(D^{p_+/3},1/g_R).}                 \tag{O1}
$$
If $C(a,b)=0$ the sum is zero. Replacing $R$ in $X,w$ and the size constraint by a comparable length only affects the constants. The exponent $p_+/3$ is strictly below $1/2$. The last section gives lower examples for the class allowing edge deletion.

## 1. Positivity, sign and first moment

Draw independent copies $\sigma,\tau$ in this same system. Set $m_z=\langle\sigma_z\rangle$ and
$$
 W=(\sigma-\tau)/2,\quad U=(\sigma+\tau)/2,\quad
 H=\sum_{z\in S}(\sigma_z-m_z)(\tau_z-m_z),\qquad
 \mathcal P(f)=2\,\mathbb E[W_aW_b f(H)] .
$$

This functional is a positive measure on the line. Indeed, conditional on $U$, the spins $W$ on the disagreement set $\{U=0\}$ have the zero-field Ising law there with doubled couplings, and $W$ vanishes elsewhere. This follows by adding the two Hamiltonians. In particular $\mathbb E[W_aW_b\mid U]\ge0$ by Griffiths. Each summand in $H$ equals $1-2\mathbf 1_{\{U_z=0\}}-2m_zU_z+m_z^2$.

Write $M_I=\langle\prod_{i\in I}(\sigma_{x_i}-m_{x_i})\rangle$ for a list of marked slots, allowing repetitions of positions and $M_\varnothing=1$. Expanding both differences at the endpoints using centered spins gives
$$
 \mathcal P(H^k)=\sum_{Z\in S^k}(M_{abZ}M_Z-M_{aZ}M_{bZ}).
                                                                    \tag{O2}
$$
In particular $\mathcal P(1)=C(a,b)$ and $-\mathcal P(H)=\sum_z C(a,z)C(b,z)$. This proves the zero case.

## 2. A bound on the centered moments

For either product in (O2) use one common list of $n=k+2$ slots, including the two fixed endpoints. Let $d_i$ be the nearest distance from slot $i$ to any other slot in the common list, with lower cutoff one. Assume $k\ge2$. The absolute value of each product is at most
$$
 K^n g_R^{k+1}\prod_{i=1}^n\frac{g(\min(d_i,R))}{g_R},             \tag{O3}
$$
where constants throughout may change between uses.

Indeed, in each factor take disjoint nonadjacent cubes of radii $\lfloor d_i/4\rfloor$ about its slots with $d_i\ge4$. Condition off their interiors (keeping all sites in the closed lattice cubes unconditioned). The conditional expectation of each centered mark there has absolute value at most $K\sqrt{g(\min(d_i,R))}$. To see this, change all spins just outside the cube from minus to plus. This brackets the conditional and unconditional means by monotonicity. The difference is bounded by that at zero background field by the [Ding–Song–Sun field comparison](https://arxiv.org/pdf/2107.09243), then by twice the full plus-boundary mean by Griffiths and spin flip. Apply (3). Sites missing from the graph can be added with zero incident couplings. For small $d_i$ the trivial bound two suffices. Conditional independence now gives a square root per occurrence. Each free slot occurs twice, each endpoint once. Enlarge the endpoint ratios to full powers, which costs a constant by (3). This proves (O3).

## 3. Summing at a mesoscopic scale

We prove
$$
 \sum_{Z\in S^k}\prod_{i=1}^n \frac{g(\min(d_i,R))}{g_R}
 \le (K_A R^3)^k w_R(n)^k.                                      \tag{O4}
$$
Let $L=R/n^{1/3}$. If $L<1$, bound each numerator by one and absorb the extra $w_R(n)^2\le K n^{2p_+/3}$ in the exponential constant. Otherwise pay $K w_R(n)$ per slot. By (3) this covers all slots with nearest actual distance $>L$. For each remaining slot draw an arrow to a nearest other slot, breaking ties deterministically. It suffices to pay additionally the kernel
$$
 F(u)=\mathbf1_{\{|u|\le L\}}\left(\frac{L}{1\vee |u|}\right)^{p_+}
$$
on each arrow at its displacement, including zero.

The undirected multigraph has at most one cycle per component since outdegrees are at most one. If $a,b$ are connected, remove one edge of length at least $R/(n-1)$ from a simple connecting path. Repeat if necessary. At most two removals suffice since removing a non-bridge leaves a tree. The omitted factors cost at most $n^{2p_+}$. We sum over all possible **remaining** directed graphs, dropping the nearest-neighbour tests. There is no multiplicity for deleted edges since each placement was assigned one remaining graph.

For a component choose a root at its fixed endpoint if present and arbitrarily otherwise. Remove a nonroot leaf whenever possible. If none is available and more than one vertex remains, the component is a cycle, possibly with a path from the cycle to the root. Remove a nonroot cycle vertex of degree two. This keeps the remainder connected, also for a two-edge cycle. Each removal costs at most $K L^3$ on summation over the position of the removed slot, by Cauchy–Schwarz and
$$
 \sum_{u\in\mathbb Z^3}(F(u)+F(u)^2)\le K L^3
$$
since $2p_+<3$. A free root costs at most $K_A R^3$. Thus for $m$ components the cost is at most $(K_A R^3)^k n^{-(n-m)}$.

For ordered component sizes $v_1+\cdots+v_m=n$ with every $v_i\ge1$, there are at most
$$
 \frac{n!}{\prod_i v_i!}\prod_i v_i^{v_i}
$$
ordered choices of labeled components with arrows. Each vertex has the option of no outgoing arrow or a target different from itself. Sum over at most $2^{n-1}$ ordered compositions, then divide by $m!$ since components have distinct labels. This yields at most $(2e)^n n!/m!$ graphs. The factorial ratio is at most $n^{n-m}$, canceling the preceding saving. All remaining polynomial factors, including $w_R(n)^2$, fit in $K_A^k$. This proves (O4).

## 4. From moments to the convolution

For each even $k\ge2$, (O2)–(O4), comparability at bounded scale ratios, and $n=k+2$ give
$$
 \mathcal P(|H|^k)\le G(a-b)\big(K_A X_R w_R(k)\big)^k .
                                                                    \tag{O5}
$$
Hölder on the positive measure gives
$$
 \frac{|\mathcal P(H)|}{C(a,b)}
 \le K_A X_R w_R(k)\left(\frac{G(a-b)}{C(a,b)}\right)^{1/k}.
$$
Take the smallest even $k\ge D$ with $k\ge2$. Then $D\le k\le3D$. This proves (O1). The same argument before optimization also gives
$$
 \mathcal P\{|H|>uX_R\}\le K_A G(a-b)\exp(-c_A u^{3/p_+})\quad (u\ge0).
$$
Indeed for large $u$ take an even order comparable to $(u/(2K'_A))^{3/p_+}$ rounded down in Markov's inequality. This is a statement for the unnormalized endpoint measure.

## 5. The volume cutoff cannot be removed

Take $R$ odd, $S=[0,R]^3\cap\mathbb Z^3$. Retain just a nearest-neighbour Hamiltonian path from $(0,0,0)$ to $(0,0,R)$, at coupling $\beta_c$ and zero field. In each horizontal layer trace successive rows in alternating directions, starting at the origin of the layer. Reverse the entire layer path on odd layers. Take $a,b$ to be the initial and final points. Their distance is $R$.

Edge products are independent with mean $t=\tanh\beta_c\in(0,1)$. Thus $C(a,b)=t^{|S|-1}$ and every summand equals $C(a,b)$. Consequently $D\asymp R^3$ and the left side divided by $C(a,b)X_R$ equals $(1+1/R)^3/g_R$. In this class no uniform bound by $K D^\delta$ for that normalized quantity is possible for $\delta<p_-/3$. If $g_R=R^{-p+o(1)}$, no $\delta<p/3$ is possible. The bounds in (3) alone do not identify an exact asymptotic power.

## 6. The same obstruction using only fixed spins

In fact no bond modification is necessary if arbitrary internal pins are permitted. Dilate the path vertices by a factor four and join consecutive vertices by the four unit steps on the corresponding grid segment. Write $P$ for this subdivided path. Use the full cube $[-1,4R+1]^3$ with free boundary, all couplings $\beta_c$, and fix all spins off $P$. Its endpoints are at distance $4R$. The unfixed graph is exactly a path. Nonincident grid segments are at least four apart and incident segments introduce no extra nearest-neighbour edges. Take **all pins plus**. For every $z\in P$ the binary Markov identity gives
$$
 C(a,z)C(z,b)=C(a,b)\operatorname{Var}(\sigma_z)
 \ge C(a,b)\operatorname{sech}^2(6\beta_c),
$$
by conditioning on the other spins. To see $D\asymp R^3$, expose the spins from $a$ to $b$ in path order. Each next spin has conditional mean $\tanh(h+\beta_c \sigma_{\rm prev})$, where $|h|\le5\beta_c$. Indeed a message from the unobserved suffix has magnitude at most $\beta_c$ by the pointwise likelihood ratio across a single edge. The slope in the previous binary spin lies in $[\beta_c\operatorname{sech}^2(6\beta_c),\tanh\beta_c]$. Multiplying these slopes over $4((R+1)^3-1)$ edges and multiplying by the variance at the first site gives the covariance.

Hence the same obstruction holds using only positive internal pins. Even a common finite positive field off the path and zero on it suffices to refute a bound **uniform** in that field, by taking the limit separately in each finite system. This example has no bearing on exterior pinning alone.
