# A cubic logarithm in the convolution estimate

This appendix uses the same hypotheses as [the convolution bound](joining.md), including [the spatial inputs (3)](README.md). It improves the power of the logarithm without extra assumptions. For $|a-b|=R\ge1$ and $S$ contained in a cube of radius $AR$,
$$
 \boxed{\quad
 \sum_{z\in S} C(a,z)C(b,z)
 \le C_A X_R C(a,b)
       \left(1+\log\frac{G(a-b)}{C(a,b)}\right)^3 .
 \quad}                                                           \tag{S1}
$$
Here $X_R=R^3g_R$, $g_R=g(R)$, and the right side is zero at $C(a,b)=0$. Replacing the endpoint separation by any distance comparable to $R$ only changes constants. The claim is uniform over arbitrary fields, allowed weakened bonds and finite volumes as in the main convolution bound.

The point is to sum each cumulant in a separate $L^2$ space. Even after any number of applications of the generator, every newly summed label occurs in exactly two different factors. This allows the separation by repeated Cauchy–Schwarz. Within a cumulant we then measure nearest distances separately in the blocks of the moment expansion.

## 1. A block estimate

For a free label use the measure $\mu=R^{-3}\sum_{x\in S}\delta_x$ on positions. Its mass is bounded by a constant depending only on $A$. All free labels are integrated independently. There may also be up to two fixed labels, from $a,b$, each used at most once. Distinct labels may occupy the same site. For a list $I$ of $t$ distinct labels, denote the Gibbs moment of the centered spins by
$$
 M_I=\left\langle\prod_{i\in I}(\sigma_{x_i}-\langle\sigma_{x_i}\rangle)\right\rangle.
$$
All norms in this appendix are over free positions with product measure $\mu$, with absolute value in the absence of free labels. The Gibbs fields are held fixed and may include the auxiliary fields in the heat expansion. We claim
$$
 \|M_I\|_2 \le C_A^t\sqrt{t!}\,g_R^{t/2}.                      \tag{S2}
$$

The case $t=1$ is zero. For $t\ge2$ let $d_i$ be the distance to the closest other label **in this block**, with lower cutoff one. Conditioning off disjoint cubes for the well-separated labels, as in [the third moment bound](README.md), gives
$$
 |M_I|^2\le C^t\prod_{i\in I}g(d_i)
 \le C^t g_R^t\prod_{i\in I}\max(1,R/d_i)^{p_+}.
$$
For clarity, use cubes of radius $\lfloor d_i/4\rfloor$ only at labels with $d_i\ge4$. They miss the other marked sites and are pairwise nonadjacent. The conditional centered mean at such a mark is bounded by $C\sqrt{g(d_i)}$ by boundary oscillation. Every other centered spin costs at most two. All constants are uniform in the fields and independent of $t$. No distances to labels in other blocks are used.

Draw from each vertex an arrow to a nearest other label, with ties broken by any fixed rule. A component of the resulting undirected multigraph has at most as many edges as vertices since each vertex has outdegree one. Oppositely directed arrows give two edges. If both fixed endpoints lie in one component, take a simple path between them. One edge has actual length at least $R/(t-1)$ by the triangle inequality. Drop that edge, at cost at most $t^{p_+}$. If the endpoints are still connected, the component is now a tree since removing a nonseparating edge destroyed its only cycle. Drop a second edge with the same bound along the remaining path. Thus **at most two** edges need to be discarded. Every resulting component contains at most one fixed endpoint. The total cost $t^{2p_+}$ is absorbed into $C^t$.

At any assignment the original product is at most $C^t$ times the retained product. To dominate the latter, sum over all directed choices of at most one outgoing edge at each vertex, with no loops, satisfying the condition on fixed endpoints. There are at most $t^t$ possibilities since each vertex can also have no outgoing edge. No multiplicity for the choices of deleted edges is needed in this upper bound. In each resulting term integrate the kernel
$$
 H(x,y)=\max(1,R/(1\vee|x-y|))^{p_+}
$$
per retained edge, with no further constraints on positions. We have
$$
 \sup_y\int H(x,y)^2\,d\mu(x)\le C_A
$$
by $2p_+<3$, summing over distance shells up to $R$ and using bounded total mass beyond $R$.

Each component with free vertices has a free vertex of degree at most two. Without fixed endpoints this follows by counting edges. With one fixed endpoint and $l\ge2$ free vertices, the free degree sum is at most $2(l+1)-1<3l$, and for $l=1$ at most two edges are possible. This count persists after deletions. Successively integrate such vertices by Cauchy–Schwarz, using the same bound for two parallel edges, and bounded mass for isolates. Each retained graph thus costs at most $C_A^t$. Finally $t^t\le e^t t!$ proves (S2).

## 2. Cumulants and products

For a list $I$ of size $n\ge2$ as above, translation by deterministic means does not change its joint cumulant. The partition formula and disjointness of the free position variables in different blocks give
$$
 \|\kappa_I\|_2
 \le \sum_{\pi} (|\pi|-1)!\prod_{B\in\pi}\|M_B\|_2
 \le C_A^n g_R^{n/2}
       \sum_\pi (|\pi|-1)!\prod_{B\in\pi}\sqrt{|B|!}
 \le (2C_A)^n n!\,g_R^{n/2}.                                \tag{S3}
$$
For the last step replace the square roots by the factorials and $(|\pi|-1)!$ by $|\pi|!$. Ordering the blocks and ordering their elements gives exactly a permutation with optional cuts in its $n-1$ gaps.

Consider a term of the $k$-th generator expansion in [the convolution proof, §1](joining.md). It is a product of cumulants with a total of $2k+2$ slots. The two fixed labels appear once each. Each of the $k$ free labels appears in exactly two distinct factors, because at birth it is put into two different factors and later operations never merge factors. The labels remain distinct in this accounting even at coincident sites. Therefore
$$
 \int \prod_{\alpha}|\kappa_{I_\alpha}|\,d\mu^{\otimes k}
 \ \le\ \prod_\alpha\|\kappa_{I_\alpha}\|_2 .                 \tag{S4}
$$
Indeed integrate one position at a time. In that coordinate replace each of its two factors by its partial $L^2$ norm using Cauchy–Schwarz. Keep its other label dependencies, even if the new function happens to be constant in a variable. This preserves the incidence rule for the remaining positions, and successive partial $L^2$ norms give the full norm by Fubini. There is no need to assume independence among the cumulant factors as functions of the shared positions.

Return from the measure $\mu$ to counting by multiplying by $R^{3k}$. By (S3)–(S4) the sum of the absolute values in a term, without its coefficient, is at most
$$
 C_A^{2k+2}g_R X_R^k \prod_\alpha |I_\alpha|!.
$$

## 3. Counting and endpoint differentiation

Weight a factor of size $n\ge2$ by $w_n=(n-2)!$. Replacing the preceding factorials by the weights costs only a constant to the power $2k+2$, since $n!\le 4^n w_n$. In the generator's splitting rule the sum of the absolute weighted ratios for splitting a factor of size $n$ is
$$
 \frac12\sum_{j=1}^{n-1}\binom nj
           \frac{w_{j+1}w_{n-j+1}}{w_n}
 =\frac12\sum_{j=1}^{n-1}\frac{n(n-1)}{j(n-j)}
 =(n-1)\sum_{j=1}^{n-1}\frac1j\ \le\ n^2.
$$
A cross term for distinct factors of sizes $n_i,n_j$ costs $(n_i-1)(n_j-1)$. Sum over factors and unordered pairs. At step $r$ starting from $r=0$, the total cost multiplier is at most $C(2r+2)^2$. The initial weight is one. Thus the absolute weighted sum of coefficients after $k$ steps is at most $C^k (k!)^2$. The heat representation [there, (2)](joining.md) is a probability average and the estimates hold uniformly at every auxiliary field. It follows that for $k\ge1$,
$$
 \sup_{s\ge0}|F^{(k)}(s)|\le C_A^k (k!)^2 g_R X_R^k .          \tag{S5}
$$

If $F(0)=C(a,b)=0$, nonnegativity and monotonicity give the result directly. Otherwise choose an integer $k\ge2$ with $2^{-k}g_R\le C(a,b)$ and $k\le C(1+\log(G(a-b)/C(a,b)))$, possible by $G(a-b)\asymp g_R$ and the field comparison. Put $h=(2 C_A k X_R)^{-1}$ using the constant in (S5). The degree-$(k-1)$ Taylor polynomial at zero approximates $F$ on $[0,h]$ with error at most
$$
 \frac{h^k}{k!} C_A^k (k!)^2 g_R X_R^k
 \le 2^{-k}g_R.
$$
Its supremum norm there is therefore at most $2 C(a,b)$. The endpoint Markov inequality as in [§3](joining.md) gives $|F'(0)|\le 4k^2 C(a,b)/h$. The identity $-F'(0)=\sum_{z\in S} C(a,z)C(b,z)$ proves (S1).
