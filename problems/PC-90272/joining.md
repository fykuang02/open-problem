# A convolution bound for a small connected correlation

Use the [model and spatial hypotheses (3)](README.md) with any finite subgraph at criticality, free edges at its boundary and arbitrary site fields, including fields representing boundary conditions. Missing or weakened ferromagnetic bonds are allowed. Constants do not depend on the fields, the subgraph or its size. Write $C(u,v)$ for the connected spin correlation, $g_R=g(R)$ and $X_R=R^3g_R$. All distances are in the maximum norm.

**Theorem.** For $a,b$ with $|a-b|=R\ge1$ and any $S$ in a cube of radius $AR$, $A$ fixed, one has
$$
 \sum_{z\in S} C(a,z)C(b,z)
 \le C_A X_R\, C(a,b)\left(1+\log\frac{G(a-b)}{C(a,b)}\right)^8 .       \tag{1}
$$
The right side is defined by continuity at zero. The same conclusion holds if $R$ is a reference scale and $cR\le |a-b|\le C R$, with adjusted constants. This improves the elementary one-spin conditioning estimate when the ratio of covariances is small but not exponentially small. In particular, if a positive proportion of a patch carries two lower bounds of size $\lambda g_R$, the output loss relative to the natural product is at most a power of $\log(2/\lambda)$.

## 1. A positive decreasing function

Let $h$ be the initial vector of fields. For $t$ a vector on $S$, set $Z(t)=\langle\exp(\sum_{z\in S}t_z\sigma_z)\rangle_h$. Denote quantities with extra field $t$ by subscripts $t$, and write $m_z(t)=\langle\sigma_z\rangle_t$. If $P_s$ is convolution with centered independent Gaussians of variance $s$ per coordinate, define
$$
 F(s)=e^{-s|S|/2}P_s(Z C_t(a,b))(0),\qquad s\ge0.
$$
This is an average with nonnegative normalized weights since $\Delta Z=|S|Z$. The heat equation and the product rule give
$$
 F^{(j)}(s)=e^{-s|S|/2}P_s(Z\,\mathcal L^j C_t(a,b))(0),
 \quad \mathcal L=\tfrac12\Delta+\sum_{z\in S} m_z(t)\partial_{t_z}.
                                                               \tag{2}
$$
For each fixed finite system all needed derivatives of moments are bounded, and derivatives of the unnormalized expressions grow at most exponentially in the fields. Differentiation and integration by parts are legitimate, including right derivatives at zero by continuity.

For a labelled list $I$ of size at least two write $\kappa_I$ for its joint spin cumulant at $t$. Inserting $z$ differentiates in its field. For the generating function $K(v)=\log\langle e^{v\cdot\sigma}\rangle_t$ with auxiliary variables at all sites,
$$
 \mathcal L K(v)=-\tfrac12\sum_{z\in S}
    \big(m_z(t+v)-m_z(t)\big)^2 .
$$
Indeed the second derivative of the log partition function at a single coordinate equals one minus the squared mean. Differentiating in the labelled variables yields
$$
 \mathcal L\kappa_I=-\tfrac12\sum_{z\in S}
   \sum_{\varnothing\ne J\subsetneq I}
   \kappa_{J,z}\kappa_{I\setminus J,z}.                          \tag{3}
$$
For a product there are additional terms, one per unordered pair of factors, inserting the same summed mark $z$ in both factors. Every insertion adds two slots. Labels are distinct as formal objects even if their assigned sites coincide. With $I=(a,b)$, (3) and FKG show $F$ is nonnegative and nonincreasing, with
$$
 F(0)=C(a,b),\qquad -F'(0)=\sum_{z\in S}C(a,z)C(b,z).            \tag{4}
$$

## 2. Uniform derivatives

For $k\ge1$ we claim
$$
 \sup_{s\ge0}|F^{(k)}(s)|\le (C_A k)^{6k}g_R X_R^k.              \tag{5}
$$
First expand the iterated operator without carrying out the sums. The two original endpoint labels each occur once. Each of the $k$ new labels occurs twice in distinct factors: a split never merges factors. Every factor has at least two slots. The total of absolute coefficients weighted by the product of the individual factorials of factor sizes is bounded by $(C k)^{3k}$. Indeed a split of a factor of size $n$ has total weighted ratio
$$
 \tfrac12\sum_{i=1}^{n-1}\binom ni(i+1)!(n-i+1)!/n!
 =\tfrac12\sum_{i=1}^{n-1}(i+1)(n-i+1)\le C n^3 .
$$
A cross term has ratio $(n_i+1)(n_j+1)$. Sum these costs over factors and pairs, using total size $2j+2$ at step $j$. Multiplication over steps proves the bound.

Assign sites to the $k+2$ labels. Let $d_i$ be the distance from label $i$ to its nearest **other label**, with a minimum of one. A factor with slot list $I$ satisfies
$$
 |\kappa_I|\le C^{|I|}|I|!\prod_{i\in I}\sqrt{g(d_i)}.            \tag{6}
$$
Center every spin first, which leaves the cumulant unchanged. For any submoment in the partition formula, condition outside small disjoint cubes at the marks as in [the third moment estimate](README.md). Use only cubes for marks separated by at least four from every other label. Coincident sites have distance convention one and cost a bounded constant. The boundary oscillation estimate applies to arbitrary fields, also on weakened graphs by Griffiths for the all-plus comparison. This bounds each submoment by the displayed product over its own slots times a constant per slot. In the cumulant formula the total absolute weight of partitions of $n$ slots is at most $2^{n-1}n!$: even ordering the blocks gives at most the number of permutations with optional cuts. This proves (6). It matters that a double occurrence of just one summation label is always in two different factors.

It remains to sum over assignments. By (3) of the main note the product of the distance factors over all slots is at most
$$
 C^{k+1}g_R^{k+1}
 \prod_{i=1}^{k+2} \max(1,R/d_i)^{p_+}.
$$
Here the endpoint factors were enlarged using exponent $p_+$ in place of $p_+/2$. For each label choose a nearest other label. There are at most $(k+2)^{k+2}$ resulting directed graphs. In a given assignment discard directed edges of actual length at least $R/(k+2)$ by paying at most $(k+2)^{p_+}$ per edge. There are at most $2^{k+2}$ choices of retained edges. Each connected component of retained edges contains at most one fixed endpoint, by the triangle inequality. Each vertex has at most one outgoing edge. Parallel edges count with their multiplicities. We can now sum freely using the retained kernels, dropping all restrictions on assignments.

In any nontrivial remaining component with free vertices there is a free vertex of undirected degree at most two. With no fixed vertex this follows from the edge count. With one fixed vertex and $l\ge1$ free vertices the sum of free degrees is at most $2(l+1)-1<3l$ for $l\ge2$, and for $l=1$ at most two edges are possible. The same argument applies after deletion. Summing this vertex costs at most $C_A R^3$ by Cauchy–Schwarz since
$$
 \sup_y\sum_{x\in S}\max(1,R/(1\vee |x-y|))^{2p_+}
 \le C_A R^3 ,
$$
using $2p_+<3$. Isolated vertices have the same bound. Thus the total cost of summation, apart from $C^{k+1}g_R^{k+1}$, is bounded by
$$
 (C_A R^3)^k\,2^{k+2}(k+2)^{(1+p_+)(k+2)} .
$$
Combining with the factorial count proves (5), absorbing fixed powers of $k$ into the exponential constant. All estimates are uniform in $t$, hence also under the average (2).

## 3. Endpoint interpolation

Put $u=C(a,b)/G(a-b)\in[0,1]$ by Ding–Song–Sun and Griffiths. If $u=0$ then $F\equiv0$. Otherwise choose $k\ge2$ comparable to $1+\log(1/u)$ with $2^{-k}g_R\le C(a,b)$. The Taylor polynomial of degree $k-1$ at zero approximates $F$ within $2^{-k}g_R$ on
$$
 [0,h],\qquad h=(C_* k)^{-6}/X_R
$$
by (5) with $C_*$ sufficiently large. Since $0\le F\le F(0)$, this polynomial has sup norm at most $2C(a,b)$ there. By [Markov's inequality for polynomials, Theorem 5.16](https://fourier.math.uoc.gr/~mk/approx1011/carothers.pdf#page=63), its derivative at zero is bounded by $4k^2 C(a,b)/h$. It agrees with $F'(0)$, proving (1).

This proof uses only finite-volume Gaussian integration and the inputs in the main note. In particular the Gaussian is an auxiliary variable, with variance free to vary in (2). It is not a source of input data.
