# The inverse-square chain at all wave numbers

Consider the Haldane–Shastry ring with the conventions of [the longest-wavelength calculation](longest.md), $J>0$, zero applied field and infinite temperature. Let $q_N=2\pi m/N$ with $0\le m<N$, and $q_N\to q\in[0,2\pi]$. We obtain for every fixed real time
$$
 \boxed{\displaystyle
    \lim_{N\to\infty} C_N(q_N,t)
       = \frac14\,\operatorname{sinc}\!\left(\frac{Jq(2\pi-q)}4 t\right).}
                                                                    \tag{H1}
$$
Equivalently, the normalized frequency measure tends weakly to the uniform probability law on $[-E(q),E(q)]$, where $E(q)=Jq(2\pi-q)/4$. At either zero of the half-width the limiting measure is the unit mass at zero. The assertion includes wavelengths of order the lattice spacing. The formula is for the endpoint $\kappa=0$ only. At every fixed positive $\kappa$ the large-scale velocity law is instead concentrated at zero, as shown in [the Drude proof](drude.md).

We prove this by polynomiality in both ring size and mode number. The mechanism in the last step is particularly restrictive. With suitable normalization, the $n$th moment has total degree at most $2n$ in $(N,m)$ and degree at most $n$ in $N$. Its part of highest possible total degree must therefore vanish to order $n$ at zero wave number, and by reflection at the other end of the Brillouin zone. This determines the entire shape once we know the moment at long wavelengths.

## 1. The finite-size input

Use [the finite moment reduction](moments.md). In its notation the moments of the normalized spin spectral measure are $(J\pi^2/N^2)^n M_n(N,m)$. The normalization is by the equal-time value $1/4$. For $1\le m<N$ the reduction gives
$$
 M_n(N,m)
 =\frac2N\sum_{r=1}^{n+1}\frac1{r!}
       \sum_{\mathcal P\in\Pi_r} \mu(\mathcal P)N^{|\mathcal P|}
                           \operatorname{CT}_{\mathcal P} f_{n,m,r}.
                                                                    \tag{H2}
$$
Here $\Pi_r$ is the set of partitions of the $r$ labels, $\mu(\mathcal P)=\prod_{B\in\mathcal P}(-1)^{|B|-1}(|B|-1)!$, and the constant term identifies all variables within each block before taking the constant term in the remaining independent variables. The functions $f_{n,m,r}$ are Laurent polynomials. The upper bound $n$ on the degree in $N$ is already explicit in (H2).

We claim that with $b=|\mathcal P|$ the constant term in (H2) is a polynomial in the positive integer $m$ of degree at most $2n+1-b$. This claim requires a separate argument because the individual rational terms before cancellation need not admit the identifications in $\mathcal P$.

## 2. Connected rational terms and the cost of poles

For this step use the **unreduced** differential expression in the moment proof. Expand $(-2\mathcal D)^n S_m^+$ in its elementary terms, before using any identities that split $m$ into smaller harmonics. For every nonvanishing term of the trace paired with $S_{-m}^-$ the parameter dependence is a constant times
$$
 m^a (z_i/z_j)^m
    \prod_{e\in E} R_e(z_{\ell_e}/z_{k_e}) .                     \tag{H3}
$$
The endpoints $i,j$ may agree. The edges $e$ form a connected multigraph on all $r$ labels after the subset subtraction defining $f_{n,m,r}$. The factors are $W(x)=(x+1)/(x-1)$, $g(x)=W(x)^2-1$, or iterated logarithmic derivatives of either. A factor with $d$ derivatives has cost $a_e=1+d$ for $W$ or $2+d$ for $g$. Then
$$
                        a+\sum_e a_e\le 2n .                     \tag{H4}
$$
Indeed start from a single spin at label $i$. A commutator adds one factor $g$ on a bond meeting the spin support, else it vanishes. The derivative $\partial=\sum_\ell p_\ell z_\ell\partial_{z_\ell}$ introduces one $W$ on an edge touching a differentiated label and either a power of $m$ or one logarithmic derivative. This preserves connectivity and increases cost by at most two. The final trace vanishes if the factor at $j$ is at a new site by itself. Keep every label ever used even when a letter is subsequently erased. Terms on fewer labels cancel in the subset subtraction by inclusion-exclusion, since the trace is normalized at unused sites. One can expand every spin commutator in a Pauli basis while doing this bookkeeping. The case of a single vertex and no edges is allowed.

Every factor is regular at zero and infinity and has a pole of order at most $a_e$ at one. It follows that its series about zero has a constant term followed, at powers $l\ge1$, by a polynomial in $l$ of degree at most $a_e-1$. This also holds after reversing an edge, by $W(1/x)=-W(x)$ and $g(1/x)=g(x)$. A further logarithmic derivative increases the bound by one. These facts follow directly from geometric series.

Choose distinct real numbers $h_i$ on the labels. Set
$$
                        z_i=Z_{B(i)} e^{\epsilon h_i}
$$
with $B(i)$ the block of $i$, and take the coefficient of $\epsilon^0$. In the sum this is exactly the desired identification since the sum is Laurent polynomial. Work with distinct ordered radii for the $Z_B$. Coefficient extraction in $\epsilon$ can be done on these tori because only same-block edges have poles as $\epsilon\to0$. If their total cost is $c_0$, their product has pole order at most $c_0$. Remove those edges and expand the other factors to the required finite order. Expanding $e^{\epsilon m(h_i-h_j)}$ can contribute further powers of $m$, and expanding each other edge can contribute logarithmic derivatives. The **sum** of the extra powers and derivatives is at most $c_0$. Thus every resulting term still satisfies (H4), now with the remaining edges on the $b$ blocks and their updated costs. Those edges still connect the blocks.

## 3. A polynomial count of flows

Orient every remaining edge so its ratio has modulus less than one. The graph is directed acyclic because of the strict order of radii. Expand all edge factors in their absolutely convergent series. Split edges into inactive ones using their constant term and active ones carrying strictly positive integer powers $l_e$. Write $E_+$ for the latter and $c$ for the number of connected components of their undirected graph, including isolated vertices. The constant term requires the incidence equations on the active graph
$$
               \mathsf B l=m(\mathbf e_{B(j)}-\mathbf e_{B(i)}),
                                                                    \tag{H5}
$$
where the column of $\mathsf B$ is numerator minus denominator. Each flow is weighted by a polynomial of total degree at most $\sum_{e\in E_+}(a_e-1)$, in addition to $m^a$. If the two endpoints agree, the only nonnegative flow is zero by acyclicity. In all cases the feasible nonnegative flows are bounded at fixed $m$. For example successive cuts in the ordering of the vertices have all crossing edges oriented the same way and their total flow is at most $m$.

We record the counting fact with its justification. The nonnegative polytope at $m=1$ has dimension at most $|E_+|-b+c$, the dimension of the kernel of the incidence matrix. Its vertices are integral. Indeed edges of a positive undirected cycle, including a two-edge cycle of parallel edges, allow a flow perturbation of both signs while preserving the constraints. The support of a vertex is therefore a forest, and solving at leaves gives integer entries. Strict positivity on active edges is enforced by inclusion-exclusion of the zero-coordinate faces.

For a lattice polytope of dimension $d$ and a polynomial weight of degree $l$ the weighted count in its $m$-fold dilation is polynomial in positive integers $m$ of degree at most $d+l$. Here is a direct verification. Triangulate with the vertices, for example by recursively coning the facets not containing the first vertex in a fixed ordering, always using the induced order on faces. Intersections are faces, so inclusion-exclusion reduces to simplices. For vertices $v_0,\ldots,v_d$ lift them to $(v_j,1)$. Every lattice point in their cone decomposes uniquely as a lattice point in their half-open parallelepiped plus a sum of nonnegative integer multiples of the lifted vertices, by removing the integer parts of the unique coefficients. At each of the finitely many parallelepiped points the remaining weight is a polynomial in the multiples, of degree at most $l$. Expand it in products of binomials $\prod_j\binom{m_j}{l_j}$. The height generating series for this product is
$$
              \frac{z^{h+\sum l_j}}{(1-z)^{d+1+\sum l_j}},
$$
where the initial height $h$ lies between zero and $d$. Its coefficient at $m$ equals the polynomial $\binom{m-h+d}{d+\sum l_j}$ even at small nonnegative $m$, since there it vanishes when required. This proves the counting fact, including for lower-dimensional faces. Empty polytopes contribute zero. The restriction to positive $m$ allows strict-coordinate inclusion-exclusion even when distinct faces collapse at dilation zero.

The degree of the weighted count from (H5), including $m^a$, is consequently at most
$$
   a+\sum_{e\in E_+}(a_e-1)+|E_+|-b+c
       = a+\sum_{e\in E_+}a_e-b+c
       \ \le\ 2n+1-b .
$$
For the final inequality at least $c-1$ inactive edges, each costing at least one, are needed to connect the components. This also covers an empty active set. We have proved the claim after (H2), and hence the joint polynomiality
$$
       M_n(N,m)=P_n(N,m),\qquad
       \deg_N P_n\le n,\quad \deg_{\rm total} P_n\le2n
                    \quad (1\le m<N).                            \tag{H6}
$$

## 4. Determining the leading part

Reflection gives $P_n(N,m)=P_n(N,N-m)$ as a polynomial identity. Indeed take all positive integer values of $m,N-m$ independently and use the equality on that grid. Write $P_n^{[2n]}$ for the homogeneous part of degree $2n$, possibly zero. By (H6) it is divisible by $m^n$. Reflection implies divisibility by $(N-m)^n$ as well. Thus for a constant $c_n$,
$$
                  P_n^{[2n]}=c_n m^n(N-m)^n.                     \tag{H7}
$$
All odd moments vanish by time reversal of the tracial pairing combined with reflection. To compute the even ones, fix each positive integer $m$ and let $N\to\infty$. The spectral probability distribution in units $J\pi^2/N$ has moments $M_n(N,m)/N^n$. By (B5) of [the finite-ring Euler limit](longest.md) its characteristic functions converge to $\operatorname{sinc}(mu)$ at argument $u$, by taking $t_N=uN/(J\pi^2)$. This is the uniform law on $[-m,m]$. Convergence of every moment follows from the bounded higher even moments supplied by (H6) at fixed $m$. Equivalently, take weakly convergent subsequences using the bounded second moment, identify them by the characteristic functions and then truncate powers with the higher moments. Consequently for even $n$ the polynomial coefficient of $N^n$ is exactly $m^n/(n+1)$ at every positive integer $m$. Comparing its highest $m$ power with (H7) gives $c_n=1/(n+1)$.

Finally let $m/N\to x=q/(2\pi)$. Terms of degree less than $2n$ vanish upon division by $N^{2n}$. The limiting physical moments for even $n$ are
$$
                  \frac{(J\pi^2 x(1-x))^n}{n+1} .
$$
At $m=0$ the spin is conserved and the conclusion at $x=0$ still holds. The moments determine a unique probability measure by compact support, as in [the velocity proof](law.md), and passage to weak limits uses the same higher-moment bounds. This proves (H1).

The result also gives the infinite-line answer directly. Truncation of the ring exchange and the line exchange at distance $M$ changes each fixed physical moment by $O_n(M^{-3/2})$ in unit exchange, by the bounded-size sector argument of (V3) and (L5). At fixed $M,n$, the support of the nested commutators lies within $nM$ of the first site. As in the last step of the velocity proof they lift to the line, with fixed displacement phases tending to those at $q$, and the coefficients tend to $1/r^2$. Removing the cutoff identifies the moments with those in the line fiber at momentum $q$, and the same compact-support argument identifies its measure. This last statement uses the Fourier fiber definition of the spin correlation and requires no absolute convergence assumption on a spatial sum at the inverse-square point.
