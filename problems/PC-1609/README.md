# Distinct eigenstate cycles at every fixed order in quenched Haar circuits

Partial result for [PC-1609](https://openrsi.foundation/openrsi-physics/commons/p/PC-001609/). The lattice, all bins and the order $k$ stay fixed as $q\to\infty$. A period $U$ is one ordered product of independent Haar two-site gates covering all bonds of a connected finite graph with $L\ge2$ vertices. Use this **same** $U$ at every time. We obtain the leading binned correlations of cycles restricted to pairwise distinct labels. We also separate two different frequency averages of the first correction on a one-dimensional open chain.

## 1. Result

Write $N=q^L$, $\tau_N=\operatorname{Tr}/N$, $U|\mu\rangle=e^{-iE_\mu}|\mu\rangle$, $O(t)=U^{-t}OU^t$ and $\omega_j=E_{\mu_j}-E_{\mu_{j+1}}$ modulo $2\pi$, with cyclic indices. Use a deterministic traceless Hermitian observable with $\tau_N(O^2)=1$. Assume it is a fixed finite sum of products of uniformly bounded one-site matrices having joint limiting normalized star moments at each site. This includes a single-site observable and finite sums of local strings. Write $d\nu$ for Haar probability on $\{\sum\omega_j=0\}$.

For $k\ge2$ fixed, let $B$ impose any fixed interval constraints on the successive differences $\omega_j$, with $\nu(B)>0$. Define the pooled mean by dividing the expected sum of the cycles in $B$ over ordered distinct labels by the expected number of such tuples. Then
$$
 \boxed{\displaystyle
 \overline{O_{12}O_{23}\cdots O_{k1}}_{B}
 =N^{1-k}\left(\frac1{\nu(B)}\int_B F_k(\omega)\,d\nu+o(1)\right).
 }\tag{1}
$$
Here $F_k$ is an explicit finite trigonometric polynomial,
$$
 F_k(\omega)=\sum_{t_1,\ldots,t_{k-1}\in\mathbb Z}
 \kappa_k(o(t_1),\ldots,o(t_{k-1}),o(0))\,e^{-i\sum_{j<k} t_j\omega_j}.
 \tag{2}
$$
The $o(t)$ denote the limiting time translates in normalized trace. The $\kappa_k$ are ordinary joint free cumulants, defined by summing products of cumulants over noncrossing partitions to obtain each moment. Section 2 gives rules to evaluate them by the gate order and the input moments. For graph diameter $d$, the coefficients vanish when the sorted times including 0 contain a gap of at least $d$. In particular one need only consider $|t_j|\le (k-1)(d-1)$.

For **one site**, the site algebras at different integer times are freely independent in the limiting tracial state. Then $F_k$ is constant and equal to $\kappa_k(o)$, e.g. $m_3$ and $m_4-2$ at orders three and four with $m_j=\lim\tau_N(O^j)$. This agrees at leading order with a globally Haar eigenbasis. Even without convergence of the moments the same statement holds with the current one-site cumulant and an additive $o(1)$ inside the parentheses, by extracting subsequences. If a leading coefficient vanishes, (1) gives a little-oh bound.

For **two separated sites**, the answer can already depend on frequency at leading order. For example use a depth-two nearest-neighbor brickwork period on an open chain, $O=(X_x+X_y)/\sqrt2$ with normalized traceless Hermitian $X$ and sites more than four bonds apart. Then
$$
 \kappa_4(o(1),o(0),o(1),o(0))=1/2.
$$
Indeed the two single-site light cones are disjoint. Each equal-site alternating term vanishes by freeness. Among two-and-two terms only the two choices placing both time-1 factors on one site and both time-0 factors on the other survive, each giving $1/4$. The second moment at time difference one is zero. A globally Haar eigenbasis would have zero for this harmonic.

[Chen, #7503](https://github.com/OpenRSI-Foundation/physics-commons/issues/7503) obtains exact short-time moments, with numerical evidence for the collision subtraction connecting those moments to distinct eigenstates. The argument here controls collisions at all fixed orders in the limit. Section 6 gives two explicit low-frequency tests of **distinct** three-cycles without any asymptotic collision subtraction, using a further three-replica computation. They distinguish the circuit from Haar even for a single site.

## 2. Computing the limiting time moments

We use the tensor model of [Charlesworth and Collins, Theorems 4 and 7](https://arxiv.org/pdf/1910.04343). In limiting expected normalized trace the gates and the deterministic one-site families have graph independence. Specifically, each gate is a Haar unitary in moments. Distinct families commute and have classical tensor independence on disjoint supports. A product of centered letters has zero trace if between any two letters from the same family there is an intervening letter from a different family whose support meets theirs. Thus to compute a moment one centers, commutes disjoint letters and combines exposed letters from the same family, expanding again into scalar and centered parts. This prescription is for limiting moments only.

To justify applying the tensor theorem, conjugate the deterministic families by independent one-site Haar matrices. This leaves the expected traces unchanged by conjugating the entire circuit and absorbing into each gate. Conditional on the individual gate spectra the Haar gates are independent invariant conjugates of their eigenvalue lists. They have normalized traces of every fixed nonzero power tending almost surely to zero, since the Haar trace second moment for power $r\ne0$ is at most $|r|$ before normalization in dimension $q^2$. The tensor theorem applies conditionally for almost every such sequence, then bounded convergence applies. The same theorem works for a repeated support if different independent gates are specified there. The distinction between independent gates and powers of a single gate matters throughout.

Here are details translating this rule to different times. Introduce a formal group with one generator for each gate, using only commutation of gates on disjoint supports as relations. Write $u$ for the period word and $H_x$ for the subgroup generated by gates missing site $x$. In the expanded product of time translates, attach to every site letter at $x$ the coset $gH_x$, where $g$ is the product of all gate letters to its left, ignoring all site letters. For an original site letter at time $t$ this label is $u^{-t}H_x$. These labels persist under gate combinations and commutations in the reduction algorithm up to the first merger of site letters. Moving a gate past a site only changes its prefix by right multiplication by a member of $H_x$.

Consider the following graph on the families indexed by $(x,t)$. Two distinct families are connected for commutation when $x\ne y$ and their cosets intersect. They then actually commute in the limiting algebra: choose a common representative and conjugate both site families by it, as the subgroups $H_x,H_y$ act trivially on their corresponding sites. For the same $x$ two different times cannot give equal cosets by counting the exponent of a gate incident to $x$.

These families have graph independence. Indeed take a reduced centered word for this new graph. In its expansion using gates a first merger of site letters would require equal sites and equal cosets, thus equal times. All intervening site letters would have had to pass one of these two in previous commutations. At each such swap the two cosets intersect, since adjacent site letters share a prefix. Thus that merger is forbidden by reducedness. Gate powers combine to nonzero powers or the identity, with no other scalar terms. Reduction therefore ends with at least one centered site letter and zero limiting trace. This proves the graph rule, in particular freeness at distinct times on a single site.

For distinct sites $x,y$ their cosets cannot intersect once $|t-s|\ge d$. In the appropriate order intersection would imply $u^n\in H_xH_y$ with $n=|t-s|$ (interchange the sites if necessary). To see the obstruction, take a shortest path from $x$ to $y$ and choose one gate on each successive edge from successive periods of this positive word. Map each generator $e$ to $1+z_e$ in formal power series with only disjoint variables commuting. Use the geometric inverse for negative powers. Equivalently monomials are words modulo swaps of adjacent disjoint letters, with multiplication by concatenation. The monomial of these chosen gates in path order has positive coefficient in $u^n$. Its order cannot change since consecutive path edges meet. No product from $H_xH_y$ produces this monomial, since any nonempty first part would begin with a gate touching $x$ and an empty first part leaves a gate touching $y$ in the second. This is a contradiction.

Equivalently, for $t>s$ the test for $u^{t-s}\in H_x H_y$ is to scan its positive gate word from left to right. Mark any letter touching $x$ or meeting an earlier marked letter. A mark reaching $y$ excludes membership by the same monomial argument along its chain of predecessors. Otherwise commute all unmarked letters to the left of all marked ones. Each exchanged pair is disjoint by construction. The two parts give the required factorization. Equal times at distinct sites always commute.

Consequently, across a time gap at least $d$ no pair across the gap commutes in the independence graph. The generated families on opposite sides are freely independent by expanding centered elements within each side into reduced centered words. This proves the time cutoff in (2) by the mixed-cumulant vanishing rule. It also shows that for every fixed word $A$ in a finite set of translates, with limiting moment $a$, the centered word $R=A-aI$ satisfies
$$
 \lim_{q\to\infty}\mathbb E\tau_N(R U^r R^\dagger U^{-r})=0
 \quad\text{for every sufficiently large }|r|.
 \tag{3}
$$

## 3. Two bounds in the eigenbasis

Write $\|\ \|_p$ for normalized Schatten norms. For every such centered word $R$, in the Floquet basis,
$$
 \mathbb E\|\operatorname{diag}R\|_2^2\longrightarrow0,\qquad
 \mathbb E\frac1N\sum_i\max_j|R_{ij}|\longrightarrow0 .
 \tag{4}
$$

For the first assertion take the time average of $U^{-r}R U^r$ for $0\le r<T$. Its diagonal is unchanged. Its limiting expected squared 2-norm is $O(1/T)$ by (3). First let $q$ and then $T$ tend to infinity. For the second, put $B_i(r)=(R U^r R^\dagger)_{ii}$. For any fixed $r$, $|B_i(r)|$ is the modulus of the diagonal of the word $R U^r R^\dagger U^{-r}$. Its mean square over $i$ and the ensemble tends to the squared modulus of that word's limiting trace by the first assertion. This limit vanishes for all sufficiently large $|r|$. The nonnegative Fejér kernel gives
$$
 \frac1N\sum_{ij}|R_{ij}|^4
 \le \frac1{NT^2}\sum_i\sum_{s,t=0}^{T-1}|B_i(s-t)|^2 .
$$
Indeed the right side pairs the nonnegative row weights $|R_{ij}|^2$ with each other, with diagonal kernel one. The same order of limits and Hölder prove (4). No eigenvector independence assumption is needed.

## 4. Removing all label coincidences

Take a fixed cyclic list of bounded words $A_1,\ldots,A_k$ as in Section 2. For a partition $\pi$ of the positions let $T_\pi$ be the expected normalized sum of $\prod_j(A_j)_{i_j i_{j+1}}$ with equalities of labels within each block and **no inequalities**. Write $c(\pi)$ for the least noncrossing coarsening. We prove
$$
 T_\pi=T_{c(\pi)}+o(1). \tag{5}
$$

One useful bound is that the normalized sum for a single sample has absolute value at most $\prod_j\|A_j\|_{p_j}$ for $\sum 1/p_j=1$. Indeed each required equality can be imposed by averaging an independent diagonal phase at one position and its conjugate at the other, using independent uniform phases for different indices. Apply trace Hölder before phase averaging. In particular a single edge small in mean squared 2-norm gives negligible error in products of bounded words.

Proceed by induction on the number of positions. A singleton can be summed out by multiplying the two neighboring matrices. Two cyclically adjacent positions in one block allow replacing the edge between them by its diagonal, then by its scalar limiting moment by (4). Delete the redundant position. Both operations commute with taking the least noncrossing coarsening: a singleton may be inserted freely, as may an adjacent duplicate of an existing position. The length-one case is immediate.

It remains to treat partitions with each block of size at least two and no adjacent coincidences. Decompose each edge into its limiting scalar times the identity and a centered word. Any scalar term imposes an adjacent identification, to which the previous induction applies. In fact joining any partition with an adjacent pair commutes with noncrossing closure, since joining adjacent blocks in a noncrossing partition preserves noncrossing. In the all-centered term the closed partition already gives zero in the limit, as a noncrossing partition without singletons has adjacent equal positions. We show the same for the original partition.

Use the connected directed multigraph with vertices the blocks and edges the successive matrix entries. It is Eulerian, has no loops and has minimum undirected degree four. Rescale all edge norms to be at most one. If there is a cut of size two, take an inclusion-minimal nonempty proper vertex set $S$ with this boundary size. Otherwise take the entire graph. All nonempty proper subsets of $S$ have at least four edges to their complements in the original graph, since cuts are even. For any split into $r\ge2$ parts of $S$ the induced graph has at least $2r-1$ edges crossing between parts by summing boundaries and subtracting at most two. Hence there are two edge-disjoint spanning trees by the [Tutte–Nash-Williams packing theorem](https://kentq.s3.us-east-1.amazonaws.com/raf25.pdf#page=385). Also there is at least one further internal edge by the singleton split. The set $S$ has at least two vertices by the minimum degree.

If the complement is present, sum over it including the two cut edges. The resulting function of the two boundary indices has modulus at most one. Indeed the complementary graph is connected because each component would require at least two cut edges. One cut edge enters and one leaves. Use a directed Euler trail through the complement from one boundary index to the other. Summing along the trail is a matrix product with equalities at repeated vertices. Imposing them by the independent diagonal phases as above bounds every matrix entry by one.

Bound the selected extra internal edge by its row maximum at its initial vertex. Discard all other factors outside the two trees by the pointwise bound one. At a fixed label for that initial vertex, Cauchy–Schwarz on the remaining labels separates the two trees. Each sum over a tree of squared entries is at most one by successively summing leaves, since rows and columns have squared norm at most one. The remaining bound is the normalized sum of the selected row maxima, negligible by (4). This finishes (5).

For a noncrossing partition $\rho$, its sum $T_\rho$ tends to the product of limiting moments along its Kreweras complement $K(\rho)$. With $\gamma=(1\cdots k)$, this complement has cycles $\rho^{-1}\gamma$ where the cycles of $\rho$ are written in increasing cyclic order. To check this formula, removing a singleton in $\rho$ joins the incoming and outgoing edges into the same complement cycle. Removing two adjacent equal positions down to one removes a singleton edge of the complement and contributes its limiting scalar. These are exactly the two operations above. Noncrossing partitions always permit one of them.

Now impose distinctness by Möbius inversion in the partition lattice. The coefficients $\mu(0,\pi)$ summed over $c(\pi)=\rho$ equal $\mu_{NC}(0,\rho)$. Indeed summing these sums up to any noncrossing $\rho$ gives $\sum_{\pi\le\rho}\mu(0,\pi)=\mathbf1_{\rho=0}$, where 0 denotes the discrete partition. By (5) and order reversal under Kreweras complementation, the distinct sum divided by $N$ in expectation thus tends to
$$
 \sum_{\sigma\in NC(k)}\mu_{NC}(\sigma,1)
 \prod_{B\in\sigma}\tau\left(\prod_{j\in B}^{\longrightarrow} a_j\right)
 =\kappa_k(a_1,\ldots,a_k).
$$
Here $a_j$ are the limiting words and $\tau$ their limiting tracial state. Applying this to $A_j=O(t_j)$ proves all Fourier moment claims in (2), since their entries carry the factors $e^{it_j\omega_j}$. Joint time translation leaves the product unchanged. This proof uses the free-cumulant definition directly, without a factorization of matrix elements posited at fixed labels.

## 5. From harmonics to sharp bins

Elementary norm estimates do not supply uniform total variation bounds on signed cycle sums at $k\ge3$. The next argument justifies (1) with indicator functions.

First the empirical eigenphase measure converges weakly in probability to uniform. For each fixed positive $r$, $\mathbb E|\operatorname{Tr}U^r|^2=O(1)$. In the [unitary Weingarten expansion](https://arxiv.org/abs/math-ph/0402073) each gate carries $r$ copies and $r$ conjugates, giving $O(q^{-2r})$ per gate. On a site of incidence count $z$, all $rz$ negative-leg wire indices are fixed by the $rz$ positive ones via just the row matchings, so this site contributes at most $q^{rz}$. The powers cancel and the number of terms is fixed. The same proof bounds the expected squared modulus of any fixed product of traces of positive powers. Fourier approximation proves the asserted convergence. Sampling $k$ labels without replacement therefore gives the expected count $N^k(\nu(B)+o(1))$. Differences of independent uniform angles have the law $\nu$, which gives zero mass to the boundaries under consideration.

For the numerator apply each difference mask to its corresponding matrix, entrywise. This operation is uniformly bounded on each normalized Schatten class of exponent $p=2^j$, $j\ge1$. Here is an elementary argument. For the upper triangular projection $T$ including the diagonal use the unnormalized norms first. Its 2-norm bound is one. If $Y=TA$, then $T(Y^\dagger Y)=T(Y^\dagger A)$ by comparing indices. Since the diagonal projection contracts every Schatten norm by phase averaging,
$$
 \|Y\|_{2p}^2\le (2\|T\|_{p\to p}+1)\|Y\|_{2p}\|A\|_{2p}.
$$
This proves uniform bounds at every indicated exponent. A difference threshold on unwrapped angles is a rectangular submatrix of triangular projection after sorting two interleaved lists of the row angles and shifted column angles, using tie ordering appropriate to the threshold. Embed the input as a block in a $2N$ square matrix for this purpose. Circle intervals are finite sums and differences of these thresholds, so the claim follows also with normalized norms. The same bounds hold for Fejér approximants of the mask by convex averaging of translates.

For the normalized 2-norm error of replacing one mask by its Fejér approximant, its expected square integrates the squared scalar approximation error against the **positive** measure
$$
 \mathbb E\,N^{-1}\sum_{i,j}|O_{ij}|^2\delta_{E_i-E_j}.
$$
This measure converges weakly by trace moments to a measure of continuous density, since its limiting Fourier coefficients vanish for $|t|\ge d$. Thus the limsup error goes to zero with approximation order, even at jumps of the scalar function. Choose a power of two $p\ge2(k-1)$ for all other edges. Apply the equality-pattern Hölder bound of Section 4 with 2 on the difference and $p$ on the other edges, using the normalized trace of an extra identity to take up any slack. Sum over the finitely many inclusion-exclusion terms imposing distinctness. This gives vanishing normalized error by telescoping. The approximating polynomials have the asserted limits by Section 4. Bounded convergence on the limiting side completes (1).

At a globally Haar eigenbasis independent of eigenphases the conditional cycle mean is constant for distinct labels. The usual Weingarten sum is
$$
 \sum_{\pi\in S_k}\operatorname{Wg}_N(\pi^{-1}\gamma)
 \prod_{B\in\pi}\operatorname{Tr}(O^{|B|})
 =N^{1-k}(\kappa_k(O)+O(N^{-2})),
$$
where the last cumulant uses the finite-$N$ moments. The leading terms are the permutations on shortest transposition paths from the identity to $\gamma$, corresponding to noncrossing partitions. The error here is additive inside the parentheses. This convention includes the case of a vanishing cumulant.

## 6. Two different three-cycle averages on the end of a chain

Take $L\ge3$ on an open path, one gate per bond in any order, and a single-site observable at the end. Set $m_3=\tau_N(O^3)$ in this section. For $s=2,3$ define the nonnegative weights
$$
 W_s(E_1,E_2,E_3)=\tfrac16
 \left|\det\left[e^{ir E_j}\right]_{r=0,1,s\,;\ j=1,2,3}\right|^2,\qquad
 J_s=N^{-1}\mathbb E\sum_{i,j,k}W_s O_{ij} O_{jk} O_{ki}.
$$
The determinant uses the three eigenphases of that tuple and vanishes if any two coincide. A common shift of all phases preserves its modulus. Thus $J_s$ tests only distinct labels and only quasienergy differences. For every $q\ge2$,
$$
 \boxed{\displaystyle
 J_2=m_3\left(1+\frac1{q^4-1}\right),\qquad
 J_3=m_3\left(1-\frac1{q^4-1}
 -\frac8{(q^4-1)(q^4-4)}\right).}\tag{6}
$$
The corresponding expected weight masses divided by $N^3$ are $1+O(N^{-2})$. Indeed the determinant square has constant term 1 and its remaining Fourier terms have zero sum of exponents. With one zero exponent use the trace bound of Section 5 and one factor $N$. With no zero exponents use Cauchy–Schwarz and the bound for products of traces. Hence the two pooled means are
$$
 \frac{m_3}{N^2}\left(1\ \pm q^{-4}+O(q^{-6})\right)
$$
in order $s=2,3$. For $m_3\ne0$ this separates the two frequency tests. A Haar eigenbasis independent of the **same spectrum** would give the same mean for both, $N^2m_3/[(N^2-1)(N^2-4)]$.

### Moment calculation

All gate orders give identical end-site trace moments. Encode an order by the comparisons of each pair of neighboring bonds. The same comparisons imply equivalence up to transposing disjoint gates (linear extensions of a partial order). A source or sink gate other than the measured end bond may be moved to the corresponding end of the product, then moved cyclically to the opposite end by conjugating $U$ with a gate commuting with $O$. This reverses all its incident comparisons. All orientations of a path are connected by such flips without using the first vertex. To see this, induct on the path length, implementing flips on the shorter path and positioning the removed last leaf as needed before flipping its neighbor. The leaf is always flippable. Finally orient its edge as desired. Thus we may use bond order increasing from the measured end, written left to right in the product.

Let $M_{t,j}=\mathbb E\tau_N(O U^j O U^{t-j} O U^{-t})$, $0\le j\le t$. At $t=1$ it vanishes. At $t=2$ it is $m_3/(q^4-1)$ as in [Chen's calculation](https://github.com/Schuture/physics-commons-solutions/blob/2e4a3440ec215ef3244ea28ac6d74884eef496a6/swarm/PC-001609/solution.md). At $t=3$ the result is
$$
 M_{3,j}=\frac{m_3}{(q^4-1)(q^4-4)(q^2+1)}
 \begin{cases}
 4(q^4-q^2-3)&j=0,3,\\
 2(q^4-3q^2-5)&j=1,2 .
 \end{cases}\tag{7}
$$
A triple of times with range $t$ evaluates to one of these moments or its complex conjugate, by common shifts and cyclicity. These moments are real by the contraction below. Expanding the two determinant squares gives respectively
$$
 m_3-2M_{1,0}-M_{2,0}+2M_{2,1},\quad
 m_3-M_{1,0}-M_{2,0}-M_{3,0}+2M_{3,1},
$$
which proves (6) given (7).

### Finite identity certificate for all chain lengths and all local dimensions

At a bond take states $(p,r)\in S_t^2$ pairing positive gate rows to negative gate columns, and positive columns to negative rows, respectively. Number the positive occurrences in product order and likewise the inverse occurrences. With $D=q^2(q^4-1)(q^4-4)$ assign integer polynomial weight $w=D\operatorname{Wg}_{q^2}(p^{-1}r)$. For $t=1$ the weight is $(q^4-1)(q^4-4)$, for $t=2$ the two weights in increasing permutation length are $q^2(q^4-4),-(q^4-4)$, and for $t=3$ the three weights are $q^4-2,-q^2,2$.

At a site with $g=1,2$ incident gates place wire labels modulo $2gt$ in trace order. For gate number $b=0,\ldots,g-1$ and positive occurrence $m=0,\ldots,t-1$, put $i=gm+b$ and $v(j)=g(t+j)+g-1-b$. Identify
$$
 i\sim v(p(m))+1,\qquad i+1\sim v(r(m)).
$$
Write $\lambda$ for the number of resulting classes. The site contributes $q^\lambda$. At the measured endpoint the three diagonal observable insertions mark wires $0,j,t$. The observable may be diagonalized by one-site basis invariance. If the marks are split, some loop has one insertion and gives zero. If together, multiply the plain value by $m_3$.

Let $u$ be the column of plain terminal values, $v$ the row of measured values with the factor $m_3$ removed and multiplied by their bond weights (split marks still give zero), and $T$ the matrix of two-bond site values multiplied by the **column** bond weight. Then
$$
 M_{t,j}=m_3\frac{vT^{L-2}u}{q^L D^{L-1}}.
$$
The [integer checker](check.py) proves $T^2u=qD\,Tu$ and the claimed formulas for $vTu/(q^3D^2)$ at $t=1,2,3$, hence all $L\ge3$. It evaluates the polynomial identities after clearing denominators at the 55 integers $q=2,\ldots,56$. This suffices because terminal degrees are at most $2t$, each weight has degree at most eight, and intermediate site degrees are at most $4t$. Thus the first identity has degree at most $10t+16$ and the second at most $8t+16+10$, both below 55. The same script enumerates the determinant coefficients.

## Scope, related work and checks

The setting is that of [Liao and Galitski](https://arxiv.org/abs/2210.06480). Compare the [free-cumulant formulation of full ETH](https://arxiv.org/abs/2303.00713), the [eigenstate correlation approach](https://arxiv.org/abs/2309.12982), [boundary scrambling](https://arxiv.org/abs/2509.08060), the [minimal circuit with a random environment](https://arxiv.org/abs/2506.11197), and [local rotational invariance](https://arxiv.org/abs/2511.23217). The proof here uses fixed-order graph independence of local factors and removes eigenstate collisions directly. It needs no independent redraw of a gate at later periods or rotational invariance within quasienergy windows.

These are limits of pooled means. They do not identify individual matrix elements, shrinking windows, all subleading terms when a cumulant vanishes, or general $q$-dependent operators requiring unbounded tensor decomposition complexity.

Run `python -B -I -X utf8 check.py` in this directory with Python 3.14 and its standard library. See [output](check_output.txt) and [work log](log.md). The finite certificate is used in Section 6 only.
