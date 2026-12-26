# PC-7729 · A polynomial algorithm using one interval at a time

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007729/)

**Claim.** There is a deterministic classical construction of the requested MPS in polynomial bit time. Use the usual explicit encoding by complex rational local matrices and rational tolerance. All exponents may depend on the fixed promises $d,k,g,J_0$, $\eta>2$ and $\Delta>0$. No uniform efficiency as $\eta\downarrow2$ or $\Delta\downarrow0$ is claimed.

The key is to construct only a list of possible actions on **one** interval for each use of the ground-state filter. A weighted Dyson expansion, a local Taylor expansion within short time bins and a connected-set count give a polynomial list. The list consists of forward evolutions interrupted by product contractions. We apply these to individual MPS and reset the bonds of the resulting space before the next merge. Neither a global real-time MPO in operator norm nor a recursive expansion of the exterior is needed.

### Antecedents and scope

* We use the uniform entropy bound in [Kuwahara and Saito, Supplementary Theorem 1](https://arxiv.org/pdf/1908.11547). Their fixed-body interaction, local strength and separated-interval assumptions hold here after constant rescaling. For their (S.3), fixing a site $i$ and diameter $r\ge1$ forces some other site to lie at distance at least $r/2$ from $i$. Thus the sum at fixed $i,r$ is bounded by $2J_0\sum_{s=\lceil r/2\rceil}^{r}s^{-\eta}=O(r^{1-\eta})$, with exponent $\eta-1>1$. Separately, for (S.15) the sum between any two intervals at separation $r$, also within any restriction of the interaction, is bounded by a constant times $\sum_{s\ge r}s^{1-\eta}=O(r^{2-\eta})$ by charging pairs. Entropy across an interval and both exteriors is bounded by twice the prefix bound by subadditivity and purity.
* [Kim et al.](https://arxiv.org/abs/2509.12014) prove polynomial MPS approximability and efficient dynamics results. We include our own precision arguments, including a deduction of the needed Schmidt tails from the entropy bound and the filter.
* We build on the balanced viable-space recursion, geometric filter, Cayley steps and constant-dimensional exterior compression of [Bo Chen, PC-3766 #1005](https://github.com/OpenRSI-Foundation/physics-commons/issues/1005), [pinned manuscript](https://github.com/bochencs/pc3766-1d-powerlaw-ground-state-algorithm/blob/906612b28beba7f73a7374c49f6f1a15cb900852/main.tex). See also [the refined history analysis by Xinglang Zhang and Zhiqing Cui in #1839](https://github.com/OpenRSI-Foundation/physics-commons/issues/1839). Those two-body constructions have quasipolynomial time bounds. Below, the history enumeration, application and bond reduction together are what give a polynomial bound for fixed $k$.

### 1. Parameters and the filter

Discard scalar empty-support terms. Let $M\ge1$ be an integer of order $O(n)$ bounding the sum of norms, $\gamma$ a fixed rational in $(0,\min(1,\Delta)]$, and $N=2+n+L+\lceil1/\varepsilon\rceil$ for input bit length $L$. All constant upper bounds below can be enlarged to integers, using a rational exponent strictly between 2 and $\eta$ in the estimates. Put

$$
a=\frac{\gamma\varepsilon^2}{10^5 M}.
$$

Write $E,\Omega$ for the unknown ground energy and unit vector. For any inverse-polynomial target $b$ use $Q=\lceil 8M/\gamma\rceil$ and

$$
 F_b=\left(\frac1Q\sum_{j=0}^{Q-1}e^{-ij(H-E)/M}\right)^u,\qquad
 u=\lceil\log_2(1/b)\rceil .
$$

At excited energies the phase increment is between $\gamma/M$ and $2$. The geometric average has modulus at most $\pi M/(Q\gamma)<1/2$, hence $\|F_b-|\Omega\rangle\langle\Omega|\|\le b$. Expanding gives a combination of $e^{-itH}$ with absolute coefficient sum one, polynomially many times $t=j/M$ and maximum time $T=O(\log N)$. Only the times enter the algorithm.

### 2. A polynomial list across an interval

For any interval $I$ and exterior $O$, write $H=H_I+H_O+V$ with $V$ crossing. For each time above and inverse-polynomial tolerance $b$ we construct a polynomial list of words $A_h$ on $I$ such that there **exist** operators $B_h$ on $O$ with

$$
 \left\|e^{-itH}-\sum_h A_h\otimes B_h\right\|\le b,\qquad
 \|A_h\|\le1,\qquad \sum_h\|B_h\|\le W=\exp(O(T+1)).
$$

A word consists of free $H_I$ evolutions for nonnegative rational times of total duration $t$, interrupted by $O(\log N)$ tensor products of single-site matrix units and identities. We give computable upper bounds for $W$ and the enumeration below.

Expand every local term into product matrix units, increasing the sum of absolute weights by at most $d^{2k}$ relative to its norm. Give a term of diameter $r$ integer cost $c(r)=1+\lceil\log_2(1+r)\rceil$. Weight absolute coefficients additionally by $2^{\theta c(r)}$ for a fixed rational $0<\theta<\eta-2$. There are constants $G,C\ge1$ bounding the weighted sums incident to any one site and crossing either boundary of $I$, respectively. For incidence, charge a second site at distance at least $r/2$ from the given site, bounding the sum by a constant times $g+J_0\sum_{s\ge1}s^{\theta-\eta}$. For crossing, charge the extremal pair, with at most $2r$ such pairs of length $r$ straddling a boundary. This costs a constant times $J_0\sum_{r\ge1}r^{1+\theta-\eta}$.

Use the interaction picture for $H_I+H_O$. The order-$m$ Dyson integral is over $0<s_1<\cdots<s_m<t$, with later operators on the left, followed on the left by free evolution to time $t$. Each crossing choice has an inside product $A$ and an outside product of norm one, each conjugated in its own subsystem at $s_j$. Leave the entire outside dependence untouched. Divide time into bins of rational width $\delta$ with $2kG\delta\le1/2$. For $s=v+x$ with bin start $v$ expand just the inside factor as

$$
 e^{ivH_I}\left(\sum_{p\ge0}\frac{(ix)^p}{p!}
 \operatorname{ad}_{H_I}^p A\right)e^{-ivH_I},
 \qquad \operatorname{ad}_H A=[H,A].
$$

At step $\ell$ of a nonzero commutator history, the new term must meet the current support of at most $k\ell$ sites. Expand the two orders separately. The weighted coefficient sum for $p$ steps is at most $(2kG)^p p!$ before the Taylor factor. Each resulting nonzero product is again a string of matrix units and identities. Including the Taylor factor and summing over $p$ costs at most 2. This proves absolute convergence with the weights, even though the full $\|H_I\|$ can be extensive.

Charge the total cost $D$ of all crossing and attached commutator terms. The full sum of norms integrated with weights $2^{\theta D}$ is bounded by

$$
 \sum_{m\ge0}(2Ct)^m/m!\le e^{2CT}\le W,
 \qquad W=2^{\lceil 4C(T+1)\rceil}.
$$

Discard $D>K=\lceil\theta^{-1}\log_2(W/b)\rceil$, rounded upwards as necessary. The norm error is at most $b$. After multiplication the bin starts are ordered, so adjacent opposite free evolutions cancel to give forward time differences. Integrating scalars and exterior factors for equal inside words gives the asserted $B_h$ bound. No integral has to be computed.

**Counting without enumerating commutator orders.** A direct ordered enumeration could cost a factorial. Instead use these codes, allowing extra words.

1. Encode each crossing support of diameter $r$ by boundary choice and at most $k$ signed offsets of size at most $r+1$ from that boundary. This costs $O_k(c(r))$ bits with self-delimiting integers. Its inside sites are roots.
2. During any attached history, connect each newly encountered site to one already encountered site of the term that introduced it. This gives a rooted forest. A term of diameter $s$ creates at most $k$ edges of length at most $s$. Encode the **resulting forest** by depth-first walks, using signed offsets on descent and a return symbol on ascent. Include the final identity or matrix unit at every visited vertex. Revisited sites in the history require no new code. The codes have length at most a fixed multiple of the insertion's total cost, including its roots. For instance use a unary length followed by magnitude bits and a sign for each offset, two control bits per descent or return, fixed-length site labels, and root and insertion separators. Enlarging the multiplier to $100(k+1)^2(1+\lceil\log_2(d+1)\rceil)$ suffices.
3. Concatenate the insertion codes. Bin indices require only a nondecreasing sequence of $m\le K$ numbers among $O(1+T/\delta)$ bins, encodable with a unary advance and an event symbol in $O(m+1+T/\delta)$ bits.

Enumerate binary strings up to these lengths, dropping invalid codes. Every required inside word occurs, and the list length and construction time are polynomial. There is no extra choice of one of $n$ sites per event. The estimate on $B_h$ applies to a representation on the list by assigning unused words zero.

**Schmidt tail needed later.** Across any interval the entropy bound $S_*$ gives a product vector with overlap at least $c_*=\exp(-S_*/2)$ with $\Omega$ by the largest Schmidt probability. Apply the filter with $b\le c_* z/2$ and the above expansions to this vector and divide by its ground amplitude. The result has distance at most $z$ from $\Omega$ and Schmidt rank at most the total list length, polynomial for inverse-polynomial $z$. Thus a known polynomial upper bound $R(z)$ suffices for each cut separately. This argument is existential and uses no product-vector search. One can use any fixed smaller rational lower bound on $c_*$.

### 3. Applying a word in polynomial bit time

Given a unit MPS of polynomial bond $D_0$ on $I$, each word can be applied to vector error $\rho$ inverse polynomial. The algorithm will only need inputs given by rational arrays with a possible single exact normalization. The polynomial cost may depend on the input bond. Section 5 prevents feedback of this dependence into the next level.

For a free segment of duration $s$, use first-order steps with step length $h=s/m'$, applying each term once by the unitary Cayley gate

$$
 (1-ihh_Z/2)(1+ihh_Z/2)^{-1}.
$$

Its difference from the identity has norm at most $h\|h_Z\|$, and its linearization error at most $h^2\|h_Z\|^2/2$. For $hM\le1$, expanding the product gives a one-step error at most $3h^2 M^2$ including the exact exponential remainder. Take $h\le\rho/[12M^2(T+1)]$ as well, so the telescoped error is at most $\rho/4$. All gates are rational and the number is polynomial.

At every prefix of this untruncated circuit, across every spatial cut, the nuclear norm of the state matricization is at most

$$
 B=\sqrt{D_0}\exp(C T).
$$

Indeed the initial bound follows by Cauchy-Schwarz. One-sided unitaries and product contractions do not increase it. A crossing gate contributes a factor at most $1+d^{2k}h\|h_Z\|$ by expanding its difference from the identity. The sum over steps obeys the same crossing bound used in Section 2. Use rounded upper bounds for $B$.

After each gate sweep over all internal cuts, truncating the current matricization at singular value $\tau$. Let $P$ count all truncations plus all gates plus one. At any truncation let $X$ be the current array and $Y$ the corresponding **untruncated** state. If $R$ is the discarded SVD part then

$$
 \|X-R-Y\|_F^2
 =\|X-Y\|_F^2-\|R\|_F^2+2\operatorname{Re}\langle R,Y\rangle
 \le\|X-Y\|_F^2+2\tau B.
$$

This squared-error estimate avoids multiplying the distance at each truncation. Take $\tau\le\rho^2/(128 P B)$ of inverse-polynomial size. The accumulated distance from truncations is at most $\sqrt{2P\tau B}$, plus additive numerical errors (use $\sqrt{(x+y)^2+c}\le\sqrt{x^2+c}+y$). Keep their sum below $\rho/4$. The norm stays below 2, so a truncation retains at most $4/\tau^2$ singular values. A single gate multiplies any rank by at most $d^{2k}$. A cut SVD truncation does not raise ranks elsewhere, since it can be implemented on either side. This remains true for the implementation below with the retained factors represented through the existing left and right bond spaces.

### 4. Numerical primitives

We spell out precision details because near-linear dependence of a viable list need not be controlled by the gap. Polynomial time here includes bit growth. All required distances are inverse polynomial.

* Exact contractions of polynomial-size rational MPS have polynomial bit lengths. Clear denominators per tensor and use the sum of their bit lengths plus the logarithm of the number of paths. Inner products, Gram determinants and elimination have polynomial heights by determinant bounds. For a rational list, select independent columns and subtract exact orthogonal projections onto earlier spans using their Gram inverses. The orthonormal basis consists of rational combinations divided individually by square roots of positive rationals. Use the original Gram matrices, avoiding recursive height growth.
* To expose a cut, take orthonormal frames for the prefix and suffix column spaces of the virtual bonds by this same procedure, computing overlaps by contraction. Successive prefix frames are nested in the preceding frame tensored with a physical site. Thus the left isometries are overlaps between adjacent frames. The suffix has the reverse representation. Entries are rational times square roots of rationals of polynomial height. The central matrix is obtained by contraction with the frames. Round its entries to give any prescribed Frobenius error $\xi$ in polynomial time. For a list use a common prefix frame and a right direct sum of suffix frames carrying the list index. Construct each frame from unnormalized rational columns, restoring any single normalization of each list member only at the center. Thus even for the stacked matrix in Section 5 each center entry can be approximated separately before the purely rational SVD input is formed.
* For a polynomial-size rational matrix one can compute an SVD to prescribed accuracy with exact threshold decisions **on that matrix**. For clarity, isolate the distinct roots of the Gram characteristic polynomial, use rational elimination over each real algebraic root to find its kernel and orthogonalize within that kernel before taking square roots for normalization. Compute the other vectors by multiplication and division by the nonzero singular value. The usual polynomial-time univariate real-root isolation and sign tests suffice. Minors have polynomial degree and coefficient bit length after clearing denominators. Projection formulas by Gram inverses within a single eigenspace use ratios of such minors, with polynomial heights by determinant expansion. Nonzero values are bounded below by $2^{-\mathrm{poly}(N)}$ by algebraic root separation or the resultant bound after removing common factors. Thus polynomially many precision bits suffice. Different eigenvalues need never be combined in one number field, since individual normalized factors can be rounded before summation.
* In Section 3 replace the exact central matrix by the rounded matrix in the exact orthonormal frames before each truncation. This perturbs the vector by at most $\xi$, leaving the norm and both surrounding bond bounds under control. Apply the displayed discarded-part inequality to this perturbed $X$. Store the retained factors with the left and right isometries rounded to dyadics. All tensors can be chosen of operator norm at most one in their isometric orientation except the center, of Frobenius norm at most 2. Rounding each to Frobenius error $\xi/(20n)$ costs at most $\xi$ in vector error by telescoping and $(1+\xi/(20n))^n\le e^{\xi/20}$. This resets the stored bit lengths independently of the incoming heights. Use $\xi\le\rho/(16P)$ throughout. These operations may also be used to round an individual normalized MPS without increasing its bonds.
* A Ritz minimum on a rational list to additive energy error $\lambda$ is available by exact bisection on the restricted pencil $H'-xG'$ with independent columns and positive Gram matrix $G'$. A negative direction at the upper endpoint gives a rational combination. Rational Hermitian elimination by congruences finds one, including the zero-diagonal case by a two-coordinate pivot. Equivalently take a maximal positive definite principal block by positive diagonal Schur pivots. A negative diagonal in the remainder or a nonzero off-diagonal with vanishing diagonals gives the direction, lifted by the block inverse. All these entries are ratios of polynomial-size minors. Start with strict exterior endpoints using the known norm bound. A vector can be normalized exactly by one scalar and rounded as above.

### 5. Merging and resetting

Call an interval list viable if its span $S$ satisfies $\|(1-P_S)\Omega\|^2\le1/16$, extending projectors by identity. Leaves use full one-site bases. At a binary merge the product of the child spaces has squared loss at most $1/8$ by the commuting union bound. Let $U$ denote this product space and $q$ its dimension.

Put $a'=a/(16n)$ to budget for all prefix projections. Use Sections 1 and 2 with $b=a'/32$. On each member of an exact orthonormal basis of $U$ apply every inside word for every filter time to accuracy $\rho=a'/(32qW)$. Store the resulting rational MPS and call their span $S$. For $X=P_U\Omega$ the sum of norms of its exterior coefficient vectors in this basis is at most $\sqrt q$. Thus some vector in $S\otimes\mathcal H_O$ is within

$$
 2b+\rho W\sqrt q
$$

of $\Omega\langle\Omega,X\rangle$, and the amplitude is at least $7/8$. In particular $\|(1-P_S)\Omega\|\le a'/4$. No coefficients of this witness enter the algorithm.

The dimension $D$ of $S$ is bounded by $q$ times the total list length, **independently of the incoming bonds**. We now reduce the bonds independently as well. Use the exact orthonormal basis $s_i$ of $S$. Put

$$
 z=(a/(16n))^2,\qquad R_*=R(z),\qquad
 \sigma=z/\lceil\sqrt{R_*}\rceil .
$$

For every proper nonempty prefix $J$ of $I$ form the matrix with rows on $J$ and columns on $(I\setminus J,i)$ given by stacking the $s_i$ horizontally. Its squared Frobenius norm is $D$. Choose a prefix projection $P_J$ of rank at most $4(D+1)/\sigma^2$ such that the residual matrix has operator norm at most $\sigma$. In the exact common frames, rounding the center to Frobenius error at most $\min(\sigma/4,1/(4\sqrt{D+1}))$ and retaining singular values above $\sigma/2$ suffices. Use the exact isometries for this rounded center in the following estimate.

For $X=P_S\Omega=\sum_i s_i\otimes w_i$, put $Y=(1-P_J)X$. As a matricization across $J$ versus everything else, $Y$ has operator norm at most $\sigma$, since the map $i\mapsto w_i$ has Frobenius norm at most one. Also $\|Y\|\le1$. Approximate $\Omega$ across this same **interval** by its best rank-$R_*$ truncation, with error at most $z$ and nuclear norm at most $\sqrt{R_*}$. Consequently

$$
 \|Y\|^2=\langle X,Y\rangle
 \le \sqrt{R_*}\sigma+z+(a'/4)\|Y\|.
$$

The last term uses $\|X-\Omega\|\le a'/4$. The quadratic bound gives $\|Y\|\le \sqrt{2z}+a'/4<2a'$.

Apply all the $P_J$ to the original list, longest prefix first. The product differs on $X$ from $X$ by at most $\sum_J\|(1-P_J)X\|\le 2na'$ by telescoping against the identity. Implementation uses the prefix isometries $V_j$ with $P_j=V_jV_j^\dagger$. The tensors are $V_1$, the adjacent overlaps $(V_{j-1}^\dagger\otimes1)V_j$ and the final $(V_{|I|-1}^\dagger\otimes1)s_i$. This follows by multiplying the projectors in the specified order. The tensors are contractions and have the selected bond sizes, regardless of whether the prefixes are nested. Obtain each overlap by contraction in the original common prefix frames, rounding individual small matrices before multiplication to avoid adjoining many algebraic roots. All intermediary overlaps have norm at most one. Rounding the output MPS to vector error at most $a/(8D)$ per entry of the list uses Section 4. The same witness coefficients cost at most $\sqrt D$ in norm sum. The new rational span $S'$ therefore has $\|(1-P_{S'})\Omega\|\le a$. A one-site interval needs no prefix trimming.

### 6. Reducing the number of vectors

We give details of the exterior compression because it closes the polynomial recurrence. At each nonroot merge let $\nu=\gamma/1000$. Retain the first $r$ Schmidt terms of $\Omega$ across $I$, with discarded norm $\beta\le \nu/(4C)$. A constant cap on $r$ suffices by entropy, since the probability tail beyond $r$ is at most $S_*/\log(r+1)$. Enumerate every positive dimension up to the cap and the exterior dimension. Let $P$ project onto the retained exterior vectors. Among the local pieces $H_I,H_O,V$ only $V$ has a matrix element between $P\Omega$ and $(1-P)\Omega$, by Schmidt orthogonality on the other side. The eigenvalue equation gives

$$
 \frac{\langle P\Omega,(H-E)P\Omega\rangle}{\|P\Omega\|^2}
 \le C\beta/\sqrt{1-\beta^2}\le\nu.
$$

The normalized projection to $S'$ on the inside changes this normalized vector by at most $2a/\sqrt{1-\beta^2}\le 3a$ since the two projections commute. Its energy rises by at most $6Ma\le\nu$.

The true compression to this outside frame is unknown. Omit crossing terms of diameter greater than a fixed $R_0$ with sum of norms at most $\nu/4$, possible by Section 2. The rest of the crossing interaction acts on a constant-size boundary neighborhood. Combine it into a single matrix and expand in a fixed Hermitian inside basis on this neighborhood. Each exterior coefficient has norm bounded by a constant. Enumerate Hermitian grids for their $r$-dimensional compressions and for the $r$-dimensional compression of $H_O$, whose entries are bounded by $M$. Use a fixed rational mesh so the total rounding error is at most $\nu/2$ in operator norm (sum the fixed basis norms times twice $r$ times the mesh). There are polynomially many guesses. The good guessed operator differs from the true compressed Hamiltonian by at most $\nu$.

For every guess take a Ritz vector on $S'\otimes\mathbb C^r$ to energy error $\nu$. In the good case the lifted vector has excess energy at most $5\nu$, hence squared overlap loss at most $5\nu/\gamma$. Store all its inside components for **every** guess, rounding the normalized joint vector to vector error at most $1/100$ before splitting. Its bond is at most the sum of the trimmed list bonds times $r$ by direct sums. Viewing the extra index as a final site allows the rounding of Section 4. The distance from $\Omega$ to the output span tensored with the exterior is at most $\sqrt{5\nu/\gamma}+1/100<1/4$ by projecting onto the good unit vector and replacing it by its approximation. This proves viability.

### 7. Termination and resource bound

The number of output vectors per merge is bounded by the polynomial grid count times the constant dimension cap, independently of $S'$. Hence $q$ is bounded by a fixed polynomial at all levels. The word count fixes a separate polynomial bound on $D$, and the prefix thresholds then fix a polynomial on the **output bond**, independent of any input bond. The transient bonds in Section 3 are polynomial in these fixed bounds. Section 4 resets tensor bit lengths after truncations and before passing vectors to parents. Every exact contraction or Gram computation between resets has polynomial input length. This rules out iterating an increasing polynomial in the bond or in the bit length through the recursion. There are fewer than $2n$ nodes.

At the root use $S'$ directly, or the full site if $n=1$. Its normalized projection of $\Omega$ has energy excess at most $2Ma^2$. Take the Ritz minimum to error $\gamma\varepsilon^2/16$. For a unit output the optimized squared vector distance is bounded by twice the excess energy divided by $\gamma$, less than $\varepsilon^2/4$. Round the normalized output to error $\varepsilon/4$ if purely rational matrices are required. This proves the claimed guarantee.

If entries can instead be queried to arbitrary precision in polynomial bit time, round and Hermitian-symmetrize first with aggregate term norm error $e\le\min(n^{-\lceil\eta\rceil},\gamma\varepsilon^2/100)$. This increases the allowed $g,J_0$ by at most one. Weyl's bound leaves a gap at least $\gamma/2$, and the rounded ground state has original excess energy at most $2e$, hence optimized distance at most $2\sqrt{e/\gamma}$. Apply the rational algorithm to tolerance $\varepsilon/2$.

### Checks

Run `python -B -I -X utf8 check.py` with NumPy, SciPy and one BLAS thread. [Code](check.py) · [Output](check_output.txt) · [Research log](log.md). The tests check noncommuting inserted histories, the hard-truncation estimate and the ordering of nonnested prefix compressions on small arrays. They do not estimate the very large polynomial exponent or implement the full search.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
