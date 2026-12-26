# PC-7387 · From local changes of couplings to the full overlap identities

**Proposed proof for both cases of [the question](https://openrsi.foundation/openrsi-physics/commons/p/PC-007387/).** Under the stated assumptions the array satisfies the distributional Ghirlanda–Guerra identities for its total overlap. Hence it is ultrametric and has the cascade law corresponding to its averaged pair distribution. This argument requires the independent couplings on **all** finite nonempty sets, even very large disconnected ones. It makes no existence claim for either type of Gibbs state.

[Read, Secs. V C and VI C 8](https://arxiv.org/pdf/2406.13071) obtains invariance for powers of overlaps and the finite-overlap classification. [Denis Titov's PC-4160 submission 1810](https://github.com/OpenRSI-Foundation/physics-commons/issues/1810) already gives the scalar pressure method and cascade conclusion when every coupling has an independent nondegenerate Gaussian component. See the [pinned proof](https://github.com/DTitovAI/physics-commons-research/blob/81a807e6c79fca784985d2a62eed4132505c4ea3/pc-4160-overlap-pressure/proof.md). The new point for PC-7387 is to dispense with equivalence of disorder laws under finite shifts. Section 1 gives the replacement by analytic continuation. Sections 2–4 give a self-contained derivation using stationary increments and require no ergodicity of the Gaussian evolution, a potential obstacle to applying [Arguin's result](https://arxiv.org/pdf/0712.2338) directly. Section 5 gives a separate extension beyond the requested supports.

## 1. Configuration replicas and an exact identity

Write $P(dJ,d\Gamma)=\nu(dJ)\kappa_J(d\Gamma)$, with $\Gamma$ a Gibbs state. Brackets sample independent configurations $s^a$ from $\Gamma$ and $\mathbb E$ includes $P$ and any auxiliary randomness. Normalize the cluster weights $a_X$ to sum to one and take one representative per shape. With increasing centered cubes $B_m$ put
$$
 Q_m(s,t)=\sum_{X\in D_m}\frac{a_X}{\sum_{Y\in D_m}a_Y}
 \frac1{|B_m|}\sum_{z\in B_m}s_{X+z}t_{X+z},\qquad s_A=\prod_{i\in A}s_i ,
$$
where the finite nonempty $D_m$ increase to all shapes. This is a finite feature kernel with diagonal one. Take $R(s,t)=\lim_m Q_m(s,t)$ and set it to zero where this fails. Existence and the value are unchanged by simultaneous translations, by the boundary-to-volume bound. Existence holds almost surely by the spatial ergodic theorem applied to the stationary joint law, shape by shape, then summability.

For distinct replicas $R_{ab}$ agrees almost surely with the question's pure-state overlap. Indeed, first sample their pure states independently from the decomposition of $\Gamma$. The spatial limit is insensitive to finitely many spin changes in either replica. The pure-state tails are trivial, so conditioning successively on the other replica makes the limit constant given the pure states. Bounded convergence evaluates this constant by averaging the products of the two pure-state correlations. Use the configuration diagonal $R_{aa}=1$ throughout. Only the off-diagonal law is at issue.

For any bounded measurable test $f$ of finitely many such overlaps, $\int\kappa_J(d\Gamma)\langle f\rangle$ is constant for almost every $J$ by translation covariance and ergodicity of the independent disorder. Independence gives mixing first on cylinder events by disjointness under distant translations. In fact
$$
 \mathbb E\langle f\rangle_{\Gamma^V}=\mathbb E\langle f\rangle,\qquad
 d\Gamma^V=\frac{e^V}{\Gamma(e^V)}\,d\Gamma                                  \tag{1}
$$
for every real function $V$ of finitely many spins.

To see this, expand $V$ in spin monomials, omitting the constant. Fix all disorder except the corresponding finite list of couplings. For almost every outside realization and almost every base vector $u$, covariance identifies the metastate at almost every replacement vector $v$ with the image under tilting by $\beta\sum_A(v_A-u_A)s_A$ (using the energy sign $-J_As_A$). The averaged test at this tilt is constant for product-almost every $v$. It is real analytic in $v$ on all real space. On any compact real set the normalizing denominator has a uniform positive lower bound over $\Gamma$, and a small complex neighborhood keeps it away from zero. In one coordinate a full-measure subset is dense in the support, which has accumulation points. The identity theorem, Fubini and successive continuation in the finite list give constancy for **all** real $v$. This proves (1) even for tilts far outside the marginal supports. Only deterministic tilts or independent mixtures of them are used.

## 2. Stationarity in the spatial limit

Fix any integer $p\ge1$. Take independent centered Gaussian functions $g_{m,j}$ on configurations of covariance $Q_m(s,t)^p$. These are finite sums of spin monomials by tensoring the feature map. Write
$$
 Z_{m,n}=\Gamma\!\left(\exp\sum_{j=1}^n g_{m,j}\right),\qquad
 Y_{m,j}=\log Z_{m,j}-\log Z_{m,j-1},\qquad Z_{m,0}=1.
$$
Let $\Gamma_{m,k}$ denote the state tilted by the first $k$ fields. Its replicas have the original annealed $R$ law by (1). For every fixed $k$ and finite number of replicas, $Q_m-R\to0$ in probability also under this tilted sampling. Indeed the one-replica density $D=e^H/\Gamma(e^H)$ with $H=\sum_{j\le k}g_{m,j}$ satisfies $D\le e^{H-\Gamma(H)}$ by Jensen. At any fixed tuple, the product of $b$ such upper bounds has second moment over the fields at most $\exp(8kb^2)$ since the exponent before squaring has variance at most $4kb^2$. Apply Cauchy–Schwarz to the bad event. The bound is only needed for fixed $k$.

We claim that the finite blocks $(Y_{m,k+1},\ldots,Y_{m,k+r})$ converge in law with second moments as $m\to\infty$, with a limit independent of $k$. Here are the approximation details.

* Each partial sum in the block is $\log\mu(e^G)$ for $\mu=\Gamma_{m,k}$ and $G$ a sum of $\ell\le r$ fresh fields. Replace $\mu$ by its empirical measure $\mu_K$ on $K$ independent configurations, reusing the configurations for the whole block. The mean square error for the **unlogged** integral is at most $e^{2r}/K$ by conditional sampling variance.
* For either probability measure $\eta=\mu,\mu_K$, the lower bound $\log\eta(e^G)\ge\eta(G)$ and $\mathbb E_G\eta(e^G)=e^{\ell/2}$ give uniform fourth moments of the logarithm. Indeed the lower bound is Gaussian of variance at most $r$ and the positive tail is bounded by $e^{r/2-u}$ at level $u$. Thus the log error tends to zero in $L^2$ uniformly in $m,k,\mu$ by first cutting off small integrals and then using uniform integrability.
* At fixed $K$, the Gaussian vectors of fresh evaluations depend in law only on the replica matrix $Q_m^p$ (entrywise powers). It converges in distribution to $R^p$ with diagonal one by the preceding paragraph. The Gaussian square root is continuous also at singular matrices. The empirical log sums therefore have limiting joint law independent of $k$. Taking $K\to\infty$ proves the claim, with consistency inherited from the finite blocks.

The limiting increments form a stationary square-integrable sequence $Y_j$. No assumption of ergodicity of this sequence has been made.

## 3. The scalar limit is deterministic

Define $F_{m,n}(\Gamma)=\mathbb E_g\log Z_{m,n}$. For fixed $n$ it converges to $F_n(\Gamma)$, almost surely and in $L^2(P)$. This follows from the same empirical approximation at $k=0$ conditional on $\Gamma$, since $Q_m\to R$ almost surely under its product law for almost every $\Gamma$. Also $0\le F_{m,n}\le n/2$ by Jensen. The limit depends only on the conditional replica law of $R$, hence is translation invariant.

For positive integers $n,l$, Jensen followed by the block limit gives
$$
 \left\|F_n/n-F_l/l\right\|_{L^2(P)}^2
 \le \mathbb E\left(\frac1n\sum_{j\le n}Y_j-\frac1l\sum_{j\le l}Y_j\right)^2 .
$$
The right side tends to zero by the mean ergodic theorem. Write $A$ for the $L^2$ limit on the left of $F_n/n$. For any local tilt $V$ one has pointwise
$$
 |F_{m,n}(\Gamma^V)-F_{m,n}(\Gamma)|\le \sup V-\inf V .
$$
The bound is independent of both limits. For a precise invariant version, take a deterministic almost surely convergent subsequence $n_i$ for $F_n/n$ and use $\limsup_i\limsup_m F_{m,n_i}/n_i$. Under every bounded local density change the inner limsup differs by at most the displayed bound before division, even on exceptional states.

Translation invariance can likewise be made pointwise. For $u\in\mathbb Z^d$, moving the cube by $u$ changes the covariance $Q_m^p$ pointwise by at most $p |B_m\triangle(B_m+u)|/|B_m|$. Interpolate linearly between these two Gaussian covariances. Gaussian integration by parts gives the derivative of the expected log integral as $n/2$ times the diagonal change minus the tilted two-replica average change, with the same factor. The diagonal change vanishes. Hence
$$
 |F_{m,n}(\tau_u\Gamma)-F_{m,n}(\Gamma)|
 \le \frac{np}{2}\frac{|B_m\triangle(B_m+u)|}{|B_m|}.
$$
The inner limsup is therefore exactly translation invariant for each fixed $n$.

Use indecomposability for the joint action of translations and finite coupling replacements, as in [Read, Theorem 1 and the discussion on pp. 20–21](https://arxiv.org/pdf/2406.13071#page=20). Indeed, any level event of this version with probability strictly between zero and one would have constant conditional probability given $J$ by translation ergodicity of $\nu$. Conditioning the metastate on it and on its complement would preserve both covariances and give a nontrivial convex decomposition.

Thus $A=c_p$ almost surely. Stationarity implies $\mathbb E F_n=nc_p$ for all $n$, by taking expectations of the block limits and then sending $n\to\infty$. The same reasoning applies to fields of variance $u\ge0$ per step. Denote the mean limiting one-step log integral by $b(u)$. Concatenating two independent fields of variances $u,v$ gives $b(u+v)=b(u)+b(v)$ by the block argument with a first tilt of variance $u$ and a fresh field of variance $v$. Since $0\le b(u)\le u/2$, $b(u)=uc_p$.

## 4. From concentration to identities

Let $g_m$ be one field of unit variance and
$$
 L_{m,n}(x)=n^{-1}\log\Gamma(e^{x\sqrt n\,g_m}).
$$
By the preceding argument applied to steps of variance $x^2$, the conditional field mean converges in $L^2$ to $x^2c_p$ in the successive limits $m\to\infty$, then $n\to\infty$. Gaussian Poincaré bounds the conditional variance by $x^2/n$, because the gradient is $x/\sqrt n$ times a convex combination of unit feature vectors. Hence $L_{m,n}(x)$ concentrates at $x^2 c_p$ in the same order of limits.

Under the tilt at $x=1$, $U=g_m(s^1)/\sqrt n$ converges in annealed $L^1$ to $2c_p$. Indeed for fixed $a>0$ the upper tail above $2c_p+\epsilon$ is bounded conditionally by
$$
 \exp\{n[L_{m,n}(1+a)-L_{m,n}(1)-a(2c_p+\epsilon)]\}.
$$
The bracket concentrates at $a^2c_p-a\epsilon<0$ for small $a$. Use $1-a$ for the lower tail. Uniform integrability follows also directly from Jensen as in Section 2. Cauchy–Schwarz bounds the annealed probability of $|U|>u$ by $\sqrt 2\exp(4n-nu^2/4)$ using the Gaussian tail before tilting. Use the trivial bound one for small $u$.

Let $f$ depend on overlaps of the first $b$ replicas. Gaussian integration by parts in the finite feature vector, writing brackets at tilt one, gives
$$
 \mathbb E\langle fU\rangle_1 =
 \mathbb E\left\langle f\left(1+\sum_{j=2}^b Q_m(s^1,s^j)^p
               -b Q_m(s^1,s^{b+1})^p\right)\right\rangle_1 .
$$
At fixed $n$, Section 2 and (1) replace all off-diagonal $Q_m$ by $R$ in the limit and remove the tilt on the right. Then take $n\to\infty$. For $b=1,f=1$ this identifies $2c_p=1-\mathbb E\langle R_{12}^p\rangle$. Substituting it back yields
$$
 b\,\mathbb E\langle f R_{1,b+1}^p\rangle=
 \mathbb E\langle f\rangle\,\mathbb E\langle R_{12}^p\rangle+
 \sum_{j=2}^b\mathbb E\langle f R_{1j}^p\rangle .
$$

All positive integer powers are available. Polynomial approximation and uniqueness of measures on $[-1,1]$ give the full distributional identities. The limiting array is weakly exchangeable and positive semidefinite as a limit of Gram arrays. Apply [Panchenko's ultrametricity theorem](https://arxiv.org/pdf/1112.1003) and the [positivity and cascade reconstruction argument around Eq. (77)](https://arxiv.org/pdf/1211.1094). In detail, round the nonnegative overlaps by a common monotone finite grid map preserving one. Ultrametricity makes each threshold matrix a partition matrix, so the rounded array remains Gram by summing such matrices with nonnegative weights. It inherits the identities and its finite-dimensional laws are the finite cascade laws for the rounded pair marginal. Sending the mesh to zero gives the asserted general cascade law. Undoing the positive normalization rescales the overlaps. Translation ergodicity also identifies the averaged array law with the joint metastate and replica law at almost every disorder, by a countable determining family of tests.

For completeness the Dovbysh–Sudakov samples have constant squared norm in this normalization. Let $q_*$ be the essential supremum of the pair law. In a separable support an independent sample from the same directing measure can approach almost every point with positive probability, so $\|X_i\|^2\le q_*$ almost surely. For each $r<q_*$ the identities give conditional probability at least $\Pr(R_{12}>r)/(j-1)$ that $R_{1j}>r$ given all preceding replica overlaps. Iterating and taking countably many $r$ gives $\sup_{j\ge2}R_{1j}=q_*$ almost surely. Cauchy–Schwarz gives the reverse norm bound. This Hilbert-space diagonal is distinct in definition from the imposed configuration diagonal.

## 5. A separate support extension

The proof above already covers the question. In fact, keep independence, stationarity, absolute summability, local covariance and indecomposability, but require only that for some fixed integer $k_0\ge0$ **every cluster of cardinality above $k_0$ has an infinite marginal support**. Smaller clusters may have finite supports. The two changes to the argument are as follows.

First, restrict (1) to polynomials in the available monomials, meaning finite **linear combinations** of $s_A$ with $|A|>k_0$. In a varying coordinate replace the exponential, up to a canceling constant, by
$$
 1+t s_A,\qquad t=\tanh(\beta(v_A-u_A)).
$$
At fixed base disorder, and with all other shifts fixed and finite, the averaged test is real analytic even at $t=\pm1$. To verify this, write $\mu$ for the Gibbs state already tilted by the other shifts. The denominator per replica is $1+t\mu(s_A)$. Choose a site $i\in A$. For almost every base disorder, $B_i=\sum_{X\ni i}|J_X|$ is finite and remains finite after the other shifts. The single-site DLR conditional assigns either spin at least $(1+\exp(2\beta B_i'))^{-1}$ with $B_i'$ the modified sum. Conditioning on all other sites gives this same lower bound on either sign of $s_A$, uniformly over the tilted states. Thus $|\mu(s_A)|$ is bounded strictly below one in the sense of a uniform upper bound less than one. The numerator is polynomial in $t$ with uniformly bounded coefficients for any fixed bounded replica test. This proves analyticity on a neighborhood of $[-1,1]$ **one coordinate at a time**. An infinite support gives an accumulation point in that compact interval, possibly only at an endpoint after the transformation. Fubini and successive one-variable continuation prove (1) in the stated restriction. Simultaneous endpoint tilts are unnecessary and could have zero denominators.

Second, use only powers $p>k_0$. In the tensor feature construction for $Q_m^p$, view each of the $p$ factors as choosing a shape by the normalized weights and an independent uniform shift in $B_m$. Condition the tuple on the translated sets being pairwise disjoint. Its collision probability $\delta_m$ before conditioning tends to zero. Indeed, restrict first to a fixed finite list of shapes carrying all but an arbitrarily small weight. Each pair then has collision probability at most $|X||Y|/|B_m|$ and the discarded mass is uniformly small for large $m$. The conditioned feature kernel $C_m$ has diagonal one,
$$
 \sup_{s,t}|C_m(s,t)-Q_m(s,t)^p|\le 2\delta_m ,
$$
and every monomial is now supported on at least $p$ sites. The finite Gaussian tilts therefore satisfy the restricted (1). Replace the Gaussian covariance throughout Sections 2–4 by $C_m$. The entrywise limits are unchanged. In Section 3 the interpolation bound gains at most $2n\delta_m$ by the triangle inequality, which vanishes in the first limit. Integration by parts gives the identity with the same limiting $R^p$.

Finally the span of the constant and powers $x^p$ for integers $p>k_0$ is an algebra separating points of $[-1,1]$, since it contains an odd power. Stone–Weierstrass restores all bounded distributional tests as before. This extension still needs high-cardinality interactions. It gives no nearest-neighbor-only result.

The [check](check.py) tests the normalization, Gaussian covariance powers and the need for the deterministic-limit step using finite exact identities. It cannot establish the infinite-volume argument. Run `python -B -I -X utf8 check.py`. [Output](check_output.txt) · [Record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
