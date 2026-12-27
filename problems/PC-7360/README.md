# PC-7360 · A volume-order variance lower bound and a local limit theorem in tall growing boxes

[Work record](log.md) · [Finite tests](check.py) · [Output](check_output.txt)

**Proposed partial result.** In a uniformly tiled rectangular box let $W=\mathrm{Tw}$ in the question's convention, $V=LMN$ even, and $\sigma^2=\mathrm{Var}(W)$. Reflection gives $W\overset{d}{=}-W$ by taking the extrusion direction parallel to the mirror plane. A possible color reversal changes both domino vectors together.

**I. All aspect ratios.** There are absolute $a,b>0$ such that, for all sufficiently large $\min(L,M,N)$, the law of $W$ is within $e^{-bV}$ in total variation of

$$
R_B+\mathrm{Binomial}(\lfloor aV\rfloor,1/2)
$$

with independent summands and integer $R_B$. In fact this decomposition holds exactly conditional on an event of probability at least $1-e^{-bV}$. Consequently, with $c>0$ independent of aspect ratio,

$$
\sigma^2\ge cV,\qquad
|\mathbb E e^{itW}|\le e^{-bV}+e^{-cVt^2}\quad (|t|\le\pi).
$$

In particular, $\sup_k\Pr(W=k)=O(V^{-1/2})$. Every subsequential weak limit on the question's scale has an independent Gaussian component of variance $a/4$.

**II. Tall boxes with a growing base.** Let $A=LM$. If $\min(L,M,N)\to\infty$ and

$$
A(L+M)=o(\log N),
$$

then $W/\sigma$ converges to the standard normal and, writing $\varphi$ for its density,

$$
\sup_{k\in\mathbb Z}\left|\sigma\Pr(W=k)-\varphi(k/\sigma)\right|\longrightarrow 0.
$$

This includes odd $A$ with even height. It allows, for example, $L=M=\lfloor(\log N)^{1/4}\rfloor$ along even heights. In this regime $\sigma^2/V=v_{L,M}+o(1)$ with an explicit variational formula and $c\le v_{L,M}\le C A\min(L,M)^2$, so the original convergence to a specified centered Gaussian of variance $v>0$ is equivalent to $\sigma^2/V\to v$. This last equivalence follows from the standardized CLT by subsequences, since diverging standard deviations in units of $\sqrt V$ would violate tightness.

[The problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007360/) asks for the volume normalization without a shape restriction. [Saldanha, Conjecture 1.1 and Theorem 3](https://arxiv.org/pdf/2007.09500) separates this from the fixed-base local limit. [The later survey, Question 8.2](https://arxiv.org/pdf/2507.22625) highlights cubes. Part I does apply to cubes, but does not bound the residual fluctuations from above. Part II controls the shape of the distribution for an explicit growing-base regime without assuming uniformity of the fixed-base theorem.

## 1. Entropy forces a positive density of trit opportunities

View lattice sites as cube centers. We use two inputs from [Chandgotia, Sheffield and Wolfram, Large deviations for the 3D dimer model, v3](https://arxiv.org/html/2304.08468v3) (CSW), with their translations by even coordinate sum, mean current and entropy per site.

* By Theorem 6.5.2 and Corollary 6.5.4 there are ergodic Gibbs measures of current zero, all with specific entropy $h_*=\mathrm{ent}(0)$. Every invariant current-zero measure attaining $h_*$ decomposes into such measures. Gibbs here means uniform resampling among compatible finite fillings.
* Theorem 5.3.5 permits patching the exterior of $B_n=[-n,n]^3\cap\mathbb Z^3$ to the interior of $B_{(1-\delta)n}$ for any fixed $0<\delta<1$ and all sufficiently large $n$ when both infinite tilings are nearly constant with the same interior current. We only use current zero, and may take rational $\delta$ and integral radii.

Here are details verifying the flux hypothesis (CSW Definition 5.3.3). In a zero-current ergodic sample put unit flow on matched edges oriented even to odd and subtract the reference $1/6$ on every edge in that orientation. The result is bounded and divergence free. Its signed component in each coordinate has spatial average zero, since the two parity classes average the probabilities of the two opposite directions with opposite signs. The pointwise ergodic theorem gives $o(n^3)$ component sums on every fixed rational rectangular prism dilated by $n$, simultaneously almost surely. Indeed split sites into pairs of opposite parity related by a unit shift, sum the paired observable over even translations, and discard $O(n^2)$ boundary sites. Here is an elementary way to get the required rectangular averages. Split the even lattice into its four cosets modulo $2\mathbb Z^3$. In each coset take successive one-dimensional Birkhoff averages along the three doubled coordinate axes. Boundedness allows simultaneous growth of all three lengths. At each induction step the inner averages converge pointwise almost surely to a bounded limit. Bound the error after outer averaging by the outer average of the supremum of the inner errors over all inner lengths at least $J$. Birkhoff at fixed $J$ and bounded convergence as $J\to\infty$ make this vanish. Thus the limit is the conditional expectation onto the common invariant field (the commuting averages project onto the intersection). Both axis signs give the same projection, and inclusion-exclusion gives the result on translated dilated prisms. Averaging the four cosets then yields the projection onto the even-translation invariant field, constant by ergodicity.

On a face rectangle of macroscopic rational endpoints compare its flux with the average over parallel copies up to distance $\eta n$ for fixed rational $\eta>0$. The average is $o(n^2)$ by the prism estimate. The difference is $O(\eta n^2+n)$ by the side walls and zero divergence. The same bound covers rounding and approximation of arbitrary face rectangles by an $\eta$ grid. Taking $\eta\downarrow0$ gives uniform $o(n^2)$ flux. Adding back the checkerboard reference contributes at most $O(n)$ per rectangle. This proves the required condition for each fixed positive patch fraction, without a uniform random threshold in the patching theorem.

Take the six sites of $\{0,1\}^3$ left after removing $(0,1,0)$ and $(1,0,1)$. These form a six-cycle. Call an anchor **active** when these six translated sites match internally. There are two alternating matchings, interchanged by a trit. Both extend over a $3\times3\times2$ box with the same exterior (also checked in the script). Writing coordinates as three digits, the complementary pairs are

$$
010\!-\!020,\quad 021\!-\!121,\quad 101\!-\!201,\quad
120\!-\!220,\quad 200\!-\!210,\quad 211\!-\!221.
$$

Every zero-current ergodic Gibbs measure assigns positive mass to activity at the origin. Indeed take as deterministic inner tiling parallel vertical pairs with this finite box substituted at the origin, aligned with the pairs. It has the zero flux property by checkerboard cancellation and finite modification. Patch to the random exterior, say with $\delta=1/2$. For some fixed large even $n$ a positive probability of exteriors admit the desired completion. Gibbs resampling gives positive conditional probability to it. This statement also holds for mixtures of the specified measures. No uniqueness or correlation decay has been used.

### Finite rectangular entropy

Write $Z_B$ for the number of exact tilings. We first show

$$
\liminf_{\min(L,M,N)\to\infty} V^{-1}\log Z_B\ge h_*.
$$

Patch in the other direction, using an ergodic zero-current Gibbs sample in $B_m$, $m=(1-\delta)n$, and the deterministic tiling by parallel $x$ pairs outside $B_n$, with even $x$ paired to $x+1$. Take $n$ even. With probability $1-o(1)$ the inner pattern can be so patched by CSW and the flux verification above. This follows by bounded convergence for the success indicators at fixed $\delta$. The patched tiling restricts to an exact tiling of $[-n,n+1]^3$, since all dimers meeting the outside of $B_n$ are prescribed and the reference pairs respect the larger cube.

Let $K_n$ count the patchable inner direction patterns, recording at each site its partner displacement, including at the boundary. The entropy of the inner sample is at most

$$
\log 2+\log K_n+o(1)|B_m|\log 6,
$$

by splitting off the exceptional event. Its entropy per site tends to $h_*$. Distinct inner patterns give distinct larger cube tilings, so the logarithmic count per site for these cubes has liminf at least $(1-\delta)^3 h_*$. Fix such a large even-sided cube and pack the large rectangular box by a Cartesian grid of copies. The remainder can be paired along any even side, since both the packed length on that axis and the full length are even. The covered fraction tends to one for each fixed cube. Let the cube grow and then let $\delta\downarrow0$.

### Exponential counting gap

There exist $\rho,d>0$ such that, uniformly for all sufficiently large minimum sides,

$$
\Pr(\#\text{ active anchors}<\rho V)\le e^{-dV}.
$$

Otherwise choose boxes with minimum side tending to infinity, and subsets of tilings with $o(V)$ active anchors and probability at least $\exp(-o(V))$, by taking both thresholds to zero. Use the uniform law on each subset. Its entropy divided by volume has liminf at least $h_*$.

Extend each tiling by periodic repetition and translate by a uniform random site of the box. Take a subsequential local limit $\nu$ of these invariant laws by finite-alphabet compactness. The probability of an active origin tends to zero, since the boundary fraction vanishes. Also $s(\nu)=0$ because a fully translation invariant matching has equal probabilities of the two opposite directions along each axis by shifting one endpoint to the other.

For clarity, for each fixed cube side $q$, subadditivity bounds the original subset entropy by the sum of entropies of disjoint $q$-blocks plus $o(V)$ from the boundary. Average over the $q^3$ grid offsets. Each possible interior block origin appears once. Include the remaining origins in the periodic extension using nonnegativity of entropy. Concavity then bounds entropy per site from above by $q^{-3}$ times the $q$-block entropy of the translated law plus $o(1)$. Passing to the local limit and then $q\to\infty$ gives $h(\nu)\ge h_*$. Thus $\nu$ attains the current-zero maximum. By CSW and the positive activity result it must give positive mass to an active origin, a contradiction.

## 2. Extracting independent unit increments

Partition into complete cubes of fixed side $K$ and a remainder. The fraction of anchors whose unit block fails to fit inside one complete cube is $O(1/K)+o(1)$. Choose $K$ large enough that this is below $\rho/2$ for large boxes. Except on the exponentially small event above, at least $\rho V/(2K^3)$ distinct cubes contain an active anchor.

Expose all dimers except those entirely inside individual complete cubes. Conditional on this information the interiors are independent uniform fillings of the available sites. Call a cube good if its exposed data permit a filling with an active anchor entirely inside. This is measurable before the interior draw. The preceding count lower bounds the number of good cubes with probability at least $1-e^{-dV}$.

In each good cube deterministically designate one such filling and the companion differing by the trit. Flag the cube if one of the two is drawn. These flags are conditionally independent with probabilities at least $2/6^{K^3}$. A binomial lower-tail bound gives at least $\lfloor aV\rfloor$ flags except with probability at most $e^{-bV}$, for sufficiently small fixed $a,b>0$. On success retain the first $\lfloor aV\rfloor$ flagged pairs in fixed order, revealing all remaining choices. This avoids bias from selecting an anchor based on the orientation drawn.

Each retained bit is still fair and independent. By [Milet and Saldanha, Theorem 1(ii)](https://arxiv.org/pdf/1410.7693), a positive trit changes the twist by exactly one independently of the exterior. A box of even volume is a cylinder using an even axis as height. Orient each pair from low to high. Even though the twist itself is nonlocal, successive trits show it equals the all-low value plus the number of high bits. Conditional on success the all-low value is the required independent residual.

Conditional variance gives $\sigma^2\ge (1-e^{-bV})\lfloor aV\rfloor/4$. The conditional characteristic function has modulus at most $|\cos(t/2)|^{\lfloor aV\rfloor}$, proving I by the elementary cosine bound and Fourier inversion. For the weak limit claim, center the binomial and shift its mean into the residual. The normalized binomial converges to a centered Gaussian of variance $a/4$. Tightness of the normalized sum along a subsequence implies tightness of the shifted normalized residual by subtraction, so a further subsequence yields the asserted convolution.

In fact if $W/\sqrt V$ converges weakly along any sequence, its limit has a smooth density $f$ and

$$
\sup_k\left|\sqrt V\Pr(W=k)-f(k/\sqrt V)\right|\to0.
$$

Use Fourier inversion after the substitution $t=s/\sqrt V$. The scaled characteristic functions on $|s|\le\pi\sqrt V$ are bounded by $e^{-cs^2}+e^{-bV}$, with the integral of the second term vanishing. The same argument needs no moment convergence.


## 3. A uniform transfer estimate

Cut the box perpendicular to $z$, the height direction. A plug $p$ records the sites in the base crossed by vertical dominoes at a cut. Each floor between $p$ and $q$ requires them disjoint and pairs the remaining sites by horizontal dominoes. Count each such choice as a distinct edge. Starting from the empty plug, at every even cut $p$ contains equal numbers of both base colors, since the color imbalance changes from $d$ to the base imbalance minus $d$ in one floor.

Use all balanced plugs as states. Let $U$ count **two-floor** edges, including the middle plug and all fillings, between them. This is a symmetric matrix by reversal. Write $n=\lfloor N/2\rfloor$. The uniform ensemble is a length-$n$ path from the empty plug, with terminal weight given by the empty plug indicator for even $N$, or the number of one-floor closures to empty for odd $N$. In the latter case sample the closure uniformly given the endpoint.

Take the extrusion direction along the shorter base axis of length $\ell=\min(L,M)$. Only pairs of mutually perpendicular dominoes transverse to this axis contribute. One is vertical, the other lies in one floor and crosses the projection of the vertical domino at exactly one of its two levels. Charge that term to this floor. Both plugs and the horizontal filling determine all terms there. Each incident vertical site can meet at most $\ell$ possible transverse partners along its line. Thus the reward $Y$ of a two-floor edge is bounded by $H=2A\ell$ in absolute value, and the possible closing floor is also so bounded. There is no height dependence since a color reversal cancels in the determinant. Reversing a two-floor edge negates $Y$ because the vertical directions reverse relative to their incident sites. This uses only the pair formula, even on segments with nonempty end plugs.

### Routing balanced plugs

For $D=2(2M+L)$ we have

$$
1\le (U^D)_{pq}\le K_0=6^{2AD}
$$

for every pair of balanced plugs. The upper bound records the partner direction at every site of the slab. For the lower bound encode a plug by its occupation bits XOR the base coloring. All balanced plugs have the same number of encoded ones. A disjoint parallel set of adjacent swaps of these bits takes one two-floor step. Swapping unequal bits toggles two equal occupations. For all pairs being added, remove their sites from the intermediate complement $p^c$ and fill them horizontally on the first floor. On the second floor fill the pairs being deleted from $p$ horizontally. All other sites follow the complement rule. Idle steps are allowed.

To route between the bit arrays, label the bits with distinct compatible destinations. Form a bipartite multigraph of source rows and destination rows, one edge per bit. It is $M$-regular with $L$ rows per side. By Hall's theorem and repeated removal of a perfect matching, color the edges with $M$ colors, one of each per row. Permute each row to place labels in their color columns, then each column to send labels to their destination rows, then each row to finish. Swaps of equal bits merely permute labels.

A line of length $r$ can be permuted in $2r$ parallel steps by alternating odd and even adjacent compare-exchanges on target labels. To check this, threshold the labels at any rank. In the resulting binary sort, index ones from right to left and zeros from left to right. An initially inverted pair $1_i,0_j$ crosses by step $2(i+j-1)$ by induction. Every intervening one must first cross $0_j$ and every intervening zero must cross $1_i$, with smaller index sums. No new bit can enter between the pair before they cross, so two more steps suffice. All thresholds sorting implies the permutation claim.

### Contraction including the conditioning at the end

Set $\epsilon=K_0^{-1}$. In a path with any fixed terminal weights, a $D$-step transition with remaining completion weights $w(q)$ has rows

$$
\frac{(U^D)_{pq}w(q)}{\sum_r (U^D)_{pr}w(r)}
\ \ge\ \epsilon\frac{w(q)}{\sum_r w(r)}.
$$

Hence two initial laws contract in total variation by at least the common mass $\epsilon$ per complete group of $D$ steps, i.e. the remaining distance after $j$ steps is at most

$$
r(j)=(1-\epsilon)^{\lfloor j/D\rfloor}.
$$

This follows by coupling on the common mass and continuing identically once the states meet. Future edge draws have the same conditional law given the state. The estimate also holds backwards by symmetry. Under the growth hypothesis $D/\epsilon=N^{o(1)}$. Thus for $m=\lceil N^{1/32}\rceil$, $r(m)$ decays faster than every power of $N^{-1}$.

## 4. Variance per site in tall boxes

Let $h>0$ and $\lambda$ be the Perron vector and eigenvalue of $U$. Use the reversible transition $P_{pq}=U_{pq}h_q/(\lambda h_p)$, stationary weights $\pi_p\propto h_p^2$, and uniform choice of edge conditional on endpoints. Positivity of $U^D$ ensures primitivity. In stationarity write $X_i$ for the plugs, $Y_i$ for the reward on $X_i\to X_{i+1}$, and $g(p)=\mathbb E[Y_0\mid X_0=p]$. Then the variance coefficient is

$$
2A v_{L,M}=\min_u \mathbb E\left[(Y_0+u(X_1)-u(X_0))^2\right]
=\mathbb E Y_0^2-2\langle g,(I-P)^{-1}g\rangle_\pi,
$$

with real functions on balanced plugs and the inverse on mean-zero functions.

Indeed the reward has mean zero and conditional mean $-g$ at the arrival state by reversal. For $j\ge1$ the covariance is $-\langle g,P^{j-1}g\rangle_\pi$ by the Markov property. The stationary transition obeys the same contraction (use completion weights $h$), so the absolute covariance is at most $2H^2r(j-1)$. Sum the covariances to get the inverse formula, or expand the square and minimize at $(I-P)u=g$. The stationary variance of an $n$-edge sum differs from $2An v_{L,M}$ by at most

$$
C H^2\sum_{j\ge1}j\,r(j-1)\le C' H^2(D/\epsilon)^2.
$$

The variational form gives $0\le 2A v_{L,M}\le H^2$.

To compare with the actual boundary conditions, drop the first and last $m$ edges and any closing floor. Conditional on two endpoints of the original $n$-edge path the law is the uniform bridge, also for the stationary path since the Perron factors telescope. Two such bridges have middle-segment laws within $2r(m)$ in total variation. Change one endpoint at a time, contracting forwards when the last is fixed and backwards when the first is fixed. All endpoint combinations are feasible for $n\ge D$. Averaging gives this same bound for the two middle-segment laws. Their variances therefore differ by $O(n^2 H^2 r(m))$. Restoring either path's end terms changes standard deviation by at most $(2m+1)H$ by the triangle inequality. Since $H=N^{o(1)}$, the stationary standard deviation is at most $N^{1/2+o(1)}$, and squaring the comparison gives

$$
\sigma^2/V=v_{L,M}+o(1).
$$

The error also tends to zero for each fixed base as $N$ tends to infinity through even heights. Part I then gives $v_{L,M}\ge c$ uniformly for all sufficiently large minimum base sides.

## 5. Standardized local limit

It suffices to use the stationary $n$-edge sum $S$ for frequencies $|s|\le T=N^{1/100}$ in the characteristic function of $W/\sigma$. Indeed, by the middle-segment comparison,

$$
\left|\mathbb E e^{isW/\sigma}-\mathbb E e^{is S/\sigma}\right|
\le 4r(m)+2(2m+1)H|s|/\sigma.
$$

The integral of this error on that interval is $o(1)$ by I.

Divide the stationary edges into blocks of length $l=\lfloor N^{1/8}\rfloor$ separated by gaps of $m$ edges, dropping the final incomplete piece. The number of omitted edges is $O(Nm/l+l+m)=O(N^{29/32})$. The variance of a sum over any subset of $k$ edges is at most $CkH^2 D/\epsilon$ by the covariance bound. Thus the omitted centered sum has standard deviation at most $\sigma N^{-3/64+o(1)}$. The joint law of the retained blocks differs from independent copies by at most $O(Nr(m))$ in total variation. This follows by successively conditioning on preceding blocks and using contraction across each gap.

Write $Z_j$ for the independent block sums and $s_*^2=\sum_j\mathbb E Z_j^2$. Comparing variances gives

$$
s_*^2/\sigma^2=1+O(N^{-3/64+o(1)}).
$$

Indeed the end deletion cost in standard deviation is $O(mH)$, and both total variation replacements cost at most $O(N^3H^2r(m))$ in variance because all sums are bounded by $O(NH)$. The characteristic function errors from the omitted sum and independent replacement are at most $|s|N^{-3/64+o(1)}+O(Nr(m))$.

Replace each independent centered block by a centered Gaussian of matching variance. By Taylor expansion through second order and telescoping the product, the further absolute error is at most

$$
C |s|^3 \sigma^{-3}\sum_j\mathbb E|Z_j|^3
\le C |s|^3 \sigma^{-3} N l^2 H^3
\le |s|^3 N^{-1/4+o(1)}.
$$

The Gaussian third absolute moment is controlled by the corresponding block moment by monotonicity of moment norms. Finally changing $s_*^2/\sigma^2$ to one costs $O(s^2 N^{-3/64+o(1)})$. All errors vanish pointwise and in integral on $[-T,T]$. This proves the CLT by continuity of characteristic functions.

For $T<|s|\le\pi\sigma$, I bounds the modulus by $e^{-bV}+e^{-cVs^2/\sigma^2}$. Since $\sigma^2/V\le N^{o(1)}$, the integral there vanishes as well. Fourier inversion on the integer lattice now gives II uniformly in $k$.

## 6. Checks and limitations

Run **python -I -B -X utf8 check.py** with the standard library. It exhausts all 229 tilings of the small gadget box, checks the three extrusion axes, tests the trit sign and a product of two trits, and independently computes the two-floor plug diameters of three small bases. A separate recursion sums each edge weight and its first two raw reward moments. It checks skew symmetry of the first moment, compares the two-floor count and variance at empty endpoints with the gadget enumeration, then computes the stationary coefficient by Perron iteration and the mean-zero Poisson equation. For an independent calculation of the same slope from that transfer matrix it also propagates the moments from empty to empty at heights 128 and 256, with no stationary initialization. The floating-point results are

| Base | Variational $v_{L,M}$ | Difference of variances divided by $128A$ |
| --- | ---: | ---: |
| $2\times3$ | 0.0008295753 | 0.0008295753 |
| $3\times3$ | 0.0037349055 | 0.0037349055 |

The checks illustrate the constructions. They do not estimate the nonconstructive constants of I or support extrapolation from two small bases.

For general boxes the residual after extracting fair bits might still be large or non-Gaussian. Even for tall boxes the variational minimum per unit area has no established limiting value here. A uniform upper bound and convergence of this coefficient, together with control of boundary effects far beyond the present contraction scale, remain missing.
