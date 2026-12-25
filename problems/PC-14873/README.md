# PC-14873 | Separating single-site fluctuations from nearest-level selection

**Partial result.** Use the Neumann profile and $W=c\sqrt N$ in the question, circular complex entries for the unitary class. Put $\beta=2$ there and $\beta=1$ for real symmetry. Let $B$ be any consecutive block containing the marked site $i$, of size $b\to\infty$ with $b=o(\sqrt{W/\log N})$. For the actual eigenvector nearest $E$ define
$$
 Y=N|u(i)|^2,\qquad A=\frac{N}{b}\sum_{j\in B}|u(j)|^2 .
$$
For **both classes at every fixed bulk energy**, the bounded-Lipschitz distance between the joint laws
$$
              (Y,A)\quad\text{and}\quad (G_\beta A,A)
                 \quad\text{tends to zero},                        \tag{1}
$$
where $G_\beta$ is an independent gamma variable with shape and rate $\beta/2$. Thus the problem reduces to a local average. Convergence of $Y$ to a finite law even implies convergence of $A$. Indeed tightness of $G_\beta A$ implies tightness of $A$, and multiplicative convolution is injective by taking out any atom at zero and using the nonvanishing characteristic function of $\log G_\beta$ from the gamma function.

For the **complex case in the central energy range** of the [Hexagon preprint, Volume I](https://hexagonmath.org/pdf/2611.00368v2), I give a more specific reduction in Section 3. Every nearest-level subsequential limit is an independent exponential times an explicitly specified Brownian density variable under a possible gap tilt. For the annealed smooth selection of that work I obtain the full single-site law without a gap tilt at microscopic window width. The tilt is the outstanding difference for the question.

Sections 4–5 show that every possible tilt in this regime leaves concrete signatures for the actual nearest-level eigenvector. I obtain a strict nonexponential survival-probability test, a lower separation of its inverse participation ratio from the complex Haar benchmark in the sense of (4), and a Gumbel law for local maxima normalized by the local average.

**Overlap and chronology.** [Qian and Yu, issue 5495](https://github.com/OpenRSI-Foundation/physics-commons/issues/5495) give the independent inverse-variance Gaussian shift and the translation of nearest selection into a gap-weighted energy window, including end cells. See their [pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/b0d9d91c05995995c4123582c1db9681a5131584/problems/PC-014873-result/proof.md). I use these overlapping steps in Sections 2–3 and do not claim them as new. The local research log of 23 December 2026 recorded the rotation and clipped-cell approach at 12:30:05 UTC, with the finite check at 12:30:07. Issue 5495 was posted at 12:30:44 UTC. The first local manuscript was written at 12:31:17 UTC and the issue was found during the later refresh. The local work was independent through that draft. Sections 4–5 were added after comparison. The main additions over issue 5495 are the local Gaussian-factor argument and the distributional consequences obtained by applying the marked eigenvector results in the central energy range.

## 1. An inexpensive local rotation

Write $\cosh\kappa=1+1/(2W^2)$. Direct solution of the Neumann recurrence gives for $j\le k$
$$
 J_{jk}=\frac{\cosh(\kappa(j-1/2))\cosh(\kappa(N+1/2-k))}
                   {W^2\sinh\kappa\,\sinh(N\kappa)}.
$$
Indeed the two factors solve the homogeneous equation with reflected endpoints, and substitution at the source gives unit jump for $I-W^2\Delta$. In particular $J_{jj}\asymp W^{-1}$, $J_{jk}\le C W^{-1}e^{-\kappa|j-k|}$, and changing one index by $s$ changes the log variance by at most $\kappa |s|$.

Set to zero the entries connecting $B$ to columns at distance greater than $D=\lceil 200 W\log N\rceil$ from $B$ and their adjoints, obtaining $\widetilde H$. This removes whole columns of the rectangular cross block, so any rotation of the block preserves the zero constraints. The expected squared Frobenius error is $O(N^{-80})$ by the exponential bound. Hence $\|H-\widetilde H\|\le N^{-25}$ with probability tending to one.

For a deterministic orthogonal or unitary $R$ on $B$ with $\operatorname{rank}(R-I)\le2$, extend it by the identity. Then
$$
 d_{\rm TV}(\widetilde H,R\widetilde H R^*)=o(1)
$$
uniformly. To see this, split into independent Gaussian factors. Each retained rectangular column meeting $B$ has diagonal real covariance (using real and imaginary coordinates) with maximal to minimal ratio $1+O(b/W)$. Conjugating the covariance by the corresponding real rotation changes it by rank $O(1)$. Thus the whitened new covariance has all eigenvalues within $O(b/W)$ of one and all but $O(1)$ exactly one. The relative entropy cost is $O((b/W)^2)$ by the Gaussian trace-minus-log-determinant formula. On the internal $b\times b$ self-adjoint block use real Frobenius-orthonormal coordinates. Here the diagonal convention in the question ensures covariance eigenvalues proportional to $J_{jk}$ with a common factor. The same argument costs at most $O(b^2(b/W)^2)$ allowing full rank. Summing over $O(D)$ external columns gives $O((D+b^2)b^2/W^2)=o(1)$. Pinsker's inequality proves the claim. Dropping the remote entries is important for this entropy estimate.

## 2. The selected index survives truncation

Here are details for transferring the rotation estimate back to the exact ensemble. Conditional on all off-diagonal entries the independent diagonal densities are bounded by $M=C\sqrt W$. For an interval of length $\ell$, writing $n_I$ for its eigenvalue count,
$$
 \mathbb E n_I(n_I-1)\le (NM\ell)^2 .
$$
Indeed interlacing gives $n_I-1\le n_I^{(j)}$ for the principal minor deleting site $j$. Multiply by the diagonal spectral projection at $j$, integrate the $j$th variable by rank-one averaging, then sum and use the same first-moment estimate on the minors. The averaging bound follows by integrating the imaginary part of the diagonal resolvent $(v-a(z))^{-1}$ over real $v$ at positive imaginary energy and taking boundary values. See also [Combes, Germinet and Klein](https://arxiv.org/abs/0804.3202).

The spectrum lies in $[-N^2,N^2]$ with probability tending to one by the second trace moment. Cover with overlapping intervals of length $3N^{-10}$ on mesh $N^{-10}$. The count estimate excludes any pair closer than $N^{-10}$ with probability tending to one. As in [issue 5495](https://github.com/OpenRSI-Foundation/physics-commons/issues/5495), the diagonal Gaussian vector splits into an independent common scalar times the identity and a residual vector. Choose the scalar variance $(\sum_j 1/\operatorname{Var} H_{jj})^{-1}\asymp 1/(NW)$, admissible by weighted Cauchy–Schwarz. Conditional on the residual matrix, no pair midpoint is within $N^{-10}$ of $E$ except with probability $O(N^2\sqrt{NW}N^{-10})$. Thus both spacing and nearest selection survive the error above. The selected rank-one projection changes by $O(N^{-15})$ by the elementary separated eigenvalue perturbation bound. These estimates suffice even after multiplying by $N$.

Now choose $R$ independently with $R^* e_i$ uniform on the unit sphere of $B$, acting identically outside the span of this vector and $e_i$ within the block. The selected vector of the conjugate is the rotated one and its block mass is unchanged. Its scaled intensity has conditional law $A$ times
$b\,{\rm Beta}(\beta/2,(b-1)\beta/2)$ by the normalized Gaussian representation. This multiplier converges to $G_\beta$ in total variation by pointwise density convergence and normalization. Applying the entropy estimate to bounded tests, and the perturbation argument on both sides, proves (1) without any a priori bound on $A$.

## 3. The Brownian factor and the cell-length correction

From here on use the complex class, $|E|\le E_*$ of Definition 1.2 of [Volume I, version 2](https://hexagonmath.org/pdf/2611.00368v2), and its unfolded eigenvalues $\xi_j=N\rho_{\rm sc}(E)(\lambda_j-E)$ in increasing order. Put $X=1/((4-E^2)c^2)$. Fix a smooth nonnegative test $\phi$ supported in $(-1,1)$ with integral one. The annealed law takes a marked eigenpair with expectation
$$
 \mathbb E_* F= \frac{\mathbb E\sum_j\phi(\xi_j)F_j}
                         {\mathbb E\sum_j\phi(\xi_j)} .
$$
This is Definition 1.8 at width $1/(N\rho_{\rm sc}(E))$. The denominator tends to one and compact-window counts have bounded second moments by Theorem 1.6 and Corollary 1.7 there. Theorem 1.18 gives limiting number variance $O_X(\sqrt L)$ on unfolding intervals of large length $L$.

By Theorem 1.10 there the mass measure $\sum_k |u_j(k)|^2\delta_{k/N}$ under $\mathbb E_*$ converges in law to $D_X(t)dt$, where for standard Brownian motion $B_t$
$$
 D_X(t)=e^{\sqrt{2X}B_t-Xt}/Z,\qquad
 Z=\int_0^1 e^{\sqrt{2X}B_s-Xs}\,ds ,
$$
and path law is tilted by $Z$. Denote this law by $Q_X$. Theorem 1.15 gives uniformly at interior sites
$$
 \mathbb E_*[N^2 |u_j(k)|^2 |u_j(l)|^2]
 =(1+{\bf1}_{k=l}) C_X(k/N,l/N)+o(1),
 \quad C_X(v,w)=\mathbb E_{Q_X}D_X(v)D_X(w).
$$
The kernel is continuous by Gaussian maximum integrability. Compare $A_j$ with the same average on the macroscopic interval $[x-h,x+h]$, $x=\lim i/N$. Their mean squared difference tends to zero in the iterated limit $N\to\infty$, $h\downarrow0$. In the three expanded double averages the diagonal corrections vanish as both block sizes diverge, and each remaining average tends to $C_X(x,x)$ in this iterated limit. The macroscopic average converges for fixed $h$ by the diffuse limiting measure. Thus $A_j\Rightarrow D_X(x)$ under $\mathbb E_*$.

The rotation argument also gives $Y_j\Rightarrow G_2D_X(x)$ under $\mathbb E_*$. For clarity one first clips the weighted sum of bounded tests at absolute value $K$. The clipping cost for the original matrix tends uniformly to zero as $K\to\infty$ by the count second moment. The same holds for its independent conjugate since counts are unchanged. Truncation of remote entries transfers the clipped sum with vanishing error for bounded Lipschitz tests, by the uniform spacing bound, eigenvalue perturbation and Lipschitz continuity of $\phi$, summing at most $N$ terms. Total variation applies to the clipped functional. This proves the annealed single-site assertion.

For the actual nearest selection set
$$
 l_j=(\xi_j-\xi_{j-1})/2,\qquad r_j=(\xi_{j+1}-\xi_j)/2,
$$
using infinity on missing sides. Extract any subsequence with $(A_j,l_j,r_j)$ under $\mathbb E_*$ converging jointly to $(D,l,r)$, compactifying gaps to include infinity. Here $D$ has the above $D_X(x)$ distribution. Along it the nearest intensity converges to
$$
 \boxed{\ \mathbb E f(Y_{\rm lim})=\mathbb E[(l+r)f(G_2D)]\ }      \tag{2}
$$
for bounded continuous tests, with $G_2$ independent of this triple and $\mathbb E(l+r)=1$.

To prove this first take the nearest block average. Shifting the target by any bounded unfolded distance changes its distribution in total variation by $o(1)$ uniformly, by translating the common Gaussian scalar of Section 2 by $O(1/N)$. Average the target $y$ with density $\phi(y)$ and count only cells within distance $K$ of their eigenvalue. The omitted probability has limsup $O_X(K^{-3/2})$ by the count variance above and Chebyshev applied to an interval of length $2K$ about the target, first taking $N\to\infty$ for fixed $K$. The retained expectation for a bounded continuous test $g$ is
$$
 \mathbb E\sum_j g(A_j)
        \int_{-\min(K,l_j)}^{\min(K,r_j)}\phi(\xi_j+s)\,ds .
$$
For each $|s|\le K$ replace $\phi(\xi_j+s)$ by $\phi(\xi_j)$ in expectation at cost $o(1)$ uniformly. Indeed after exchanging the integral and sum, the gap indicators and block masses are invariant under common shifts. Use the same Gaussian translation bound on clipped sums and the compact-window second moments to remove clipping. This gives the limit $\mathbb E[g(D)(\min(K,l)+\min(K,r))]$ up to the omission bound. Taking $g=1$ and then $K\to\infty$ yields unit mean for $l+r$. General bounded $g$ then gives the tilted block law. Apply (1) to get (2).

Thus agreement with the untilted exponential–Brownian law is equivalent to $\mathbb E[l+r\mid D]=1$ for every such joint subsequential limit. Neither the annealed profile nor the number variance alone proves this conditional statement. I leave open the actual tilt, the full comparison with the specified open-wire prediction, and identification of the block law in the real case and away from the preprint's central energy range.

## 4. Consequences for the actual nearest eigenvector, independent of the unknown tilt

These consequences use the complex ensemble and central energy range of Section 3. Write $Y_N(x)=N|u(\lceil Nx\rceil)|^2$ for $0<x<1$, allowing any deterministic site sequence converging to $x$ in the first result. For every $t>0$,
$$
 \liminf_{N\to\infty}\left[
 \Pr(Y_N(x)>2t)-\Pr(Y_N(x)>t)^2\right]>0 .                       \tag{3}
$$
Thus no subsequence at fixed $X>0$ can have a single exponential intensity law, even with an adjusted mean. Moreover with $\mathrm{IPR}(u)=\sum_i |u(i)|^4$,
$$
 \lim_{\delta\downarrow0}\limsup_{N\to\infty}
       \Pr\{N\,\mathrm{IPR}(u)\le 2+\delta\}=0,\qquad
 \liminf_{N\to\infty}\mathbb E[N\,\mathrm{IPR}(u)]>2 .           \tag{4}
$$
The constant 2 is the complex Haar value in the limit. These statements concern the sample selected by proximity to $E$, including any selection bias. They do not assert a deterministic positive gap above 2 on every sample.

**Common path limit.** Given any subsequence, extract a further subsequence on which the joint annealed law of the mass probability measure and $(l_j,r_j)$ converges. This is possible by compactness. The limiting marginal of the measure has continuous strictly positive density $D_X$ under $Q_X$. Each $D_X(x)$ is recoverable measurably from the measure by shrinking interval averages. For any finite list $x_1,\ldots,x_m$ of distinct interior locations, include the local block averages at those sites. Their joint limit on the *same* subsequence consists of the corresponding density values. Indeed the mean square approximation by fixed-width averages in Section 3 applies to each location, and for fixed widths those averages converge jointly with the measure and gaps by continuity at diffuse measures. Sending widths to zero proves the claim.

The clipped-cell transfer works unchanged for bounded continuous tests of this list of averages, since they are invariant under shifts by the identity. Consequently under nearest selection their limit is a single random density path $\widetilde D$ evaluated at the list, where the path law is obtained by weighting the limiting joint law by $l+r$. In particular it is absolutely continuous with respect to the original Brownian density law. The weight need not be independent of the path.

Rotations in Sections 1–2 can now be performed independently in the finitely many blocks. Their mutual distances exceed the truncation distance for large $N$, so all entries between different blocks have been deleted. The entropy costs add for the remaining independent Gaussian factors, and truncation still changes the selected projection negligibly. The result is
$$
 (Y_N(x_a))_{a=1}^m\ \Longrightarrow\
       (\widetilde D(x_a)G_a)_{a=1}^m,\qquad
        G_a\ \text{independent mean-one exponentials},           \tag{5}
$$
with these variables independent of $\widetilde D$. The convergence also holds jointly with the corresponding block averages converging to $\widetilde D(x_a)$. One does not need conditional convergence given the full eigenvalue process.

**Proof of (3).** At fixed $x$, $D_X(x)$ is atomless. Under the original Wiener measure condition on the Brownian bridge $B_t-tB_1$. The independent endpoint $B_1$ has a density. As a function of that endpoint, $\log D_X(x)$ is strictly concave, since the second derivative of the log normalization equals $2X$ times the strictly positive variance of the time coordinate under the normalized path density. Each level therefore has at most two preimages. Absolute continuity preserves atomlessness under both tilts. Along the extracted subsequence the expression in (3) tends to
$\operatorname{Var}(\exp(-t/\widetilde D(x)))>0$ by (5). Applying the same extraction to a subsequence realizing the liminf proves (3).

**Empirical intensities and proof of (4).** For any bounded continuous $f$, along the extracted subsequence,
$$
 \frac1N\sum_{i=1}^N f(N|u(i)|^2)
 \ \Longrightarrow\ \int_0^1\int_0^\infty
              f(\widetilde D(x)v)e^{-v}\,dv\,dx.                  \tag{6}
$$
For real tests write the left side as an integral over $x$. Its $k$th moment is an integral over $k$ sites in the unit cube. Almost every tuple has distinct interior coordinates, so (5) and dominated convergence give exactly the $k$th moment of the right side. Boundedness gives moment determinacy. This avoids estimates uniform down to the endpoints.

Take $f(y)=\min(y^2,M)$ on $y\ge0$. The left side is at most $N\,\mathrm{IPR}(u)$, and the limiting right side $V_M$ increases to $2\int_0^1\widetilde D(x)^2 dx>2$ almost surely. Indeed the path integrates to one and is nonconstant almost surely under the original Brownian law when $X>0$, a property preserved by absolute continuity. For any deterministic $\delta_N\downarrow0$, the limsup along this subsequence of the probability at threshold $2+\delta_N$ is at most $\Pr(V_M\le 2)$ by applying the closed-set bound first at $2+\epsilon$ and decreasing $\epsilon$ to zero. Send $M$ to infinity. Since every subsequence admits such an extraction this proves the first part of (4) by a diagonal argument. For the second part start with a subsequence realizing the expectation liminf, and use the bounded tests above to lower bound it by $\lim_M\mathbb E V_M>2$. No uniform integrability of the finite-size IPR is assumed.

**Recovering the full IPR law.** Along the same extracted subsequence there is in fact convergence in distribution
$$
                    N\,\mathrm{IPR}(u)
                 \ \Longrightarrow\ 2\int_0^1\widetilde D(x)^2\,dx .       \tag{7}
$$
To prove it remove the clipping in (6) by comparing to an annealed sum rule. Let $B_{N,M}$ be the average on the left of (6) for $f(y)=\min(y^2,M)$, and $R_{N,M}=N\,\mathrm{IPR}(u)-B_{N,M}\ge0$. The same notation applies to any eigenvector selected by the annealed measure. Under that measure the first moment of $B_{N,M}$ converges to $\int_0^1\mathbb E_{Q_X,G_2}\min(D_X(x)^2 G_2^2,M)\,dx$ by the single-site assertion of Section 3 and dominated convergence, without a tilt. As $M\to\infty$ this increases to $2\int_0^1 C_X(x,x)\,dx=2+2X/3$. Precisely this last value is the limiting annealed expectation of $N\,\mathrm{IPR}$ by Theorem 1.15 in Volume I. Therefore
$\lim_{M\to\infty}\limsup_N\mathbb E_* R_{N,M}=0$.

The clipped-cell calculation of Section 3 applies also to size-dependent marks bounded by one and unchanged by scalar shifts. Its translation errors use only this bound and the count estimates. Thus, under nearest selection, for every $\epsilon>0$ and fixed large $K$,
$$
 \limsup_N\Pr(R_{N,M}>\epsilon)
 \le 2K\epsilon^{-1}\limsup_N\mathbb E_* R_{N,M}
       +O_X(K^{-3/2}) .
$$
Send $M$ to infinity before $K$. Equation (6) with monotone convergence of its limiting truncated variables proves (7). This argument transfers tail **probabilities** and does not claim convergence of the untruncated nearest-level expectations.

## 5. Local extremes without knowing the intensity scale

For a growing block $B$ as before, now with $b=o((W/\log N)^{1/3})$, define
$$
 R_N=\frac{\max_{k\in B}N|u(k)|^2}{A}-\log b .
$$
Then for the complex nearest eigenvector throughout the central energy range,
$$
             \Pr(R_N\le t)\longrightarrow e^{-e^{-t}} .          \tag{8}
$$
This limit is unaffected by the possible dependence of $A$ on neighboring gaps.

Indeed one may replace the low-rank rotation in Section 1 by a full Haar unitary on $B$. Now the external column entropy costs $O(b(b/W)^2)$ per column and the total is $O((Db+b^2)b^2/W^2)=o(1)$, with $D$ here the truncation distance of Section 1. On the high-probability perturbation event of Section 2, replacing the normalized maximum by its truncated counterpart changes it by $o(1)$ on $A\ge a$ for any fixed $a>0$. To see this, each intensity and the block average have additive errors $O(N^{-14})$ and the maximum divided by the average is at most $b$. The excluded event has arbitrarily small limiting probability as $a\downarrow0$, since every subsequence has a further one with $A$ tending to a strictly positive random variable. A vanishing truncated block can be assigned an arbitrary ratio on its negligible event.

In the Haar-rotated block the ratio before centering has law $\max_{j\le b} G_j/(b^{-1}\sum_{j\le b}G_j)$ with independent mean-one exponentials. The maximum minus $\log b$ has distribution function $(1-e^{-t}/b)^b$ at fixed $t$ for all sufficiently large $b$. The sample mean differs from one by $O_{\mathbb P}(b^{-1/2})$, hence the denominator changes the centered maximum by $o_{\mathbb P}(1)$. This proves (8) by the rotation and truncation comparison.

[Bourgade's survey](https://arxiv.org/abs/1807.03031) gives background. Run `python -I -B check.py` with NumPy. [Output](output.txt) checks the Neumann Green kernel, rotation cost and clipped cell identity.
