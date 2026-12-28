# A mixing entropy maximizer with decaying pair correlations and no quasilocal version

Follow-up to [PC-13634](https://openrsi.foundation/openrsi-physics/commons/p/PC-013634/). [Qian, #6606](https://github.com/OpenRSI-Foundation/physics-commons/issues/6606) already answers the general question negatively using a mixture with a random spatial density and constant $g=5/4$ off zero. Here the bad conditional persists without any density mixture, with $g(n)\to1$ and a maximizing process mixing in the ergodic-theory sense.

## Statement

For any $0<\epsilon<1$ on $\mathbb Z$, take density $1/2$. There are explicit data satisfying
$$
 1\le g(n)\le 1+\epsilon^2,\qquad g(n)\longrightarrow 1\quad (|n|\to\infty),\qquad
 \bar\rho\ge 1/(1+\epsilon)>1/2
$$
for $n\ne0$, with $g(0)=0$. One maximizer is mixing. Every entropy maximizer has **no continuous single-site conditional version**, in fact every version has oscillation at least $\epsilon$ in every nonempty exterior cylinder. All maximizers and their exact entropy rate are characterized below. No uniqueness claim is made.

This sharpens the setting of [Kuna, Lebowitz and Speer, Section 7](https://arxiv.org/abs/math-ph/0612075) by requiring decay and arbitrarily small uniform deviation. The deviations are not summable, so the construction does not enter the regime of [Koralov](https://arxiv.org/abs/0903.0432).

## 1. A binary mixing signal with singular spectrum

Use angular frequency on the circle with Haar probability $m$. For $j\ge1$ take $n_j=4^j$ and $a_j=1/\log(j+2)$. Take the weak limit $\sigma$ of
$$
 \prod_{j=1}^J(1+a_j\cos(n_j x))\,dm(x).
$$
This is a classical Riesz product. The following details also supply the properties needed here. Each integer has at most one finite representation $\sum e_j4^j$, $e_j=0,\pm1$, by dominance of the highest differing digit. High digits force large magnitude. Thus the products are probability measures and all Fourier coefficients stabilize, giving the weak limit by polynomial approximation. Write $r(k)=\int e^{ikx}d\sigma$. The coefficient is zero without such a representation and otherwise equals the product of $a_j/2$ over the nonzero digits. It is nonnegative and tends to zero at infinity.

For every integer $l\ge1$ the convolution power $\sigma^{*l}$ is singular relative to $m$. Under that power the real variables $\cos(n_j x)$ have means $c_j=(a_j/2)^l$ and are pairwise uncorrelated by the coefficients at $n_j\pm n_i$. Under $m$ they are uncorrelated with zero means. Since $S_J=\sum_{j\le J}c_j^2\to\infty$, the statistic $\sum_{j\le J}c_j\cos(n_j x)/S_J$ has variance at most $1/S_J$ under both laws, with means one and zero. Along a deterministic subsequence with $S_J\ge k^2$ at step $k$, the almost sure limits therefore separate the laws.

Take a real stationary centered unit Gaussian process with covariance $r$. Positive definiteness follows from the measure. It is mixing since joint Gaussian blocks at large separation converge to independent blocks by their covariance matrices, and bounded continuous cylinder functions are dense in $L^2$. Put $B_i$ equal to its sign. This unbiased binary process is also mixing. Rotational symmetry of two independent standard normals gives
$$
 c(k)=\mathbb E B_0B_k=\frac{2}{\pi}\arcsin r(k).
$$
The power series of $2\arcsin(z)/\pi$ has nonnegative coefficients summing to one at $z=1$. Thus $c$ is the Fourier sequence of a singular probability $\sigma_B$, a countable convex combination of the above singular convolution powers. Also $c(k)\to0$. The sum of $c(n_j)$ diverges, already from the linear term.

Set $g(k)=1+\epsilon^2 c(k)$ for $k\ne0$. For each density $0\le\rho\le1/(1+\epsilon)$ take occupations independent given $B$, of probabilities $\rho(1+\epsilon B_i)$. This gives the prescribed data. It is mixing as a factor of the product with independent uniform variables. The following proof of optimality at half filling uses a spectral component of the observed occupations that can be recovered from any remote past.

## 2. The singular part is in every past

Consider **any** stationary realization at density $1/2$. Write $X_i=2\eta_i-1$, so $\mathbb EX_i=0$. Its covariance measure must be
$$
 \tau=(1-\epsilon^2)m+\epsilon^2\sigma_B .
$$
Indeed the off-zero coefficients are prescribed and the diagonal is one. In the closed linear span of the $X_i$ identify $X_i$ with $\exp(\mathrm i\,i x)$, via the covariance isometry onto $L^2(\tau)$. Choose a symmetric null set $D$ of full $\sigma_B$ measure. Let $Y_i$ correspond to $\mathbf1_D(x)\exp(\mathrm i\,i x)$. These are real, stationary and have second moment $\epsilon^2$.

For every integer $k$ all the $Y_i$ belong to the closed span of the $X_j$, $j\le k$. Indeed if $f\in L^2(\tau)$ annihilates these exponentials, the finite measure $\overline f\,d\tau$ has vanishing Fourier coefficients on a half-line. By the [F. and M. Riesz theorem](https://jordanbell.info/LaTeX/mathematics/fandmriesz/) after shifting and reflecting if necessary, this measure is absolutely continuous. It vanishes on $D$, giving the claim by orthogonal complementation. In particular all $Y_i$ are measurable in every completed past. Also $X_i-Y_i$ is orthogonal to every earlier $X_j$ since its cross covariance with them is from the Haar part alone.

## 3. Entropy and the exterior law

Let $A_i=\mathbb E[X_i\mid X_j,\ j<i]$. Orthogonal projection onto the linear past gives $Y_i$, hence $\mathbb E A_i^2\ge\epsilon^2$ with equality exactly when $A_i=Y_i$ almost surely. Let $H$ denote binary entropy in nats and put $\Phi(t)=H((1+\sqrt t)/2)$. The expansion
$$
 \Phi(t)=\log2-\sum_{l\ge1}\frac{t^l}{2l(2l-1)}
$$
shows strict concavity and decrease on $[0,1]$. By the stationary entropy formula,
$$
 h=\mathbb E\Phi(A_i^2)\le\Phi(\mathbb EA_i^2)\le\Phi(\epsilon^2).
$$
The construction in Section 1 reaches this since conditioning any finite block on the entire sign field leaves entropy $\Phi(\epsilon^2)$ per site. Equality for an arbitrary maximizer forces $A_i=Y_i$ and $Y_i^2=\epsilon^2$ almost surely.

For such a maximizer the entire field $Y$ belongs to each past. Given $Y$, the $X_i$ must be independent with means $Y_i$: in any finite product of site indicators, condition first on the past of the last index, including any bounded multiplier measurable in $Y$. The last indicator is replaced by its Bernoulli probability depending only on $Y_i$. Repeat in reverse order. Conversely any unbiased stationary sign field with the same $c(k)$ followed by the Section 1 channel at half filling realizes the data and achieves the bound. This describes all maximizing laws.

Now $Y_0$ is recoverable from the exterior, so the conditional occupation probability is $(1+Y_0)/2$. Every prescribed finite exterior pattern has probability at least $((1-\epsilon)/2)^s$ conditionally on $Y$ if it prescribes $s$ sites. Both possible values of $Y_0$ therefore occur with positive probability in every exterior cylinder. Modifying a conditional probability on a null set cannot remove this oscillation. A summable pair potential with finite chemical potential gives a continuous conditional by uniform convergence of the local field, and all off-zero $g$ are positive. This excludes the requested Gibbs representation.

## 4. Extension to every prescribed density

In fact fix $0<\rho<1$, write $m_0=2\rho-1$ and choose $|m_0|<u<1$ as close to $|m_0|$ as desired. Use the same Gaussian process, now thresholded to signs $B_i$ of mean $m_0/u$. The covariance of $B$ is a nonnegative series in powers $r(k)^l$, $l\ge1$, summing at $k=0$ to $1-m_0^2/u^2$. To see this, expand the centered threshold in the orthonormal Gaussian Hermite basis. For standard normals of correlation $r$, pairing the normalized polynomials of degrees $j,l$ gives $\mathbf1_{j=l}r^l$ by multiplying their exponential generating functions and taking expectations. The Hermite polynomials are complete by analyticity of the Gaussian Laplace transform for an $L^2$ multiplier. This proves the expansion, with positive first coefficient since thresholding has positive covariance with the input. The centered spectrum is singular as before.

Use conditional occupation probabilities $(1+uB_i)/2$. Then
$$
 0\le g(k)-1=\frac{u^2\operatorname{Cov}(B_0,B_k)}{4\rho^2}
 \le \frac{u^2-m_0^2}{4\rho^2}\qquad (k\ne0)
$$
and the deviations tend to zero. Multiplying both probabilities by the same factor up to $2/(1+u)>1$ preserves $g$, leaving strict room below the density ceiling. Apply Section 2 to the centered spins $X_i-m_0$, with singular mass $u^2-m_0^2$ and white part $1-u^2$. Adding the constant $m_0$ to that singular projection gives the affine predictor with second moment $u^2$. Section 3 applies with this predictor and $\Phi(u^2)$, and the oscillation in every cylinder is at least $u$. Thus the conclusion holds even at any chosen low positive density, with a mixing maximizer and uniformly arbitrarily small pair deviations. This does not answer the case of summable deviations.

## Reproduction

Run `python -B -I -X utf8 check.py` here. The [checks](check.py) test finite Riesz products, the two frequency identities, entropy curvature and the biased Bernoulli channel. The infinite singularity and entropy arguments are analytic. [Output](check_output.txt) · [Work log](log.md).
