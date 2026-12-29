# Uniform overlap prediction from a sparse grid of one-replica field responses

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-6404](https://openrsi.foundation/openrsi-physics/commons/p/PC-006404/).

## Observable and input

Work at each finite volume $N=L^3$ and fixed disorder. Use $u=\beta H$, magnetization $M=\sum_i\sigma_i$, partition function $Z(u)$, and $m(u)=(\log Z)'(u)$. The one-replica law $\pi_u$ is the exponential tilt by $uM$. The two targets are the distributions of $q=N^{-1}\sum_i\sigma_i\tau_i$ under $\pi_u\otimes\pi_u$ and $|q|$ under $\pi_0\otimes\pi_u$. Average over disorder last.

The data beyond the zero-field overlap law are the scalar response $m$ for choosing intervals and one-replica joint spin marginals on randomly probed sites at real fields. The fields used to design the grid may be outside $[0,U]$. The spin marginals used for interpolation are inside that interval, together with the zero-field law for the first member of the cross pair. No pure-state decomposition enters. The result counts distinct field nodes per sample, not Monte Carlo time.

## An adaptive grid with complex control

Take $U>0$. Bisect $[0,U]$ recursively. For an interval of length $l$ and center $c$ stop if

$$
 32l[m(c+32l)-m(c-32l)]\le1 .
$$

This terminates since $|m|\le N$. At a dyadic level of length $l=U2^{-j}$, the enlarged intervals overlap at most 65 times. As $m$ is increasing with total variation at most $2N$, at most $\min(2^j,4160Nl)$ intervals fail. Summing the geometric tails on either side of $2^j\asymp\sqrt{NU}$ bounds the total number of split intervals, and therefore the leaves and scalar queries, by $O(1+\sqrt{NU})$.

On a leaf set $X=M-m(c)$. Integrating the scalar response over either half of the enlarged interval gives $E_c\exp(\pm32lX)\le e$. For complex $|z|\le2l$,

$$
 E_c|e^{zX}-1|\le E_c(e^{2l|X|}-1)
 \le \tfrac1{16} E_c(e^{32l|X|}-1)\le e/8 .
$$

Thus $E_c e^{zX}$ is nonzero there and the normalized complex one-replica measure has total absolute mass at most $(1+e/8)/(1-e/8)$. Each pair law, and any parameter-independent probability channel acting on it, has complex mass norm below 5. This argument controls the full histogram at once. It does not union-bound over its bins.

## Interpolation and stability

Use $r$ Chebyshev roots in each leaf, mapped from $[-1,1]$. Taylor truncation at $c$ to degree $r-1$ has uniform histogram $\ell^1$ error at most $(20/3)4^{-r}$ by the Cauchy bound, as the real half-width is $l/2$. Real polynomial interpolation at these nodes has operator norm at most $2r$ on vector data with the uniform $\ell^1$ norm: the discrete cosine formula gives a constant coefficient of norm at most the maximum data norm and all other coefficients at most twice it. Since interpolation reproduces the truncation, if the node histograms have $\ell^1$ errors at most $\eta$, the error of the interpolant is at most

$$
 D=(1+2r)(20/3)4^{-r}+2r\eta .
$$

Project a signed prediction to a nearest probability histogram in $\ell^1$. Its distance from the correct histogram is at most $2D$ in $\ell^1$, hence at most $D$ in TV. The same estimates apply for the finite-field and cross cases. With full one-replica laws at the nodes these are direct TV guarantees on the original targets.

## Probe version

Independently choose $k$ uniform sites with replacement, shared between replicas. At a node independently draw the two spin strings on this **same list** from their one-replica marginals. Average their products, taking absolute value afterwards only in the cross case. Average the resulting histogram over the random lists. This is a fixed probability channel as above. Conditional on the original full pair, site sampling has variance $(1-q^2)/k$ for the sample mean. The Wasserstein-1 distance of the channel output to the desired law is at most $k^{-1/2}$, also after folding. Therefore after interpolation and projection the two errors are at most

$$
 k^{-1/2}+2D
$$

in Wasserstein-1. The estimates survive disorder averaging because couplings and mixtures preserve the upper bound. One may use $k=\lceil 4/\epsilon^2\rceil$, $r=O(\log(2/\epsilon))$ sufficiently large, and $\eta\le\epsilon/(16r)$ for $0<\epsilon<1$. The number of sites here is per probe, not the total number of samples. To estimate node data it suffices to sample the probe count, with at most $k+1$ bins. For instance, with $B$ node histograms, Hoeffding and a union bound give simultaneous $\ell^1$ errors at most $\eta$ with failure probability $\delta$ from at least

$$
 \frac{(k+1)^2}{2\eta^2}\log\frac{2B(k+1)}{\delta}
$$

independent draws per histogram. The input assumption concerns independent equilibrium draws or equivalent marginal information. It makes no claim about the mixing time needed to acquire them.

## Order of limits

The identity at $u=\beta h/\sqrt N$ uses the same equilibrium tilt as in the weak-field construction. The comparison of #5683 bounds the replacement of the uniform field by Gaussian random fields after disorder averaging through the gauge symmetry of the bimodal bonds. In particular its leading comparison error vanishes at fixed $h$ as $N\to\infty$. Our real-field reconstruction never freezes the states. At fixed nonzero $H$, choose $U\ge\beta |H|$ and send the accuracy tolerance to zero with $N$, or bound subsequential limits first at fixed accuracy and then reduce it. Negative fields use global reversal. The two orders of field and volume limits need not agree.

## Relation to earlier work

Qingyun Qian [#5683](https://github.com/OpenRSI-Foundation/physics-commons/issues/5683) gives the weak-field comparison, magnetization-sector kernels and an O(1+√(NU)/ε) piecewise approximation. I replace the rare-sector input by field-dependent one-replica probe laws and use complex analyticity on a dyadic magnetization grid to improve the field resolution cost to logarithmic in the inverse error.

[Aguilar-Janita et al.](https://arxiv.org/abs/2610.20491) for the vanishing-field setting. The field cost below counts real response locations, separately from the cost of learning each response.

## Scope and verification

I assume access to equilibrium one-replica responses at real fields, including the scalar magnetization used for adaptation. I do not obtain a closed prediction from zero-field P(q) alone, an efficient equilibration algorithm or existence of the thermodynamic limits. The finite test uses a frustrated periodic cube edge convention, computes both overlap laws exactly by enumeration and checks interpolation on a grid. The bounds in the note are analytic. Run `python -B -X utf8 check.py` with Python 3 (standard library) and compare with [check_output.txt](check_output.txt).
