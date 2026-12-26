# PC-6271 · Singular energy normalization in a triangular lattice

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-006271/)

For the literal Lennard–Jones bonds in the question I find a singularity **already in the initial ensemble** for either boundary condition. Take fixed-aspect growing lattice parallelograms with periodic bonds or fixed boundary rows, including all nearest bonds incident to moving sites. Give the selected real normal modes equal harmonic energies totalling $N\varepsilon$ before rescaling, with $N$ moving sites. Multiply both displacements and velocities by a common positive factor $a$ to impose the exact energy $N\varepsilon$. Then at every fixed $\varepsilon>0$,

* with probability tending to one every such root tends to zero, in the sense that the largest possible root converges to zero in probability,
* the harmonic energy fraction at initialization vanishes, and a vanishing fraction of bonds carries asymptotically all the energy.

These statements concern the first limit in the problem. They do not determine how fast energy subsequently spreads or whether the two fitted exponents reviewed by [Fu et al., p. 11](https://arxiv.org/pdf/2603.23347#page=11) agree. The singularity uses the unmodified inverse powers at short distances. It need not survive a regularized potential or a different preparation.

## Bond covariance

Let $K$ be the Hessian on moving sites. Its infinite-lattice symbol is
$$
 K(k)=72\sum_{i=1}^3 b_i e_i e_i^\top,\qquad b_i=4\sin^2(k_i/2),\qquad k_3=k_2-k_1 ,
$$
where the unit vectors at $0,60,120$ degrees are the three positive bonds. The factor is $V''(1)$. Let $B$ take full vector differences on all bonds. Then $B^*B\le C K$ uniformly. Indeed the three square roots of $b_i$ are triangle sides (chord lengths between three points on the unit circle), so the largest is at most twice the second. The two leading directions span the plane at a fixed angle. Fourier analysis proves the estimate on the torus and zero extension proves it for clamping. Thus $D=BK^{-1/2}$ has uniformly bounded operator norm with zero modes omitted.

Let $P$ select the bottom tenth of positive modes. With $M=\operatorname{rank}P$, independent phases give the array of unscaled differences
$$
 Y=\sqrt{2N\varepsilon/M}\sum_{j\in P}D u_j\cos\theta_j ,
$$
where the $u_j$ are orthonormal real modes fixed before the phases are drawn and $N/M\to5$. I claim that the empirical distribution across interior bonds of each fixed orientation tends weakly in probability to a nondegenerate Gaussian.

Here are details to handle the low frequencies, degeneracies and the walls.

1. The limiting normalized spectral law of $K$ is the two-band uniform Fourier law. For polynomials this follows by finite range, as all but a vanishing fraction of sites see the infinite stencil. The spectrum is uniformly bounded, giving the continuous-function version by approximation. There are no atoms, since for fixed $a$ the trigonometric polynomial $\det(K(k)-aI)$ is not identically zero (test zero momentum for $a\ne0$ and a generic momentum for zero). The band ranges are intervals starting at zero. Thus the empirical cut converges to a positive quantile $\lambda_0$, and splitting a degenerate last level affects only $o(N)$ modes.
2. For bonds whose distance from the walls tends to infinity the spectral measures of each local difference vector $B^*e$ converge to their infinite-lattice versions by the same polynomial argument. These finite positive measures have atomless limits. In particular their largest atom tends to zero, by compactness and weak convergence. Above any fixed spectral cutoff $\eta>0$, this forces $\max_j |(D u_j)_b|\to0$ on such bonds. For the omitted low modes the mean squared contribution over bonds is bounded by $C\,\operatorname{rank}1_{(0,\eta)}(K)/N$, vanishing in the successive limits. Hence the maximum coefficient vanishes in probability for a uniform bond.
3. For that bond the covariance converges in probability to
$$
 5\varepsilon\int b_i(k)K(k)^{-1}1_{(0,\lambda_0]}(K(k))\,\frac{d^2k}{(2\pi)^2}.
$$
Indeed the local spectral argument applies to the bounded multiplier $1_{[\eta,\lambda_0]}/\lambda$ using polarization and the absence of endpoint atoms. The moving cut can be sandwiched in an arbitrarily small fixed interval, and the low tail was controlled above. This covariance is positive definite since both branches are selected near zero, with $b_i>0$ almost everywhere there.
4. For two independently sampled bonds of this orientation the off-diagonal covariance tends to zero in probability. The squared Frobenius norm of $DPD^*$ is $O(N)$ by its rank and norm bounds, whereas there are order $N^2$ pairs. Conditional on typical sampled locations the bounded independent summands now obey the multivariate triangular-array central limit theorem, by the maximum-coefficient bound. Equivalently take a subsequence where the coefficient and covariance conditions hold almost surely for the locations and apply the theorem there. The one- and two-bond laws give convergence of the mean and vanishing variance of the empirical average of every bounded continuous test. This proves the claim without requiring any particular basis within equal-frequency spaces.

## Why every global normalization collapses

The kinetic energy before rescaling is $N\varepsilon M^{-1}\sum_j\sin^2\theta_j$, so with high probability all roots are at most 2. A root exists almost surely by continuity from zero up to any first singularity, or by growth of the kinetic term if none occurs.

For any fixed $a>0$ and one orientation, the limiting Gaussian $Y_\infty$ gives
$$
 \mathbb E V(|e_i+aY_\infty|)=+\infty .
$$
Its two-dimensional density at $-e_i/a$ is strictly positive and the radial integral diverges. To get a statement about a **data-dependent** root, fix $0<\delta<2$. Truncate the potential at height $H$ with its continuous capped value at zero. On $[\delta,2]$ its Gaussian expectations increase to infinity uniformly as $H\to\infty$ by compactness and monotonicity. For fixed $H$ the empirical averages converge uniformly on this same interval by a finite parameter net, first on a compact set of differences and then by tightness. There are $(1+o(1))N$ bonds of the chosen orientation. Choosing the truncated expectation above $2\varepsilon$ excludes all roots in $[\delta,2]$ with high probability. This argument uses bounded tests throughout and does not replace an empirical average by an infinite mean.

Finally the initial harmonic fraction is $a^2$. Uniformly in the phases $\sum_b |Y_b|^2\le C' N\varepsilon$ by the Hessian comparison. Except for $O(a^2N\varepsilon)$ bonds one has $a|Y_b|\le1/2$ and the potential there sums to at most $C''a^2 N\varepsilon$ by Taylor's theorem. This proves the concentration assertion. In particular an expansion requiring uniformly small bond deviations cannot justify interchanging the thermodynamic and weak-energy limits for this protocol.

The check samples the Fourier covariance on successively finer meshes. It includes the whole cutoff shell and tests the symbol, not the rare-collision limit or a dynamical exponent.

[Work log](log.md)

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
