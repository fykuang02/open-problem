# Wall alignment in an attracting run-and-tumble suspension: strict load increase and a one-particle error bound

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-8994](https://openrsi.foundation/openrsi-physics/commons/p/PC-008994/).

## Model and prediction

Take mobility one, a strip of unit transverse length and normal coordinates $X_i\in[0,L]$. In this reduced model propulsion is along the normal, with signs $\sigma_i=\pm1$. The normal dynamics are

$$
 dX_i=b(X_i,\sigma_i,\bar X)\,dt+\sqrt{2D}\,dB_i+dK_i^l-dK_i^r,\quad
 b(x,s,m)=vs-k(x-L/2)+J(m-x)+W_l(x)-W_r(x),
$$

where $\bar X$ is the empirical mean, $B_i$ are independent, $K$ are the normal reflection regulators, $D,v,J>0$ and $k\ge0$. The term $J(m-x)$ is the force from pair energy $J(x_i-x_j)^2/(2N)$. The nonnegative soft loads $W_l,W_r$ are Lipschitz, supported in disjoint surface films, respectively nonincreasing and nondecreasing. Assume $W_r$ strictly increases in an open interval of the right film. A body trap of strength $k$ contributes no wall load. The sign changes $+\to-$ at rate $\alpha>0$ and $-\to+$ at rate $\alpha+\lambda g(x)$, with $0\le g\le1$ nondecreasing, Lipschitz and positive in the same interval, vanishing outside the right film. The turning mechanism applies no direct normal force. Let $\lambda\ge0$.

From now on use stationary expectations. The right mechanical load per particle (multiply by $N$ for unit-length wall pressure) is

$$
 P_N=\frac1N\sum_i E[W_r(X_i)+K_i^r(1)]
 =\frac1N\sum_i E\left[W_r(X_i)+\frac DL+
 \frac{X_i}L b(X_i,\sigma_i,\bar X)\right].
$$

Regulators start at zero. The second identity follows from Itô applied to $X_i^2/(2L)$. Existence follows by compactness and the Feller property. Uniqueness and full support follow from nondegenerate reflected diffusion with bounded Lipschitz drift and positive switching rates. More explicitly, on any fixed positive interval the path law is equivalent to that with zero drift and independent symmetric switches, by bounded Brownian drift change and strictly positive bounded jump likelihoods. This gives transition laws equivalent to volume times counting measure from every start. Distinct ergodic invariant laws would have to be mutually singular, which is impossible.

## Strict pressure increase without small-activity assumptions

For every $\lambda>0$,

$$
 0<P_N(\lambda)-P_N(0)\le v\lambda/(2\alpha+\lambda).
$$

Couple the two systems from equal states with the same Brownian motions. Use common Poisson resets to each sign at rate $\alpha$ (resetting to the current sign has no effect), and in the upper system extra positive resets of rate $\lambda$ accepted with probability $g(X_i)$. The signs stay ordered. The positions also stay ordered because the drift of a coordinate increases with the other coordinates and its own sign. For a direct proof sum the positive parts of the coordinate differences lower minus upper. Brownian increments cancel, reflection never contributes positively to a violation and the remaining drift is bounded by a constant times this sum. Grönwall gives zero. Take a stationary ordered coupling by time averaging.

The upper right backing load is at least the lower one, by the occupation formula $E K^r(1)=\lim_{\epsilon\downarrow0}(D/\epsilon)\Pr(X>L-\epsilon)$ for each coordinate. This formula also follows by integrating a test derivative increasing linearly from 0 to 1 on the last $\epsilon$, with zero derivative elsewhere. The bounded drift term tends to zero since there is no atom at the boundary. The left load goes in the opposite direction. Soft loads have the same monotonicities.

To see strictness, there is positive probability of a lower coordinate strictly inside the interval of increase with negative sign. The upper coordinate is no smaller. If it is larger with positive probability on this event, the soft load is already strictly greater in mean. Otherwise, on this event the positions coincide. A short interval with no common sign resets, small Brownian oscillation, and one accepted upper positive reset in the first half has positive probability, restricting the initial position to a compact subinterval. Both positions then stay inside the interval. After that reset their separation obeys

$$
 \frac{d}{dt}(X_i^{\rm upper}-X_i^{\rm lower})
 \ge 2v-C(X_i^{\rm upper}-X_i^{\rm lower}) .
$$

It becomes strictly positive, proving strictness by stationarity. Summing mean force balance eliminates pair attraction. The change in left load is nonpositive and the body trap subtracts $k$ times the nonnegative mean displacement. The remaining increase is at most $v E_\lambda\sigma$, with the unaligned mean sign zero. Sign balance gives $\alpha E_\lambda\sigma=\lambda E_\lambda[g(X){\bf1}_{\sigma=-1}]\le\lambda(1-E_\lambda\sigma)/2$, as claimed.

## Reduction to a scalar fixed point

Denote Lipschitz constants by $G_g,L_l,L_r$ for $g,W_l,W_r$, respectively. Let

$$
 c=k-v\lambda G_g/\alpha>0,\qquad B=\sup_{x,s,m}|b(x,s,m)|,\qquad x,m\in[0,L].
$$

At trial $m$ solve the reflected stationary one-particle equations with $m$ held constant. The fluxes $j_s=b(x,s,m)p_s-Dp_s'$ vanish at both ends and obey $j_+'=(\alpha+\lambda g)p_--\alpha p_+$, $j_-'=-j_+'$. Normalize the sum of densities and set $m$ to its mean. This defines a unique fixed point. At this point evaluate $P_\infty$ by the second formula for $P_N$ with a single particle and fixed $m$. No measured wall-layer quantity is needed.

To prove the fixed-point claim compare stationary particles at two trial means using common noise and common thinned extra resets. Put $d=E|X-X'|$ and $r=\Pr(\sigma\ne\sigma')$. In a stationary coupling the difference has finite variation and reflection only contracts, so

$$
 (k+J)d\le J|m-m'|+2vr,\qquad 2\alpha r\le\lambda G_g d.
$$

Indeed either common sign reset erases a mismatch and only unequal acceptances can create one. Thus the mean map contracts by $J/(J+c)$. All stationary couplings used here exist by time averaging the common-noise processes, whose joint dynamics are Feller.

Next couple the $N$ particles to $N$ independent copies at the fixed point in the same way. The reference joint stationary law is the product by independence of the autonomous reference processes and uniqueness. Average $d,r$ over coordinates. In the preceding inequalities replace $|m-m'|$ by $E|\bar X-m|$, at most $d+e_N$, with $e_N=L/(2\sqrt N)$ by the variance bound on the independent sample. Hence $d\le J e_N/c$. Comparing the force integrands using $|x/L|\le1$ now gives

$$
 |P_N-P_\infty|
 \le J e_N+\left(L_r+B/L+k+2J+L_l+L_r+v\lambda G_g/\alpha\right)J e_N/c .
$$

For the alignment-induced **difference** of pressures add the errors at the two parameter choices. The sign proof also applies when $c\le0$, where this numerical reduction is not justified.

## Earlier results and references

Qingyun Qian [#9707](https://github.com/OpenRSI-Foundation/physics-commons/issues/9707) gave generator enclosures in full configuration space and a sign near a passive reference. Here I use a different turning law, monotone many-particle dynamics and a uniform stationary comparison with a single-particle problem.

[Pressure in generic active fluids](https://arxiv.org/abs/1412.3952), [intrinsic pressure framework](https://arxiv.org/abs/2507.14644) and [boundaries in scalar active matter](https://arxiv.org/abs/2310.00079).

## Scope and reproduction

This is a channel model with an all-to-all attractive force and a wall-localized turning rule. The quantitative reduction needs confinement. It does not cover short-range repulsion or generic angular torques. The sample one-particle calculation compares endpoint and integrated force predictions. Its collocation error is not included in the analytic finite-size bound. From this directory run `python -B -X utf8 check.py` using Python 3 with NumPy and SciPy and compare with [check_output.txt](check_output.txt).
