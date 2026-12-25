# A two-sided current test for a slow inelastic density mode

**PC-4543, partial result in one dimension.** Under a uniform static density bound, a slow mode with order-one weight in a relaxation annulus forces a *contiguous macroscopic interval* of bonds with comparable current variance in that bin. The current matrix elements on the interval are almost parallel as vectors over transitions. A converse recovers weight in a bounded number of the longest density modes. For open chains these are local currents. On a ring one must subtract the spatially uniform current.

This gives two exclusions for ETH at the level of binned second moments. A common power law for the regular local current spectra must have a particular exponent. And a spatially decorrelated joint ETH ansatz for the currents cannot hold, even if their individual variances have been tuned correctly. I do not assume or obtain a microscopic example of ETH with subdiffusion.

## 1. Input and notation

Use sites $1,\ldots,L$, a conserved density $n_x$ and the exact continuity equation
$$
 i[H,n_x]=j_{x-1}-j_x .
$$
Here $j_0=j_L=0$ for open ends. For instance in a finite-range charge-preserving chain these are the currents across cuts. In a stationary bulk ensemble use a joint energy and sector basis with weights $p_i$. Restrict transitions consistently to allowed sectors and take the bin
$$
 B=\{(i,k):a\Omega\le |E_k-E_i|\le b\Omega\},\qquad 0<a<b<\infty.
$$
Write $D_x=(\sqrt{p_i}\langle k|n_x|i\rangle)_B$, $J_x=(\sqrt{p_i}\langle k|j_x|i\rangle)_B$, and $W$ for multiplication by $E_k-E_i$ on this transition space. The same argument allows two-sided shell restrictions. Suppose
$$
 \left\|\sum_x u_x D_x\right\|^2\le\chi\sum_x|u_x|^2
$$
uniformly in volume, as follows from a static connected covariance norm bound. This is the static hypothesis used in [Damböck #397](https://github.com/OpenRSI-Foundation/physics-commons/issues/397), whose result constrains density spectra on a positive fraction of sites. We have $\sum D_x=0$ exactly since the frequencies are nonzero.

Write $K=J$ on the open chain and $K_x=J_x-L^{-1}\sum_yJ_y$ on the ring. Let $u_k$ now denote a normalized spatial mode of the site graph Laplacian. Use the cosines $\sqrt{2/L}\cos(\pi k(x-1/2)/L)$ for open ends and normalized complex exponentials on a ring, omitting the constant. Let $r_k=k$ for $1\le k<L$ on the path, $r_k=\min(k,L-k)$ on the ring. Define
$$
 m_k=\left\|\sum_x\overline{u_k(x)}D_x\right\|^2,\qquad
 A_L=\frac{\sum_{\rm bonds}\|K_x\|^2}{L^2\Omega^2}.
$$

## 2. Equivalence and a local converse

The following are equivalent along the volume sequence, with constants independent of $L$ and arbitrary positive $\Omega=\Omega_L$.

1. There is a fixed $R$ with $\liminf_L \sum_{r_k\le R}m_k>0$.
2. $\liminf_L A_L>0$.
3. $\liminf_L\max_x\|K_x\|^2/(L\Omega^2)>0$.

In particular even one sufficiently active bond at this scale implies long-wavelength density weight. The index of that bond can vary.

For the proof let $\nabla$ map site functions to successive differences, including the closing bond on a ring. With the orientation $(\nabla u)_x=u_{x+1}-u_x$, the continuity equation gives $\nabla^*K=iWD$. The nonzero eigenvalues $\lambda_k$ of $\nabla^*\nabla$ are $4\sin^2(\pi k/(2L))$ for the path and $4\sin^2(\pi k/L)$ for the ring. The vectors $\nabla u_k/\sqrt{\lambda_k}$ are an orthonormal basis on bonds orthogonal to the null space of $\nabla^*$. Expanding $K$ gives exactly
$$
 A_L=\sum_{k\ne0}\frac{\|W\sum_x\overline{u_k(x)}D_x\|^2}{L^2\Omega^2\lambda_k}.
$$
Consequently
$$
 \frac{a^2}{4\pi^2}\sum_k\frac{m_k}{r_k^2}
 \le A_L\le \frac{b^2}{4}\sum_k\frac{m_k}{r_k^2}.
$$
Each $m_k\le\chi$, hence the right tail beyond $R$ is at most $b^2\chi/(2R)$. This proves the first equivalence, and averaging gives 2 implies 3.

Summing the continuity equation over an arc gives
$$
 \|K_x-K_y\|\le b\Omega\sqrt{\chi\,d(x,y)},\qquad
 \|K_x\|\le b\Omega\sqrt{\chi L}.                                   \tag{1}
$$
Use the number of intervening sites as distance, the shorter arc on a ring. The second bound follows from an open endpoint or from averaging differences on a ring. Suppose the maximum norm is at least $c\Omega\sqrt L$. Fix $0<\varepsilon<1/2$. On an interval of at least $\kappa L$ bonds around a maximizer, possibly one-sided, all vectors differ from the maximizing vector by at most $\varepsilon c\Omega\sqrt L$, where any sufficiently small fixed $\kappa<\varepsilon^2c^2/(4b^2\chi)$ works. Hence all norms are at least $(1-\varepsilon)c\Omega\sqrt L$, proving 3 implies 2. Moreover **every pair** there satisfies
$$
 \frac{\operatorname{Re}\langle K_x,K_y\rangle}{\|K_x\|\|K_y\|}
 \ge 1-\frac{2\varepsilon^2}{(1-\varepsilon)^2}
$$
by expanding the squared distance. Thus one can choose any fixed desired accuracy to parallelism by shortening the interval by a constant factor. The Gram matrix on all bonds has operator norm at least a constant times $L^2\Omega^2$ by testing the normalized interval indicator with small fixed $\varepsilon$. Its trace is at most $b^2\chi L^2\Omega^2$. The trace-to-norm ratio stays bounded even if the number of transitions is exponential.

## 3. What this excludes

Take $\Omega\asymp L^{-z}$ with $z>2$. One sufficient input to condition 1 is the two-window test of #397. For a low density mode with total inelastic mass $s\ge s_0>0$, integrate its spectral measure against $\operatorname{sinc}^2(\omega T/2)$, where $\operatorname{sinc} u=\sin(u)/u$. If the result is at least $s/2$ at $T=1/\Omega$ and at most $s/16$ at $KT$ for fixed $K>1$ (here a scalar), the mass between $\Omega/K$ and $4\Omega$ exceeds $s/4$. Indeed the early bound forces at least $s/3$ below the upper cutoff and the late one allows at most $36s/529$ below the lower cutoff. This avoids assigning a linewidth to a single revival.

In an **open chain** with condition 1 the following constraints hold.

* If outside $o(L)$ exceptional bonds the current mass in this bin satisfies $c_1\Omega^{1+\gamma}\le\|J_x\|^2\le c_2\Omega^{1+\gamma}$ with uniform positive constants, necessarily
$$
                       \gamma=1-1/z .
$$
Indeed on a positive fraction the mass is comparable to $L\Omega^2$, and (1) gives the corresponding upper bound everywhere. A quadratic zero of a smooth spectral density, a nonvanishing regular background and the diffusive square-root law all fail this test for finite $z>2$. More generally a volume-uniform Lipschitz spectral density vanishing at zero would give only $O(\Omega^2)$ mass, too little even if such an upper bound holds away from just $o(L)$ exceptional bonds.
* Normalized cross-bin covariances cannot vanish uniformly between distant active bonds. Nor can they vanish in mean absolute value over pairs, assigning zero to zero-norm rows. A fixed positive fraction of all pairs have separation of order $L$ and normalized covariance bounded below by a positive constant. This concerns correlations **between operators** over the same transitions. It does not exclude random residuals with the required spatial covariance.

On rings the conclusions pertain to $K$, since a circulating component evades the continuity equation. The argument does not require translation invariance, a particular frequency line shape or independence of eigenstates. It uses annular mass, which need not follow from a bare lower bound on a relaxation time. It constrains the stated ETH ansatz only when bin averages of its level-counting and residual factors justify the proposed spectral or covariance bounds. Smoothness at each finite volume alone allows singular size dependence.

For context see [Luitz and Bar Lev](https://arxiv.org/abs/1607.01012), [hydrodynamic ETH](https://arxiv.org/abs/2405.16975) and the [localization review](https://arxiv.org/abs/2403.07111). Run `python -I -B check.py` with NumPy for finite matrix checks.
