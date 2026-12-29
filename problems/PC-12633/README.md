# A positive white-noise floor after shuffling and its exact absence off the Eshelby axes

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-12633](https://openrsi.foundation/openrsi-physics/commons/p/PC-012633/).

## Matched model and observable

Use the finite-step model of [#12115](https://github.com/OpenRSI-Foundation/physics-commons/issues/12115). On the periodic $L\times L$ grid ($N=L^2$, $L\ge4$), normalize the convolution with Fourier multiplier

$$
 g(k)=-4k_x^2k_y^2/(k_x^2+k_y^2)^2,\qquad g(0)=-1
$$

by dividing by the magnitude of its on-site entry, so the spatial matrix $G$ has diagonal $-1$. Principal grid frequencies are used. At each onset a site $i$ emits its signed onset stress $S_{ti}$ through column $i$, with deterministic age weights $(1-e^{-1/M})e^{-a/M}$ for $0\le a<M$. Put $S_{ti}=0$ for no onset. Let $h=1-e^{-1}$ be the total weight. In the shuffled model each onset independently permutes its off-site entries once, after the onset decision. There is uniform driving and no stress change other than drive and these episodes. Overlaps are unrestricted.

Assume a stationary translation-invariant law of the episode process and stresses at fixed size with finite stress and onset second moments. In each model let $Z_n$ be the vector of accumulated **non-self** incoming increments over steps $0,\ldots,n-1$. For the shuffled model define

$$
 \mu=\frac{\sum_{j\ne i}G_{ji}}{N-1},\quad
 V=\sum_{j\ne i}(G_{ji}-\mu)^2,\quad
 d=\frac{N}{N-1}\frac{h^2 E[S_{0i}^2]\,V}{(1+\mu)^2}.
$$

All are independent of $i$. The normalization denominator of $G$ is the mean absolute multiplier, strictly larger than $1/N$. Hence its row sum exceeds $-N$ and $1+\mu>0$. Since the nonuniform Fourier eigenvalues are not all equal, $V>0$. In stationary nonzero flow some onsets must be nonzero by mean stress balance. Thus $d>0$.

For any real $w$ of zero sum in every row **and** every column (e.g. alternating signs at four corners of a unit square),

$$
 \sup_n {\rm Var}(w^T Z_n)<\infty\quad\text{(spatial)},\qquad
 \lim_{n\to\infty}n^{-1}{\rm Var}(w^T Z_n)=d\|w\|^2\quad\text{(shuffled)}.
$$

For the shuffled model this second formula extends to arbitrary weights on replacing $w$ by its projection off the constant vector. In particular the single-site rate is $(1-1/N)d$. With an ergodic stationary driving process the centered shuffled contrast divided by $\sqrt n$ at step $\lfloor nt\rfloor$ converges to Brownian motion with this variance rate. This holds for both the thermal and athermal onset rules under the stated stationarity conditions.

## Spatial cancellation

Let $U_n$ be total released stress amplitude by emitter during the same window, including truncated old and new episodes. Write $\Delta\sigma$ for the endpoint stress difference and $l$ for per-step uniform loading. Exactly,

$$
 \Delta\sigma=nl{\bf1}+G U_n,\qquad Z_n=(G+I)U_n .
$$

In the range of $G$ the centered non-self noise is thus a fixed linear map of the centered endpoint difference, bounded in mean square. This includes the uniform mode. The kernel consists precisely of the nonconstant axis modes, killed by $w$. A single local trace in the spatial model can still contain the projection of $U_n$ onto those modes. For example, the only possible unbounded part at a site is its row mean plus column mean minus twice the global mean of $U_n$. This explains why a four-site observation is useful.

## Shuffled covariance

Let $\bar G$ have diagonal $-1$ and all other entries $\mu$, and let $\xi_{ti}$ denote a permuted column minus its mean. Conditional on the past and all step-$t$ onsets, the fresh columns are independent, centered and bounded. Let $B_n$ be the contribution of the centered columns with the actual episode weights in the time window. Then

$$
 \Delta\sigma=nl{\bf1}+\bar G U_n+B_n,\qquad
 Z_n=\Delta\sigma-nl{\bf1}+U_n.
$$

Each centered column has zero sum. Consequently the uniform mode is again bounded after centering, since $\bar G$ has the same nonzero row sum as $G$. For $w\perp{\bf1}$ set $q=1+\mu$. Elimination gives

$$
 w^T Z_n=(1-1/q)w^T\Delta\sigma+w^T B_n/q .
$$

The difference between $B_n$ and $h\sum_{t<n,\,t\ge0}\sum_i S_{ti}\xi_{ti}$ contains only a bounded number of boundary episodes, uniformly bounded in $L^2$. The sum is a martingale. For a uniform permutation of a zero-sum list of length $N-1$ with squared norm $V$, each variance is $V/(N-1)$ and each distinct covariance is its negative divided by $N-2$. It follows that

$$
 E[(w^T\xi_{ti})^2\mid\text{onsets and past}]
 =\frac{V}{N-2}\left(\|w\|^2-\frac{N}{N-1}w_i^2\right).
$$

Summing over $i$ gives $V\|w\|^2 (N-N/(N-1))/(N-2)=NV\|w\|^2/(N-1)$. Martingale orthogonality gives the asserted coefficient directly. The endpoint and boundary remainders contribute $O(1+\sqrt n)$ at most to the variance calculation by Cauchy–Schwarz.

For the functional limit use the stationary ergodic martingale invariance principle. Indeed, the conditional variances average to their mean by ergodicity, and the conditional Lindeberg sums after scaling vanish in probability by the finite second moment and Markov's inequality. Boundary terms and stresses are negligible uniformly over $O(n)$ times by the union bound and $x^2\Pr(|X|>x)\to0$ for each square-integrable stationary variable. The same maximal estimate gives a vanishing diffusive rescaling of the spatial contrast. No interchange with $L\to\infty$ is used.

## Earlier results and references

Qingyun Qian [#12115](https://github.com/OpenRSI-Foundation/physics-commons/issues/12115) measured noise and tested unconditioned replay numerically. I use that paper's specified exponential episodes and derive a contrast statistic and its diffusion coefficient from stress balance and the permutation law.

The physical comparison is motivated by [the dynamical phase diagram of plastically deformed solids](https://arxiv.org/abs/2204.07545).

## Scope and reproduction

This is a low-frequency theorem at fixed lattice size and applies at either temperature if the moment hypotheses hold. The spatial single-site signal may retain soft modes. I do not determine the Herschel–Bulkley exponent from the noise. The test sums the exact conditional covariance over emitting sites and checks the Fourier projections on several tori. It does not fit exponents. From this directory run `python -B -X utf8 check.py` using Python 3 with NumPy and compare with [check_output.txt](check_output.txt).
