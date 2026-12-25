# PC-3064 · Fragmentation in the square-root window above the critical filling

**Partial result for the open chain.** Put $b=k-2$, $q=d-1$, and assume $0<1/b<q$. Use any nonempty exact sectors with
$$
 \frac{N-L/b}{\sqrt L}\to\delta,\qquad
 \frac{X-N(L-1)/2}{L^{3/2}}\to\theta ,
$$
where both limits are finite. Denote their uniform law by $\mathbb P_L$. Define $p(\delta,\theta)$ below. I prove
$$
 \limsup D_{\max}/D\le p(\delta,\theta)<1,\qquad
 p(\delta,\theta)=0\quad\Longleftrightarrow\quad\delta\le2|\theta|. \tag{1}
$$
Thus no fixed multiple of $\sqrt L$ extra particles suffices for weak fragmentation. Even a positive multiple gives strong fragmentation if the tilt is large enough, including equality. The bound is **exact for the largest common level set of all the integer prefix invariants** of [Titov, #3796](https://github.com/OpenRSI-Foundation/physics-commons/issues/3796). Every other fiber is negligible when $p>0$. I do not prove connectivity within that exceptional fiber. The result applies to holes as well, using their own two offsets. In particular if $q=2/b$ one of the two bounds always gives zero.

The [earlier chain proof](https://github.com/DTitovAI/physics-commons-research/blob/787b467290016da9853a1b1de9c4f4cfa7701dfe/pc-3064-dipole-components/chain.md) treats $N\le L/b+O(1)$ at the threshold, and separates the strict-density regimes. I use its invariant and [two-constraint probability lemma](https://github.com/DTitovAI/physics-commons-research/blob/787b467290016da9853a1b1de9c4f4cfa7701dfe/pc-3064-dipole-components/probability.md). The new issue above criticality is an actual atom at the endpoint minimum. Centering at the chord and controlling both discrete end slopes resolve its mass. See [background on dipole fragmentation](https://arxiv.org/abs/2208.13800).

## 1. The exceptional fiber

Use sorted particle positions $x_1\le\cdots\le x_N$ with multiplicities. Set
$$
 G_j=\sum_{a=1}^j x_a-bj(j-1)/2,\quad s=G_N/N,\quad M_c=\min_{0\le j\le N}(G_j-cj),\quad c\in\mathbb Z.
$$
Each $M_c$ is unchanged by a move. As in #3796, spread two interior particles in the window one step apart until at most one interior particle remains, ignoring occupancy bounds only in this comparison. Each decreased prefix drops by one and had adjacent gap at most $b-1$, whereas a minimizing interior prefix needs gap at least $b$. Integrality protects the minimum. The terminal list is fixed by the two totals inside the window.

Define $E_L$ by $M_c=\min(0,G_N-cN)$ for every integer $c$. It suffices to check $\lfloor s\rfloor,\lceil s\rceil$ by monotonicity on each side of the chord slope. In particular all points above the chord imply $E_L$, and on $E_L$ all points lie at most $N$ below it. We will show
$$
 \mathbb P_L(E_L)\to p,\qquad
 \max_{F\ne E_L}\mathbb P_L(F)\to0 \tag{2}
$$
where $F$ ranges over the common level sets, omitting the specified endpoint pattern even if it is empty.

## 2. Scaling with the endpoint slopes retained

Let $\sigma^2$ be the variance of the law proportional to $e^{\lambda a}$ on $a=0,\ldots,q$ at mean $1/b$. Write $B_0$ for a standard Brownian bridge conditioned to have zero integral. Define the piecewise linear process with values
$$
 B_L(i/L)=\frac{\sum_{v<i}n_v-Ni/L}{\sqrt L}.
$$
In the uniform topology $B_L\Rightarrow B(t)=\sigma B_0(t)+6\theta(t^2-t)$. Indeed the exact conditioning lemma of Titov gives the centered process with white noise projected off $1,t$, which integrates to $\sigma B_0$. For the mean, the two tilt parameters differ from their limits by $O(L^{-1/2})$ by the nonsingular mean map. Linearizing gives
$\mu_i=N/L+(12\theta/\sqrt L)(i/L-1/2)+o(L^{-1/2})$
uniformly, from the centered first moment. This also gives $\int B=-\theta$.

At $i=x_{j+1}$ the count to the left differs from $j$ by at most $q$. Thus $\sup_{j<N}|x_{j+1}/L-j/N|=O_{\mathbb P}(L^{-1/2})$. Uniform tightness of the modulus of continuity gives
$$
 \sup_{j<N}\left|
 \frac{x_{j+1}-Lj/N}{\sqrt L}+\frac LN B_L(j/N)
 \right|=o_{\mathbb P}(1).
$$
Linearly interpolate $Y_L(j/N)=(G_j-sj)/L^{3/2}$. Its piecewise constant slopes converge in law, uniformly up to both endpoints, to
$$
 -B(t)+\delta(1/2-t)-\theta .
$$
This follows by multiplying $x_{j+1}-bj-s$ by $N/L^{3/2}$ and using $s/\sqrt L\to b(\theta-\delta/2)$. Equivalently use a common representation with almost surely uniform convergence of $B_L$ and then the displayed deterministic inversion estimate. Integration gives
$$
 Y(t)=-\sigma\int_0^t B_0(u)\,du+
 t(1-t)\{\delta/2+\theta(2t-1)\},\qquad
 p=\Pr\{Y(t)\ge0\text{ on }[0,1]\}. \tag{3}
$$
Both $Y_L$ and $Y$ vanish at both endpoints.

## 3. Sign and size of the atom

A negative inward derivative at either end forces $p=0$. At equality one inward derivative vanishes. Near that end integrated Brownian motion has negative excursions larger in magnitude than $Ct^2$ for every integer $C>0$ arbitrarily close to zero almost surely. Indeed along a sequence decreasing to zero the marginal probabilities approach $1/2$ by Brownian scaling. The infinitely-often event has positive probability and is a Brownian germ event. Projection to the conditioned bridge changes the integral by a random $O(t^2)$ there, using the time-reversed process at the right endpoint and the zero integral condition. This treats either sign of the noise and proves the equality case.

For $\delta>2|\theta|$ the deterministic part dominates a positive multiple of $t(1-t)$. The integrated noise is bounded by $\sigma\|B_0\|_\infty\min(t,1-t)$ since its total integral vanishes. A small uniform ball has positive probability, for example by projecting a small Brownian path using the endpoint and area. Thus $p>0$. A single interior value has nondegenerate Gaussian noise, so $p<1$ for every finite pair.

There is almost surely no interior contact with zero on a nonnegative path. Project the driving white noise along $h''$, $h(t)=t^2(1-t)^2$. This direction is orthogonal to $1,t$. After two integrations the corresponding independent Gaussian coefficient multiplies a strictly positive function in the interior, up to a constant sign. Conditional on the complement there is at most one coefficient giving both nonnegativity and interior contact. The same argument gives no atom of $\min Y$ at any negative value.

Use the common representation from Section 2. If $\min Y<0$, then $E_L$ eventually fails. If $Y$ is nonnegative, except on null events both inward slopes are strictly positive and the interior is strictly positive. On fixed small end intervals the slopes of $Y_L$ then point strictly upward moving inward. Replacing $s$ by either adjacent integer perturbs slopes by at most $N/L^{3/2}$. On the remaining compact interval the positive margin also survives both changes. Hence the two integer tests eventually pass. This proves the first limit of (2).

Finally $L^{-3/2} M_{\lfloor s\rfloor}$ converges to $\min Y$, zero on the exceptional event. On the complement of $E_L$ the subprobability laws converge to the law of that minimum restricted to strictly negative values by the same coupling. This limiting measure has no atoms. Tightness and the closed-interval upper bound imply the largest point mass tends to zero. Each remaining common fiber fixes the tested value, proving (2) and hence (1).

## Reproduction

Run `python -IB check.py`. The script enumerates small centered and tilted sectors, verifies the two-integer reduction and compares all invariant fibers against actual block connectivity. For example $L=14,k=5,q=1,N=4,X=26$ gives endpoint fiber size 16 and largest component size 15. The finite tests illustrate why equality for the fiber must not be silently transferred to the connected component.
