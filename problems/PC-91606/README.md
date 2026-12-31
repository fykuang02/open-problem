# A diffusive spectral gap for the alternating ball–piston path

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91606](https://openrsi.foundation/openrsi-physics/commons/p/PC-091606/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with source comparison, derivation, drafting and verification. This is a research note for expert review.

**Answer.** Yes. For the kernel, both orientations and the isolated endpoints in [Li's #15771](https://github.com/OpenRSI-Foundation/physics-commons/issues/15771), the displayed Dirichlet form $\mathcal D$ satisfies
$$ \operatorname{Var}_{\pi_N}f\le C N^2\mathcal D(f). $$
This is the specified version of [Bálint et al., Conjecture 6](https://arxiv.org/pdf/2009.06284#page=36), with rates from [the ball–piston model, Eq. (30)](https://arxiv.org/pdf/1510.06408#page=13). The input on long paths is [Sasada, Theorem 1 and Eq. (2.1)](https://arxiv.org/pdf/1305.4066). Its homogeneous sites will represent whole cells. The internal shares are controlled separately. All unspecified constants below are independent of $N$.

[Peng, Deng and Zou, Lemma 2 and its proof](https://arxiv.org/pdf/2612.23908v2#page=5) already use a two-jump lower density and a sweep from a largest site to obtain a fixed-length shell gap. Their constant there depends on the block length. Below I spell out a version for pairs and four sites to fix the normalization. The size-uniform step is the passage to homogeneous cell totals and the separate estimate on internal shares.

## Two elementary comparisons

If a reversible Markov step $P$ with stationary law $\nu$ satisfies $P^k(x,dy)\ge\epsilon\,\eta(dy)$ almost everywhere for a probability $\eta$, then
$$ \epsilon\operatorname{Var}_\nu f\le
 \mathbb E_\nu[(f(X_k)-f(X_0))^2]\le 2k^2\langle f,(I-P)f\rangle_\nu . $$
The lower bound integrates against the product of $\nu$ and $\eta$. The upper telescopes with Cauchy–Schwarz and stationarity. The same proof works for unbounded square-integrable functions since $\nu\ge\epsilon\eta$.

Condition on a neighboring ball and piston having sum $s>0$, and fix the exterior. Write $x=p/s$ and $y=u/s$. In units of $\sqrt s$ the kernel is
$$ q(x,y)=\frac{\max(\sqrt y,\sqrt x)}{\sqrt{y(1-x-y)}}\mathbf1_{0<y<1-x}. $$
The reversible density is $1/(2\sqrt x)$ by symmetry after multiplication. This argument uses the piston coordinate on either side. The integral of $q$ is at most $\pi$ by the arcsine integral, and $q\ge1$ on its open support. Take the jump density $q/\pi$ and hold with the unused probability. If $x\le3/4$, a jump into $(0,1/4)$ has probability at least $1/(4\pi)$. If $x>3/4$, the entire jump interval lies there and its probability is at least $\sqrt x$ by the same arcsine integral. From there the next step dominates $dy/\pi$ on $(0,1/2)$. The preceding comparison gives
$$ \mathcal D_e(f)\ge c_2\,\mathbb E_{\pi_N}\left[\sqrt{s_e}\operatorname{Var}_e f\right] $$
where $\operatorname{Var}_e$ resamples the pair conditionally and the total form sums the original edge forms. The bounds are uniform as $x$ tends to either endpoint. Boundary faces have zero stationary measure. This already proves the result for $N=1$.

Now condition on four consecutive sites $B,P,B,P$ with sum one. For a discrete step choose one of the three edges uniformly and perform conditional pair resampling with probability $\sqrt{s_e}/2$, holding otherwise. This is reversible since $s_e$ is unchanged. Its Dirichlet form is $1/6$ times the sum of the three weighted conditional variances in the last display.

This step admits a six-step minorization. Choose the leftmost largest site $m$, whose energy is at least $1/4$. Use edges $m-1,m-2,\ldots,1$ in that order, at each resampling leaving at least half the pair sum on the left. Each prescribed move has probability bounded below by a fixed positive number because the incoming energy is at least $1/32$ and either beta law for the left fraction has positive mass above $1/2$. Hold for $4-m$ steps. Site 1 now carries at least $1/32$. Next use edges $1,2,3$ in that order, leaving the left energy in
$$ J=(1/256,1/128) $$
at each step. The incoming sum is always at least $1/32-2/128=1/64$. For each possible pair orientation the resampled left energy has density at least $1/(2s_e)\ge1/2$ throughout $J$. Thus the three final energies on sites 1 to 3 dominate a constant times Lebesgue measure on $J^3$, with site 4 fixed by conservation. This is a common lower bound regardless of the starting $m$.

By the six-step comparison and homogeneity upon restoring the sum $S$, the three original forms control a constant times $\mathbb E[\sqrt S\,\operatorname{Var}_{\rm four} f]$. Sum over adjacent cells $(B_i,P_i),(B_{i+1},P_{i+1})$. No original edge is charged more than twice, so
$$ D:=\sum_{i=1}^{N-1}\mathbb E[\sqrt{S_i}\operatorname{Var}_{{\rm four},i}f]\le C\mathcal D(f). $$

## Lifting a homogeneous gap

Let $X_i=B_i+P_i$, $S_i=X_i+X_{i+1}$ and $Y_i=P_i/X_i$. By grouping Dirichlet coordinates, $X/(2N)$ has identical shapes $3/2$ and is independent of the independent $\mathrm{Beta}(1/2,1)$ shares $Y_i$. Four-site resampling draws the split of $S_i$ with $\mathrm{Beta}(3/2,3/2)$ and independently refreshes both shares. Denote these commuting projections by $Q_i$ on totals and $A_i$ on shares. With weight $\sqrt{S_i}$ their product is the four-site projection. Therefore $D$ dominates each of
$$ \sum_i\mathbb E\sqrt{S_i}|f-Q_i f|^2,\qquad
   \sum_i\mathbb E\sqrt{S_i}|f-A_i f|^2 $$
by orthogonal decomposition in the weighted space.

Apply Sasada's theorem to the first sum at fixed $Y$. The reference chain is exactly (2.1) on $N\ge2$ sites, with shape $\gamma=3/2$, exponent $m=1/2$, mean energy 2. Its rate is continuous on the closed quadrant, its split law is constant and the conditioned Gamma product is reversible by conditional resampling. At any mean $a>0$ its two-site gap is $\sqrt{2a}$, verifying hypothesis (1.3). Hence
$$ \mathbb E_Y\operatorname{Var}_X f\le C N^2 D . $$

Put $h(Y)=\mathbb E_X f$. Tensorization gives $\operatorname{Var}_Y h\le2\sum_i\mathbb E_Y|h-A_i h|^2$, by assigning each single share to an incident edge and enlarging the set resampled. For each $i$ weighted Cauchy–Schwarz gives
$$ |h-A_i h|^2\le \mathbb E_X[S_i^{-1/2}]\,\mathbb E_X[\sqrt{S_i}|f-A_i f|^2]. $$
Here $\mathbb E_X S_i^{-1}=(3N/2-1)/(4N)$ by the first inverse moment of $\mathrm{Beta}(3,3N/2-3)$ for $N>2$. This formula also holds at $N=2$ since $S_1=4$. Thus $\operatorname{Var}_Y h\le C D$. Total variance proves the claim without a small-energy cutoff.

The argument gives no sharp prefactor and makes no hydrodynamic-limit assertion. The code checks the minorization geometry and inverse-moment algebra. The lower bound for all lengths uses the cited theorem.
