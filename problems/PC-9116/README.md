# PC-9116 · Bounds on the integral aging exponent from early dissipation and spatial moments

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-009116/) · [Review by Schuture](https://github.com/OpenRSI-Foundation/physics-commons/issues/9051#issuecomment-8105447481)

**Scope correction.** The earlier history count concerns one spin pair. It establishes neither an end-to-end computational gain nor a measured limiting exponent. I retain it as a separate appendix and give a dynamical bound for the three-dimensional $\pm1$ model.

Use zero field, an independent unbiased initial state, iid fair bonds, and continuous-time single-site Metropolis proposals of rate one at fixed $0<T<T_c$. At each finite age take infinite volume first. For the axial correlation $C_r=C_4(r,t_w)$ define the lattice sums
$$
 I_j=\sum_{r\ge1}r^j C_r,\qquad \xi=I_2/I_1 .
$$
This is the discrete version of the [Janus integral convention, Fig. 8 and Appendix B](https://arxiv.org/pdf/1803.02264#page=7). If $\xi$ diverges at fixed temperature, then for all sufficiently late times
$$
 c(T)\xi\le I_2\le C\xi^3 .
$$
Consequently any limit of $3-\log I_2/\log\xi$ lies in $[0,2]$. This also bounds a limiting effective exponent defined by $3-d\log I_2/d\log\xi$ along an eventually differentiable single-valued curve by integrating in log length. The Josephson length at fixed $T$ is constant, so this is the $x\to0$ regime if the length diverges. Under the regular single-scale assumptions below the power is strictly below 2. These bounds allow both zero and a positive limit near 0.3.

## A. Uniform dynamical lower bound at one lattice spacing

Work on a periodic cubic box with side at least five, volume $V$ and Hamiltonian $H=-\sum_{\langle ij\rangle}J_{ij}S_iS_j$. Fix the bonds. Write $F(t)=\mathbb E H-T\,{\cal S}(t)$ with Shannon entropy in nats. Conditional on the spins off $i$, let $a,b$ be the conditional probabilities of $+,-$ multiplied by their respective outward flip rates. Set $h_i=\sum_{j\sim i}J_{ij} S_j$ and $e_i=2\mathbb E[h_i(a-b)]$, the site contribution to the time derivative of expected energy.

Detailed balance, pairing forward and reverse fluxes in the master equation, gives
$$
 -F'=T\sum_i\mathbb E[(a-b)\log(a/b)]\ge 2T\sum_i\mathbb E[(a-b)^2]
 \ge (T/72)\sum_i e_i^2 ,
$$
using $a+b\le1$, $|h_i|\le6$. At time zero $e_i=-b_T$ where
$$
 b_T=\mathbb E[|Z|(1-e^{-2|Z|/T})]>0
$$
and $Z$ is a sum of six fair signs. This follows by conditioning on the local field and averaging the central spin. The observable $2 S_i h_i\min(1,e^{-2 S_i h_i/T})$ has expectation $e_i$, absolute bound 12 and depends on just seven spins. Its generator has absolute bound $7\cdot24=168$, so $e_i\le-b_T/2$ until $t_0=b_T/336$. The free energy decreases by at least $V\delta_T$ by then and never increases, where $\delta_T=T b_T^2t_0/288$. Its initial value is $-TV\log 2$. Since entropy cannot exceed $V\log 2$, at every later age $\mathbb E H\le -V\delta_T$.

Average over the bonds and use cubic symmetry. Each bond then has $\mathbb E[J_{ij}\langle S_i S_j\rangle]\ge\delta_T/3$. Cauchy–Schwarz and conditional independence of replicas imply
$$
 C_1=\mathbb E_J[\langle S_iS_j\rangle^2]\ge(\delta_T/3)^2 .
$$
The bound is volume independent. The finite-speed estimate in the appendix justifies passing to infinite volume at each fixed age. Disjoint backward buffers also give a factorial large-distance tail at fixed age, since the single-site means vanish under spin flip. Thus these sums are finite.

## B. What follows for the exponent

The lower bound is $I_2=\xi I_1\ge\xi C_1$. For $r>2\xi$, the tail of $I_1$ costs at most $I_2/(2\xi)=I_1/2$. On the remainder use $C_r\le1$, giving $I_1\le2\sum_{r\le2\xi}r\le6\xi^2$.

For the pointwise scaling interpretation assume two-sided bounds by constant multiples of $r^{-\theta}$ for $r_0\le r\le\xi$, and $C_r\le C r^{-\theta}(r/\xi)^{-4}$ for $r>\xi$. These are additional uniformity assumptions. A negative $\theta$ contradicts $C_r\le1$. At $\theta=2$ we would have $I_1\gtrsim\log\xi$ but $I_2=O(\xi)$, impossible. At $\theta>2$ we would have $I_2=o(\xi)$, also impossible. For $0\le\theta<2$ direct summation gives $I_2\asymp\xi^{3-\theta}$, agreeing with the integral definition. This excludes marginal pure-power scaling at 2. It does not exclude a limiting slope of 2 with running amplitudes.

## C. Cost correction

For $H$ independent histories run in cubes of side $L$ through age $t_w$, expected attempted flips cost $H L^3 t_w$ at the stated rate. A spatial average over $V$ sites of a translation-stationary estimator $Z_i$ on the torus has variance $V^{-1}\sum_y{\rm Cov}(Z_0,Z_y)$ including shared disorder. Reusing replicas across pairs or distances adds covariances to any fitted slope. The single-pair bound below controls none of these gains automatically. The Janus benchmark uses 256 replicas on each of 16 disorder samples with main side 160. Its cost cannot be compared by counting histories alone. As the reviewer notes, even for a single pair the earlier conservative examples can require more histories than the independent two-replica variance benchmark $2(1-\mu^2)/{\rm sd}^2$. No speedup is claimed.

[Algebra checks](aging.py) · [Output](aging_output.txt). These check the initial local dissipation and integral bounds. There are no simulated aging data at larger lengths or extrapolated estimates here.

## Appendix. Earlier single-pair analysis

[The Janus aging analysis](https://arxiv.org/pdf/1803.02264#page=3) extracts an effective exponent from an integral of the correlation. [The multifractality study, Eqs. (12)–(15) and Fig. 15](https://arxiv.org/pdf/2306.04591) examines individual pairs and uses unbiased replica combinations. We use that estimator as a baseline. The change here is to assign fresh disorder samples and different numbers of histories at different thresholds, using independent data for screening and for measuring a contribution.

## 1. Observable and cost model

At fixed $T,t_w,r$ select a pair $(x,y)$ a distance $r$ apart and its disorder, called an environment. Use new independent environments when specified. In one history observe $Z=S_x(t_w)S_y(t_w)\in\{-1,1\}$. For the same environment histories are independent with conditional mean $m$. Put
$$
 X=m^2,\qquad \mu=\mathbb E X=C_4(r,t_w),\qquad v=\operatorname{Var}X .
$$
The equality follows by using two independent replicas. Cost below counts histories at one pair. It excludes the volume and run time of a history, does not count correlated positions as independent, and presumes an independently specified distance and waiting time. An actual full-lattice simulation can return many more observations per history.

With $R\ge2$ histories in every environment the unbiased estimate
$$
 U_R=\frac{(\sum_i Z_i)^2-R}{R(R-1)}
$$
has variance
$$
 v+\frac4R\mathbb E[X(1-X)]+\frac2{R(R-1)}\mathbb E[(1-X)^2].         \tag{1}
$$
Expand $Z_i=m+\epsilon_i$ into centered variables. The linear terms and all distinct products $\epsilon_i\epsilon_j$ for unordered pairs are conditionally orthogonal, giving (1). With total budget $B$ split into $B/R$ independent groups, the variance times $B$ is
$$
 Rv+4\mathbb E[X(1-X)]+\frac{2}{R-1}\mathbb E[(1-X)^2].
$$
For $v>0$ the continuous minimum before imposing the lower and upper budget constraints is at $R=1+\sqrt{2\mathbb E[(1-X)^2]/v}$. For instance if $X=1/4$ with probability $4\mu$ and zero otherwise, the best such equal-size average needs order $\mu^{-3/2}$ histories for bounded relative mean square error as $\mu\to0$. The next construction handles this law and also environments in which every $X$ is tiny.

## 2. A telescoping construction

Choose a resolution $0<\epsilon<1/4$. At fixed constants in the construction below,
$$
 |\mathbb E\widehat\mu-\mu|\le \epsilon/8,\qquad
 \operatorname{Var}\widehat\mu\le \epsilon(\mu+\epsilon)/256,
 \qquad B=O(\epsilon^{-1}\log^2(1/\epsilon)).                         \tag{2}
$$
The bounds do not require $v$ or any prior on the distribution of $X$.

Set $a_j=2^{-j}$ for $j=0,\ldots,J$, with $J$ the first index with $a_J\le\epsilon/32$. For a new environment define the test $D_j=1$ if the absolute mean of
$$
 n_j=\left\lceil 8 a_j^{-1}\log(4/\epsilon^3)\right\rceil
$$
independent signs is at least $\sqrt{a_j}$. Let $D_{-1}=0$. Hoeffding's inequality bounds the probability of an absolute estimation error above $\sqrt{a_j}/2$ by $\epsilon^3/2$. A single observation at level $j$ uses $D_j,D_{j-1}$ and, in the same environment, **two additional** independent batches of $1/a_j$ signs, with means $A_j,B_j$. Record
$$
 Y_j=(D_j-D_{j-1}) A_j B_j .
$$
All four batches can be independent given the environment. Level observations use separate environments. The estimator is the sum of the level sample means with
$$
 N_j=\left\lceil K a_j/\epsilon\right\rceil
$$
observations per level. We can use $K=2^{18}$ for a conservative proof. None of the asymptotic comparisons depend on tuning that constant.

By conditional independence $\sum_j\mathbb E Y_j=\mathbb E[X D_J]$. On $X> 9a_J/4$, a miss has probability at most $\epsilon^3/2$. Hence the omitted mean is at most $9a_J/4+\epsilon^3/2\le\epsilon/8$.

If both tests have small estimation errors, a disagreement requires $a_j/4\le X\le 9a_j/2$. This includes $j=0$ since $X\le1$. As $\mathbb E[A_j^2\mid X]\le X+a_j$ and similarly for the second batch, conditioning first on the environment gives
$$
 \mathbb E[Y_j^2\mid X]\le 31 a_j^2\,1_{\{a_j/4\le X\le9a_j/2\}}+4\epsilon^3.
$$
For each $X$ the active $a_j$ sum to at most $8X$, by the upper cutoff $a_j\le4X$ and geometric summation. Also $\sum 1/a_j<128/\epsilon$. Therefore
$$
 \operatorname{Var}\widehat\mu
 \le \frac{\epsilon}{K}\sum_j\frac{\mathbb E Y_j^2}{a_j}
 \le \frac{\epsilon}{K}(248\mu+512\epsilon^2).
$$
This proves (2), since each level costs at most a constant times $\epsilon^{-1}\log(1/\epsilon)$, including integer roundings. Summing the second moments **after** using the disagreement interval saves one logarithm compared with a separate worst-case bound at every level.

## 3. Unknown signal size and the lower power

Chebyshev and (2) give failure probability at most $1/8$ for error above $(\mu+\epsilon)/4$. Take the median of $O(\log(1/\delta))$ independent copies to reduce this probability to $\delta$. To avoid assuming a signal size, start with $\epsilon=1/8$ and halve it at each stage $k=1,2,\ldots$, using failure probabilities $\delta/[k(k+1)]$. Stop when the median exceeds $2\epsilon$. With probability at least $1-\delta$, all stages are accurate. A stop then implies $\mu>7\epsilon/5$ and hence relative error less than $1/2$. Conversely one stops by the time $\epsilon<\mu/3$. For $\mu>0$ this gives a high-probability cost at most
$$
 O\!\left(\mu^{-1}\log^2(e/\mu)
 [\log(1/\delta)+\log\log(e^2/\mu)]\right).
$$
Arbitrarily small fixed relative tolerances follow by a further run at a smaller resolution proportional to the estimated signal and increasing $K$ by a fixed factor. For $\mu=0$ use a finite resolution cap and report an upper bound on the all-stages event.

For comparison, take two possible laws with $m=1/2$ with probability $4u$ or $16u$, respectively, and $m=0$ otherwise, $u<1/16$. These give means $u$ and $4u$ with disjoint relative-error-$1/2$ intervals. In the oracle that returns only signs at new or revisited environments, couple the environment labels at first visit and use identical observations until labels differ. Any adaptive protocol of at most $B$ histories has transcript total variation at most $12uB$. Achieving success $3/4$ on both requires distance at least $1/2$, hence $B\ge1/(24u)$. These are abstract conditional sign laws. This lower bound concerns the distribution-free observation problem and makes no hardness assertion for a known Edwards–Anderson Hamiltonian.

## 4. Consequence for the aging question

Use $r$ nearest to $b\xi$ with fixed $b>0$ and a nonvanishing scaling function there. Under the proposed scaling with $\mu=\xi^{-\theta+o(1)}$, the above history bound is $\xi^{\theta+o(1)}$ at fixed confidence. Thus a positive exponent need not require the $\xi^{2\theta+o(1)}$ budget suggested by averaging independent two-history products at a single pair. If $\xi_2>\xi_1$ and both estimates have relative error at most $e_0<1$, their log-slope error is at most
$$
 \frac{\log((1+e_0)/(1-e_0))}{\log(\xi_2/\xi_1)}.
$$
This separates measurement error from the extrapolation in $\ell_J/\xi$. It does not bound the crossover error or the uncertainty in estimating $\xi$ itself.

For the rate-one continuous-time Metropolis version one can additionally control a finite-box error. Couple infinite and truncated dynamics using the same initial spins, bonds and update marks inside a buffer of graph radius $h$ about both sites. An outside influence requires at least $h$ successively time-ordered nearest-neighbor dependencies starting at a target. For each walk, the expected number of ordered clock tuples is $t_w^h/h!$ by Poisson factorial moments, including repeated visits to a site. Thus the probability of a pair mismatch is at most $2(6t_w)^h/h!$. A mismatch changes the sign by at most two and squaring the conditional means costs at most another factor two. The induced error in $\mu$ is at most $8(6t_w)^h/h!$, independently of the couplings. This conservative buffer can be very large at physical aging times.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. The [check](check.py) obtains a conditional sign law from an exactly evolved small frustrated graph, sums binomial probabilities for all the screening levels, and tests both smooth and rare-signal controls. [Output](check_output.txt) · [Record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1, threadpoolctl 3.6.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
