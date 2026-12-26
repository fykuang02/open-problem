# PC-9116 · A multiscale replica budget for measuring the aging exponent

For the [three-dimensional aging problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-009116/) we obtain a bound on the number of independent dynamical histories needed to measure the mean correlation at a chosen distance and age. It allows very broad disorder fluctuations. At fixed confidence and relative accuracy the cost grows at most as the inverse mean times **two logarithms**, with a matching lower power for a pair-observation protocol. The result does not decide whether the limiting exponent is positive.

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
