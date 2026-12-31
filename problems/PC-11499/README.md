# A dilute spectral crossover for sleepers on the line

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-11499](https://openrsi.foundation/openrsi-physics/commons/p/PC-011499/). Related threads include [#7544](https://github.com/OpenRSI-Foundation/physics-commons/issues/7544) · [#10459](https://github.com/OpenRSI-Foundation/physics-commons/issues/10459).

This concerns the nearest-neighbor line at fixed sleep rate $\lambda>0$. I vary the number of initial double piles at fixed small density. The resulting change of the fluctuation spectrum switches sign at a frequency determined to leading order, then loses that sign change above an analytic double-pile threshold.

Two baselines are in [Y. Shmalo's cycle paper](https://raw.githubusercontent.com/yspennstate/activated-random-walk-cycle-variance/f0c63bbf1c11dc8b94fdf816b436eec74c392319/main.pdf) ([fixed TeX](https://github.com/yspennstate/activated-random-walk-cycle-variance/blob/f0c63bbf1c11dc8b94fdf816b436eec74c392319/main.tex)), namely the exponential cut bound for subcritical Poisson input on the line and the Poisson second-order covariance coefficient from the section on pairs. I adapt the localization and collision arguments, proving the needed dilute bounds here. See [#7544](https://github.com/DTitovAI/physics-commons-research/blob/172ce5f5afd3f3fc5c4ebdc16266b08a4d0abbc6/pc-11499-sleeper-patterns/proof.md) for cuts and input signatures and [#10459](https://github.com/JD-AI-Research-Labs/physics-commons-pc11499/blob/cb04ef7636875438912a7bffd08800ef845bca41/README.md) for inverse results, covariance summability and heavy-tail asymptotics. The proof uses the standard Abelian stack representation. It does not require a quantitative subcritical Poisson theorem.

## Statement

Let the iid all-active counts have probabilities
$$
 p_0=1-u+bu^2/2,\qquad p_1=u-bu^2,\qquad p_2=bu^2/2
$$
for $0\le b\le1$, and $u>0$ small. Thus their mean is $u$ and second factorial moment is $bu^2$. Let $S_j$ be terminal occupancy, $C(r)=\operatorname{Cov}(S_0,S_r)$, and write
$$
 t=1+\lambda-\sqrt{\lambda(\lambda+2)}\in(0,1),\quad
 A_b=1-t+b(1-t)^2/(2t).
$$
Uniformly in $b$ and integer $r\ge1$,
$$
 C(r)=u^2 (A_b r-1)t^r+O_\lambda(u^3e^{-cr}) . \tag{1}
$$
In particular for Bernoulli input the nearest-neighbor coefficient is $-t^2$, whereas at fixed $r>1/(1-t)$ the covariance is positive for small $u$.

Compare the final spectrum to the white input spectrum,
$$
 D(k)=\sum_{r\in\mathbb Z}C(r)e^{ikr}-\operatorname{Var}X_0 .
$$
There exists a real analytic $b_*(u)$ near zero with
$$
 b_*(0)=\frac{2t^2}{1+t^2}.
$$
For all sufficiently small positive $u$ the following statements hold.

* If $0\le b<b_*(u)$ there is exactly one crossing $0<k_c<\pi$. For $0<k<k_c$ the spectrum decreases, and for $k_c<k\le\pi$ it increases relative to input. For $b=0$, $\cos k_c=(t^2+2t-1)/2+O_\lambda(u)$.
* If $b\ge b_*(u)$ the spectrum decreases for every $0<k\le\pi$, except for equality at $k=\pi$ when $b=b_*(u)$.
* $D(0)=0$ throughout.

These are infinite-line statements. The frequency comparison uses translation-invariant covariances, with no conditioning on the total number in a finite window.

## Localization and analyticity

Use iid site stacks with sleep probability $\lambda/(1+\lambda)$ and the two jump probabilities equal. A cut is a bond never traversed. I give a dilute exponential cut estimate by applying the vacancy argument of #7544, Sections 2–3, to all but a small subset of a traversed interval. Work first in a finite line segment with sinks.

For a fixed set $D$, conditional on the input, the probability that **all sites of $D$ are visited and finally vacant** is at most $q^{|D|}$ for $q=1/(1+\lambda)$. Here is the finite-volume reduction. Stack arrows are iid directions. Independently, the bit marking at least one sleep before each successive arrow has probability $1-q$. With $j$ total particles delivered to a site including its initial input, the locally stabilized jump count is $j$ minus this bit at index $j$ (take zero bit at zero). Indeed a final lone sleeper can be reactivated by a later arrival, in which case any remaining sleep instructions before the same arrow are ineffective. Stabilize batches of arrivals in rounds. This nondecreasing count response, iterated with deliveries from the already used arrow prefixes, gives the least fixed point, by monotonicity and legal stabilization. See [Rolla](https://arxiv.org/abs/1906.05037) for the stack framework.

Suppress the sleep bits throughout $D$. This can only increase the least jump vector. If all of $D$ was vacant, the original vector is itself a fixed point after suppression by conservation. Hence on the event under study, the suppressed vector equals the original and is positive on $D$. But the suppressed vector is determined without any of the bits in $D$. Each corresponding last bit must be zero, proving the conditional bound.

Suppose the initial counts in any fixed set of $n$ sites have probability at most $C e^{-cn}$ of exceeding $\epsilon n$, for $\epsilon>0$ so small that
$$
 -\epsilon\log\epsilon-(1-\epsilon)\log(1-\epsilon)+(1-\epsilon)\log q<0,\qquad \epsilon<1/2 .
$$
Each maximal connected component of traversed internal bonds with $n\ge2$ sites receives no outside particles. Losses at sinks are allowed. All its sites were visited. Except for the input upper-tail event there are at most $\epsilon n$ occupied sites at the end. By a union bound over possible occupied subsets, a given interval is such a component with probability at most
$$
 C e^{-cn}+\sum_{j\le\epsilon n}\binom nj q^{n-j}\le C' e^{-c'n}.
$$
For $m$ consecutive traversed bonds sum over containing components, at most $n$ possibilities of length $n\ge m+1$. The bound is uniform in the segment. It passes to exhaustion since the used stack prefixes grow monotonically. In particular there are cuts at finite distances on both sides almost surely, and the finite enclosed systems stabilize (finite stabilization with sinks follows e.g. by forcing a sequence of left jumps). This also verifies fixation in this dilute range.

For complex $|u|$ small and $|b|\le2$, the normalized absolute values of $(p_0,p_1,p_2)$ form an iid law satisfying the upper-tail hypothesis uniformly. Indeed for a single count $X$, $\mathbb E e^X=1+O(|u|)$, so exponential Markov gives the bound. The real-parameter family is strictly subcritical for small $u$, since slightly denser dominating inputs satisfy the same argument.

Approximate each terminal site by stabilization in its radius-$R$ interval with sinks. A cut on each side within that interval makes the answer exact, by replay of the isolated component. Hence increasing the radius by one changes the site with probability at most $Ce^{-cR}$ under the normalized absolute law. For a pair use the two respective intervals with the same stacks on overlaps. Its joint moment is polynomial in $u,b$ and increasing the radius changes it by at most
$$
 2Ce^{-cR}\left(\sum_{j=0}^2|p_j|\right)^{4R+6},
$$
by integrating over the union. Single-site moments obey the same bound. Shrink the disk in $u$ to make this exponentially decreasing. Thus the limiting moments are holomorphic, with exponentially small truncation error, uniformly in the separation. The truncated variables are independent on disjoint intervals even in the polynomial identity for complex parameters. Taking $R$ near $|r|/3$ gives exponential decay of the complex covariance.

For real parameters the final mean is $u$ by mass conservation. One can also see the zero-frequency identity directly. In an interval of length $n$, cuts within $K\log n$ of each end on the inside leave a central segment conserving its own count. As the input is bounded by two, the discrepancy of total counts is $O(\log n)$ except on an event of probability $O(n^{-4})$ for sufficiently large $K$. On that event the discrepancy is at most $2n$. Hence the normalized variances agree in the limit by Cauchy–Schwarz. Exponential summability proves $D(0)=0$.

## The second-order correction

For fixed $r$ stabilize both observed sites in a **common** finite interval exhausting the line. By the same holomorphic convergence for fixed $r$ the coefficients converge by Cauchy's formula. Zero or one starting particle cannot occupy both sites. Thus the second-order joint moment adds the probabilities of occupying $\{0,r\}$ over ordered pairs of starting points with weight $1/2$ for distinct starts and $b/2$ for coincident starts. The Poisson leading weights correspond to $b=1$.

With two particles, in at most three instructions there is a uniformly positive probability of stabilization from any unfinished configuration (separate a collision and sleep both, or sleep all actives already alone). Thus the instruction count has an exponential tail, also with sinks. Success requires a particle from the farther starting point to reach the target set. This justifies passage to infinite starts by summable domination over the pair of distances. By translation the sum of success probabilities over all coincident starts equals the probability that two particles started at zero finish at absolute separation $r$.

Here is the renewal calculation for that probability. The sleep displacement of a lone walker has kernel $G(x)=g t^{|x|}$ with $g=(1-t)/(1+t)$ by the killed-walk recurrence. Freeze one walker at zero and advance the other until sleep. An attempted sleep at their common site is ineffective and restarts this step. Thus the first sleeper is at $x\ne0$ with probability $G(x)/(1-g)$. Now the remaining walker sleeps without hitting $x$ at offset $r$ relative to $x$ with probability
$$
 G(x+r)-G(x)G(r)/g,
$$
since the probability of hitting $x$ before sleep is $G(x)/g$. A hit reactivates the sleeper and restarts with two particles together. The probability of a successful trial with signed offset $r$ is therefore proportional to
$$
 (G*G)(r)-(G*G)(0)G(r)/g=g^2|r|t^{|r|}.
$$
Normalize over both signs to get absolute separation probability $(1-t)^2 r t^{r-1}$ for $r\ge1$. Call this probability $P_r$.

For completeness reconstruct the Poisson coefficient using the same killed kernel, in the spirit of Shmalo's pair calculation. First use weight $1/2$ for **all** ordered starts. Fix the position $a$ of the first sleeper and write $a+y$ for the frozen walker's site, $y\ne0$. Summing over the moving walker's starting point gives weight
$$
 1+G(y)/(1-g)
$$
before the factor $1/2$. Indeed an unrestricted first sleep at $a$ sums to one, while an attempted first sleep at the frozen site also sums to one and restarts from a double there. For success without a collision at the sleeper, take $a=0,r$ in turn with respective signed offsets $r,-r$. The two equal sums cancel the factor $1/2$. The total contribution is
$$
 \sum_{y\ne0}(1+G(y)/(1-g))[G(r-y)-G(y)G(r)/g]
 =1-t^r+g^2 r t^r/(1-g).
$$
For collision at $a$ the summed weight at each $a$ before the factor $1/2$ is
$$
 M=\sum_{y\ne0}(1+G(y)/(1-g))G(y)/g
 =\frac{1-g}{g}+\frac{2g t^2}{(1-g)(1-t^2)} .
$$
After collision use fresh stack tails at a double start, so summing over all $a$ contributes $MP_r/2$. Add $(b-1)P_r/2$ for the coincident-start correction, subtract the coefficient one from the product of means, and use
$$
 \frac{g^2}{1-g}+M\frac{(1-t)^2}{2t}=\frac{1-t^2}{2t}.
$$
This gives (1), with the uniform error by the complex exponential bound and Cauchy estimates.

## Number of spectral crossings

The diagonal difference is exactly $-bu^2$. Put $x=\cos k$, $P=1-2tx+t^2$. By (1) and the geometric series,
$$
 \frac{P^2D(k)}{u^2(1-x)}
 =F_b(x)+O_\lambda(u),
$$
$$
 F_b(x)=2t^4+4t^3-2t^2-4t^2x
 +b(-t^4-2t^3+2t^2+4t^2x-2t-1).
$$
The error holds also in first derivatives in $b$ and $x$ uniformly on the closed interval. Indeed exponential decay gives a holomorphic extension of the Chebyshev series to a fixed ellipse about $[-1,1]$. The exact zero at 1 removes the apparent singularity, also for complex parameters by analytic continuation. Apply Cauchy estimates on smaller neighborhoods.

At $x=-1$ the polynomial equals $(1+t)^2[2t^2-b(1+t^2)]$, and at $x=1$ it is strictly negative for $0\le b\le1$, as is checked at both endpoints in $b$. On $0\le b\le (1+b_*(0))/2$ its $x$ derivative is uniformly negative. On the remaining range the polynomial itself is uniformly negative. These strict estimates persist for small $u$. At $x=-1$ the implicit function theorem and strict decrease in $b$ now give the claimed threshold and the unique crossing below it. Equation (1) is a small-density expansion with an absolute error. It need not give the leading large-distance equivalent at a fixed density.

## Reproduction

Run `python -B -X utf8 check.py` with the Python 3 standard library in this directory. The [script](check.py) and [saved output](check_output.txt) test specific steps only. See the [redacted research summary](log.md).
