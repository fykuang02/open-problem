# PC-14343 · A quenched escape curve for a perforated boundary

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014343/). Partial result for a shrinking **total** opening made of many small boundary cells. Each table, cell grid and mask is fixed throughout a trajectory. There is no stochastic absorption on repeated visits. I derive a mixture of exponential curves on arbitrary invariant components, and give explicit examples in a disk and a concentric annulus. This concerns a different family from one connected arc or finitely many windows. It does not settle those families.

See the [open billiards survey](https://arxiv.org/abs/1007.4166), [integrable hitting statistics](https://arxiv.org/abs/1606.04068), [Poisson visits in dispersing systems](https://arxiv.org/abs/1803.06865) and the [drivebelt example](https://arxiv.org/abs/1111.7124). [Issue #9403](https://github.com/OpenRSI-Foundation/physics-commons/issues/9403) concerns optimizing three disk windows. Here arbitrary mixing or independence of successive collisions is unnecessary. The condition on the number of cells matters even in integrable tables.

## 1. The family and limiting rate

Consider a bounded planar billiard with area $A$ and perimeter $P$, normalized equilibrium flow measure, and a well-defined stationary collision section of finite intensity $\nu=P/(\pi A)$. Assume the section represents almost every trajectory as a suspension over a probability-preserving collision map $F$ with normalized collision law $\mu$ and roof $\tau>0$ of finite mean $1/\nu$. The boundary coordinate $q$ has uniform marginal in arclength. These normalizations follow from the inward flux $\int_{-\pi/2}^{\pi/2}\cos\theta\,d\theta/(2\pi)=1/\pi$. No uniform minimum time between collisions is required.

Choose an available part $J$ of the boundary, a finite union of arcs of total length $bP$, $0<b\le1$. Concatenate them in arclength. Divide into $N=jm$ equal cells and open a uniform subset of exactly $m$ cells. Thus $h=b/j$. All probabilities of survival for a given mask refer to the initial flow measure. Define
$$
 D=\{q\in J,\ q(F^l z)\ne q(z)\text{ for every }l\ge1\},\qquad
 R(z)=\frac{E_\mu[1_D\mid\mathcal I_F]}{E_\mu[\tau\mid\mathcal I_F]}(z),
$$
where $\mathcal I_F$ is the invariant sigma field and $q=q(z)$. Transfer $R$ to the flow by constancy along each flight. For every such table one can choose $m=m_j$ sufficiently large so that **almost every sequence of masks** satisfies
$$
 \lim_{j\to\infty}P_{b/j}(s j/b)= E_{\rm flow} e^{-sR/b}
 \quad\text{for all }s\ge0. \tag{1}
$$
Only uniform sampling within each grid is needed, with no independence across $j$. If every fixed positive-lag equality of collision positions is null, replace $D$ by $q^{-1}(J)$. In this case $E_{\rm flow}R=\nu b$, so the limit is nonconstant. For an ergodic flow it is $e^{-\nu s}$, and more generally the limit as $s\to\infty$ is the flow mass of $R=0$.

## 2. Proof

Along a typical trajectory the number $D_*(t)$ of distinct positions in $J$ hit by time $t$ satisfies $D_*(t)/t\to R$. In a finite collision list count a position at its **last** occurrence. From below count collisions in $D$. From above count those without a repeat in their next $l$ collisions, adding $l$ for the end. Apply the ratio of the two Birkhoff averages for these counts and elapsed flight times, then decrease the finite-lookahead events to $D$. This works also under the length-biased section law for a random flow start by absolute continuity. Initial and final partial flights do not change the limit, by the ergodic theorem for successive roof sums.

Let $d$ be the number of distinct grid cells visited by time $s j/b$. Conditional on the trajectory the probability over masks of survival is exactly
$$
 \binom{N-d}{m}\big/\binom{N}{m}.
$$
For each $j$, at the longer horizon $j^2/b$, almost every trajectory has a finite collision list. As $m$ grows, distinct positions in that list eventually occupy distinct cells. Choose $m_j\ge j$ so the probability of any erroneous identification is below $1/j$. This guarantees $d/j\to sR/b$ in probability for each fixed $s$. For $d\le Cj$ the log of the ratio differs from $-d/j$ by $O_C(1/j+1/m)$, by expanding $\sum_{i=0}^{m-1}\log(1-d/(N-i))$. Tightness and bounded convergence give (1) for the mask mean.

Exchanging one selected cell with another changes the flow-averaged survival by at most the probability of visiting either, bounded by their mean visit count $2\nu s/m$ by stationarity. Expose the sample successively without replacement. Conditional completions at any step with different next choices couple by transposing the two choices. The resulting Doob martingale has increments bounded by $2\nu s/m$. Thus deviations by $\delta>0$ have probability at most
$2\exp[-\delta^2m/(8\nu^2s^2)]$
for $s>0$. Borel-Cantelli gives almost sure convergence on the nonnegative rationals, and monotonicity and continuity give all $s$ simultaneously. In particular one may choose deterministic sequences satisfying (1).

## 3. A criterion that avoids a table-dependent choice of grid

It suffices for the collision positions in $J$, numbered by visits to $J$, to have a uniform bound
$$
 \Pr(\text{visits }a,a+l\text{ occupy the same cell})\le C/N,\quad a,l\ge1
$$
on the visiting population, under the initial flow law. Assume in this criterion that this population has infinitely many visits almost surely. Then any $m_j/\log(j+1)\to\infty$ works. In fact the visit count up to the scaled time is tight divided by $j$. For its first $Kj$ visits the expected number of same-cell pairs is at most $C K^2j/m$, so the loss in distinct count divided by $j$ vanishes in probability by first fixing $K$ large. Only the fraction of repeats needs to vanish. Concentration is as before.

## 4. Exact location dependence in a concentric annulus

Use outer radius $R_o$ and inner radius $r>0$, and take $J$ to be the **inner** circle, $b=r/(R_o+r)$. For unit speed let $u$ be the absolute impact parameter. Under the equilibrium flow it has density
$$
 p(u)=\frac{4[\sqrt{R_o^2-u^2}-\sqrt{(r^2-u^2)_+}]}{\pi(R_o^2-r^2)}
 \quad(0<u<R_o).
$$
Indeed fix the velocity by rotation and integrate the two chords at signed offsets $\pm u$. For $u>r$ the trajectory never sees the inner circle. For $u<r$ it alternates, with time
$T(u)=2(\sqrt{R_o^2-u^2}-\sqrt{r^2-u^2})$
between inner hits. Their angular step up to orientation is
$2[\arcsin(u/r)-\arcsin(u/R_o)]$ by integrating the angular change along each straight leg. Its derivative is bounded below by $2(1/r-1/R_o)>0$. Thus the step in turns has bounded density, including after conditioning on $u<r$. For any lag $l$, multiplication by $l$ modulo one preserves an upper density bound (extend the step density by zero to one turn). Same-cell hits require distance in turns at most $1/N$ from zero. This proves the criterion in Section 3.

Consequently the explicit curve is
$$
 \int_r^{R_o}p(u)\,du+
 \int_0^r p(u)\exp[-s/(bT(u))]\,du.
$$
Opening the **outer** circle instead gives no plateau. Use $b=R_o/(R_o+r)$ and replace the upper branch of zero visit rate by $1/(2\sqrt{R_o^2-u^2})$ for $u>r$. On that branch the absolute angle step is $2\arccos(u/R_o)$ with derivative bounded away from zero in modulus, so the same proof applies. With no inner obstacle the disk formula equivalently averages $\exp[-s/(2R_o\sin\pi a)]$ against $2\sin^2(\pi a)\,da$ for oriented step $0<a<1$.

Even though the same-cell pairs are correlated, they enter the proof only through an expected count. No Poisson approximation for the unperforated dynamics is involved. The test integrates the annulus curves and exhausts a finite mask example.

[Work log](log.md)

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
