# PC-11498 · Active stationary laws and a density gap bound

**Partial answer to [the conservative ARW question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011498/).** For every dimension, finite $\lambda>0$ and prescribed $\zeta>1$, I construct a translation-invariant stationary probability law of mean density $\zeta$ with no mass on configurations lacking active particles. More precisely, either there is such a law of deterministic spatial density $\zeta$, or there are two such laws of deterministic spatial densities
$$
 0<D_-<\zeta<D_+,\qquad D_+-D_-\le 1/D_+<1/\zeta. \tag{1}
$$
In the second case interpolation gives the stated mean. All the laws have finite second moments. Thus high-density gaps in the set of realizable deterministic densities shrink at least as fast as the reciprocal density.

The hypotheses here are weaker than spatial ergodicity. Deterministic spatial **particle density** alone need not fix all spatial averages. I do not prove translation ergodicity, uniqueness, or existence at prescribed means in $(\zeta_c,1]$. See [Dickman, Rolla and Sidoravicius, Problem 2](https://arxiv.org/pdf/0910.2725#page=15). The recent [one-dimensional explosivity result](https://arxiv.org/pdf/2601.03411#page=2) concerns persistence given a spatially ergodic start. The construction here starts from stationary systems on periodic boxes.

## 1. A two-point balance and compactness

Write $N_x$ for total particle count, $S_x$ for the sleeper indicator and $A_x=N_x-S_x$ for the active count. A sleeping site has exactly one particle. The jump generator of a single continuously active walker is $\Delta f(x)=(2d)^{-1}\sum_{|e|=1}(f(x+e)-f(x))$.

On a torus of $V$ sites take $k>V$ particles. The finite chain has a stationary law. Average it under translations and inversion, and put $a=\mathbb E A_0$. Then
$$
 \mathbb E[A_0N_x]=a\left(\frac{k-1}{V}+\mathbf1_{\{x=0\}}\right). \tag{2}
$$
Indeed, with labels used only for counting, sum an even test function of displacement over ordered pairs of distinct particles. Sleep does not move the pair. Applying the generator to the sum and dividing the expected result by $2V$ gives
$$
 0=\sum_x(\mathbb E[A_0N_x]-a\mathbf1_{\{x=0\}})\Delta f(x).
$$
The subtracted term removes the moving particle itself. Inversion symmetry gives the same identity for all tests, so the coefficient is harmonic and constant. Its sum is $a(k-1)$, giving (2).

Since $N_0(N_0-1)=A_0(N_0-1)$,
$$
 \mathbb E N_0^2=k/V+a(k-1)/V .
$$
Take cubic tori with lengths tending to infinity and $k/V\to\zeta>1$. The bound gives tightness of all marginals, hence a subsequential local limit $\mu$ by a diagonal argument. Uniform integrability of the counts preserves $\mathbb E_\mu N_0=\zeta$ and gives $a\to a_\infty=\mathbb E_\mu A_0\ge\zeta-1$. The limit is translation and inversion invariant. It has finite second moment by Fatou.

## 2. Why the local limit is stationary

Here is a finite-time justification for the limit despite unbounded occupation. Use at each site independent rate-one level clocks indexed by $j\ge1$, with independent uniform directions. A ring moves one particle precisely when $A_x\ge j$. A rate-$\lambda$ clock sleeps a lone active particle. Share all clocks in a box when comparing two processes, one of which may discard particles at its boundary. The law at a site with many particles needs no labels.

Suppose the starts agree in a large box. Let $M_x(s)$ count arrivals at $x$ not matched in the two evolutions by time $s$, including exterior arrivals suppressed for a killed box. Until such an arrival the states at $x$ are identical. Subsequently $|N_x-N'_x|\le M_x(s)$. Indeed, a jump unmatched at departure goes from the larger active count, hence from a total count at least as large as the other. At equal totals it can create a difference of one only at a site already affected. Common departures and sleep events preserve total differences. Therefore the instantaneous unmatched departure rate is
$$
 |A_x-A'_x|\le |N_x-N'_x|+\mathbf1_{\{\text{states differ}\}}\le2M_x(s).
$$
For $b_x(t)$ the expected cumulative unmatched departures, this gives
$$
 b_x(t)\le 2\int_0^t\frac1{2d}\sum_{y\sim x} b_y(s)\,ds
$$
with exterior incoming contributions bounded by using the cumulative expected total departures there. Up to fixed time $T$ all such expected counts are at most $C_T$ uniformly in the volumes. For stationary tori this follows from the density bound. For killed boxes started with uniformly bounded site means $K$, dropping departures from the mass balance bounds the maximum mean by $K e^T$, hence the required departure bound. Iterating to distance $R$ from the exterior costs at most $C_T(2T)^R/R!$. The arrival estimate at a fixed site follows by averaging the neighboring departure bounds, losing at most one layer.

In particular killed-box constructions with a common infinite start of bounded site means and common clocks stabilize on any specified finite space-time window as the boxes increase. The error probabilities for successive boxes are summable. They define the infinite evolution by the local rules. Comparing the stationary torus to a fixed killed box on its interior has the same vanishing error as the box radius increases. For a fixed box, local weak convergence of the starts on the discrete state space gives convergence of their evolved marginals. Taking the torus limit first and then increasing the killed box proves $\mu P_t=\mu$ for every $t$.

## 3. The spatial density and a one-sided moment inequality

Let $D$ be the almost sure and $L^2$ limit of averages of $N_x$ over expanding cubes, by the spatial ergodic theorem. For each fixed time, the expected change in total count in such a cube in absolute value is bounded by the expected number of jumps across its boundary, of order the surface area by stationarity. After division by volume this tends to zero. Consequently $D$ is conserved almost surely between the two times. Thus disintegrating $\mu$ with respect to $D$ gives translation- and inversion-invariant stationary laws $\mu_u$ with deterministic spatial density $u$ for almost every $u$. For precision, take a common full set for rational times and a countable family of cylinder indicators. Right continuity extends the assertion to all times. Finiteness of the second moment holds for almost every conditional law.

We only need the following inequality in the original limit law:
$$
 \mathbb E_\mu[A_0(D-\zeta)]\le0 . \tag{3}
$$
For a fixed cube $B$ containing zero, apply (2) to $A_0 |B|^{-1}\sum_{x\in B}N_x$. By nonnegativity and Fatou, its limiting-law expectation is at most $a_\infty(\zeta+1/|B|)$. Send the cube to infinity in $L^2$ and use $A_0\in L^2$. This avoids assuming uniform integrability of quadratic products along the tori.

## 4. A stationary sleeper bound at fixed spatial density

For a conditional law $\mu_u$ write $a(u)=\mathbb E_{\mu_u}A_0$ and $s(u)=u-a(u)$. We claim
$$
 \operatorname{Var}_{\mu_u}N_0=u(1-s(u)),\qquad s(u)\le1/u\quad (u>1). \tag{4}
$$
For the first assertion, $f(x)=\mathbb E_{\mu_u}[A_0N_x]-a(u)\mathbf1_{\{x=0\}}$ is bounded and harmonic. To verify this locally, apply stationarity to $N_0N_x-\mathbf1_{\{x=0\}}N_0$, the number of distinct ordered pairs at the indicated sites. Moving the first member contributes
$$
 \frac1{2d}\sum_{y\sim0}\mathbb E_{\mu_u}[A_y(N_x-\mathbf1_{\{y=x\}})]
 -\mathbb E_{\mu_u}[A_0(N_x-\mathbf1_{\{0=x\}})]=\Delta f(x).
$$
Moving the second gives $\Delta f(-x)=\Delta f(x)$ by symmetry. Absolute jump increments times rates are integrable by the local second moment, so expectation of the generator vanishes. Cauchy–Schwarz gives boundedness. The bounded harmonic functions of simple random walk on $\mathbb Z^d$ are constant. For example, average the harmonic identity over continuous-time walk steps and couple two such walks from neighboring sites, using identical transverse coordinates and independent walks along the differing coordinate until they meet. One-dimensional recurrence makes the coupling time finite almost surely.

Average this constant over a growing cube. The deterministic spatial density and the $L^2$ ergodic theorem give $f(x)=u a(u)$. At zero this is $\mathbb E N_0(N_0-1)$, proving the variance identity. For $u>1$, the conditional variance between the sleeping and nonsleeping events alone is at least $s(u)(u-1)^2/(1-s(u))$. Comparison gives
$$
 (u-s(u))(1-u s(u))=u(1-s(u))^2-s(u)(u-1)^2\ge0 .
$$
Since $u-s(u)>0$ this proves (4).

## 5. Selecting the densities

If $D=\zeta$ almost surely, $\mu$ suffices. Otherwise there is positive mass on both sides of the mean. Weight the conditional density parameter $u$ by $(u-\zeta)_+$ and separately by $(\zeta-u)_+$. Their total weights agree and are positive. By (3) the upper weighted average of $a(u)$ is at most the lower weighted average. Taking independent draws under these two normalized weights gives at least one pair of admissible conditional laws for which
$$
 a(D_-)\ge a(D_+)>0 .
$$
Indeed otherwise the difference has strictly negative expectation. It follows from (4) that
$$
 D_+-D_-\le s(D_+)-s(D_-)\le1/D_+ .
$$

Each selected law has positive probability of some activity. Remove any mass on the event of global inactivity by conditioning on its complement. This preserves stationarity since global inactivity is absorbing and its probability is constant under the stationary evolution. It preserves deterministic spatial density and the symmetries as well. In particular its mean density is unchanged. Positive probability of activity at the origin follows by translation invariance and countability of sites. Taking the convex combination with upper weight $(\zeta-D_-)/(D_+-D_-)$ now gives the prescribed mean and proves (1). The conclusion does not require claiming that individual translation-ergodic components of a stationary law remain stationary.

[Code](check.py) · [Output](check_output.txt) · [Record](log.md). Run `python -B -I -X utf8 check.py` with NumPy. The test constructs the conservative generator, including waking and sleeping, and solves its balance equations independently of the moment calculation.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
