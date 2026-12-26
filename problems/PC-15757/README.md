# PC-15757 · The flight immediately following a long flight and its covariance contribution

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015757/) · [Dettmann, Eq. (35)](https://arxiv.org/pdf/1402.7010) · [Nándori, Szász and Varjú, Theorem 1 and Conjecture C](https://arxiv.org/pdf/1210.2231)

## Result

For $d\ge3$ consider the fixed periodic gas in the question with $C^3$ disjoint obstacles and **positive principal curvatures**, and a non-incipient principal horizon. Write $\ell$ for the forward residual flight under invariant flow probability and $\ell'$ for the full flight immediately after its ending collision. Then for each $\epsilon>0$ there are $0<c<C<\infty$ such that
$$
\liminf_{t\to\infty}
\Pr(c t^{1/d}\le\ell'\le C t^{1/d}\mid\ell>t)\ge 1-\epsilon. \tag{1}
$$
This is a probability-order version of the geometric Conjecture C above, also valid with $t^{1/d}$ replaced by $\ell^{1/d}$. I prove the same bound for successive full flights under collision probability and derive a vanishing lag-one contribution at the logarithmic covariance scale. This addresses a dynamical obstruction to the proposed Gaussian limit. It does not control an increasing range of lags or prove the CLT.

## 1. Slab selection and angular tails

Use the principal-horizon decomposition from Nándori, Szász and Varjú (NSV). There are finitely many maximal positive-width slabs modulo the lattice, counted without orientation. For such a slab $H$ let $n$ be a unit normal, $w$ its width and $p_H$ the period in the normal coordinate, the transverse covolume. Let $P$ be the obstacle volume fraction, $S_j$ the area of the unit $j$-sphere and $\sigma_H$ uniform probability on the unit sphere in $n^\perp$. Write $v$ for the velocity.

Let $A_H(t)$ require that the straight segment for times $[0,t]$ lie in this slab. For normal velocity $a$, the admissible normal starting interval has length $(w-t|a|)_+$. Conditional on $a$ and that starting height, the tangential base point is Haar on the $(d-1)$-torus of the parallel lattice and the tangential unit direction $u$ is independently uniform. The density of $a$ on the full sphere is $(S_{d-2}/S_{d-1})(1-a^2)^{(d-3)/2}$. Thus for continuous $f$,
$$
t\,E[f(v)1_{A_H(t)}]\longrightarrow C_H\sigma_H(f),
\qquad C_H=\frac{w^2 S_{d-2}}{(1-P)p_H S_{d-1}}.
$$
Distinct parallel slabs are disjoint up to null sets. Nonparallel intersections have probability $O(t^{-2})$ by the two velocity constraints. NSV Theorem 1 now shows that the event $\{\ell>t\}$ differs from the union by probability $o(t^{-1})$, giving
$$
t\,E[f(v)1_{\ell>t}]\to C_f:=\sum_H C_H\sigma_H(f). \tag{2}
$$
In particular $\ell/t$ is tight conditionally, so (1) implies its stated variant.

## 2. Reaching the first obstacle after leaving the slab

It suffices to work on $A_H(t)$, orienting the normal toward the approached end, with slab heights $-w<z<0$ and $a>0$. We may restrict to
$$
\eta/t\le a\le w/t
$$
at a loss $O(\eta)$ in conditional probability, by the triangular density in Sec. 1. Constants below may depend on $\eta$ and the fixed geometry. Continue the straight line past the exit at height zero, ignoring collisions for the moment. At this exit its tangential position is still Haar independent of $u$ conditional on $a$ and initial height, by translation invariance.

For small $h>0$, all obstacle surfaces in the layer $0\le z\le h$ near this slab end are caps at finitely many tangencies modulo the tangential lattice. This follows by local finiteness in a compact transverse strip, the empty slab and strict convexity. Their total area per tangential period is $O(h^{(d-1)/2})$ and the obstacle outward normals there are $-n+O(\sqrt h)$ by positive curvature. Moreover for **every** height in $[h/2,h]$ the obstacle section contains the same tangential ball of radius $c_0\sqrt h$ around a chosen tangency projection, by the local graph with quadratic bounds.

We use the following elementary estimate on any fixed flat $m$-torus, $m=d-1\ge2$. A straight line from Haar position $x$ with independent uniform unit direction $u$ misses a prescribed ball of small radius $\delta$ over length $J\ge1$ with probability at most
$$
\frac{C}{J\delta^{m-1}}. \tag{3}
$$
Take a nonnegative smooth bump supported in the ball obtained by scaling a fixed nonzero one. Its time average on the segment has mean comparable to $\delta^m$. By Parseval in $x$, the variance is at most
$$
C_N\delta^{2m}\sum_{k\ne0}(1+\delta|k|)^{-2N}
 E_u\min(1,(J|k\cdot u|)^{-2})
\le \frac{C\delta^{2m}}{J\delta^{m-1}}.
$$
Here $k$ runs through the dual lattice. The angular expectation is bounded by $C/(J|k|)$ by integrating near zero, where the coordinate density is bounded even for $m=2$, then bounding the remainder away from zero. The lattice sum follows by shells with $N>m$. Chebyshev proves (3).

Put $h=M t^{-2/d}$ for fixed large $M$. In the interval of heights $[h/2,h]$ the tangential length is at least $c ht$ and the starting position there is again conditionally Haar independent of $u$. A miss of all obstacles up to height $h$ requires missing the indicated ball. By (3) this probability is at most
$$
C/(t h^{d/2})= C M^{-d/2}. \tag{4}
$$
This uses the unrestricted straight continuation, so there is no assumption about uniformity after conditioning on having missed a smaller cap.

## 3. Grazing incidence and the reflected flight

Write $\nu$ for the outward normal of the hit obstacle and $g=-v\cdot\nu>0$ for incidence cosine. We need to exclude much smaller cosines than the local cap scale. On the event of a hit before height $h$, the first collision is by time $C_\eta t$. Under **unconditioned stationary flow**, the probability of any incoming collision by this time in those caps with $|v\cdot n|\le w/t$ and $g\le b t^{-1/d}$ is at most
$$
 C_\eta t\, h^{(d-1)/2}\,\frac{1}{t}\, b t^{-1/d}
 = C_\eta M^{(d-1)/2} b/t . \tag{5}
$$
Indeed bound probability by the expected count. The stationary incoming flux per unit time is proportional to $g\,dS(q)\,dS(v)$ on the incoming hemisphere, by sweeping the surface element along velocity during an infinitesimal interval. The cap area, velocity strip measure and cosine upper bound give (5). Caps can be counted with multiplicities in one lattice period, which only inflates the bound. Dividing by the order $1/t$ slab probability leaves a bound arbitrarily small for fixed $\eta,M$ by choosing $b$ small.

Except for the losses in (4), (5) and the normal-speed cutoff, we have
$$
 b t^{-1/d}\le g\le a+C\sqrt h,\qquad
 v'=v+2g\nu,\qquad
 c_b t^{-1/d}\le -v'\cdot n\le C_M t^{-1/d}.
$$
The lower bound uses $\nu\cdot n\to-1$ and $a=O(t^{-1})$. The reflected trajectory reaches height zero in $O_{M,b}(t^{-1/d})$ time without another collision, by the positive minimum gap between distinct obstacle copies and convexity at the departing one. It must then cross the open slab, yielding the lower bound in (1).

For the other bound fix a height $-w-\zeta$ slightly past the opposite end where an obstacle contains a tangential open ball persisting through a neighborhood of this height. For almost every $u$, translation along $u$ on the tangential torus has dense forward orbits, since no nonzero dual vector is orthogonal to $u$. From **every** starting point it then hits that ball in some common finite time $J(u)$, and this holds also for velocities sufficiently close to $u$. Indeed the successful translates of the open ball cover the compact torus and finitely many suffice, with the cover stable under small perturbations. The tangential component of $v'$ differs from $u$ by $o(1)$ uniformly on the retained events. If the reflected trajectory reaches the specified height without hitting an obstacle, its normal drift in the next $J(u)$ time tends to zero, so it must collide by then. One can take a uniform finite time and velocity tolerance outside an arbitrarily small set of original directions by taking a finite subcollection of the open velocity neighborhoods covering almost every $u$. The exclusion cost uses the original uniform marginal, with no independence assertion about $v'$. The travel time to this height is at most $C_b(w+\zeta+h)t^{1/d}$. This proves (1) by taking $\eta$ small, $M$ large, then $b$ small and finally $t$ large.

## 4. Collision tails and the logarithmic tensor

Let $\mu$ be stationary outgoing collision probability, $\tau_0,\tau_1$ successive full flights, $v_i$ their velocities and $\bar\tau=E_\mu\tau_0$. Suspension integration gives
$$
\bar\tau E[f(v)1_{\ell>t}]=E_\mu[f(v_0)(\tau_0-t)_+].
$$
For $f\ge0$ the right side is the integral of a decreasing tail. Compare difference quotients over $[(1-\delta)t,t]$ and $[t,(1+\delta)t]$ and let $\delta\downarrow0$ in (2). This gives $t^2 E_\mu[f(v_0)1_{\tau_0>t}]\to\bar\tau C_f$, also for signed continuous $f$ by subtraction. Likewise for a bad set $B_t$ of following lengths,
$$
\mu(\tau_0>t,\tau_1\in B_t)\le
\frac{2\bar\tau}{t}\Pr(\ell>t/2,\ell'\in B_t).
$$
Since $\mu(\tau_0>t)\sim\bar\tau C_1/t^2$ with $C_1=C_f$ at $f=1$, (1) transfers to the two full flights by choosing the flow error correspondingly smaller. In particular $\mu(\tau_0>t,\tau_1>t)=o(t^{-2})$.

Write $X_i^{(R)}=\tau_i v_i1_{\tau_i\le R}$. Integration of the preceding angular tail shows
$$
\frac{E_\mu[X_0^{(R)}(X_0^{(R)})^\top]}{2\bar\tau\log R}
\longrightarrow
\sum_H C_H\frac{I-n_H n_H^\top}{d-1}.
$$
Since $S_{d-2}/(d-1)=V_{d-1}$ this is precisely the proposed tensor. At cutoff $R=\sqrt{n\log n}$ the factor $2\log R/\log n$ tends to one.

Furthermore $E_\mu[|X_0^{(R)}||X_1^{(R)}|]=o(\log R)$. For a ratio of the shorter flight to the longer at most $\delta$, the bound is $O(\delta\log R)$ by the diagonal estimates. For larger ratios group the maximum by dyadic scales $[s,2s]$. Each contribution is at most $4s^2\mu(\tau_0>\delta s/2,\tau_1>\delta s/2)=o(1)$ for fixed $\delta$. Sum and then send $\delta\downarrow0$. Centering changes these moments by bounded terms since the first moments are finite.

Thus one-step clustering contributes no leading logarithmic covariance in this class. The higher-lag summation and the distributional convergence remain essential problems. No general decorrelation hypothesis such as [Dettmann's Conjecture 3](https://arxiv.org/pdf/1103.1225) was assumed.

[Code](check.py) · [Output](check_output.txt) · [Record](log.md). Run `python -B -I -X utf8 check.py` to probe the layer and normal-speed scalings for a cubic array of spheres.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
