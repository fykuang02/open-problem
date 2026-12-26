# PC-15756 · A slab obstruction and a conditional route to flow rates

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015756/) · [Dettmann, Sec. 4](https://arxiv.org/pdf/1402.7010)

Consider the compact periodic Lorentz gas of the question in $d\ge3$, with at least one positive-width principal slab. I obtain the following results.

* Unconditionally, for every $0<\eta<1/2$ there is a fixed $\eta$-Hölder observable smooth to all orders along the flow whose time-integral variance has order $t^{1-2\eta}$. Its autocorrelation cannot be $o(t^{-1-2\eta})$. Thus no power strictly better than $1/t$ can work across the entire class with arbitrary positive Hölder exponents.
* Assuming a collision tower with exponential return tail and the itinerary, hyperbolicity and nonresonance hypotheses in Sec. 2, the flow has correlations $O_\epsilon(t^{-1+\epsilon})$ for regular observables, for each $0<\epsilon<1$. A further short-return test in Sec. 4 suffices for $O(1/t)$. The argument uses the general flow theorem of Bálint, Butterley and Melbourne. I give estimates for the induced roof, including an endpoint comparison independent of the number of flights.
* If strict convexity allows isolated zero curvatures, the map's proposed exponential bound fails in general. Section 5 gives a smooth example. This obstruction does not apply to strictly dispersing positive-curvature tables.

The conditional results do not construct a higher-dimensional infinite-horizon tower. For positive curvatures the general unconditional upper rates, and sharpness at a specified Hölder exponent, remain open here.

## 1. An unconditional obstruction with a regular observable

Let $z$ be the normal coordinate modulo its transverse period, $a=v\cdot n$ the normal velocity and $\chi$ a smooth nonconstant function compactly supported in the interior of a collision-free slab interval. Define
$$
 f(q,v)=\chi'(z)|a|^\eta,\qquad
 G(q,v)=\chi(z)|a|^\eta/a
$$
with $G=0$ when $a=0$. The observable $f$ has mean zero since the tangential cross section is the full torus throughout its support. It is $\eta$-Hölder, as are all its flow derivatives, because the $j$th derivative there is $\chi^{(j+1)}(z)a^j|a|^\eta$ and everything vanishes near the collision surfaces. Write $\Phi_s$ for the flow.

For almost every initial condition,
$$
 S_t=\int_0^t f\circ\Phi_s\,ds=G\circ\Phi_t-G.
$$
This follows on each segment, with zero endpoint values at all collisions. In particular **only the endpoint segments contribute**, even for orbits with many collisions. Each segment contribution of duration at most $t$ is bounded by $C\min(t |a|^\eta,|a|^{\eta-1})$. This applies also to the unbroken case. By invariance and bounded normal-velocity density near zero,
$$
 E S_t^2\le C\left[t^2\int_0^{1/t} a^{2\eta}\,da+
 \int_{1/t}^1 a^{2\eta-2}\,da\right]\le C' t^{1-2\eta}.
$$
For the reverse inequality choose intervals of starting heights and positive displacements $b$ bounded away from zero, with the intervening segment in the slab and $|\chi(z+b)-\chi(z)|\ge c$. Impose $ta=b$ in this displacement interval. This set has probability at least $c'/t$ and there $|S_t|\ge c''t^{1-\eta}$. Hence $E S_t^2\asymp t^{1-2\eta}$.

Let $C_f(s)=E[f(f\circ\Phi_s)]$. If $C_f(s)=o(s^{-1-2\eta})$, then
$$
 E S_t^2=2\int_0^t(t-s)C_f(s)\,ds,\qquad
 \int_0^\infty C_f(s)\,ds=0
$$
by division by $t$ and dominated convergence. Replacing the first term by $-2t\int_t^\infty C_f(s)\,ds$ and estimating the weighted term gives $E S_t^2=o(t^{1-2\eta})$, a contradiction. For any proposed improvement $O(t^{-1-\delta})$ applying to every such observable take $2\eta<\delta$. This argument avoids an assumption about cancellation between free and collided trajectories.

## 2. Conditional framework and a roof estimate

Write $T$ for the collision map, $\nu$ for invariant collision probability, $h$ for the free-flight time and $\bar h=\int h\,d\nu$. The following are sufficient hypotheses for the flow assertion.

1. Assume the nonuniformly hyperbolic map structure of [Bálint, Butterley and Melbourne (BBM), Sec. 7.1, including (7.1)–(7.4)](https://arxiv.org/pdf/1710.02671). In particular the induced map $F=T^R$ on a product set $Y$ has stable leaves and a Gibbs-Markov quotient with separation time $s$. Take the invariant base probability $m$ with $m(R>n)\le C e^{-cn}$ and tower projection equal to $\nu$. Thus for nonnegative $b$,
$$
 \int_Y\sum_{i=0}^{R-1} b(T^iy)\,dm(y)=\left(\int_Y R\,dm\right)\int b\,d\nu.
$$
2. On each base atom fix the sequence of lifted obstacle copies through the return, aligning the initial copy. Assume that throughout this word, including its endpoint, corresponding collision positions of points on the same stable leaf differ by at most $C d_Y(y,y')$, and on the same unstable leaf by at most $C\vartheta^{s(y,y')}$ with $0<\vartheta<1$. Use the base metric from the product bounds. These requirements are explicit about intermediate positions since the inducing time need not count first returns.
3. Assume absence of approximate eigenfunctions for the induced suspension as in BBM. One sufficient test, BBM Proposition 6.6, is three fixed points of $F$ in the indicated partition with flow periods $L_1,L_2,L_3$ for which $(L_1-L_3)/(L_2-L_3)$ is Diophantine.

For the map itself, under the hyperbolic structure, exponential unstable-leaf return tail and ergodicity of every power in [Young, Theorem 2](https://math.nyu.edu/~lsy/papers/towers-billiards.pdf), exponential Hölder mixing follows directly from that theorem. I do not identify its full hypotheses with the three conditions above. Flow nonresonance is unnecessary for that map statement.

For the flow the induced time is $\varphi=\sum_{i<R} h\circ T^i$. Its variation need not be estimated by adding $R$ crude bounds. For two paths hitting the same sequence of convex obstacles write $q_i,q_i'$ for their positions and $u_i$ for the first path's unit velocity on leg $i$. Convexity of the norm implies for every prefix length $l$,
$$
 \sum_{i<l}\bigl(|q_{i+1}'-q_i'|-|q_{i+1}-q_i|\bigr)
 \ge u_{l-1}\cdot(q_l'-q_l)-u_0\cdot(q_0'-q_0)
 +\sum_{0<i<l}(u_{i-1}-u_i)\cdot(q_i'-q_i).
$$
Each interior term is nonnegative. Reflection makes $u_{i-1}-u_i$ a nonpositive multiple of the obstacle's outward normal, and $q_i'$ is in its inward half-space. Exchange the paths to get
$$
 |\text{difference of prefix durations}|
 \le |q_l'-q_l|+|q_0'-q_0|. \tag{1}
$$
In particular BBM (8.1) and (8.2) hold, so their Lemma 8.3 gives condition (H).

For clarity, BBM Definition 7.6 for the individual flights and observables also follows for phase-Hölder observables which are uniformly Hölder in elapsed time, using the latter control also for the finitely many required derivatives of the smooth factor. For two points in one atom compare both to their product intersection. Positions along corresponding endpoint lists differ by at most
$$
 D_0=C(d_Y(y,y')+\vartheta^{s(y,y')}).
$$
This uses the product bound and equality of separation times under stable projection. Leg lengths differ by at most $2D_0$, and unit directions by at most $C D_0$ since the minimum distance between obstacle copies is positive. At time $u$ on either path, evaluate the intersection path at the same fraction of the corresponding leg. Its time differs from $u$ by at most $2D_0$ by interpolating (1) at successive endpoints. Position differs by at most $D_0$ by linear interpolation. Thus the two comparison times differ by at most $4D_0$ and the observed differences are $O(D_0^\eta)$ for exponent $\eta$. Use matched one-sided values at endpoints. This is the dynamic Hölder comparison with a possible change of contraction factor. Observables in Sec. 1 qualify.

## 3. Tail from a single-flight estimate

The free residual time in the invariant flow has survival probability $O(1/t)$ by [Nándori, Szász and Varjú, Theorem 1](https://arxiv.org/pdf/1210.2231) in this principal-slab case. Suspension integration gives
$$
 \int(h-t)_+\,d\nu=O(1/t),\qquad \nu(h>t)=O(t^{-2}),
$$
the second by using the first at $t/2$. These statements require no tower assumption. Choose $M=\lceil A\log t\rceil$ with $A$ large enough that $m(R>M)=O(t^{-3})$. On $R\le M$ the contribution of flights of duration at most $t/(2M)$ is at most $t/2$. Thus by Markov's inequality and tower projection,
$$
 m(\varphi>t)\le O(t^{-3})+
 \frac{2 E_m R}{t}\int h\,1_{\{h>t/(2M)\}}\,d\nu
 =O(t^{-2}\log t).
$$
In particular this is $O_\epsilon(t^{-2+\epsilon})$. [BBM, Corollary 8.1(b) and its dynamically Hölder extension](https://arxiv.org/pdf/1710.02671) now give the conditional $O_\epsilon(t^{-1+\epsilon})$ rate with one factor sufficiently smooth in the flow direction (the required order may depend on $\epsilon$). No estimate of successive long-flight probabilities entered this part.

## 4. A sufficient test for removing the exponent loss

In addition to Sec. 2 suppose, for all large $u$ and sufficiently large fixed $A'$ (for example $A'>3A$), that
$$
 \sum_{j=1}^{\lceil A'\log u\rceil}\nu(h>u,\ h\circ T^j>u)
 \le \frac{C}{u^2(\log\log u)^2}. \tag{2}
$$
This concerns only a logarithmic range of collision lags. Then $m(\varphi>t)=O(t^{-2})$, sufficient for BBM to give $O(1/t)$.

Indeed exclude $R>M$ as before and any flight above $t/16$ in the return, at total cost $O(t^{-2})$ by tower projection. On the remaining set divide lengths into $(u,2u]$ with $u=t/32,t/64,\ldots$, stopping at the first $u\le t/(4M)$. Shorter flights together contribute at most $t/4$. All bins with only one flight together contribute at most $\sum 2u\le t/8$. For a bin let $N_u$ count its visits on the return, set to zero when $R>M$. By counting pairs and then using tower projection,
$$
 \int N_u^2 1_{N_u\ge2}\,dm
 \le 4(E_m R)\sum_{j=1}^{M}\nu(h>u,h\circ T^j>u).
$$
Here $M\le A'\log u$ for all bins at large $t$. By (2), the $L^2(m)$ norm of $2uN_u1_{N_u\ge2}$ is $O(1/\log\log t)$ uniformly. There are $O(\log\log t)$ bins. Their sum therefore has bounded second moment and the required tail follows. This test does not follow merely from a one-step estimate.

## 5. A qualification about map mixing

If smooth strictly convex means that boundaries contain no line segment but may have flat points, place obstacles
$$
 \sum_{i=1}^d x_i^4\le r^4,\qquad 0<r<1/3,
$$
at $\mathbb Z^d$. The table has open slabs. The boundaries are smooth and strictly convex as sets. The tips on the first axis support a normal two-cycle between neighboring copies. Here the map cannot have exponential correlation decay for all Lipschitz observables.

At the two facing tips use coordinates $y$ transverse to the axis and transverse outgoing velocity $v_\perp$. For $N$ large consider the patches $|y|\le a/N,\ |v_\perp|\le a/N^2$ with the correct outgoing axial sign. A smaller patch with both bounds multiplied by a fixed sufficiently small constant remains in the stated patches for $N$ collisions when $a$ is sufficiently small. Indeed as long as $|y|\le a/N$ each reflection changes $v_\perp$ by at most $C(a/N)^3$ by the explicit surface normal. Near the axial orbit the next flight hits the opposite tip neighborhood within time two, by transverse incidence and positive clearance from other obstacles. Taking initial bounds $a/(16N)$ and $a/(16N^2)$, and $Ca^2<1/16$, the sum of all velocity changes leaves $|v_\perp|\le a/(8N^2)$. The total transverse drift is at most $a/(4N)$. Induction closes these estimates, including the preimpact position needed for the next reflection.

Use a Lipschitz bump $b_N$ equal to one on the patches and zero outside doubled patches, with norm $O(N^2)$. The collision density in these charts is bounded above and below by positive constants. Therefore
$$
 \operatorname{Cov}_\nu(b_N,b_N\circ T^N)\ge
 cN^{-3(d-1)}-C N^{-6(d-1)}.
$$
This defeats every uniform exponential estimate in Lipschitz norm. It also rules out pair-dependent exponential estimates for **every** pair. Otherwise the product of the two Lipschitz Banach spaces would be covered by the closed sets where $|\operatorname{Cov}_\nu(f,g\circ T^n)|\le k e^{-n/k}$ for all $n\ge1$, $k$ ranging over positive integers. Baire gives one set with an interior product ball. Taking the mixed difference of the bilinear form on that ball yields a uniform exponential norm bound, contradicting the bump test.

[Code](check.py) · [Output](check_output.txt) · [Record](log.md). Run `python -B -I -X utf8 check.py`. The calculation tests the free-segment variance scaling and the endpoint estimate on reflected trajectories.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
