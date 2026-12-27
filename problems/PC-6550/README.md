# PC-6550 · A dilute independent-entry estimate and a tuned Jacobi example

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006550/) · [Block checks](check.py) · [Output](check_output.txt) · [Original log](log.md) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9501#issuecomment-8109993848)

**Partial result.** Section 5 adds an untuned example with independent sparse entries, mean degree about $c$, and a relative error bound on the strong-resonance window. In mean decimation measures, taking $N\to\infty$ before $c\downarrow0$, the error against the closed density is $O(c^3)$ in total variation, or $O(c^2)$ relative to the total pivot density there. Bin averages have vanishing relative error also on mark intervals of width $c$. This dilute window has positive density for every fixed small $c$, vanishing with $c$. I do not establish pointwise relative error at arbitrary fine resolution or universal validity of the closure.

The original three-site ensemble below is deliberately tuned for agreement with the closed law. The parameter $1/N$ removes finite-size error only. Section 3 shows that even in the infinite system a change of order $\eta$ in that component law can produce an order-$\eta$ error at unchanged entry marginal. The fixed-density construction by itself is an exactly solvable example.

## 1. Ensemble and observable

Count one decimation per unordered pivot and divide by the dimension $N$. To count entries including their transpose multiply the resulting densities by two. Use the strength coordinate $w=1.1-0.1t$ with $0\le t\le1$. In particular, increasing $t$ means decreasing strength. Choose any fixed $0<m<1/4$. The desired initial unordered density in $dt$ is $m$. Define

$$
a(t)=\frac1{1+4mt},\quad r(t)=m a(t),\quad
Q(t)=\int_0^t r(u)\,du=\frac14\log(1+4mt).
$$

Partition $N$ sites, a multiple of three, into independent triples. One can permute all sites uniformly. Diagonals are independent uniform on $[-0.05,0.05]$. All nonzero bonds have independent fair signs. In a triple make these choices with the indicated probability densities:

* A two-edge path with marks $t<u$ on the two edges has density $3k(t,u)$, where $k(t,u)=4m^2 a(t)^2$.
* A single edge of mark $t$ has density $3d(t)$, where $d(t)=r(t)-\int_t^1 k(t,u)du$.
* Use no edges with the remaining probability.

The formulas are nonnegative since $4m a(t)(1-t)<1$. Total nonempty probability is $3Q(1)<1$. The marginal density per state at mark $u$ is

$$
r(u)+\int_0^u k(t,u)\,dt=m.
$$

Each triple can be diagonalized independently, so the eigenvectors are localized within at most three sites. Consider the largest-magnitude Jacobi rule through the last pivot with $w\ge1$.

For an untouched block the two-site diagonal difference has magnitude at most $0.1$. Thus the angle $\theta$ diagonalizing its pivot obeys $|\tan(2\theta)|\ge20$ with the infinite case understood, and $\max(|\cos\theta|,|\sin\theta|)<0.73$. These rotations are strong resonances. On a path the smaller bond is split between two entries each below $0.73\cdot1.1<1$. Even if the Jacobi rule is continued below one, the next rotation in that block removes the larger split component. The sum of squared upper-triangle entries then falls below $1.1^2/2<1$ and never increases. No strong pivot returns. Hence the true spectrum of decimations on this window is exactly one mark, the first, per nonempty block. Its mean density per state is $r(t)$, or $10r(10(1.1-w))$ in $dw$. Empirical cumulative counts converge uniformly with error $O_{\mathbb P}(N^{-1/2})$ by the empirical distribution bound for independent triples, assigning empty blocks an infinite mark.

For example $m=0.2$ yields $Q(1)=0.146946\ldots$ pivots per state. Ignoring feedback would instead give $0.2$.

## 2. Independent-draw flow on the window

I use the marginal mixing term of [Vanoni, Long and Chandran, Sec. V A, Eq. (37)](https://arxiv.org/pdf/2605.05445#page=13) with the pivot-angle law on the specified scale. All estimates below hold for **any** such angles bounded by $0.73$ in both sine and cosine. There is no need to infer them from an independent diagonal model. The closed law draws the two off-diagonal inputs independently from the current marginal. This is the approximation tested here.

Write $y$ for the unsigned off-diagonal measure per state, counting each unordered edge once, including zeros. Its mass is $(N-1)/2$. One pivot removes $1/N$ at the top, adding that mass to zero. The $N-2$ affected pairs give, in expectation, a loss $q y$ and the gain from rotating $N-2$ independent pairs divided by $N$, where

$$
q=\frac{4(N-2)}{N(N-1)}.
$$

For signed inputs use a signed lift before taking absolute values. The following estimates are insensitive to the signs. An ordinary single nonzero input in the window cannot feed that window since its two outputs are below one. When the nonzero mass is bounded, double nonzero draws occur with probability $O(N^{-2})$ per pair. On the scale $\tau=$ pivots divided by $N$, the limiting rate of removal of each surviving density by mixing is therefore four. Its survival is $e^{-4\tau}$. The largest-first prescription gives $d\tau/dt=m e^{-4\tau}$ with zero initial count, exactly $\tau=Q(t)$. In particular the reduction in the strong population is order one on the per-state scale.

### Error control, including nonmonotone offspring

For clarity one can define a positive finite-resolution version of the closed flow. The point subtraction of a delta from a continuous law in (37) is implemented by removing the top quantile of mass $1/N$ from $(1-q)y$, returning it to zero. Then add the mixed gain computed from the old law. Use a fractional final step if less than $1/N$ mass in the window or above remains after the mixing loss. Equivalently for the estimates stop when this happens, leaving at most $O(1/N)$ per state. The full steps preserve positivity and total mass. The top quantile simply implements a positive moving front. The estimates below refer to this version and to its continuum limit.

Each full strong step lowers the second moment by at least $1/N$ because rotations preserve the sum of input squares. Initially that moment is $\le1.21m$. During these $O(N)$ steps the nonzero mass $M_j$ stays bounded since the increase per step is at most $4M_j/N$ by a union bound on nonzero draws. Thus the mixed gain from two nonzero entries is $O(N^{-2})$ per state per step. To bound large offspring from earlier collisions let $B_j$ be mass above $1.1$. It starts at zero and satisfies

$$
B_{j+1}\le(1+4/N) B_j+C/N^2
$$

since a lone input cannot grow and only two nonzero inputs can first create that excess. Hence $B_j=O(1/N)$. The total mixed gain at strengths $\ge1$ is now $O(N^{-2})$ per step, including all descendants of such excess. This does not require exact monotonicity of the approximate pivot sizes.

For a threshold $w(t)$ let $Y_j$ be surviving mass at or above it. Then

$$
Y_{j+1}=[(1-q)Y_j-1/N]_++R_j,\qquad 0\le R_j\le C/N^2 .
$$

With $R_j=0$ and $Y_0=mt$, the linearly interpolated crossing step divided by $N$ is within $1/N$ of

$$
-\frac{\log(1+Nqmt)}{N\log(1-q)}=Q(t)+O(1/N)
$$

uniformly in $t$. Indeed before clipping, $Y_j+1/(Nq)$ decays geometrically. Restoring the gains changes the surviving mass by at most $\sum R_j=O(1/N)$ by the Lipschitz recursion. Until clipping all the removed quantile lies above threshold. Beyond the unperturbed crossing at most $O(1/N)$ more mass can be decimated there, including future gains. The same reasoning at $t=1$ controls the stopping step. This proves a uniform $O(1/N)$ error for the closed cumulative count with population input. Initial cumulative error adds a constant times that error by the same crossing formula. The exact block frequencies thus agree with the closed flow to $O_{\mathbb P}(N^{-1/2})$ in cumulative counts. On bins of width $h$ in mark space the density error compared with $r$ is $O_{\mathbb P}(h+N^{-1/2}/h)$, vanishing for instance at $h=N^{-1/4}$.

## 3. Correlations at fixed marginal

With probability $\eta$ independently replace a triple by one having only a dimer of uniform mark with probability $3m$, empty otherwise. The initial edge marginal, signs and first-pivot angle law conditional on strength are unchanged. At mark $t$ the actual density of later surviving marks is $m b(t)$ per unit mark, with

$$
b(t)=(1-\eta)a(t)+\eta,\qquad r_\eta(t)=m b(t).
$$

Indeed in the original ensemble subtract $\int_0^t k(x,u)dx$ from $m$ at any $u>t$, while the replacement loses no sibling. The true conditional expected number of strong siblings with mark in $du$ per pivot at $t$ is

$$
J_\eta(t,u)\,du=\frac{(1-\eta)k(t,u)}{r_\eta(t)}du,\quad t<u<1 .
$$

To read this as a joint distribution, choose a uniform external index of the two pivot rows. On the strong projection, the pair is zero except for probability $J_\eta(t,u)du/[2(N-2)]$ on each of the two single-input axes, with independent fair sign. This uses a random ordering of the pivot endpoints. Both components are never strong simultaneously in the true law. Independent draws from the actual surviving marginal predict, summed over all spectators, $4m b(t)du+O(1/N)$ strong inputs. Consequently the leading conditional correction per pivot is

$$
J_\eta(t,u)-4m b(t)
=4m\left[\frac{(1-\eta)a(t)^2}{b(t)}-b(t)\right]
=4m(a(t)-2)\eta+O(\eta^2).
$$

The uniform $O(1/N)$ normalization correction can be retained separately. At $\eta=0$ the projected input intensity agrees, although independence of all magnitudes is false. Integrating the sibling loss, $m b'(t)=-r_\eta(t)J_\eta(t,u)$ for $u>t$, recovers the exact corrected flow. The uncorrected prediction misses $\eta m(1-a(t))$ in the limiting decimation density. Thus an order-$\eta$ pivot-conditioned correlation can matter even when the unconditional marginal is held exactly fixed.

## 4. Verification and scope

Run `python -B -I -X utf8 check.py` with NumPy. The code tests actual three-site Jacobi rotations, samples the exact cluster law for several perturbations, and checks the finite-size front formula. The analytical claim concerns the top resonance window. Weak fragments elsewhere in the matrix are generally correlated. The tuning controls only this chosen observable in this window.

## 5. Independent entries and a relative estimate at small connectivity

Now consider a separate ensemble on $N$ vertices. Each edge is present independently with probability $c/N$, where $0<c<1/4$. Give present edges independent uniform marks $t\in[0,1]$, magnitude $1.1-0.1t$, and independent fair signs. The diagonal law is the one in Section 1. All upper triangular entries are independent. This is a localized regime in the component sense. The expected size of the component of a random vertex is at most $\sum_{k\ge0}c^k=1/(1-c)$ by summing simple paths. Eigenvectors may be taken component-supported.

Write $\nu_N$ for the expected empirical measure per state of actual Jacobi pivots on this window before the first pivot below it. A pivot larger than 1.1 can be processed and discarded from the counts. Take the independent-draw flow of Section 2 with the initial population marginal $m_N\,dt$ where $m_N=(1-1/N)c/2$. Supply the angle law of a fresh two-site rotation at the current pivot magnitude using the original diagonal law. Its support obeys the strong-angle condition used there. This is an explicit closure, with no fitting to a desired pivot distribution. Its cumulative count converges to $\tfrac14\log(1+2ct)$, thus its continuum prediction in $dt$ is
$$
 r_c(t)=\frac{c/2}{1+2ct}.
$$
For the finite closure this use of Section 2 is convergence of cumulative counts. The variation estimate below compares the true expectation with the **continuum density**.

The component count is particularly simple because pivoting never creates intercomponent entries. On isolated edges the only pivot has the input mark. On an isolated two-edge path the earlier mark is the only pivot in the window, by Section 1. Relative to the input measure, each such path therefore subtracts its later mark, with density $2t$. The mean number of these paths per vertex is exactly
$$
 b_N=\binom{N-1}{2}(c/N)^2(1-c/N)^{3N-8}
    =\tfrac12c^2+O(c^3+c^2/N)
$$
for $N\ge3$. Indeed choose the two neighbors of the center, require the closing edge absent and all three vertices disconnected from the outside.

To control the rest, any present edge in a component with at least three edges extends to three distinct connected edges by adding an adjacent edge, then one touching the enlarged vertex set. Conditional on presence, the union bound over the at most $2N\cdot3N$ ordered choices gives probability at most $6c^2$. Therefore per vertex these components have at most $3c^3$ edges in expectation. On any component the squared mass of the strict upper triangle drops by precisely the squared pivot magnitude at each step. Consequently at most 1.21 times its initial edge count can be pivots of size at least one. This bound needs no assumption on the angles or order inside large components.

With total variation defined as the whole variation mass, counting both deleted inputs and inserted outputs gives
$$
 \left\|\nu_N-(m_N-2b_Nt)\,dt\right\|_{\rm TV}
 \le 3(1+1.21)c^3 .
$$
The linear term $c/2-c^2t$ differs from $r_c(t)$ by at most $2c^3$ uniformly. Combining the bounds,
$$
 \|\nu_N-r_c(t)\,dt\|_{\rm TV}\le C(c^3+c/N).
$$
Here $r_c\ge c/3$, so after taking $N\to\infty$ the upper limit of the relative error in the mass of any interval of width $h$ is at most $C' c^2/h$. This works uniformly for $h=c$. It captures the first depletion term $-c^2t$ caused by rotations. Ignoring mixing altogether loses that term. The comparison concerns the mean measure and the specified independent-draw flow, with the fresh angle distribution. It does not address the weak-entry tail.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
