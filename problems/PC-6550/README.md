# PC-6550 · A finite-density Jacobi window with controlled factorization and an explicit correlation correction

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006550/) · [Code](check.py) · [Output](check_output.txt) · [Research log](log.md)

I construct a disordered, strictly localized ensemble for which the independent-draw marginal flow gives the exact limiting decimation density throughout a finite interval of strong resonances. The density per state stays positive as the small parameter $1/N$ goes to zero. A positive fraction of strong matrix elements are **lost by rotation** before they can become pivots. I also perturb the ensemble at fixed initial marginal and derive the leading joint-law correction to the predicted density.

This is an existence example for the question. It uses finite components with a deliberately specified law. It does not assert propagation of independence on generic random graphs, in the weak-entry tail, or at a delocalization transition.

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

Run `python -B -I -X utf8 check.py` with NumPy. The code tests actual three-site Jacobi rotations, samples the exact cluster law for several perturbations, and checks the finite-size front formula. The analytical claim concerns the top resonance window. Weak fragments elsewhere in the matrix are generally correlated. The construction controls the error in the requested observable without deriving a general-purpose independence principle.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
