# Time-first equilibration on a positive fraction of a Kac ring

**PC-14072 · partial result, zero transverse field.** Let $J_0\ne0$, $h=0$, $0<\alpha<1$ and use the periodic distance of the question. Start from $\rho^{\otimes L}$ with arbitrary one-spin density matrix. In the $X$ basis write $p=\rho_{++}$, $q=1-p$, $\tau=\operatorname{diag}(p,q)$, $u=\operatorname{Tr}\rho^2$ and $s=p^2+q^2$. Write $\sigma_b(t)$ for the first $b$ spins and use a bar for the infinite-time Cesàro mean at fixed $L$.

The [fixed-block theorem in #3835](https://github.com/DTitovAI/physics-commons-research/blob/05d46861563ed3d066a3f669f5869af24de41ec7/pc-14072-local-ensembles/zero.md) identifies the local product limit and the time windows for fixed observables. Here we control the **whole growing marginal** and its instantaneous fluctuations. In particular at the suggested $\alpha=1/2$ one can take $b=\lfloor L/8\rfloor$, for every fixed $\rho$ with $s<1$ satisfying the inequality below. For $p=q=1/2$ this choice works even for a pure coherent quench.

## Statement

Set $D=\lfloor(L-b)/2\rfloor$, $b\le D$, and $M=\lfloor L/2\rfloor$. Call a distance $d\le M$ isolated if any rational relation $\sum_{j=1}^M a_j j^{-\alpha}=0$ forces $a_d=0$. Let $m$ count the isolated distances in $[b,D]$. Then
$$
 \|\overline{\sigma_b}-\tau^{\otimes b}\|_1^2
 \le \overline{\|\sigma_b(t)-\tau^{\otimes b}\|_1^2}
 \le 2^b(u^b-s^b)s^m.                                           \tag{1}
$$
For precision the middle expression may be taken as an upper Cesàro limit. The diagonal case is exact at all times. For $0<p<1$, $b/L\to f\in(0,1/3)$, exponential convergence follows if
$$
 f\log(2u)<\kappa\log(1/s)
$$
with either of the following choices.

* Outside a **single countable set** of exponents, $\kappa=(1-3f)/2$. In particular a balanced pure quench works for $f<1/5$.
* At $\alpha=1/2$, $\kappa=(6/\pi^2)((1-f)/2-\max\{1/8,f\})_+$. For a balanced pure quench at $f=1/8$ this is $15/(8\pi^2)>1/8$.

For every exponent, including the exceptional ones, the middle quantity is $O_\rho(2^b L^{-1/2})$ when $b=o(L)$. Thus any $b\le(1/2-\epsilon)\log_2 L$ works unconditionally. The block statements include control of all norm-one tests, even tests depending on $L$.

## Collision equations and independent pivots

For $X$ strings $a,a'$ on $[0,b-1]$, put $\delta_x=a_x-a'_x$. As in [#3835](https://github.com/OpenRSI-Foundation/physics-commons/issues/3835), the reduced entry equals its initial value times an internal phase and the characteristic function of the exterior field
$$
 \sum_{x=0}^{b-1}\sum_{y\notin[0,b-1]}\delta_x\,d(x,y)^{-\alpha}\xi_y ,
$$
evaluated at time multiplied by a common nonzero factor. This follows by tracing in the diagonal energy basis. The signs are independent with probabilities $p,q$. The internal phase disappears in the squared modulus. Integrating the finite exponential sum shows that the time-averaged squared modulus is the initial squared modulus times the collision probability of two independent copies. Thus replace $\xi_y$ by $\eta_y=\xi_y-\xi'_y$ and require the field to vanish. The independent $\eta_y$ have maximal atom $s$.

Fix a distinct pair and put $t=\max\{x:\delta_x\ne0\}$. In a collision, every isolated $d\in[b,D]$ requires
$$
 \sum_x\delta_x(\eta_{d+x}+\eta_{L-d+x})=0.                       \tag{2}
$$
These indices are exterior and the two branches are distinct: $D+b-1<L-D$. No wrap or antipodal double count occurs. For increasing $d$ select $d+t$ as pivot. Its coefficient is $\delta_t\ne0$. All left-branch indices $L-d+x$ exceed every pivot. Right-branch nonzero terms apart from the pivot use smaller indices. Condition first on all nonpivots and then reveal pivots in increasing order. Each equation costs probability at most $s$, even conditional on earlier successes. This proves the bound $s^m$ with **no** probabilistic independence assumption about equations.

The diagonal stays fixed. The total off-diagonal squared initial mass is $u^b-s^b$. Apply $\|A\|_1^2\le2^b\|A\|_{\rm HS}^2$ and Jensen to obtain (1). Kac normalization cancels from the collision event. The argument takes time to infinity first and has no uniform finite-time implication.

## Counting distances

A nonzero finite rational vector gives a nonidentically zero analytic function of $\alpha$ by linear independence of exponentials with distinct rates (or isolate the smallest distance as $\alpha\to+\infty$). The union of its zero sets over all vectors and lengths is countable.

At $\alpha=1/2$, every squarefree $d>M/4$ is isolated. Indeed $j=e k^2$ with squarefree $e$ gives $j^{-1/2}=\sqrt e/(ke)$, and $4d>M$ precludes a second representative. For completeness, the square roots of squarefree integers are independent over the rationals. Adjoin the involved prime roots one at a time. Inductively the monomials in the old roots form a basis with independent sign flips. If the next prime had its square root in this field, that root would be an eigenvector for every flip, hence a rational multiple of a single old monomial by distinct characters. Prime valuations rule this out after squaring. The new quadratic extension doubles the basis and extends the flips, proving the claim. Finally, counting squarefree integers up to $x$ by $\sum_{k\le\sqrt x}\mu(k)\lfloor x/k^2\rfloor$ gives $6x/\pi^2+O(\sqrt x)$ using the Euler product. Counting the indicated subinterval yields $\liminf m/L\ge\kappa$.

## Bound without arithmetic assumptions

For $b\le y<L/2$ the exterior coefficient is
$F(y)=\sum_x\delta_x(y-x)^{-\alpha}$. It has at most $b-1$ distinct zeros there. To see this, divide by one active kernel $(y-x_0)^{-\alpha}$, differentiate, and discard the common nonvanishing factor $\alpha(y-x_0)^{\alpha-1}$. Each remaining term has coefficient multiplied by $x_0-x$ and exponent increased by one. Rolle's theorem and induction starting from one term prove the bound. Thus for $b=o(L)$ a positive fraction of the exterior coefficients are nonzero uniformly over distinct pairs.

For $p,q>0$ express each $\xi_y$ as a fair coin with probability $2\min(p,q)$ and a fixed sign otherwise. Except with probability $O_\rho(L^{-1})$ at least $c_\rho L$ nonzero terms are fair by the variance bound for a binomial variable. Condition on the choices, other variables and second copy. After sign changes these fair coefficients are positive. Subsets giving one specified sum form an antichain, whose size is at most the middle binomial coefficient by counting maximal chains. The collision probability is therefore $O_\rho(L^{-1/2})$. The same norm argument completes the estimate.

## Implication for the plateau

For a coherent pure product, the entropy per spin of the growing reduced state tends at typical late times to $-p\log p-q\log q$ in the ranges just proved. Indeed the time fraction with trace distance above any fixed tolerance goes to zero by (1) or its logarithmic counterpart. The entropy continuity bound at trace distance $d=\|\Delta\|_1/2$ costs at most $d\,b\log2+\log2$ for small $d$. The diagonal ensemble reduced to that same growing block has the same limiting entropy per spin. For contrast, the one-site state at each fixed time becomes pure as $L\to\infty$: the exterior field variance is bounded by a constant times
$\sum_{r\le L/2}r^{-2\alpha}/\mathcal N_{\alpha,L}^2=o(1)$.
The same holds for time sequences for which $t^2$ times that bound vanishes. The one-site characteristic function then has modulus tending to one. Subadditivity gives vanishing block entropy density in this window, even for the linear blocks. For $p\ne q$ the block limit also retains the signed one-site expectation $p-q$, unlike any symmetry-preserving finite-volume Gibbs state.

This does not extend the nonzero-field solution, determine the sharp equilibration time of growing blocks, or establish blockwise Gibbs equivalence. The [phase selection discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/4739) matters for Gibbs comparisons. For related dynamical settings see [Kastner](https://arxiv.org/abs/1103.0836), [the long-range scar analysis](https://arxiv.org/abs/2309.12504) and [fragmented ETH](https://arxiv.org/abs/2607.15350).

Run `python -I -B check.py`. The finite test compares exact radical-class collision counts with pivot bounds and verifies the rank for every nonzero difference pattern in the listed small windows.
