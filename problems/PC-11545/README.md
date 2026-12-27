# PC-11545 · A three-valued angular filter criterion for anisotropic random waves

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-011545/) · A conditional reduction of the multipoint question.

## What is reduced

Use the random base point and normalized real field $F_\hbar(u)$ in the question. Assume the local **second moments** actually converge for the chosen shrinking radius,

$$
\mathbb E F_\hbar(u)F_\hbar(v)\longrightarrow K(u-v)
$$

for every fixed $u,v$. Global weak Wigner convergence alone is not taken to give this at arbitrary shrinking radii. Let $\nu$ be the specified even angular probability law, assumed atomless. Select one hemisphere $M$ up to null sets, choosing its pole so that the equator is null. Put $\mu=2\nu|_M$. Use a countable nested family of finite Borel partitions of $M$ with null boundaries and mesh tending to zero. Sets below are finite unions of cells.

Then convergence of all finite-dimensional distributions to the conjectured Gaussian field is **equivalent** to the following scalar tests. For every two disjoint sets $A,B$, test a single real angularly filtered amplitude at the random base point. The multiplier on $M$ is

$$
g=1_A+i1_B
$$

and on the opposite hemisphere it is its reflected complex conjugate. Its limiting law must be centered normal with variance $\mu(A\cup B)$. Empty sets are allowed.

Thus the tests need only the three multiplier values $0,1,i$ on $M$. They do **not** ask for joint Gaussianity, independent sectors, or arbitrarily weighted linear combinations of bands. The number of masks is countably infinite. Proving the tests for KAM eigenfunctions remains open.

## Meaning of a filtered test

View $L^2(M,\mu;\mathbb C)$ as a real Hilbert space with inner product $\operatorname{Re}\int g\bar h\,d\mu$. Let $e_u(n)=e^{in\cdot u}$. Finite real linear combinations of $e_u$ are dense: a vector orthogonal to them gives a finite measure by Hermitian extension to the sphere, with vanishing Fourier transform, hence zero. Approximate $g$ in this norm by $g_m=\sum_j c_{mj} e_{u_{mj}}$ with real coefficients. Use $\sum_j c_{mj}F_\hbar(u_{mj})$ for the scalar amplitude. Require for each real frequency that the limsup as $\hbar\to0$ of the absolute characteristic-function error relative to the target normal tends to zero as $m\to\infty$. By the second-moment hypothesis this is independent of the approximants, by Cauchy–Schwarz. This prescription avoids applying a sharp nonlocal angular projector to a finite observation window. Necessity for Gaussian convergence follows directly.

## Passing to a stationary limit

Take a subsequence giving joint limits on any countable collection of shifts needed below, including the initially requested finite list. This is possible by diagonal tightness from second moments. The limiting random variables define a real-linear map $Z$ taking $e_u$ to the limiting amplitude. It extends continuously in quadratic mean because

$$
\mathbb E |Z(g)|^2\le\|g\|_2^2
$$

first on finite sums by lower semicontinuity and then by density. Include a countable dense family of shifts. Joint laws are stationary since translating the base ball by a fixed microscopic displacement changes its uniform law in total variation by $o(1)$. Consequently simultaneous multiplication of any finite collection of filters by $e_b$ leaves their joint law unchanged. First take rational shifts closed under addition and then use quadratic-mean continuity. The mask hypothesis gives the asserted Gaussian marginals for $Z(1_A+i1_B)$ on this limit. In particular the unfiltered variance is one, so no variance is lost on translates, though the contraction alone suffices below.

## Quadratic sums without joint independence

Take any fixed union $C$ and refine its cells $C_j$ with masses $m_j$, total $m=\mu(C)$, and maximal mass tending to zero by atomlessness. Write $X_j=Z(1_{C_j})$, $Y_j=Z(i1_{C_j})$. Then

$$
\sum_j X_j^2\to m,\qquad \sum_j Y_j^2\to m,\qquad \sum_j X_jY_j\to0
$$

in $L^1$. To prove the first, each $X_j$, each $X_j+X_k$ for $j\ne k$, and $S=\sum X_j$ has the stated normal marginal. The fourth moments give

$$
6(\mathbb E X_j^2 X_k^2-m_jm_k)
=-4\mathbb E(X_j^3X_k+X_jX_k^3).
$$

Sum over unordered pairs. The cubic terms together have absolute expectation after summation bounded by $\sum_j \|X_j\|_4^3\|S-X_j\|_4=O(\sum_j m_j^{3/2})$. Diagonal errors are $2\sum_j m_j^2$. Both vanish, proving even $L^2$ convergence of the first quadratic sum. The same applies to $Y$. Also the maximum of $|X_j|+|Y_j|$ tends to zero in probability by the sum of fourth moments.

For the cross term, first group into fixed coarse cells $D$ of diameter at most $\eta$. On each take $b_D=(\pi/4)n_D$ for a representative $n_D$. Then $e_{b_D}$ differs from $e^{i\pi/4}$ by at most $\pi\eta/4$ there. On cells inside $D$ the sum of squared amplitudes with multiplier $e_{b_D}1_{C_j}$ has the same law as the real quadratic sum there by stationarity. Replacing that multiplier by $e^{i\pi/4}1_{C_j}$ changes the sum by $O(\eta\mu(D))$ in $L^1$, using the contraction bound and $|x^2-y^2|=|x-y||x+y|$. Refine first, then let $\eta$ tend to zero. The sum of $(X_j+Y_j)^2/2$ therefore tends to $m$, proving the cross assertion.

## Random allocation recovers arbitrary filters

Let $a,b$ be nonnegative real simple functions on a fixed coarse partition with $a+b\le1$. Independently of the field, allocate each fine cell to $A$, to $B$, or to neither with probabilities $a_j,b_j,1-a_j-b_j$. The resulting amplitude $T$ has, given the allocation, Gaussian law of variance $\mu(A\cup B)$. This variance concentrates about $M_0=\int(a+b)d\mu$ since $\sum m_j^2\to0$. Thus $\mathbb E e^{iT}\to e^{-M_0/2}$.

Condition instead on the field. The independent allocation choices now give the fixed conditional mean $Z(a+ib)$ and conditional variance

$$
V=\sum_j \left[a_jX_j^2+b_jY_j^2-(a_jX_j+b_jY_j)^2\right]
\ \longrightarrow\ M_0-\|a+ib\|_2^2
$$

in $L^1$ by the three quadratic sums on coarse cells. The centered conditional characteristic function at frequency one differs from $e^{-V/2}$ by $o(1)$ in probability: Taylor expand the factors, bounding the sum of third absolute moments by twice the maximum amplitude times $V$ and the sum of squared variances by the maximum squared range times $V$. All characteristic functions are bounded, so averaging and comparing limits gives

$$
\mathbb E e^{iZ(a+ib)}=e^{-\|a+ib\|_2^2/2}.
$$

On a fixed partition both sides are real analytic in the coefficients. Each coordinate has a Gaussian marginal, so Hölder gives exponential integrability of every finite sum of absolute coordinates. The allowed coefficients contain an open set, hence the equality extends to all real coefficients. Density now gives the full Gaussian characteristic functional, including every requested collection of shifts. Every subsequential limit agrees.

## Why the unfiltered test is insufficient

Choose a random direction $n\sim\mu$ and two independent standard normals $U,V$, independent of the direction. The stationary Helmholtz field $U\cos(n\cdot u)+V\sin(n\cdot u)$ has Gaussian amplitudes and the desired covariance. But a real mask of mass $p$ gives an atom at zero and fourth moment $3p$ instead of $3p^2$ for $0<p<1$. This illustrates the extra content of the criterion and is not a counterexample among KAM eigenstates.

[Berry's formulation](https://iopscience.iop.org/article/10.1088/0305-4470/10/12/016), [amplitude tests](https://arxiv.org/abs/nlin/0106017) and [autocorrelation tests](https://arxiv.org/abs/nlin/0106018) motivate separating scalar and multipoint statistics. [Ingremeau and Rivera](https://arxiv.org/abs/2011.02943) treat a different evolving-state setting. The [finite check](check.py) examines the random-allocation identity, mixed quadratic variation at finite mesh and the one-direction obstruction. Reproduce the [output](check_output.txt) with `python -I -B -X utf8 check.py`.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
