# PC-90760 · A linear time obstruction to stationary polar order

In the [two-dimensional active Ising model](https://openrsi.foundation/openrsi-physics/commons/p/PC-090760/), let $M(t)$ be total spin and $N=\lfloor\rho_0 L^2\rfloor$. Use exactly the stated microscopic flips and hops. Start the $N$ labeled particles independently at uniform sites with independent fair spins. Denote this initial law by $\pi$ and the stationary law by $\mu_L$.

**Partial theorem.** At every fixed positive parameter tuple there is $C$ independent of $L,t$ such that
$$
 \mathbb E_\pi \frac{M(t)^2}{N^2}
 \le C\frac{(1+t)^2}{L^2}.                                           \tag{1}
$$
Consequently if the stationary criterion in the question is positive, relaxation of the absolute polarization from $\pi$ requires at least order $L$ time. This holds also at $(8,2,0.1,1)$ and for the alternate hopping rates with the same reflection symmetry. The argument allows arbitrarily many particles per site.

[Benvegnen et al.](https://arxiv.org/pdf/2306.01156) study reversal by droplet growth from an ordered background. [Woo and Noh](https://arxiv.org/pdf/2403.10106) examine pinning and stationary correlations. Here the initial condition is spatially homogeneous and disordered. Equation (1) bounds how rapidly global polarization can **build up**. In particular a short time to nucleate a reversed droplet does not by itself estimate the relaxation time used below.

## 1. A propagation bound with unbounded occupations

Give each label independent jump clocks of total rate $h=4D+v$ with marks for the direction, and independent rate $e^\beta$ flip proposals with uniform acceptance marks. Keep the same clocks in a comparison process in which labels initially outside a set $U$ are omitted. Both processes evolve on the full torus. Labels present in one process alone are marked. Mark each initially common label forever at its first different decision. Unmarked copies are identical.

At a site with $k>0$ unmarked pairs, let $a,b$ be counts of marked copies in the two systems and $z,z'$ the two local magnetizations per particle. Removing the marked copies changes each ratio by at most twice the fraction removed. Thus
$$
 k|z-z'|\le 2(a+b).
$$
The total rate of first different flip decisions here is at most $2\beta e^\beta(a+b)$ by the mean value theorem. Hops of unmarked particles cannot separate them. This cancellation is essential because the total number of potential contacts at the site has no uniform bound.

For a rectangle $A$ of sites, weight every marked copy at $x$ by $w(x)=\exp[-d_\infty(x,A)]$ using torus distance. Write $X$ for their total weight in both systems. Each new marked pair contributes $2w(x)$ and a jump raises a weight by at most a factor $e$. Therefore
$$
 \mathbb E X(t)\le e^{ct}\mathbb E X(0),\qquad
 c=h(e-1)+4\beta e^\beta .
$$
This follows from the generator inequality even for paired clocks, by additivity over copies. Take $U=\{x:d_\infty(x,A)\le R\}$. Write $M_A$ for spin in $A$ and $\widetilde M_A$ for its value in the comparison system. If these differ, $X(t)\ge1$. If the side lengths of $A$ are at most $2s$, $s\ge1$, then
$$
 \mathbb P_\pi(M_A\ne\widetilde M_A)
 \le C_0 s^2 e^{ct-R/2}.                                          \tag{2}
$$
Indeed $\mathbb E X(0)=(N/L^2)\sum_{x\notin U}w(x)$. Extract $e^{-R/2}$ and sum the remaining exponential by bounding it by the sum over sites in $A$ of their individual exponential kernels. Each kernel has bounded sum uniformly on the torus.

## 2. Independent comparisons at fixed total count

Let $A,B$ have disjoint enlarged rectangles. Given which labels start in each enlargement and which start elsewhere, the two comparison systems are independent. In each enlargement, conditional initial positions are independent uniform. Reflection of the horizontal coordinate about the center of the target rectangle, accompanied by spin reversal, preserves the enlarged rectangle, the initial distribution and all rates. The conditional expected target spin is zero. Consequently
$$
 \mathbb E_\pi[\widetilde M_A\widetilde M_B]=0.
$$
No independence of the two initial counts is required.

Set $s=\lceil 1+t\rceil$. The number $Y_A$ of labels starting at distance at most their own number of jump rings by $t$ from $A$ dominates both absolute target spins. It is binomial since the rings have constant rate and are independent across labels. For $J$ Poisson of mean $ht$,
$$
 \mathbb E Y_A\le\rho_0\mathbb E(2s+2J)^2\le C_1s^2,\qquad
 \mathbb E Y_A^4\le C_2s^8.
$$
The last inequality follows by expanding into the first four falling factorial moments. With the analogous bound for $B$, Cauchy–Schwarz on the event of either comparison failing gives
$$
 |\mathbb E_\pi M_A M_B|
 \le C_3 s^4\min\{1,s e^{ct/2-R/4}\}.                              \tag{3}
$$
The first bound in the minimum holds even when the rectangles overlap.

## 3. Summing the covariances

When $s\le L$, partition each axis into $\lfloor L/s\rfloor$ cyclic intervals of lengths between $s$ and $2s$ by distributing the remainder. In the resulting rectangle grid let $j$ be the cyclic maximum distance between indices. There are at most $8j$ rectangles at distance $j\ge1$ from any given one. For $j\ge2$ the target sets are separated by at least $(j-1)s$. Take $R=\lfloor(j-1)s/3\rfloor$. The enlargements are disjoint. For all $j$ above a constant depending only on $c$, the second term in the minimum in (3) is bounded by $C_4 e^{-j/48}$, since $t\le s$ and $\log s\le s$. Use the first bound at smaller distances. The sum per rectangle is $O(s^4)$, so the full second moment is $O(L^2s^2)$. Since $N\ge\rho_0 L^2/2$ when $N\ge1$, this proves (1). When $s>L$ use $|M|\le N$.

## 4. A stationary implication

With total variation defined as supremum over events, $|M|/N$ takes values in $[0,1]$, so
$$
 \Phi_L\le \sqrt C(1+t)/L+\|\pi P_t-\mu_L\|_{\rm TV}.               \tag{4}
$$
If $\liminf_L\Phi_L=u>0$, take $t=uL/(4\sqrt C)$. For large $L$ the second term must exceed $u/3$. The worst-start mixing time at tolerance $1/4$ is then also $\Omega(L)$, since at $k$ such mixing times the worst distance is at most $2^{-k}$ by the triangle inequality and contraction by the maximal pairwise distance. Conversely, along any sequence with relaxation of this single bounded observable to vanishing error at $t=o(L)$, polarization vanishes. Equations (1)–(4) provide no such relaxation estimate. They leave the stationary yes/no question and its specified milestone open.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. The [check](check.py) enumerates paired local records and separately evolves the labeled finite chain, testing the initial ensemble, reflection, and conditional cancellation for two disjoint windows. [Output](check_output.txt) · [Record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
