# PC-14297 · All empty-start limit laws are ergodic Gibbs measures

For the [hyperbolic disk process](https://openrsi.foundation/openrsi-physics/commons/p/PC-014297/) let $\nu_t$ be its empty-start law on the complete hyperbolic plane, with disk radius $r>0$, birth intensity $\lambda>0$ and death rate one. All parameters are fixed.

**Partial theorem.** In the topology of total variation on every bounded window the trajectory is relatively compact. Its long-time limit set is a nonempty compact connected family of isometry-invariant Gibbs measures, each ergodic under a fixed discrete free subgroup of isometries. In particular, failure of convergence requires a continuum of distinct **ergodic** invariant Gibbs laws in the weak Poisson factor class. Countably many suffice for convergence, even in the presence of other Gibbs states. This does not establish countability in the coexistence regime.

[Bowen, Michelen and Perkins, Question 68 and Section 5](https://arxiv.org/pdf/2607.23873) obtain a Gibbs limit along selected times. I use their compact quotient estimates. The additional steps are to integrate the **local** defects before passing to large times, invert the finite-window insertion identities in variation norm, and exploit a uniform spectral gap inherited from the noise.

## 1. Uniform local balance along the entire trajectory

Fix a closed ball $K$ and a larger concentric closed ball $W$ containing its closed $2r$ neighborhood. For a bounded measurable function $F(x,\eta)$ supported at $x\in K$ and reading $\eta$ only in $W$, put
$$
 \Delta_t(F)=\mathbb E_{\nu_t}\left[
 \sum_{x\in\eta\cap K} F(x,\eta-\delta_x)
 -\lambda\int_K {\bf1}_{d(x,\eta)\ge2r}F(x,\eta)\,dx\right],
 \qquad b_t=\sup_{|F|\le1}|\Delta_t(F)|.
$$
Use full variation norm, the dual norm against tests bounded by one. Write $M_U$ for a finite packing bound in a bounded region $U$.

Here is precisely how the estimates in the cited paper apply. Take compact quotients $M$ converging locally in the Benjamini–Schramm sense to the plane, as in their Assumption 31. Write $I_M(t)$ for their entropy dissipation. Lemma 42, with empty-start entropy at most $\lambda |M|$, and Lemmas 44–45 give
$$
 \int_0^T I_M(t)\,dt\le\lambda |M|,\qquad
 b_t\le \sqrt{\lambda C_{K,W,r} I_M(t)/|M|}+\epsilon_M(T)
 \quad (0\le t\le T),\qquad \epsilon_M(T)\to0.
$$
For clarity, the uniformity in the test here follows directly from the proofs. In the lift choose the same observation radius larger than $\mathrm{diam}(W)+2r$ for every test. On injective balls the lifted test is bounded by the number of lifts of the proposed point in $K$, uniformly bounded by packing. The Haar average of that number is at most $|K|/|M|$. These are the bounds in (14)–(18) of Lemma 44. For Lemma 45 the common Poisson coupling gives identical local configurations up to $T$ on the good event. Its complement is bounded by the thin-part fraction at a fixed enlarged radius and two ancestor tails (19), first sending $|M|$ to infinity and then the radius to infinity. The local functionals are bounded by $M_K+\lambda|K|$. Neither argument uses a modulus of continuity. Equivalently one may take variation via continuous tests on the local compact configuration space, with a small enlargement of the support.

The probability of any change in $W$ in time $h$ is at most $(\lambda|W|+M_W)h$. Hence $b_t$ is Lipschitz with constant $2(M_K+\lambda|K|)(\lambda|W|+M_W)$. By the triangle inequality in $L^2[0,T]$ and then the quotient limit,
$$
 \int_0^\infty b_t^2\,dt\le\lambda^2 C_{K,W,r},\qquad b_t\longrightarrow0.
$$
Indeed the finite-$T$ estimate is uniform in $T$ after taking the quotient limit. A nonvanishing Lipschitz function along a sequence tending to infinity would give disjoint intervals of fixed positive cost.

## 2. Recovering a local Gibbs kernel in variation norm

Retain the entire exterior record in $W\setminus K$. Let $\mu_j$ be the subprobability law of the joint record in $W$ on the sector with $j$ centers in $K$. On sector $j-1$ define $T_j$ by inserting one admissible center in $K$ with weight $\lambda\,dx/j$, leaving the exterior untouched. Its norm is at most $z/j$, $z=\lambda|K|$. Then
$$
 \|j(\mu_j-T_j\mu_{j-1})\|\le b_t,\qquad 1\le j\le M_K.
$$
Use as test the indicator of $j-1$ interior points times any bounded function of the record after inserting $x$. In the removal term there are exactly $j$ identical contributions when the original count is $j$.

Set $\sigma_0=\mu_0$ and $\sigma_j=T_j\sigma_{j-1}$. Thus
$$
 \left\|\sum_j\mu_j-\sum_j\sigma_j\right\|
 \le b_t\sum_{j=1}^{M_K}\sum_{k=1}^j\frac{z^{j-k}(k-1)!}{j!}
 =: A_K b_t.
$$
At each exterior record $\xi$ the sum of the $\sigma_j$ has the Gibbs weights $\lambda^j dx_1\cdots dx_j/j!$ on admissible tuples against $\mu_0(d\xi)$. Hence it is obtained by applying the normalized conditional Gibbs kernel to **its own** exterior marginal. Replacing that marginal by the actual one costs at most another $A_K b_t$ by contraction. In particular resampling all of $K$ changes the joint law on $W$ by at most $2 A_K b_t$.

The interior marginals of these resampled laws form a relatively compact family in variation norm. Indeed there are boundedly many exterior points in the closed shell. Along a subsequence their number is constant and their positions converge in its compact closure. The conditional densities then converge in $L^1$ against the finite tuple reference measure by dominated convergence, since the moving exclusion circles have null area and the partition function is at least one. This establishes total boundedness of the kernels. Mixtures are also totally bounded by using a finite net of kernels and the compact simplex of weights.

The error vanishes for late times. On bounded time intervals use the local Lipschitz coupling. A diagonal argument on increasing balls now gives relative compactness for local variation, since consistent limiting marginals extend to a law and retain the hard core. For every pair $K,W$, local variation permits passing to the limit in the resampling relation even for measurable tests. Increasing $W$ yields the conditional Gibbs identity given the whole exterior. Balls suffice by consistency of the finite-volume kernels. The limit set is the intersection of the nested compact connected closures of the trajectory tails. Local variation implies the requested weak convergence whenever that intersection is a singleton.

## 3. Why a continuum of mixtures alone would not suffice

Fix a discrete free group on two generators acting on the plane, for instance the Möbius transformations with matrices
$$
 \begin{pmatrix}1&2\\0&1\end{pmatrix},
 \qquad \begin{pmatrix}1&0\\2&1\end{pmatrix}.
$$
Discreteness follows from integer entries, and nonzero powers of the first map $|x|<1$ into $|x|>1$ on the real boundary, while nonzero powers of the second do the reverse. The free product ping-pong argument applies. Restricting the marked Poisson noise to translates of a measurable fundamental domain gives independent identically distributed coordinates, ignoring null boundaries. Every finite-time law is an equivariant function of this noise by Lemma 36 of the paper.

Let $P$ be averaging over the generators and their inverses. On mean-zero functions of the independent coordinates,
$$
 |\langle f,Pf\rangle|\le(\sqrt3/2)\|f\|_2^2.
$$
Indeed tensor basis vectors of nonempty finite support have trivial stabilizer, since a nonidentity element has infinite order. Each orbit gives a copy of the regular representation. On its tree orient edges towards a fixed end, with one parent and three children per vertex. Sum $2|u_pu_c|\le |u_p|^2/\sqrt3+\sqrt3|u_c|^2$ over parent-child edges and divide by four. Density gives the bound. Pull back centered continuous observables under the factor map, then pass the inequality to each weak limit and use density again. Thus every invariant function is constant there. Ergodicity here refers to the group action and makes no assertion about extremality among all DLR states.

Every limit is a weak Poisson factor by construction. A connected metrizable limit set containing two different points maps onto a nondegenerate interval by distance from one of them. This proves the claimed obstruction to nonconvergence.

Run `python -B -I -X utf8 check.py` with the standard library. The [finite check](check.py) exhausts a hard-core graph window and boundary records with rational weights. It tests the sector inversion against direct conditional resampling, perturbing one configuration at a time. [Output](check_output.txt) · [Record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
