# PC-3554 · The number of ground-state patterns within a small disorder ball

**Partial theorem.** In the [Gaussian box problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003554/) write $M_L$ for the minimum of $\Delta(A)/\sqrt{|\partial A|}$ over the specified macroscopic flips. For each of the three boundary conditions and $d\ge2$,
$$
 \mathbb E M_L^2\le C_d L^{d-2}.                                         \tag{1}
$$
More importantly, **failure of a small flip requires exponentially many locally accessible labels**, even when the disorder perturbation is restricted to predetermined shells. Define $N_r$ below. For all $h\ge0$, $r>0$ and large $L$,
$$
 \mathbb P\{M_L>2r,\ \log N_r\le h\}
 \le C_d\frac{1+h}{L r^2}.                                               \tag{2}
$$
Thus $\log N_r=o_{\mathbb P}(L)$ for each fixed $r>0$ suffices. If $\mathbb P(M_L>2r)\ge p>0$, then except on an event of probability at most $p/2$, samples with $M_L>2r$ must have at least $\exp(c_d pLr^2-1)$ labels. The count is of distinct patterns, with no assertion of extensive pairwise separation.

[Chatterjee, §1.4](https://arxiv.org/pdf/2301.04112) asks about the square-root normalization. [Pei, unrefereed preprint, §2–4](https://peabrane.github.io/files/papers/pei-2026-macroscopic-flips.pdf) gives a planar result using a short conditional list and Gaussian selection. Here a **clipped** global score allows a list defined *after seeing the hidden couplings*, with no independence assumption on that list. The estimate (1) does not give vanishing, and (2) leaves the local counting problem open for $d\ge3$.

## Geometry and labels

Let $n=|V^\circ|$. Divide the unfixed box into 16 rectangular pieces by splitting its first axis as evenly as possible. For a small fixed $c_d>0$ put $k=\lfloor c_d L\rfloor$. In each piece delete $j$ layers from every face and take the edge cut of the resulting rectangle, for $j=k,\ldots,2k-1$. These cuts are edge-disjoint since one step changes the depth by at most one. Let $z$ be just these Gaussian coordinates and $w$ all others. Take the core of each piece after deleting $3k$ layers. Their union $U$ covers at least $.97n$ sites and each core has size at most $.07n$ for large $L$, for instance by taking $c_d=10^{-5}/d$. All cuts avoid the outer boundary, including the periodic seam.

Use the vector $v(s)=(s_i s_j/n)$ on ordered pairs in different cores. Its norm is at most one. Conditional on $w$, let $S_v$ consist of all values of the hidden coordinates admitting a ground configuration with label $v$, including ties. Keep all nonempty sets. They are finite unions of closed polyhedra and cover the space. Let
$$
 d_v(z)=\operatorname{dist}(z,S_v),\qquad N_r=\#\{v:d_v(z)\le r\}.
$$
All distance sublevel events are measurable by the finite inequalities and compactness of the perturbation ball. Uniformly over hidden perturbations,
$$
 \log N_r\le C_d L^{d-1}.                                                 \tag{3}
$$
Indeed prescribing the outermost site layer of each core fixes its entire interior a.s. in $w$. Distinct fillings differ on some internal product and their scores therefore tie only on a null hyperplane. There are only finitely many rim choices, involving in total $O_d(L^{d-1})$ bits.

Let $s$ be the original ground configuration. If $t$ is a ground configuration at hidden distance at most $r$, its energy excess at the original sample is at most $2r\sqrt{|\partial\{s\ne t\}|}$ by comparing the two scores at the perturbed sample and using Cauchy–Schwarz. When $M_L>2r$, its absolute overlap on unfixed sites must exceed $1/2$. Thus for **every** such label,
$$
 v(s)\cdot v(t)
 =\left(\frac1n\sum_{i\in U}s_i t_i\right)^2
   -\sum_{\text{cores }C}\left(\frac1n\sum_{i\in C}s_i t_i\right)^2
 \ge .47^2-.07>.15.                                                     \tag{4}
$$

## A bounded score with a local comparison

Use an independent standard Gaussian vector $g$ in label space. For $B>0$ and $\lambda=3B/r$ define
$$
 F(z,g)=\max_v\{[g\cdot v]_{-B}^{B}-\lambda d_v(z)\},\qquad
 H(z)=\mathbb E_g[gF(z,g)],
$$
where brackets clip the scalar. A zero-distance label always exists, so $|F|\le B$ and every maximizer has $d_v<r$. Also $F$ is $\lambda$-Lipschitz in $z$.

Negating one cut in $z$ corresponds to flipping all spins inside it. This permutes the label sectors by a diagonal sign change $T$ of their vectors. Consequently $H$ transforms by $T$, since clipping commutes with simultaneous relabeling of $g$ and $v$. Every component $H_i$ is odd under at least $k$ disjoint cut negations. Conditional Gaussian Poincaré in each corresponding block applies with mean zero. Summing the resulting bounds over those blocks and then over components gives
$$
 k\,\mathbb E_z\|H\|^2
 \le\mathbb E_z\|\nabla H\|_{\rm F}^2
 \le\mathbb E_{z,g}\|\nabla_z F\|^2\le\lambda^2.                         \tag{5}
$$
The middle step is Bessel's inequality in the functions $g_i$ for each weak derivative. Lipschitz bounds justify taking derivatives under the integral in the weak sense.

At fixed $(w,z)$ compare to the unclipped local maximum
$$
 F_0(g)=\max_{d_v\le r}\{g\cdot v-\lambda d_v\}.
$$
Its first Gaussian coefficient $\mathbb E_g[gF_0]$ is the mean winning label by integration by parts. Ties of distinct labels have Gaussian measure zero. Writing $Z=\max_{d_v\le r}|g\cdot v|$, the localization of $F$ gives $|F-F_0|\le(Z-B)_+$. If $\log N_r\le h$ the squared error has mean at most $4e^{h-B^2/2}$ by integrating the union bound. Bessel therefore controls the **vector** error without a dimension factor. Choose $B^2=2(h+10)$. By (4), on the event of (2) we have $\|H\|\ge .15-2e^{-5}>.13$. Applying (5) conditionally and then averaging proves (2).

## Mean-square bound

For (1), integrating (2) alone would lose a logarithm. Instead use a single score with $B^2=2(C_d L^{d-1}+10)$ from (3) and $\lambda=\epsilon\sqrt k$ with small absolute $\epsilon$. Then $\|H\|<.13$ with probability at least $3/4$ in $z$ for every typical $w$. At each such $z$, the mean winning label for the local comparison at $r=3B/\lambda$ has norm below $.15$. Consequently for **every** test configuration $s$ there exists a nearby ground configuration $t$ of absolute overlap at most $1/2$, by the overlap calculation in (4).

Define $D(z)$ to be the largest over test configurations of the distance to the union of sectors admitting a ground configuration with that overlap property. Here use the actual configurations in each sector, imposing the overlap restriction before taking the distance. This is finite by the preceding positive-probability event and is 1-Lipschitz. Its conditional variance is at most one by Gaussian Poincaré, and $\mathbb P_z(D\le r)\ge3/4$ implies $\mathbb E_z D\le r+2$. Taking the original configuration as test gives $M_L\le2D$. This proves (1).

Run `python -B -I -X utf8 check.py` with NumPy. [Check](check.py) · [Results](check_output.txt) · [Record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
