# PC-15444 · Late tie activity and a percolation condition on fixation

For the [binary nearest-neighbor dynamics](https://openrsi.foundation/openrsi-physics/commons/p/PC-015444/), set $J=1$. Write $A$ for the random set of sites making infinitely many flips, $\rho=\Pr(0\in A)$, and
$$
 \tau_T=\frac1T\int_0^T\Pr\{\Delta H_0(t)=0\}\,dt .
$$

**Partial results.** In every stated dimension,
$$
 \tau_T\le \frac1{3-2^{1-d}}+
 O_d\left(\sqrt{\frac{1+\log T}{T}}\right), \qquad T\to\infty .         \tag{1}
$$
Thus in three dimensions the expected mean flip rate per site has upper limit at most $2/11$. The estimate comes from a quantitative late-time uniformity of spins on simultaneously tied neighbors. It does not require that an infinite-volume stationary limit exist.

There are also two constraints on the actual **infinite-flip set**.

* If $\liminf_T\tau_T=0$, every component of $A$ is infinite almost surely. In this case a proof of no percolation of $A$ would imply fixation everywhere.
* If all components of $A$ have at most two sites, every site outside $A$ must have at least $d+1$ **satisfied** neighbors outside $A$ in the final frozen pattern. In particular every frozen component is infinite. More generally each finite frozen component forces a local connection between different active neighbors or contact with an infinite active component, as specified below.

The distinction between a positive late rate and infinitely many flips of vanishing rate is essential. I do not establish whether $\rho$ is zero, one, or strictly intermediate.

The classical finite-energy argument for the rarity of strict decreases is reviewed by [Newman and Stein](https://arxiv.org/abs/cond-mat/9911353). See also [Gandolfi, Newman and Stein](https://arxiv.org/abs/cond-mat/0010296) for the two-dimensional mixed class and [Pei, Sec. 5.5](https://peabrane.github.io/files/pei-2026-dancing-with-frustration.pdf) for context. I use the entropy of the evolving **joint law** to control the zero-cost transitions, which the energy argument alone does not count.

## 1. Local symmetry of a time-averaged law

First work on a large even torus with $n$ sites. Write $q(t)$ for the probability that the origin is strictly unstable. Initial mean energy is zero and the minimum possible energy is at least $-dn$. A strict flip drops at least four units, so $\int_0^T q(t)dt\le d/4$. Let $\mu_t$ be the joint law of signs on bonds and sites, and $H(t)$ its Shannon entropy. For each state $z$, the map $z\mapsto z^x$ reverses just spin $x$. Pairing the two directed transitions on every tie at a fixed site gives the following nonnegative contribution to $H'(t)$ per site by translation invariance:
$$
 D(t)=\frac14\sum_{z:\,\Delta H_0(z)=0}
 \big(\mu_t(z)-\mu_t(z^0)\big)\log\frac{\mu_t(z)}{\mu_t(z^0)}.
$$
All probabilities are positive at finite time since no clocks may ring. The remaining per-site contribution is
$$
 \sum_{z:\,\Delta H_0(z)<0}\mu_t(z)\log\frac{\mu_t(z)}{\mu_t(z^0)}
 \ \ge\ q(t)\log q(t)
$$
by the log-sum inequality since the target probabilities sum to at most one. The initial joint distribution is uniform, so $H(T)\le H(0)$. Integrating and using concavity gives for $T\ge d$
$$
 \int_0^T D(t)dt\le \int_0^T q(t)\log(1/q(t))\,dt
 \le (d/4)\log(4T/d).                                               \tag{2}
$$

Let $U_x$ be the kernel which refreshes spin $x$ to a fair independent sign if tied and otherwise does nothing. From $(a-b)\log(a/b)\ge2(a-b)^2/(a+b)$ and Cauchy–Schwarz,
$\|\mu_t-\mu_t U_x\|_{\rm TV}\le\sqrt{D(t)}$.
For $\bar\mu_T=T^{-1}\int_0^T\mu_t\,dt$ the bound is thus $\sqrt{(d/4T)\log(4T/d)}$. These inequalities for local events, including after any fixed finite sequence of refreshes, pass to the infinite grid by the graphical construction. For fixed $T$ the chance that a local dependency path reaches distance $n_0$ is bounded by the starting set size times a tail of $\sum_{h\ge n_0} (2dT)^h/h!$ by ordered clock events. We take volume to infinity first.

## 2. Conditional count at one star

Apply the refreshes at all $2d$ neighbors of the origin. By contraction and telescoping, the new time-averaged law $\nu$ differs on any local event by at most
$$
 \xi=2d\sqrt{(d/4T)\log(4T/d)} .
$$
The neighbors are pairwise nonadjacent. The set of tied neighbors is unaffected by all refreshes because each tie depends only on the spins next to the updated site. Let $k$ be their number, $r$ the number of satisfied origin bonds to nontied neighbors, and $l$ the number of satisfied origin bonds to tied neighbors. Under $\nu$, given $k,r$, $l$ has the fair binomial law with $k$ trials. This holds even for arbitrarily correlated starting spins.

On $r<d$, the event $l=0$ forces strict instability, so
$$
 \nu(r<d)\le 2^{2d}\left(d/(4T)+\xi\right).
$$
On $r\ge d$ one has $k\le d$. The conditional chance of the origin not being tied is at least $1-2^{-k}$. For $1\le k\le d$ the ratio $k/[2(1-2^{-k})]$ is increasing, and $k=0$ contributes nothing to $l$. Consequently
$$
 \mathbb E_\nu l\le
 \frac{d}{2(1-2^{-d})}\nu(\text{origin not tied})+2d\,\nu(r<d).
$$
Under $\bar\mu_T$ the same expectation is exactly $d\tau_T$: count satisfied incidences sent from each tied site to its neighbors and use translation invariance. Returning to $\bar\mu_T$ costs at most $2d\xi$ on the left and $\xi$ in the nontie probability. Rearrangement proves (1). The expected number of actual flips per unit time is $\tau_T/2+T^{-1}\int_0^Tq(t)dt$.

## 3. Active components and genuine fixation

Almost surely each individual site has finitely many strict flips by the mean energy bound. A finitely flipping site also eventually has strictly positive stability at all times. Indeed every fresh entry into nonpositive stability offers probability at least $1/[2(2d+1)]$ of a flip at the next ring in its closed star. The competing clocks are memoryless. Repeated trials at successive nonoverlapping opportunities rule out infinitely many entries without infinitely many flips. A final interval of nonpositive stability continuing forever forces flips by the same argument. These conclusions hold simultaneously at countably many sites. In particular $\limsup_T\tau_T\le\rho$.

For $m\ge1$ let $a_m$ be the probability that the origin lies in a finite component of $A$ with at most $m$ vertices. Then
$$
 \liminf_T\tau_T\ \ge\ 2^{1-m}a_m.                                  \tag{3}
$$
Indeed, after the neighboring frozen sites stop, a finite component evolves by a finite-state dynamics with fixed boundary. It eventually enters a closed irreducible class. All transitions there are ties, since an energy-decreasing move is irreversible. The class is uniform by symmetry of the rates. Every infinitely flipping site in it has at least one allowed move connecting two configurations, so its tie fraction is at least $2/2^m$. This argument need not condition Poisson clocks on a future fixation event. For every deterministic finite set, boundary assignment, initial assignment and integer starting time, take the almost-sure ergodic conclusions for the process driven by the actual clocks with the specified fixed boundary, then intersect these countably many full-probability events. On the event of interest one such process agrees after a sufficiently late integer. Fatou's lemma now gives (3). If $\liminf_T\tau_T=0$, all the $a_m$ vanish and countability rules out all finite active components.

Finally take a frozen site $x$ whose adjacent active sites belong to **distinct finite** active components. Each such site takes both signs in its eventual class. The product chain on those components visits a simultaneous assignment where all their bonds to $x$ are unsatisfied. The countable fixed-boundary argument above applies to the product as well. Eventual strict stability thus requires at least $d+1$ satisfied frozen neighbors. Any finite connected component of frozen sites has a vertex maximizing the sum of its coordinates, with at most $d$ frozen neighbors. At such a vertex at least one adjacent active component must be infinite or two active neighbors must belong to the same finite active component. Distinct neighbors cannot belong to a common component of size two on this lattice. This proves the geometric assertions.

Run `python -B -I -X utf8 check.py` for [checks](check.py) of the exact binomial optimization, entropy terms under a finite Markov generator, and the recurrent-class time fractions for small pinned chains. [Output](check_output.txt) · [Record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
