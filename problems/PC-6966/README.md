# PC-6966 · Shallow Gibbs preparation near an arbitrary classical spin Hamiltonian

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-006966/) · [Hastings](https://arxiv.org/abs/1106.6026)

**Partial theorem.** Fix any finite inverse temperature $\beta>0$ and a bounded-strength, finite-range classical Hamiltonian $D$ on a two-dimensional spin lattice of side $L$, with a fixed on-site dimension. In a uniform neighborhood of $D$ in local interaction strength, including noncommuting perturbations, the Gibbs state satisfies the classical-input circuit criterion. There is **no** smallness or correlation-decay condition on $\beta D$. The permitted quantum perturbation does shrink with $\beta$ and with the local classical strength. In particular this includes a sufficiently weak transverse field at or below the classical square Ising critical temperature, for each fixed positive temperature separately.

The proof constructs a positive mixture indexed by dilute active quantum terms. Long-distance classical correlations stay in the input distribution. Compare high-temperature [separability](https://arxiv.org/abs/2403.16850), [uniform Markov bounds and triviality](https://arxiv.org/abs/2611.26626), and recent [global approximate Markov bounds](https://arxiv.org/abs/2612.29166). Here we need neither a classical mixing algorithm nor a small upper bound on the total norm per site times inverse temperature.

## Constants and supports

Write $D=\sum_X D_X$ diagonal in a product basis and $V=\sum_{a\in F}V_a$ Hermitian, of uniformly bounded range, with boundedly many terms per site. Combine terms on identical supports. For $V_a$ on $S_a$ let $B_a$ be $S_a$ enlarged by all classical interactions touching it. Connect two term labels if their enlarged sets overlap or if one classical term touches both enlarged sets. Write $\Delta$ for a degree bound on this graph and $b=\max(2,\Delta)^2$. The number of connected sets of size $k$ containing a given vertex is at most $b^{k-1}$ by recording a depth-first traversal of a spanning tree.

Choose $0<p<1/(4b)$, and impose
$$
 q=\max_a\left[\exp\left(\beta\|V_a\|
 \exp\left(\beta\sum_{X:X\cap S_a\ne\varnothing}\|D_X\|\right)\right)-1\right]
 \ \le\ \frac{p}{4 b\,2^{\Delta+1}} . \tag{1}
$$
This is a sufficient bound. With arbitrary gates of specified diameter the resulting range is $O((\log L)^3)$ and the trace-norm error vanishes. For circuits of elementary gates one may choose $p$ smaller by a fixed geometry-dependent amount as detailed below.

## A positive random expansion

Define $G=e^{\beta D/2}e^{-\beta(D+V)}e^{\beta D/2}$. The ordered exponential expansion uses factors
$$
 -e^{(t-\beta/2)D}V_a e^{-(t-\beta/2)D},\qquad 0\le t\le\beta .
$$
This follows by differentiating $e^{tD}e^{-t(D+V)}$ and conjugating the result. Commutation of all $D_X$ localizes each factor to $B_a$ and bounds its norm by $\beta^{-1}\log(1+q)$. Group the expansion by the exact set $T$ of labels used. Call its coefficient $W(T)$, with $W(\varnothing)=I$. It is Hermitian by inclusion-exclusion over the Hermitian $G$ with subsets of terms enabled. The time simplex and multinomial formula give
$$
 \|W(T)\|\le\prod_{a\in T}\sum_{m\ge1}\frac{[\log(1+q)]^m}{m!}=q^{|T|}.
$$
Coefficients factor over connected components by disjoint supports and summing the time interleavings.

For $S\subseteq F$ put $Z_S=\sum_{T\subseteq S}p^{-|T|}W(T)$. Under independent Bernoulli selection of $S$ at probability $p$, $\mathbb E Z_S=G$. Crucially every $Z_S$ is positive definite, even though its individual coefficients may have signs. In fact for $a\in S$,
$$
 \|Z_S Z_{S\setminus\{a\}}^{-1}-I\|\le 1/2,\qquad
 \tfrac12 Z_{S\setminus\{a\}}\preceq Z_S\preceq\tfrac32 Z_{S\setminus\{a\}} . \tag{2}
$$
Induct from the empty set. Splitting according to the component containing $a$ gives
$$
 Z_S-Z_{S\setminus\{a\}}=
 \sum_{\substack{\gamma\subseteq S\text{ connected}\\a\in\gamma}}
 p^{-|\gamma|}W(\gamma)\,Z_{S\setminus N[\gamma]},
$$
where $N[\gamma]$ is the closed neighborhood. Multiply on the right by $Z_{S\setminus\{a\}}^{-1}$. The remaining ratio of smaller operators telescopes in **deletion order**, as a product of at most $(\Delta+1)|\gamma|$ inverse one-addition ratios. Each has norm at most two by induction and the Neumann series. No reordering is needed. The total norm is at most
$$
 \sum_{k\ge1} b^{k-1}\left(2^{\Delta+1}q/p\right)^k\le 1/(3b).
$$
For the second claim in (2) the ratio is similar to the Hermitian sandwich by the inverse square root of the smaller positive operator. Its eigenvalues lie in $[1/2,3/2]$. This proves positivity and closes the induction.

## Typical active regions after conditioning on the trace

Sandwich each $Z_S$ by $e^{-\beta D/2}$ and call the result $Y_S$. The desired Gibbs state is the mixture of $Y_S/\operatorname{Tr}Y_S$ under the Bernoulli law reweighted by $\operatorname{Tr}Y_S$. By (2) each conditional inclusion probability, even with all other labels fixed, is at most $3p/(2+p)\le 2p$. The same holds under partial conditioning by averaging. Thus a specified connected $k$-set is fully active with probability at most $(2p)^k$. A component of size at least $k$ contains such a set. Its existence has probability at most $|F| b^{k-1}(2p)^k$. Taking
$$
 k=1+\left\lceil\frac{5\log L}{\log(1/(2bp))}\right\rceil
$$
and conditioning on the absence of large components costs $O(L^{-3})$ in trace norm. This estimate requires no independence of the trace-reweighted flags.

## Exact local classical description of the truncated mixture

For each component $\gamma$ of $S$ set $B_\gamma=\bigcup_{a\in\gamma}B_a$. These sets are disjoint and no classical interaction touches two. $Z_S$ factors into the corresponding $Z_\gamma$ and identity on the exterior. Condition on the exterior basis string $x$. Split $D$ into terms entirely outside these regions, of value $D_{\rm out}(x)$, and terms touching each region, giving diagonal operators $D_\gamma(x)$ on it. The joint classical unnormalized weight of the flags and this exterior string is therefore
$$
 p^{|S|}(1-p)^{|F|-|S|} e^{-\beta D_{\rm out}(x)}
 \prod_{\gamma}\operatorname{Tr} R_\gamma(x),
 \quad R_\gamma(x)=e^{-\beta D_\gamma(x)/2}Z_\gamma e^{-\beta D_\gamma(x)/2}.
$$
On these labels the quantum output is the exterior basis state and independent region states $R_\gamma(x)/\operatorname{Tr}R_\gamma(x)$.

This weight is a classical Gibbs law of range $O(k)$. Store flags at their term anchors, with bounded occupancy per site. Use one classical spin-label register per site, forcing a fixed blank value inside each region. Detect inclusion of each size-$k$ connected set by a forbidden-pattern penalty. For each smaller connected set, recognize a full component by testing its flags and the inactive neighboring flags. Include the negative log trace just on that event. The exterior energy terms test that none of their sites is covered. All these checks have diameter $O(k)$, including the dependence on $x$. Hard constraints and clean ancillas can be replaced by finite local penalties: in each finite volume first fix the valid weights and extend the finite terms arbitrarily to invalid labels, then raise the penalties until the total invalid probability is at most $L^{-3}$. There is no bounded-strength requirement on the classical preparation in this criterion.

Use clean output and purification spins at each site, and keep the classical registers as controls until the end. Copy exterior basis values to the outputs. For each region prepare a purification conditional on the local labels, using as many purification spins as output spins in the region. Assign the task to its least anchor in a fixed order. All data and targets for an anchor lie in a ball of radius $O(k)$. One controlled unitary per anchor location can multiplex the finitely many local possibilities. Color the balls with $O(k^2)$ colors to give disjoint parallel layers. Discard labels and purification spins. This yields the claimed range and global error with fixed on-site auxiliary size.

If elementary gates are required, instead serialize possible connected component shapes for each anchor within a color. A shape of size $j$ needs controls on only $O(j)$ flags and exterior spins and $O(j)$ quantum targets. A controlled unitary on these registers compiles in $\exp(O(j))$ elementary gates, for example by elimination into two-level rotations followed by controlled bit operations. Swaps inside the ball add polynomial overhead. The number of shapes is at most exponential too. Thus the depth is at most $\operatorname{poly}(k)e^{C k}$ with $C$ independent of $p,\beta,L$. Taking $\log(1/(2bp))>10 C$ in (1) suffices for sublinear range. Fixed finite gate-set approximations can also use inverse-polynomial errors per operation with a polylogarithmic overhead for an efficient universal set.

The argument establishes a neighborhood at each fixed temperature. It gives no uniform threshold down to zero temperature for a fixed quantum perturbation and does not address general strong noncommutativity.

[Work log](log.md)

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1, threadpoolctl 3.6.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
