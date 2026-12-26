# PC-13628 · Quantitative costs of a second magnetization jump

Consider the [ordered Potts phase on the cubic lattice](https://openrsi.foundation/openrsi-physics/commons/p/PC-013628/) in dimension $d\ge3$ with integer $q\ge3$. Take $p_c<p_-\le p_+<1$, and write $-$ for the free FK law at $p_-$ and $+$ for the wired law at $p_+$. Let $S$ be the size of the origin cluster, $1/\infty=0$, and $e=\{0,e_1\}$. Set
$$
 J=\Pr_+(S=\infty)-\Pr_-(S=\infty),\quad
 B=\Pr_+(e\text{ open})-\Pr_-(e\text{ open}),\quad
 K=\mathbb E_-(1/S)-\mathbb E_+(1/S).
$$
Thus $K$ is the decrease in finite-cluster count per site. At $p_-=p_+=p$ the jump in the specified magnetization is $(1-1/q)J$.

**Partial result.** Put $a_s=\Pr_-(S=s)$ for finite $s$, $b=p_-/(p_-+q(1-p_-))$, and let $H_R$ be the upper-law probability that no vertex of $[-R,R]^d$ belongs to an infinite cluster. For all integers $R\ge1$,
$$
 (1-p_+)^{2d-1}b^{dR+3}(B-H_R)_+
 \le J
 \le \inf_{t\ge0}\left[tK+\sum_{s\ge1}a_s(1-t/s)_+\right].           \tag{1}
$$
The budget in the upper estimate satisfies
$$
 \tfrac12(1-p_+)^{2d-1}B\ \le K\le (d-b^3/4)B.                    \tag{2}
$$
These estimates work across an interval as well as at coexistence. They quantify the costs of absorbing finite clusters and the loss due to redundant open edges. They do not exclude $B>0$ at an individual supercritical parameter.

## 1. Which limits give the jump?

See [Biskup, p. 36](https://arxiv.org/pdf/math-ph/0610025) for the problem, [Grimmett](https://arxiv.org/abs/math/0205237) for infinite-volume FK measures, and [Severo](https://arxiv.org/abs/2312.06831) for the FK-Ising slab theorem. We use the standard FK facts of monotonicity, translation ergodicity of free and wired laws, almost sure uniqueness of the infinite cluster when it exists, and equality of free and wired laws outside a countable set of parameters. Qualitative uniqueness from equality of the infinite-cluster densities is already known, as discussed by [Cerf and Pisztora](https://sites.math.northwestern.edu/~auffing/papers/CerfPistora.pdf).

For increasing cylinder events the free law is left continuous by increasing finite-volume approximation. The wired law is right continuous by decreasing approximation. For the wired infinite-cluster probability take the infimum over connections to finite box boundaries, preserving right continuity by monotonicity. For the left limit, choose uniqueness parameters increasing to $p$ strictly above $p_c$. Couple their configurations increasingly. Their union has the free law at $p$ by cylinder continuity. The first configuration has an infinite cluster almost surely. Every vertex of the unique infinite cluster of the union has a finite path to that first cluster, already present at some finite stage. Hence the left limit of the wired density equals the free density at $p$. This identifies $J$ at equal parameters. The same cylinder argument identifies $B$ and $K$ as the corresponding one-sided changes since $1/S$ is a uniform limit of local observables.

## 2. Absorption and the cluster count

Use any ordered coupling, with $S_-\le S_+$. If $y_s=\Pr(S_-=s,S_+=\infty)$ for $s<\infty$, then
$$
 J=\sum_s y_s,\qquad 0\le y_s\le a_s,\qquad
 \sum_s y_s/s\le K.
$$
The last inequality counts only clusters absorbed into the infinite one. Mergers of surviving finite clusters also decrease reciprocal size. Split $1=t/s+(1-t/s)$ in the sum for $J$ to obtain the upper bound of (1). It is optimal given just these three linear constraints. Spend the count budget first on the largest clusters, taking a fraction at the cutoff if needed. Indeed $\sum_{s>m}a_s/s\to0$, and if $0<K<\sum_s a_s/s$ one can choose an integer cutoff $m$ with tail cost above $m$ at most $K$ and tail cost including $m$ at least $K$. Filling that tail and part of $m$ attains equality at $t=m$. The endpoints follow by $t=0$ or $t\to\infty$.

For example, if $\chi_-^{\rm fin}=\sum_s s a_s<\infty$ then Cauchy–Schwarz gives
$$
 J^2\le K\chi_-^{\rm fin}\le (d-b^3/4) B\chi_-^{\rm fin}.
$$
If the finite-size tail obeys $\sum_{s>m}a_s\le C e^{-c m^\alpha}$, then $J=O(B(1+|\log B|)^{1/\alpha})$ for small $B$, by choosing $t$ of order $(|\log B|/c)^{1/\alpha}$. These conclusions are conditional on the stated moments or tails.

## 3. Local resampling and redundant edges

A deterministic scan of a finite edge list, using a fresh common uniform variable for each pair of single-edge heat baths, preserves both marginal laws and the order. Conditional opening probabilities are $p$ for already connected endpoints and $p/(p+q(1-p))$ otherwise, with the parameter of the relevant marginal. Thus both copies open with conditional probability at least $b$ and both close with conditional probability at least $1-p_+$. We never require the joint law of the coupling to be invariant under these scans.

If the edge $e$ disagrees initially, keep it untouched and close all other incident edges at the origin in both copies. With probability at least $(1-p_+)^{2d-1}$ the origin is then isolated below and belongs to a cluster of size at least two above. This proves the lower bound in (2).

For the upper bound, restrict the coupled samples to a box of side $n$. Tile its first two coordinates by disjoint $2\times2$ vertex squares in every layer, ignoring leftover strips. Keep the bottom edge of each square untouched and update its three other edges in a fixed order. A square has probability at least $Bb^3$ of ending with a disputed bottom edge and a three-edge lower path around it. Such an edge contributes no merger when added to the lower sample, regardless of all other additions. The difference between the numbers of lower and upper components in the box is at most the total count of disputed edges minus the number of these successes. Taking expectations costs no independence between squares. Divide by $n^d$ and pass to the limit. The edge density tends to $d$ and square density to $1/4$. For the component density use the box average of reciprocal cluster sizes. Replacing restricted by full sizes changes this average by at most the boundary vertex fraction, since only components meeting that boundary can change and each contributes at most one to the sum. This proves (2).

## 4. Attaching a disputed edge to infinity

On the event of an initial disagreement at $e$ and an upper infinite cluster meeting the radius-$R$ box, some boundary vertex $z$ has an infinite upper path whose remaining vertices lie strictly outside the box. Take a last exit of a simple ray. Inside the box, $e_1$ can reach $z$ avoiding the origin in at most $dR+3$ steps. A shortest coordinate path costs at most $dR+1$, and if it passes through zero one can reroute through a perpendicular coordinate at cost at most two more steps, still inside the box.

Use one fixed scan of **all** internal edges except $e$. Require uniforms forcing closure of the other $2d-1$ edges at zero and opening of the selected detour path. Although the path can be selected from the initial pair, the scan itself is deterministic, and no restriction is needed on the remaining uniforms. The exit ray survives. The final origin is isolated below and infinite above. This proves the lower bound in (1). Since $H_R\downarrow0$, any positive $B$ forces a positive $J$. As a quantitative example, a bound $H_R\le C e^{-cR^{d-1}}$ would give a lower bound of order at least $B\exp[-C'(1+|\log B|)^{1/(d-1)}]$ by choosing $H_R\le B/2$. No such uniform bound is presumed.

Run `python -B -I -X utf8 check.py` with the standard library. The [checks](check.py) verify the optimized count budget, the redundant-edge subtraction on every ordered pair of a finite ladder, and the detour lengths. [Results](check_output.txt) · [Record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
