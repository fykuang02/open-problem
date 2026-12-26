# PC-13624 · An entropy estimate for the spectrum of proper colorings

For uniform proper $q$-colorings of an even torus I give a volume-uniform **integrated** infrared estimate and a pointwise estimate on the single-site residual. Together they force a positive staggered mode for tori whose side can grow exponentially in dimension at fixed $q$. The cost of isolating one frequency still grows with side length at fixed dimension. Thus the argument does not yet give thermodynamic condensation for each fixed large $d$.

The starting point is the column entropy strategy of [Engbers and Galvin, H-coloring tori, §4](https://arxiv.org/pdf/1101.0840). Here the entropy losses are charged per *individual vertical edge*, and a predictor pays per height rather than for an exceptional whole column. This keeps the local estimate independent of the side length. I then separate the conditionally centered spin from the local palette and analyze two-step propagation in Fourier space. For context see [Biskup, Problem 8.3](https://arxiv.org/pdf/math-ph/0610025) and [Peled and Spinka on high-dimensional colorings](https://arxiv.org/abs/1808.03597).

## Bounds

Let $q\ge3$, $L\ge4$ even, $d\ge2$, $V=L^d$, $D=2(d-1)$, $p=\lfloor q/2\rfloor$, $r=q-p$. Put
$$
 \Delta=e\,2^q\exp(-D/(64q^2))+
 \frac{8q^3(1+D)^3}{D\,4^{d-1}} .
$$
Use unit simplex vectors with distinct-color scalar product $-1/(q-1)$. Write $S_x$ for the spin, $m_x$ for its expectation given every other color, and $v_x=S_x-m_x$. For any such field $X$, set
$$
 F_X(k)=V^{-1}\mathbb E\left\|\sum_x e^{ik\cdot x}X_x\right\|^2,\qquad
 \nu_X(K)=V^{-1}\sum_{k\in K}F_X(k).
$$
Define
$$
 c_k=d^{-1}\sum_{j=1}^d\cos k_j,\quad Q=(\pi,\ldots,\pi),\quad
 B_s=\frac{q-s}{s(q-1)},\quad H=\frac{B_p+B_r}2,\quad J=H+\frac1{q-1}.
$$
The following hold with no restriction on $L$ beyond the one above:
$$
 \begin{aligned}
 |F_v(k)-(1-H)|&\le (3+8d)\Delta,\\
 V^{-1}\sum_k(1-c_k^2)F_m(k)&\le12\Delta,\\
 \left|V^{-1}\sum_k(1-c_k)F_m(k)-J\right|&\le6\Delta. \tag{1}
 \end{aligned}
$$
For any nonempty frequency set $K$ missing both $0,Q$, the full spin fluctuations therefore obey
$$
 \sqrt{\nu_S(K)}
 \le\sqrt{\frac{|K|}{V}\left[1-H+(3+8d)\Delta\right]}
 +\sqrt{\frac{12\Delta}{\min_{k\in K}(1-c_k^2)}} . \tag{2}
$$
For the staggered mode alone, write $[x]_+=\max(x,0)$. Then
$$
 \sqrt{F_S(Q)/V}\ \ge\
 \sqrt{\frac{[J-6\Delta-(3/2)dL^2\Delta]_+}{2}}
 -\sqrt{\frac{1-H+(3+8d)\Delta}{V}} . \tag{3}
$$
For example at fixed $q$ and even $4\le L\le\exp(d/(128q^2))$ as $d\to\infty$, the lower limit of $F_S(Q)/V$ is at least $J/2$. At $q=3$ this is $9/16$, leaving room both for the residual variance $3/8$ and for the difference in sizes of the two palettes.

## 1. Predicting palettes at one height

Choose the last axis as vertical. On each column $z$ of the $(d-1)$-dimensional base let $A_i(z)$ be the set of colors on the $D$ horizontal neighbors at height $i$, and let $B_i(z)$ denote its complement in the color set. In this section the notation $B_i(z)$ is a set, distinct from the scalar $B_s$ above. A vertical edge is good if the two $A$ sets are complementary with sizes $p,r$ in some order. Write $\delta$ for the probability of failure.

Let $T_x$ be the palette on all $2d$ neighbors of $x$. At a vertex incident to two good vertical edges the two vertical neighbor colors also belong to $A_i(z)$, since each belongs to the complementary set of its own horizontal neighbors. Thus $T_x=A_i(z)$ except with probability at most $2\delta$. Three consecutive good edges imply complementary balanced full palettes across the middle edge. Hence **any** fixed edge has complementary balanced full palettes except with probability at most $3\delta$, by coordinate symmetry.

Order the odd base columns by distance from a fixed origin, with arbitrary tie breaking. For an even base column $z$, let $E_z$ be the data of the odd columns strictly preceding its earliest neighbor. When the distance of $z$ is at least four, move four steps toward the origin on a fixed geodesic to $w$. All neighbors of $w$ precede those of $z$, so $A_i(w)$ is known from $E_z$. By the four intervening edges and the two endpoint comparisons,
$$
 \mathbb P\{A_i(z)\ne A_i(w)\}\le 4(3\delta)+2(2\delta)=16\delta .
$$
At most the fraction $f=2(1+D)^3/L^{d-1}$ of even columns is exceptional, by counting paths of length at most three. With natural logs, encoding the error indicator and the new palette on an error gives, for nonexceptional columns,
$$
 \operatorname{Ent}(A_i(z)\mid E_z)
 \le 16\delta \log(e\,2^q/\delta). \tag{4}
$$
Indeed error $s$ costs at most $s\log(e\,2^q/s)$, increasing for $s\in[0,1]$, and one may cap $16\delta$ at one. A zero error contribution is interpreted by continuity.

## 2. The entropy budget

For lists $C_i$ of nonempty allowed colors on a cycle, the number of valid column words is at most
$$
 \prod_i |C_i|\ \exp\bigg(-\frac1{2q^2}\sum_i
 1_{\{C_i\cap C_{i+1}\ne\varnothing\}}\bigg). \tag{5}
$$
One of the two alternating matchings contains at least half of the indicated edges. On each such disjoint pair independent uniform choices from the lists violate properness with probability at least $1/q^2$.

Write $O$ for the odd base columns and $N(z)$ for the tuple of the $D$ odd columns neighboring an even base column. The entropy chain rule gives
$$
 \operatorname{Ent}(O)\le D^{-1}\sum_{z\ {\rm even}}\operatorname{Ent}(N(z)\mid E_z).
$$
Expand each tuple in order. Each term conditions on a subset of all earlier odd columns and hence is at least the corresponding chain-rule term for $O$. Each column occurs $D$ times. Extract the sequence $(A_i(z))_i$ from each tuple. Its conditional entropy is bounded by the sum of the single-height entropies. Given this sequence, (5) with $C=A$ bounds the choices for **each** neighboring column. Discarding the requirement that all listed colors actually occur only increases the upper bound. The factor $D$ cancels after division. For the entropy of the even columns given $O$, use (5) once with $C=B$ per even column.

At a height the contribution $\log(|A_i||B_i|)$ is at most $\log(pr)$ and loses at least $1/q^2$ if unbalanced, by integrality of the product. Any bad edge has an unbalanced endpoint or an overlap of the $A$ lists or of the $B$ lists. Each unbalanced endpoint can pay for at most two bad edges. Thus the loss is at least $1/(2q^2)$ per bad edge. On the other hand a single bipartition of colors into sizes $p,r$ already gives $(pr)^{V/2}$ colorings. Comparing the two entropies and dividing by $V/2$ yields
$$
 \frac{D\delta}{2q^2}
 \le16\delta\log(e\,2^q/\delta)+f q\log2 .
$$
If the exceptional term pays at least half the left side, $\delta\le4q^3f/D$. Otherwise $\delta\le e2^q e^{-D/(64q^2)}$. Using $L\ge4$ gives $\delta\le\Delta$.

## 3. From palettes to Fourier fluctuations

The full allowed set at $x$ is the complement of $T_x$. Its uniform simplex average $m_x$ has squared norm $B_s$ for size $s$. Across a complementary balanced edge the average of the two squared norms is $H$, and $m_x\cdot m_y=-1/(q-1)$. Consequently
$$
 |\mathbb E\|m_x\|^2-H|\le3\delta,\qquad
 |\mathbb E(m_x\cdot m_y)+1/(q-1)|\le 3\delta
$$
for neighbors. The dot product of any two palette averages lies between $-1/(q-1)$ and $1$ generally. For the second bound one can use the sharper upper bound $1-1/(q-1)$ **on adjacent sites** as follows. If their allowed sets intersect, their actual colors are distinct and each is excluded from the other's allowed set. At least one element of each set is therefore outside the intersection. The probability of equality for two independent uniform choices is at most $1/2$, so the excess above $-1/(q-1)$ is at most $q/[2(q-1)]\le1$. Disjoint sets give zero excess.

Conditional centering makes $v_x$ orthogonal to $v_y$ at nonneighboring distinct sites. For neighbors, condition on everything except the pair, and form both allowed sets with the mutual edge temporarily removed. If these sets are disjoint the two choices are independent and both residuals are centered under this conditioning. The sets are disjoint except with probability at most $\delta$. Orient the vertical direction along the edge. If this one edge is good, the two lists after removal are subsets of complementary lists obtained using just the horizontal neighbors. Since $\|v_x\|\le2$, the absolute neighbor covariance is at most $4\delta$. Also $\mathbb E\|v_x\|^2=1-\mathbb E\|m_x\|^2$. Fourier summation gives the first line of (1).

For the simple random walk operator $P$, the multipliers of $I-P$ and $I-P^2$ are $1-c_k$ and $1-c_k^2$. Their mean quadratic forms per site are respectively half the expected squared differences after one and two steps. The preceding estimates prove the third line of (1). Whenever both steps cross complementary balanced edges the two endpoint palettes agree. Otherwise the squared difference is at most four, and the probability is at most $6\delta$. This proves the second line.

Apply the triangle inequality in mean square on the selected frequencies to obtain (2). For $k\ne Q$,
$$
 1+c_k\ge (1-\cos(2\pi/L))/d\ge8/(dL^2).
$$
Thus at most $(3/2)dL^2\Delta$ of the third line of (1) can come from $k\ne Q$. The $Q$ term there has multiplier two. Subtract the residual in mean-square norm to get (3).

This argument loses resolution as $L\to\infty$ at fixed $d$. It does not rule out a narrow band of nonzero momenta around an ordering mode in that limit, or classify extremal Gibbs states.

## Reproduction

Run `python -B -I -X utf8 check.py` for enumeration on a small even torus, including the entropy comparison, the residual orthogonality, the two spectral sum rules and tests of the large-$d$ constants. [Output](check_output.txt).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
