# A quantitative endpoint information bound by paired Fourier cancellation

[PC-090245](https://openrsi.foundation/openrsi-physics/#commons/p/PC-090245) · Feng-Yuan Kuang

## Result and relation to the earlier proof

For the open qubit chain in the question let the depth be $d$, $g=\lambda/(n\ln n)$, and let $J$ be the gate average of the classical endpoint conditional mutual information in bits given every interior bit. I obtain
$$
 F(\lambda)=\limsup_{n\to\infty,\ n\ {\rm even}}\sup_d J(n,d,g)
 =O(\lambda^{-10^{-15}}).
$$
The tiny power is deliberately conservative. More specifically, in the band $\tfrac14\ln n\le d\le6\ln n$ write $\kappa=(4/5)^{d-1}$ and let $n\kappa\to R$. **For $R\le10^{-11}\lambda$ the inner limsup is exponentially small in $\lambda$** with absolute constants.

This strengthens the qualitative result of Zhang and Cui in [#2557](https://github.com/OpenRSI-Foundation/physics-commons/issues/2557). I use their [proof, revision bfe74a2](https://github.com/DelicateNorman/pc-90245/blob/bfe74a2fc644a6be57155556b97a195f14cd45c5/submission/proof.md), abbreviated ZC, and the exterior depth estimates cited there from [#2418](https://github.com/OpenRSI-Foundation/physics-commons/issues/2418). For domain-wall background see [Dalzell, Hunter-Jones and Brandão](https://arxiv.org/abs/2011.12277). The new part suppresses paths that could carry a **conditional** dependence by pairing Fourier strings in a determinant. Local biases need not be exponentially small. No monotonicity in depth or noise enters.

Throughout, first hold $\lambda$ fixed and take the size limit on a subsequence with $R$ fixed in $[0,\infty]$. All block counts below may depend on this fixed budget.

## 1. Inputs from ZC

Use $f(v)=v+h_2(v)$, with binary entropy in bits. For a binary variable $X$, the difference of two conditional entropies costs at most $f(v)$ at total variation $v$, by splitting the common mass and bounding the mixing entropy. Thus vanishing mean TV errors are harmless. At finite $R$, ZC §5 allows removal of end and final damping and replacement of the remaining noise by a unital Pauli channel with multipliers $(1,\sqrt{1-g},\sqrt{1-g},1-g)$. In fact the mean normalized squared error after the deletions is bounded by $2e^{n\kappa}[(1+g^2)^{nd}-1]=o(1)$. We work with this replacement at finite $R$.

The squared Pauli coefficients of the averaged second moment have nonnegative paths. At each Haar gate redistribute a nonidentity pair uniformly among the 15 nonidentity pairs, fixing identity. The noise multiplies by squared multipliers at its locations. Omitting all noise majorizes every path. For the clean full diagonal output test, at reverse slice $j=1,\ldots,d$ the weight on label $Q$ is (ZC §§2 and 7, rectangular case)
$$
 \sum_B c_B^{(j)} 2^{-|B|}\mathbf1_{\operatorname{supp}Q\subseteq B},
\quad 0\le c_B^{(j)}\le [(4/5)^{j-1}]^{w(B)}, \tag{1}
$$
where $w$ counts changes along the open bit string of a subset. If the ends are idle in the last layer one may Haar rotate them by absorption into their last gates. No end noise remains. A one-site swap expansion gives the same support test and rotation never changes whether a label is identity. In particular
$$
 \sum_B z^{w(B)} c_B^{(j)}\le2\exp(zn(4/5)^{j-1})\qquad(z>0).
$$
Pairing any one summand in (1) with the forward state costs at most $c_B^{(j)}$ by the purity bound. At the input all diagonal Pauli strings have squared expectation one, and all other entries vanish. The total clean mass is at most $2e^{n\kappa}$.

## 2. A cancellation at fixed gates

Use the normalized output density $q(x)=2^n p(x)=\sum_S a_S(-1)^{S\cdot x}$ with $a_S$ the diagonal Pauli expectations. Partition the $n-2$ interior sites into $M$ contiguous blocks of nearly equal lengths. For each set $A$ of blocks write $q_A$ for the part whose Fourier supports hit exactly those blocks. Endpoint support is unrestricted. For fixed interior outcome $y$ denote the four entries by $q_{ab}$ and put
$$
 D(y)=q_{00}q_{11}-q_{01}q_{10}.
$$
Expand both products. **Only ordered pairs $(A,B)$ with $A\cup B=[M]$ need be retained** once all blocks exceed $2d+2$ sites.

Indeed, for a pair of Fourier supports missing a common block choose the first such block. Exchange their right pieces starting strictly after this block, including the last endpoint. The supports on opposite sides have disjoint backward cones. Product input and independent local channels imply exact factorization of each coefficient across the empty block at fixed gates. Therefore the product of coefficients is unchanged. The interior characters also multiply to the same sign. The first endpoint stays fixed, while the last endpoint assignments in the two factors are exchanged, interchanging the two terms of the determinant. The chosen first empty block is invariant. This is an involution with exact cancellation.

Let
$$
 C=\mathbb E\sum_S a_S^2,\qquad
 C_*=\mathbb E\sum_{S:\,\text{at least } M/2\text{ blocks hit}}a_S^2 .
$$
In every retained pair one member hits at least half the blocks. Under uniform interior $y$, the expected square of any fixed-endpoint restriction of $q_A$ is at most four times its full uniform second moment. By Cauchy–Schwarz over $y$ and gates, and Parseval,
$$
 \mathbb E_{\rm gates,unif\ y}|D(y)|\le 8\cdot3^M\sqrt{C C_*}. \tag{2}
$$
The three choices per block are left only, right only, or both.

To pass to physical probabilities, put $\beta(y)=\sum q_{ab}/4$, the density of the interior relative to uniform. At $\beta>0$ the conditional TV discrepancy from the product of the endpoint marginals is $v=|D|/(8\beta^2)\le1/2$. Set $v=0$ otherwise. Then $(\beta v)^2\le|D|/16$. Replacing the joint law by this conditional product leaves the first endpoint marginal given the interior unchanged. Entropy continuity and Jensen give
$$
 J_{\rm unital}\le f\big(\mathbb E_{\rm gates,unif\ y}\beta v\big),\qquad
 \mathbb E\beta v\le \tfrac14\sqrt{\mathbb E|D|}. \tag{3}
$$
Here $f$ is increasing on $[0,1/2]$. This avoids a lower bound on any individual outcome probability.

## 3. A support estimate with many required hits

Set $M=\lfloor\lambda/32768\rfloor$, assuming $\lambda$ sufficiently large, and suppose $R\le10^{-11}\lambda$. Thus $e^{12}R\le M/4$ and $C\le2\exp(n\kappa)$. Consider a clean Pauli path whose diagonal output hits at least $M/2$ blocks. Every such hit requires an input nonidentity within distance $d$ of that block, since pair identity cannot create a signal. Keep this necessary **input mask** and relax the output to the full diagonal test when upper bounding its mass. In particular any input swap set $T$ supporting the masked label must have its $d$-neighborhood intersect at least $M/2$ blocks.

Fix a central reverse slice $d/3\le j\le2d/3$. Bound the clean mass of the required paths having at most $n/64$ nonidentities there. Use (1) at that slice.

* For $|B|\ge n/8$, discard the input mask. The forward profile is at most one on every label. The contribution per unit swap weight is at most
$$
 2^{-|B|}\sum_{l\le |B|/8}\binom{|B|}{l}3^l
 \le 2^{-|B|(1-h_2(1/8)-\log_2(3)/8)}.
$$
The exponent coefficient is strictly positive. The total weight at this slice is $\exp(o(n))$, so these terms vanish.
* For $|B|<n/8$ retain the input mask and discard the slice weight restriction. More than $n/d^2$ walls at this slice cost $o(1)$ by (1) with $z=2$ and $d^2(4/5)^{j-1}=o(1)$. For the rest continue each swap term backwards to the input. Wall count cannot increase and at most one bit changes per moving wall per layer. Thus $|T|\le n/8+n/d$. Continuing is legitimate after removing the intermediate Pauli restriction because both updates represent the same clean Haar twirl and the remaining mask is applied only at the bottom. These nonnegative swap contributions form a subsum of the input weights.

If $w(T)<M/3$, then $T$ has at most $w(T)/2+1$ runs of ones. Thickening each by $d$ and counting the blocks it can touch gives at most
$$
 \frac{|T|+2d(w(T)/2+1)}{\lfloor(n-2)/M\rfloor}+w(T)+2
 \le M/8+M/3+2+o(1)<M/2
$$
for sufficiently large $M$. This violates the mask. Thus the surviving small sets cost at most
$$
 2e^{-4M}\exp(e^{12}n\kappa)
$$
by (1) at $j=d$ with $z=e^{12}$. No shared positive coupling of intermediate swap and Pauli histories is needed.

The estimates are uniform over the central slices. Paths sparse on at least half these slices cost at most twice the preceding mass bound by averaging. On the others at least $d/8$ slices have at least $n/128$ damped nonidentities for large $n$, allowing for the deleted ends. Each costs at most $1-g$ and all these interfaces have noise. By $d\ge(\ln n)/4$ the cost multiplier is at most $\exp(-\lambda/4096)$. Consequently
$$
 \limsup C_*\le 4e^{-4M+e^{12}R}+2e^{R-\lambda/4096}.
$$
Equations (2) and (3) now give $O(e^{-\Omega(\lambda)})$ in this range. For instance the exponent of the first term in (2), ignoring constants, is at most $M\ln3-15M/8+R/2$.

## 4. Completing the rate

For the remaining finite $R\ge c\lambda$ take $c=10^{-11}$, $L=(c/256)\ln\lambda$ and $K=\lfloor c\lambda/(8L)\rfloor$. These numbers are fixed in each size limit. There is room for $K$ blocks of length $\lfloor L/\kappa\rfloor$ well inside the chain since $KL/R\le1/8$. From ZC §§4 and 6 the limsup is at most
$$
 2f\big((4e^{-3L/10})^{1/4}\big)
 + f\big(e^{48L/c}\sqrt{\ln 2/(2K)}\big).
$$
Specifically their clean-block product approximation gives the first term. Their integrated inverse for the core Pauli averaging costs at most $e^{48L/c}$ since $gd\lfloor L/\kappa\rfloor\le 12L/c$ eventually. The sum of the physical information gains over the blocks is at most one bit. Selecting one of gain at most $1/K$ gives the displayed second term by Pinsker. All edge deletion errors vanish at fixed $(L,K,\lambda)$. Both arguments of $f$ eventually fall below $1/2$. The first term is $O((1+\ln\lambda)\lambda^{-3c/10240})$ and the second is $O((1+\ln\lambda)^{3/2}\lambda^{-5/16})$.

When $R=\infty$ the inner limit is zero by ZC §5. Outside the band ZC §1 gives zero in the shallow range and at most $\log_2(1+e^{-\lambda/20})$ in the deep range. Taking subsequences realizing the size limsup with deterministic nearly maximizing depths proves the stated power bound. It gives no joint limit with budget growing with size, no optimal power and no sampling algorithm.

## Checks

Run `python -B -X utf8 check.py` using standard-library Python 3. The [output](output.txt) checks the determinant cancellation on a dependent XOR process with exact empty-block factorization and nonzero determinant, compares all reverse support weights with swap sums on eight sites, and tests constants. These checks are separate from the asymptotic argument. [Log](log.md) · [events](trace/events.jsonl).
