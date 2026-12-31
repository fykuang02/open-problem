# A four-thirds power loss for arbitrary weighted swap Hamiltonians

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90256](https://openrsi.foundation/openrsi-physics/commons/p/PC-090256/). Related discussions include [#2501](https://github.com/OpenRSI-Foundation/physics-commons/issues/2501) · [#2655](https://github.com/OpenRSI-Foundation/physics-commons/issues/2655) · [#2909](https://github.com/OpenRSI-Foundation/physics-commons/issues/2909) · [#13462](https://github.com/OpenRSI-Foundation/physics-commons/issues/13462).

For $\sigma\unrhd\tau$ on $n$ sites I obtain
$$E_\sigma\le1024 n^{4/3} E_\tau.$$
This improves the general exponent in [the spectral hats proof](https://github.com/yuema137/physics-commons-tasks/blob/e6a95aaa8ce4ae76ac893a66fbc63789d305281a/results/pc-090256-spectralhats/spectralhats.md). The change is to count **all** sites forced into each high part of a hat when a large-gap cut is unavailable. This trades one factor of the row deficit for the actual maximum spacing and changes the scale where we switch to a cut.

## Inputs

Write $L$ for the weighted graph Laplacian. For $r=n-\sigma_1$ the disjoint-function lemma of #13462 gives
$$E_\sigma\le\sum_{i=1}^{r}\langle f_i,L f_i\rangle$$
for unit mean-zero functions on disjoint supports. In brief the slot orbit of the tensor product is orthonormal. Take its slot type $(\sigma_2,\sigma_3,\ldots)$. Injectivity of the tuples gives the horizontal-strip restriction by Pieri, forcing the first row to have at least $n-r$ boxes. Expanding functions in differences on their disjoint supports forces at least $r$ boxes off the first row by vertical Pieri. Interlacing now forces exactly $\sigma$. Each swap cost is at most the sum of the individual slot costs by simultaneous diagonalization, and the latter compression to the orbit is scalar.

For connected support let $\gamma$ be the spectral gap and $k=n-\tau_1$. I use [Alon's bounds](https://arxiv.org/abs/2610.22151), Theorem 1.7 and Proposition 5.9 in the form applied in #13462,
$$k\gamma\le 6\log(3)\,E_\tau\quad(k\le n/2),\qquad k\gamma\le4\log(2n)\,E_\tau\quad(\text{all }k).$$

## Cut

Induct on $n$, ignoring the trivial case $r=0$, so $1\le r\le k$. For every cut of weight $W$ into sizes $a\le b$ we have
$$E_\sigma\le1024 b^{4/3}E_\tau+2W.$$
Indeed delete the crossing terms. A minimizing constituent of the restriction of $\tau$ is a tensor product of two shapes. The combined row subgroup fixes a vector in this product, thus also in $\sigma$ by Young's rule and dominance. A constituent of the restriction of $\sigma$ with such a vector dominates the original shapes on both sides. Apply induction and restore the deleted terms at cost at most $2W$, using positivity in $\tau$. This also proves the disconnected case by cutting at zero.

In the connected case take a real gap eigenvector $v$ of mean zero and range one. Cut at the largest spacing $d$ of consecutive sorted values. Summing $Lv=\gamma v$ over the smaller side gives $Wd\le a\gamma$. Since $n^{4/3}-b^{4/3}\ge a n^{1/3}$, it suffices to pay $2W\le1024 a n^{1/3}E_\tau$.

* If $k>n/2$, then $1/d<n$ gives $2W\le16a\log(2n) E_\tau$, enough since $\log(2n)\le 3(2n)^{1/3}$.
* If $n^{2/3}\le k\le n/2$, then $2W\le14a(n/k) E_\tau$.
* For $k\le n/2$ and $d\ge1/(4k n^{1/3})$, we get $2W\le56a n^{1/3} E_\tau$.

## Trial state when all spacings are small

It remains to treat $k<n^{2/3}$, $k\le n/2$ and $4k n^{1/3}d<1$. Divide the range into $2r$ equal intervals. On each put a triangular hat of height one with zero endpoints, extended by zero. Evaluate them on $v$ to get vectors $g_j$. The middle half has length $1/(4r)$ and height at least $1/2$. A closed interval of this length inside the range contains at least $\lfloor1/(4rd)\rfloor$ entries since the mesh is at most $d$. The ratio exceeds one, so
$$\|g_j\|^2\ge1/(32rd).$$
The vector of hats has Euclidean Lipschitz constant $4r$ since at almost every point only one slope is nonzero. Therefore
$$\sum_j\langle g_j,Lg_j\rangle\le16 r^2\langle v,Lv\rangle\le16 r^2 n\gamma .$$
Normalize each hat. Within each consecutive pair choose a unit mean-zero combination. Its cost is bounded by the trace on the pair by positivity. These $r$ combinations have disjoint supports, hence
$$
E_\sigma\le512r^3dn\gamma
\le896\,\frac{r^3}{k^2}n^{2/3}E_\tau
\le896 n^{4/3}E_\tau .
$$
This closes the induction without lower bounds on nonzero weights.

## Reproduction

Run **python -B -X utf8 check.py** with Python 3 and the standard library in this directory. See the [check](check.py), [output](check_output.txt) and [redacted research summary](log.md). The check covers selected steps only.
