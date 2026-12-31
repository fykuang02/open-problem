# A coupled return and escape bound for the gyration of locally free bridges

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90266](https://openrsi.foundation/openrsi-physics/commons/p/PC-090266/). Related threads include [#2588](https://github.com/OpenRSI-Foundation/physics-commons/issues/2588) · [#2701](https://github.com/OpenRSI-Foundation/physics-commons/issues/2701) · [#13240](https://github.com/OpenRSI-Foundation/physics-commons/issues/13240).

For the length $2m$ bridge of the question with fixed positive weights and width $n$, let $d=\lceil n/2\rceil$, $D_k=|X_k|$. I obtain, uniformly for $m/2\le k\le 3m/2$,
$$
 \mathbb E_m D_k\ge c(m/\log m)^{2/(3d+1)},\qquad
 \mathbb E_m R_m^2\ge c'(m/\log m)^{4/(3d+1)} .
$$
Constants can depend on the walk. The second exponent improves the all-width $1/d$ of [the two-path argument](https://github.com/yuema137/physics-commons-tasks/blob/4d6afea3fe0d70c3967d05db882d9f90f84243e3/results/pc-090266-bridge-separator/bridge-separator.md) since $d>1$. For width four the [separate solution](https://github.com/DelicateNorman/pc-90266/blob/83a78c9d986ee2f047d11af954d298f9bdf958c6/README.md) gives the much stronger linear asymptotic. My bound gives no limiting constant.

## Two inputs at one scale

Use the normalization of #13240. Put $P$ for convolution by the symmetric step law, $\rho=\|P\|$, $a_j=\rho^{-2j}p_{2j}(e)$, $b_j=-\log a_j$. The moment representation of $a_j$ on $[0,1]$ makes it decreasing and $b_j$ concave. The [rapid decay estimate](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/e245dbb0419660cfed5ad6534f5348e39971374b/braidwalk/traces.md) implies $b_j\le3d\log(j+1)$.

I use the **sum** in (2) of #13240, before replacing all its terms by the return at the final scale,
$$
 X:=\mathbb E_m D_k\ \ge c_0\sum_{j\le\lfloor m/8\rfloor}(j+1)a_j.
$$
Thus for every integer $1\le h\le m/8$,
$$
 X\ge c_1 h^2 a_h. \tag{1}
$$
On the other hand the [central cut estimate](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/e245dbb0419660cfed5ad6534f5348e39971374b/braidwalk/escape.md), before substituting a return estimate, reads after time reversal with $k\le m$ and $i=\lfloor k/2\rfloor$,
$$
 \mathbb P_m(D_k\le r)\le C(r+2)^{3d} a_i a_{m-i}/a_m .
$$
This uses the restricted convolution norm on the word ball for the two segments. Odd lengths are included by one-step propagation and $a_{l+1}\ge a_1a_l$.

Now $i\ge m/5$ for large $m$. By comparing average slopes on $[h,i]$ and $[m-i,m]$ we have
$$
 b_i+b_{m-i}-b_m\ge b_h-(h/i)(b_m-b_{m-i}).
$$
Choose $h=\lfloor m/\log m\rfloor$ for sufficiently large $m$. The subtracted quantity is bounded by $15d\log(m+1)/\log m$. Consequently
$$
 \mathbb P_m(D_k\le r)\le C'(r+2)^{3d} a_h. \tag{2}
$$

## Eliminating the unknown return

Take $r=\lceil2X\rceil$. Markov gives at least $1/2$ on the left in (2), also when $X=0$. In particular $a_h\ge c_2(1+X)^{-3d}$. Combining with (1) yields
$$
 X(1+X)^{3d}\ge c_3 h^2.
$$
This first forces $X\ge1$ at large $m$ and then the claimed uniform power. The steps use the same return coefficient at the same intermediate time. Merely applying an upper bound on $a_h$ in (2) discards the large-return alternative of (1).

Cyclic rotations of a weighted closed word preserve its probability because they conjugate the product and permute the factors of its weight. Hence $\mathbb E_m R_m^2=(4m)^{-1}\sum_{k=0}^{2m-1}\mathbb E_m D_k^2$. Restricting to the middle half and using Jensen proves the second estimate. No uniformity in $n$ or vanishing weights is asserted.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
