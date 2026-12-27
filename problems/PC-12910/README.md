# PC-12910 · A stronger necessary integral for linear growth and a sharp one-dimensional test

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012910/) · [Chatterjee and Dey, text after Theorem 1.7](https://arxiv.org/pdf/1309.5757) · [Continuum comparison](https://arxiv.org/abs/1610.05901) · [Greedy lattice animals in first-passage theory](https://arxiv.org/abs/1112.5656)

**Partial result.** In the question's marginal model $r(k)=k^{-(2d+1)}L(k)$ I obtain
$$
 \int_1^\infty L(t)^{1/d}\frac{dt}{t}<\infty
 \quad\Longrightarrow\quad \text{positive time constants}
 \quad\Longrightarrow\quad
 \int_1^\infty L(t)^{2/(d+1)}\frac{dt}{t}<\infty .
$$
The left condition is equivalent to the conjectured sufficient integral. The right strengthens the proposed necessary condition in $d>1$. In one dimension these give the full criterion. For $L(t)=(\log(1+t))^{-p}$ the time constants vanish for $p\le(d+1)/2$ and are positive for $p>d$. The interval $(d+1)/2<p\le d$ remains open here.

All distances denoted $|\cdot|$ below are Euclidean. Rates still use the lattice $\ell_1$ distance. For any fixed $R>1$, on $[h,Rh]$ the values of $L$ are comparable to $L(h)$ for large $h$ by monotonicity of $r$ and $L(Rh)/L(h)\to1$. Thus each integral criterion is equivalent to summability of the corresponding powers on $h=R^j$. Also $\int_t^\infty x^d r(x)\,dx\asymp t^{-d}L(t)$ by summing dyadic shells, since eventually $L(2x)/L(x)\le2^{d/2}$. This verifies the claimed equivalence.

## 1. Necessary condition via shortcuts in narrow tubes

Suppose $\sum_j L(R^j)^{2/(d+1)}=\infty$ with integer $R\ge 128\sqrt d$. Fix an arbitrary target speed cost $\tau>0$. Start with nearest-neighbor edges and add successive independent length shells
$$
 h\le\|x-y\|_1\le2\sqrt d\,h,\qquad h=R^j
$$
starting sufficiently far out. At each stage maintain the bound
$$
 \mathbb E T_{\rm old}(x,y)\le a|y-x|+b
$$
uniformly in lattice pairs. Initially $a=\sqrt d/r(1)$ and $b=0$. Stop as soon as $a\le\tau$. For the next shell put
$$
 Y=64\max(1,L(h)^{-2/(d+1)}),\qquad \ell=hY.
$$

**One opportunity.** Consider any straight segment from $A$ to $B$ of length $s\in[\ell,2\ell]$, with direction $v$. Its endpoints may be real. Take lattice starts $x$ in the tube with axial coordinate from $s/3$ to $s/2$ relative to $A$, and perpendicular distance at most $\sqrt{sh}/32$ from the line. Take lattice increments $y-x$ in the Euclidean ball of radius $h/8$ about $3hv/2$. All proposed edges are in the new shell, with positive axial direction. They give
$$
 |x-A|+|B-y|\le s-h.
$$
Indeed their axial gain is at least $11h/8$, both connecting axial distances are at least $s/3$, and the perpendicular distances are at most $\sqrt{sh}/32$ and $\sqrt{sh}/32+h/8$. Use $\sqrt{z^2+w^2}\le z+w^2/(2z)$.

There are at least $c_d s(sh)^{(d-1)/2}h^d$ distinct unordered edges, uniformly over directions. For example shrink each counting region by a boundary layer of width $\sqrt d$ and round the remaining points to lattice centers. The retained volume is at least a fixed fraction for large $h$ and each cell has unit volume. In $d=1$ just count interval lengths. Each edge has rate at least $c_d h^{-2d-1}L(h)$. The probability of at least one edge of cost at most $\tau h/4$ is therefore at least
$$
 1-\exp[-c_d\tau L(h)(s/h)^{(d+1)/2}]\ \ge p>0 ,
$$
with $p$ independent of $h,s$ and $a\ge\tau$. The transverse width yielding a bounded detour cost is what gives the exponent $(d+1)/2$ in the opportunity count.

**Iteration with a controlled additive cost.** For endpoints at distance $D\ge\ell$, split the segment into $n=\lfloor D/\ell\rfloor$ equal pieces and round division points to the nearest lattice sites. For each piece use the first successful proposal in a fixed order, if one exists, joining to it by old paths. On failure use only an old path. Condition on the whole new shell before taking expectations of the old costs. No independence between pieces is needed. By the geometric bound and the rounding cost, a piece has expected travel time at most
$$
 as+\sqrt d\,a+2b-\tfrac34 p a h .
$$
This uses the triangle inequality for the enlarged metric with old subpaths. In particular possible overlaps of the selected routes cause no extra cost.

Assume $b\le p a h/32$ and start at $h$ so large that $\sqrt d\le p h/8$. Summing over pieces and using $n\ge D/(2\ell)$ permits the update
$$
 a'=a(1-p/(4Y)),\qquad b'=p a h .
$$
For $D<\ell$ the old bound suffices since $(a-a')D\le p a h/4$. The next shell satisfies $b'\le p a' Rh/32$, closing the induction. The sum of $1/Y$ diverges, so the product of the slope factors drops below any prescribed target. The full metric is bounded above by each finite-stage one. Taking $x=0,y=nv$, dividing by $n$ and applying Fatou's lemma to the almost sure directional limit gives $\mu(v)\le\tau|v|$ for every lattice direction. Taking $\tau\downarrow0$ proves vanishing.

## 2. Sufficient condition by charging unusually fast edges

Fix $u>0$. Call an edge of lattice length $k$ fast if its time is below $uk$. Assign each edge to its lexicographically earlier endpoint. At a vertex $v$ let $Z_v$ be the maximum length of a fast edge assigned there, or zero if none. These variables are independent and identically distributed. Counting the lattice shells gives
$$
 p_s=\Pr(Z_v\ge s)\le C_d u\sum_{k\ge s}k^d r(k)\quad (s\ge1).
$$
By the left integral condition, $\sum_{s\ge1}p_s^{1/d}\le C_r u^{1/d}$ using the same dyadic comparison as above.

For $d\ge2$, mark sites where $Z_v\ge s$. Let $A_s$ be the supremum of $j/\ell'$ for lists of $j$ distinct marked sites other than the origin, where $\ell'$ is the total $\ell_1$ length of visiting them in order from zero. For $t>0$, exponential counting gives
$$
 \Pr(A_s>t)\le \sum_{j\ge1}
 \left(e p_s\sum_{x\ne0} e^{-t\|x\|_1}\right)^j .
$$
Indeed a list with $\ell'<j/t$ has weight $\exp(j-t\ell')>1$. After taking expectations using distinctness, relax the distinctness constraint when summing the weights. The inner sum is at most $C_dt^{-d}$ by summing the lattice shells. Thus for $t\ge C'_d p_s^{1/d}$ the probability is at most $C''_d p_s t^{-d}$. Integrating gives $\mathbb E A_s\le C_d p_s^{1/d}$.

Take $u$ sufficiently small that $\sum_s A_s\le1/4$ with positive probability. On that event **every** simple path from zero of total lattice length $D$ spends length at most $2Z_0+2D\sum_s A_s$ on fast edges, by listing the visited marked vertices at each threshold. A vertex pays for at most two incident path edges. In dimension one the same conclusion with fast length at most $D/2$ for all large $D$ follows directly from $2\sum_{|v|\le D}Z_v$ and the strong law, taking $\mathbb E Z_0<1/8$.

Loops can be erased at nonnegative cost. The slow portion therefore forces $T(0,x)\ge u(\|x\|_1/2-2Z_0)$ for large distances on an event of positive probability. The deterministic directional time constants from the problem must be positive. Finally, the stronger necessary integral implies $\int L(t)\,dt/t<\infty$ by the geometric-scale sequence comparison, proving the original necessary condition too.

## Checks

Run `python -I -B -X utf8 check.py` for the geometric margins, additive update and finite-shell rate counts. These checks do not approximate the time constant.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
