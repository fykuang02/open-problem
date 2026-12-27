# PC-91094 · The exact disordered tail of every quadratic-neck amplitude

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091094/) · [Zhang and Cui, #9620](https://github.com/OpenRSI-Foundation/physics-commons/issues/9620) · [Their analysis](https://github.com/DelicateNorman/critical-neck/blob/ad4ca9e204c24af123b7cabc93a3a57f6e86c67c/proof.md)

**Partial result.** With $F_-,F_+$ the lower and upper limits in Section 3 of the proposal, I obtain
$$
 \lim_{S\to\infty}\frac{\log F_-(-S)}{S^{3/2}}
 =\lim_{S\to\infty}\frac{\log F_+(-S)}{S^{3/2}}
 =-\frac{16}{3}. \tag{1}
$$
This replaces the unspecified positive rates of the disordered tail by one exact rate. The size limit points are always taken first. I do not prove that $F_-=F_+$ at any fixed offset.

## 1. Homogeneous inputs

I use the proposal's reduction, subject to review, to $F_r(s)=r^{1/4}m_r(s)^2$ in a plus square of radius $W=100r\lceil\log r\rceil^3$ with midpoint couplings $K_c+s/r+x_e^2/r^3$. Its magnetization is at the center. I also use the scale-uniform FK-Ising estimates of its Sections 4–6: at couplings within $C/h$ of criticality on a buffered region, fixed-aspect crossings at scale $h$ cost bounded factors even for free conditions, and a point arm to scale $h$ costs order $h^{-1/8}$ with fixed enlargement. In an ordered buffered rectangle of scale $l$ and excess at least $\Delta>0$ small, crossing failure is at most $C e^{-c\Delta l}$. See [Duminil-Copin, Garban and Pete](https://arxiv.org/abs/1111.0144) and [Duminil-Copin and Manolescu](https://arxiv.org/abs/2011.15090). All radii and distances in the block estimates below use the maximum norm.

For $K<K_c$ close to critical let $\gamma(K)$ be the infinite-plane axis inverse correlation length, defined as minus the limiting log spin correlation per lattice step. I use
$$
 \gamma(K)/(K_c-K)\longrightarrow 4 . \tag{2}
$$
This is the axis case of [Messikh, Proposition 2](https://arxiv.org/pdf/math/0610636#page=3), using the dual temperature $K^*>K_c$ with $\sinh(2K^*)\sinh(2K)=1$, so $(K^*-K_c)/(K_c-K)\to1$. Only the **iterated** limit in that proposition is used. Below I compare finite blocks with this rate without a factor polynomial in $h$.

We need the [GHS inequality, Theorem 3.6 here](https://arxiv.org/pdf/1205.6610#page=27). With nonnegative fields all mixed second field derivatives of a spin mean are nonpositive. Integrating in field strengths and taking them to infinity shows that the magnetization with a union of sets pinned plus is at most the sum of the magnetizations from pinning them separately. This works on finite ferromagnetic graphs including after contracting vertices.

## 2. Block estimates with no mesh prefactor

Work at homogeneous $K$ with $0<K_c-K\le C_0/h$ and $h$ a large integer. Constants may depend on fixed $C_0$. Let $B_j(z)$ be the square of radius $j$ centered at $z$. Let $P(d)$ be the largest infinite-plane probability of connecting $B_{4h}(0)$ to $B_{4h}(z)$ by open edges, over $\|z\|_\infty=d$. For $d\ge100h$ I claim
$$
 c(1+d/h)^{-2} e^{-\gamma(d+2)}
 \le P(d)\le C e^{-\gamma d}. \tag{3}
$$

For the upper bound choose an attaining $z=(d,j)$ after a lattice symmetry. Concatenate events with displacements $(d,j),(d,-j)$ alternately. At each joining center require an open circuit between radii $5h$ and $8h$, of probability at least $c$ by crossings and FKG. It connects both incoming paths, which extend from inside to outside the circuit. At the two endpoints connect the center spins to the circuits at positive cost for fixed $h,K$. FKG on $2n$ repeated blocks gives an axis connection over $2nd$ at probability at least $c_{h,K}(c P(d))^{2n}$. Take $n\to\infty$ first.

Here are the localization details for the lower bound. Write $q(d)$ for the probability of a physical open path from $B_{4h}(0)$ to the wired boundary of $B_d(0)$. Write $m(d)$ for its center magnetization with plus boundary. Then
$$
 q(d)\le C h^{1/8}m(d)\le C(1+d/h)P_{\rm loc}(d), \tag{4}
$$
where $P_{\rm loc}$ uses the same two blocks as $P$ but free boundary on $B_{d+10h}(0)$. The first inequality follows by adding the joining circuit and a point arm from 0 to radius $9h$ by FKG. For the second split the boundary into $O(1+d/h)$ chunks, each within radius $h$ of a boundary site $z$. By GHS it suffices to control a single chunk pinned plus, leaving all else free. Extend the graph to the larger free square with only that chunk pinned. This increases the magnetization by ferromagnetic comparison. In FK language the probability is a connection from the center to the wired chunk. Such a connection needs both the arm from 0 to radius $2h$ and an outside path from the boundary of that small square to the chunk. The arm costs at most $C h^{-1/8}$ after conditioning on the exterior by maximal wiring. The outside path probability is bounded by the probability that $B_{4h}(0)$ reaches the wired chunk itself.

To remove the wiring at a bounded cost, in the free square expose from inside the first open circuit surrounding the chunk between radii $2h$ and $4h$ about $z$. Its existence costs a bounded factor. For a fixed such circuit the exterior law sees its vertices wired by actual open edges. The chance of reaching this fixed circuit from the other block is at least the chance of reaching the smaller wired chunk in the unconditioned chunk model: the latter event requires reaching the fixed curve, and the internal configuration induces at most full wiring of that curve. This comparison uses the innermost circuit, found without observing edges strictly outside it (the inner-boundary version of the outermost exploration in Section 9 of the proposal). Equivalently explore closed dual edges from the inside and retain the separating open boundary, discarding loops not enclosing the inner square. The same comparison works simultaneously at two disjoint chunks with separate wiring, by FKG for the two circuit events and the spatial Markov property outside. This proves (4).

For blocks separated by $2d+2$ their radius-$d$ neighborhoods are disjoint. Both must have internal arms to their respective boundaries. Successive conditioning therefore gives
$$
 P(2d+2)\le q(d)^2\le C(1+d/h)^2 P(d)^2 .
$$
At fixed $h,K$, $-\log P(d)/d\to\gamma$ as $d\to\infty$ by the upper bound and the ordinary axis point correlation as a lower bound. Iterating at $d_j=2^j(d+2)-2$ and dividing logarithms by $2^j$ gives the first inequality of (3), since $\sum_{j\ge0}2^{-j-1}\log(1+d_j/h)\le\log(1+d/h)+O(1)$. Using $P(2d+2)\le q(d)^2$ once more and (4) yields
$$
 P_{\rm loc}(d)\ge c(1+d/h)^{-2} e^{-\gamma(d+2)} . \tag{5}
$$
This lower bound needs no control on the transverse position of a maximizing block.

We also need an annular upper bound, conditional on arbitrary exterior data. Consider a square annulus of thickness $d\ge100h$, outer radius $b$, with couplings at most $K$. Its physical crossing probability is at most
$$
 C(1+b/h)^2 e^{-\gamma d}. \tag{6}
$$
Indeed increase the couplings to $K$ and wire all boundary sites. Wiring the inner and outer sets **separately** instead changes event probabilities by at most a factor two, since the cluster count changes by zero or one. Under separate wiring the probability of an actual crossing is the correlation of the two contracted spins. Pin one plus, use GHS to split its boundary into chunks, then exchange the roles of source and target in each resulting correlation and split the other boundary as well. More explicitly the first split leaves one contracted boundary and a single pinned chunk, whose mean at the contracted spin equals the two-spin correlation after contracting just that chunk and the opposite boundary. Thus one obtains a sum of two-chunk connection probabilities. Extend to the full plane keeping only those two wirings, by ferromagnetic comparison. The two-circuit argument in (4) and the upper bound in (3) give (6).

## 3. Upper bound at the neck

Set $h=\lfloor r/S\rfloor$, $D_r=r\sqrt S$. Fix a subdivision count $m\ge2$. First let $S$ be large depending on $m$, then take $r$ arbitrarily large at that fixed $S$. For $i=0,\ldots,m-2$ require crossings of disjoint square annuli running from $iD_r/m+20h$ to $(i+1)D_r/m-20h$ up to integer rounding. They are necessary for the central plus arm, as is the point arm to $h$. The couplings on the $i$th annulus are bounded above by
$$
 K_i=K_c-\frac S r \left[1-\left(\frac{i+1}m\right)^2\right].
$$
Since the conditional bounds hold for arbitrary wiring we can multiply them, using (6) and the point-arm bound. The polynomial factors depend only polynomially on $S$ for fixed $m$. By (2),
$$
 \limsup_{S\to\infty}\limsup_{r\to\infty}
 \frac{\log(r^{1/8}m_r(-S))}{S^{3/2}}
 \le -\frac4m\sum_{i=0}^{m-2}\left(1-\left(\frac{i+1}m\right)^2\right).
$$
The $O(h)$ changes of widths cost bounded exponents. The power $r^{1/8}$ has canceled before the limit in $S$.

## 4. A matching construction

Use $d=\lfloor D_r/(2m)\rfloor$. In each step from $(2id,0)$ to $(2(i+1)d,0)$ for $i=0,\ldots,m-1$ use two connections of type (5), each with horizontal displacement $d$, reflecting the second across a horizontal line to cancel transverse displacement. The free squares of radius $d+10h$ can be centered at the first and last centers of the step respectively, by reversing the second connection and using reflection symmetry of the homogeneous square. Each path in the pair thus visits the same intermediate block. The least available coupling in the two squares is bounded below by
$$
 K_i'=K_c-\frac Sr\left[1-\left(\frac{(i-1)_+}m\right)^2\right].
$$
Indeed their leftmost horizontal coordinate is $2id-d-10h$ and for $i\ge2$ this exceeds $(i-1)D_r/m$ for sufficiently large $S$ and then $r$. The comparisons are from below with free boundaries. All required junction circuits, and the initial arm to $9h$, are available since the couplings everywhere exceed or equal $K_c-S/r$. Positive association suffices even when the boxes overlap. We obtain the exponential cost $2(d+2)\sum_i\gamma(K_i')$ plus $O_m(\log S)$ in negative logarithms after including the normalization.

For precision about the last part of the path, one can extend the quadratic couplings beyond the plus square, working with free boundary at radius $10W$. A connection beyond radius $W$ gives a lower bound on the original wired arm by spatial comparison. From the last center $2md=D_r+O_m(1)$ connect to horizontal coordinate $2D_r$ by a corridor of height comparable to $D_r$, costing at most a polynomial in $S$. Here are details. Use only rectangles going to the right of that center. Start with a crossing from inside the last joining circuit out to $12h$ to the right, of height $2h$. Thereafter use rectangles at offsets $[l,4l]$ and heights $2l$ centered vertically at zero for $l=4h,8h,\ldots$ until the offset exceeds $2D_r$. Vertical crossings of the overlapping strips, spanning the larger height, connect them. The first vertical join is taken inside offsets $[5h,10h]$, spanning the full height of the first larger rectangle. Each of these rectangles beyond the initial step is on the ordered side for large $r$, so costs at most a constant by critical RSW. The $O(\log S)$ factors are harmless.

Continue the same overlapping construction at doubling scales past $W$. At offsets $l\ge2D_r$ an appropriate fixed-fraction buffer has coupling excess at least $c l^2/r^3$. The failure estimates from Section 1 sum to at most $\sum_j C\exp(-c\, 8^j S^{3/2})$ there. One can stop at the first rectangle extending past $W$, which fits with its buffer in the extended domain. This gives a probability bounded below by a positive constant for the portion at offsets above $2D_r$. Hence
$$
 \liminf_{S\to\infty}\liminf_{r\to\infty}
 \frac{\log(r^{1/8}m_r(-S))}{S^{3/2}}
 \ge -\frac4m\sum_{i=0}^{m-1}\left(1-\left(\frac{(i-1)_+}m\right)^2\right).
$$
Send $m\to\infty$ in both estimates. The magnetization rate is $-4\int_0^1(1-u^2)\,du=-8/3$. Squaring gives (1).

[Checks](check.py) · [Output](check_output.txt) · [Record](log.md)

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, sympy 1.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
