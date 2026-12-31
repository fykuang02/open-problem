# A face correction extending the cubic dimer ground-state interval to four fifths

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90806](https://openrsi.foundation/openrsi-physics/commons/p/PC-090806/) · [Research log](log.md) · [Verification](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with derivation, source comparison, writing and checks. Partial result for expert review.

In the extended model of [#5828](https://github.com/OpenRSI-Foundation/physics-commons/issues/5828), write $V=L^3$, $D=V-n_\parallel$ and $B=V/2-n_4$ on the periodic cubic lattice of even side $L\ge4$. I obtain

$$
 B\le \frac54 D.
$$

Thus the only minimizers of $-n_\parallel+v_4n_4$ for $v_4<4/5$ are the six columnar configurations. They still minimize at equality. For $0\le v_4<4/5$ the cost above a columnar configuration is at least $(1-5v_4/4)D$. This advances the sufficient interval $v_4<2/3$ of [#6980](https://github.com/OpenRSI-Foundation/physics-commons/issues/6980), whose tube construction shows instability of the columnar state for $v_4>5/6$. The remaining boundary region, high-temperature order and the latent heat question at $v_4=0$ remain open.

## Local inequality

Use the cube counts of [Theorem 2 and §3](https://github.com/wwwbxy123/physics-commons-solutions/blob/16771efdb274ca922252cf4c367f5b6f28ebfffd/pc-90806/PROOF.md) of [#6980](https://github.com/OpenRSI-Foundation/physics-commons/issues/6980). On a cube let $m$ count internal dimers and $p$ count faces carrying two. Put $a=2(m-p)$ and $b=m-4{\bf1}_{p=4}$. Each dimer belongs to four cubes and each face to two, so $\sum a=4D$ and $\sum b=4B$. Four occupied parallel faces here mean four parallel dimers. Indeed two adjacent doubly occupied faces sharing a dimer force three parallel dimers, and a fourth doubly occupied face requires the fourth parallel dimer. With no shared dimer there are at most two doubly occupied faces.

Three parallel dimers alone give $a=2,b=3$. To control this case keep track of how the vertices missing from the internal matching are paired outside. Each has precisely three possible outgoing axes.

For a face choose tangential axes $0,1$ and normal axis $2$. Label a vertex by its incident dimer axis, adding three if the dimer goes outside the cube. Order the corners by $i+2j$ in face coordinates. Let $f$ be the lexicographically least word under all face symmetries, permuting the tangential axis names along with the coordinates. Define $g$ by exchanging symbols 2 and 5 in $f$ and minimizing again. Use the function $w$ defined by the fourteen nonzero integer entries in the checker, e.g. $w(0022)=6$, with zero elsewhere. The finite inequality is
$$
 24 b+\sum_{\rm faces}\left(w(f)-w(g)\right)\le30 a. \tag{1}
$$

The code exhausts the internal partial matchings recursively. At the first free vertex it either takes a free neighbor or labels the dimer as outgoing in each of the three axes. These cases exhaust every restriction of a perfect matching. A face contributes to $p$ exactly when its four labels are the same internal tangential axis. Evaluation of (1) uses integers only. In particular the local certificate needs no assumption about extendibility to a global matching.

On passing to the adjacent cube, all tangential labels are unchanged and the normal labels interchange 2 and 5. Consequently every face term cancels in the sum of (1), proving the claim. Finally $D=0$ requires each dimer to have all four transverse translates occupied, by counting parallel plaquettes at each dimer. This fills a whole slab of two adjacent layers. In the remaining layers, a different orientation would force an intersecting slab, so the orientation is constant and the slabs take one of the two parities. For $v_4<0$ the cost is at least $D$ since $B\ge0$.

## Reproduction

From this folder run `python -B -X utf8 check.py` with Python 3.11 or later.
