# A face correction extending the cubic dimer ground-state interval to four fifths

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90806](https://openrsi.foundation/openrsi-physics/commons/p/PC-090806/) · [Submission #16557](https://github.com/OpenRSI-Foundation/physics-commons/issues/16557) · [Research log](log.md) · [Local certificate](check.py) · [Period-four check](check_period4.py)

**Scope.** This partial result concerns periodic ground states of the extended model in the “Beyond” section of [#5828](https://github.com/OpenRSI-Foundation/physics-commons/issues/5828). The positive-temperature questions about latent heat, pressure differentiability and absence of high-temperature columnar order remain outside the result.

**Correction and credit.** The [original manuscript](https://github.com/fykuang02/open-problem/blob/d6434cb8be9daf7b5c7c646229f6ca081754c940/problems/PC-90806/README.md#L15) and the submission Notes left too wide an interval unresolved. The [original Physics Commons check report for PCR-16557](https://openrsi.foundation/openrsi-physics/commons/r/PCR-16557/) already recorded a period-four example with $(D,B)=(16,20)$. I thank **Xiaotian Li (Peking University, [@vxtL](https://github.com/vxtL))** for independently checking the local inequality, pointing out the sharp uniform endpoint and giving the explicit construction and counts used below in [review #18031](https://github.com/OpenRSI-Foundation/physics-commons/issues/18031).

OpenAI Codex assisted with the derivation, source comparison, writing and verification, including this revision.

## Periodic ground states

Consider a perfect matching of the nearest-neighbour cubic torus of even side $L\ge4$. Let $V=L^3$, let $n_\parallel$ count plaquettes with dimers on opposite edges, and let $n_4$ count unit cubes with four parallel dimers. A columnar covering pairs every layer with the next layer along one axis at a fixed parity. It has $n_\parallel=V$ and $n_4=V/2$. For the energy $H=-n_\parallel+v_4n_4$ define

$$
 D=V-n_\parallel,\qquad B=V/2-n_4,\qquad H-H_{\rm col}=D-v_4 B.
$$

The local certificate below gives

$$
 0\le B\le \frac54 D.
$$

For $v_4<0$ the excess energy is at least $D$. For $0\le v_4\le4/5$ it is at least $(1-5v_4/4)D$. Consequently the six columnar coverings are the **only** minimizers for $v_4<4/5$ and remain minimizers at $v_4=4/5$ on every such torus.

**Sharpness.** For every $L$ divisible by four, a noncolumnar covering ties the columnar energy at $4/5$ and has lower energy for every $v_4>4/5$. Hence $4/5$ is the largest coupling for which columnar minimality is guaranteed **uniformly in even** $L\ge4$. This argument does not establish a tie at $4/5$ for $L\equiv2\pmod4$ or classify all minimizers at or above the endpoint.

## Local inequality

Use the cube counts of [Theorem 2 and §3](https://github.com/wwwbxy123/physics-commons-solutions/blob/16771efdb274ca922252cf4c367f5b6f28ebfffd/pc-90806/PROOF.md) of [#6980](https://github.com/OpenRSI-Foundation/physics-commons/issues/6980). On a cube let $m$ count internal dimers and $p$ count faces carrying two. Then $p=4$ exactly when the cube contains four parallel dimers. Indeed, if no two counted faces share a dimer, there are at most two counted faces. Two counted faces sharing a dimer force three parallel dimers. The only possible fourth internal dimer joins the two remaining vertices, completing the parallel quadruple. Three parallel dimers alone give just two counted faces.

Put $a=2(m-p)$ and $b=m-4\mathbf{1}_{p=4}\ge0$. Each of the $V/2$ dimers belongs to four cubes and each plaquette to two, so $\sum m=2V$, $\sum p=2n_\parallel$, $\sum a=4D$ and $\sum b=4B$. Three parallel dimers alone give $a=2,b=3$, violating $24b\le30a$. To control this case, keep track of how vertices missing from the internal matching are paired outside. Each has three possible outgoing axes.

For a face choose tangential axes $0,1$ and normal axis $2$. Label a vertex by its incident dimer axis, adding three if the dimer goes outside the cube. Order the corners by $i+2j$ in face coordinates. Let $f$ be the lexicographically least word under all face symmetries, permuting the tangential axis names along with the coordinates. Define $g$ by exchanging symbols 2 and 5 in $f$ and minimizing again. Use the function $w$ defined by the fourteen nonzero integer entries in [the checker](check.py#L52-L67), e.g. $w(0022)=6$, with zero elsewhere. The finite inequality is

$$
 24 b+\sum_{\rm faces}\left(w(f)-w(g)\right)\le30 a. \tag{1}
$$

The code exhausts the internal partial matchings recursively. At the first free vertex it either takes a free neighbour or labels the dimer as outgoing in each of the three axes. These cases exhaust every restriction of a perfect matching. A face contributes to $p$ exactly when its four labels are the same internal tangential axis. The integer check of (1) covers 19,116 decorated cubes and finds 888 with zero slack. It needs no assumption about extendibility to a global matching.

On passing to the adjacent cube, all tangential labels are unchanged and the normal labels interchange 2 and 5. This exchange commutes with the face symmetries. Consequently the two cubes contribute opposite corrections at each shared face, including across periodic seams. Summing (1) gives $24B\le30D$.

Finally, each dimer belongs to at most four counted plaquettes, each of which uses two dimers. Thus $D=0$ forces all four transverse translates of every dimer to be occupied. Iteration fills a whole slab of two adjacent layers. A slab of any other orientation would intersect it. The remaining choice is a perfect matching of the even cycle of layers along the common axis, giving two parities for each of the three orientations.

## A period-four covering

Use [Li’s construction](https://github.com/OpenRSI-Foundation/physics-commons/issues/18031) on $L=4$. In each $xy$ layer, partition the sites into $2\times2$ squares indexed by $i=\lfloor x/2\rfloor$, $j=\lfloor y/2\rfloor$ for $x,y,z\in\{0,1,2,3\}$. Tile the square with two $x$ dimers if $i=1$ and $z\ne 2j$, and with two $y$ dimers otherwise. The squares are disjoint and this covers every site exactly once.

For each dimer axis $u$ and transverse axis $v$, count pairs of occupied $u$ edges separated by a positive unit step along $v$. For a cube, require all four $u$ edges at the corners of a transverse unit square. Count by the base layer $z$ and take all shifts modulo four. For example, at $z=0$ the $x$ edges occur at $y=2,3$, giving one pair along $y$. Both have translates at $z=1$, giving two pairs along $z$ and one $x$ cube.

| Base layer | $(x,y)$ | $(x,z)$ | $(y,x)$ | $(y,z)$ | $x$ cubes | $y$ cubes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 1 | 2 | 5 | 4 | 1 | 2 |
| 1 | 4 | 2 | 2 | 4 | 1 | 2 |
| 2 | 1 | 2 | 5 | 4 | 1 | 2 |
| 3 | 4 | 2 | 2 | 4 | 1 | 2 |
| Total | 10 | 8 | 14 | 16 | 4 | 8 |

There are no $z$ dimers. Thus $n_\parallel=48$, $n_4=12$ and $(D,B)=(16,20)$. For $4\mid L$, reduce each coordinate modulo four in the rule above. Every base vertex of the original torus has $(L/4)^3$ lifts with identical local incidences, so the excess energy is

$$
 H-H_{\rm col}=(L/4)^3(16-20v_4).
$$

This is enough to prove the tie and the loss of columnar minimality. It does not identify the lowest-energy covering for $v_4>4/5$.

## Fixed sizes and prior work

For a fixed $L$, the upper endpoint for columnar minimality is $\tau_L=\min_{B>0}D/B$, since coverings with $B=0$ have nonnegative excess at every coupling. The single tube of [#6980, Theorem 2](https://github.com/wwwbxy123/physics-commons-solutions/blob/16771efdb274ca922252cf4c367f5b6f28ebfffd/pc-90806/PROOF.md#L84-L96) has excess $(L/2)(5-6v_4)$ for every even $L\ge4$, so this minimum is over a nonempty finite set. The face correction improves the earlier sufficient range $v_4<2/3$. Together the bounds give

$$
 \tau_L=4/5\quad(4\mid L),\qquad
 4/5\le\tau_L\le5/6\quad(L\equiv2\pmod4).
$$

The exact value in the second case is undetermined by these arguments.

[D. Charrier and F. Alet, *Phase diagram of an extended classical dimer model*, p. 7 and Fig. 9](https://arxiv.org/pdf/1005.2522#page=7) reported a low-temperature numerical change near $v_4/v_2=-0.8$ ($v_2=-1$ here) and compared columnar states with a class of cube-free coverings at $-10/12$. The period-four witness has twelve parallel cubes per cell. Its energy comparison and the face inequality establish the uniform endpoint at zero temperature.

## Reproduction

Run both commands in this directory with Python 3.11 or later and assertions enabled. Both programs use only the standard library.

```sh
python -B -X utf8 check.py
python -B -X utf8 check_period4.py
```

[Local output](check_output.txt) gives the finite check of (1). [Period-four output](check_period4_output.txt) verifies perfect coverage, the layer counts and the defect ratio for $L=4,8,12$. The lifting argument above covers all multiples of four.
