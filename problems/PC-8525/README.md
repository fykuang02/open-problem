# Uniform conditional overlap on compact families of crossings

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-8525](https://openrsi.foundation/openrsi-physics/commons/p/PC-008525/). Related threads include [#10471](https://github.com/OpenRSI-Foundation/physics-commons/issues/10471) · [#14196](https://github.com/OpenRSI-Foundation/physics-commons/issues/14196) · [#16964](https://github.com/OpenRSI-Foundation/physics-commons/issues/16964).

## What is assumed

For a compact family $\mathcal C$ of crossing traces in the unit square, use the closed $m\times m$ grid. Traces are nonempty compact sets with the Hausdorff metric. Write $k_m(K,L)$ for the number of cells met by both traces. For a finite measure $\nu$ put

$$
 H_m(K,\nu)=\int k_m(K,L)\,d\nu(L),\qquad
 Q_m(\nu)=\int H_m(K,\nu)\,d\nu(K).
$$

Let $W_m$ be the infimum of $Q_m$ over probability laws on $\mathcal C$. Assume for one probability $\mu$ on the family that

$$
 W_m=m^{\beta+o(1)},\qquad Q_m(\mu)=m^{\beta+o(1)}. \tag{1}
$$

This is the input from Yan Ru Pei's [#14196 paper](https://doi.org/10.5281/zenodo.25768608), Theorem 1, applied conditionally on its Section 2 resistance hypotheses from [Đanković, Markering, Miller and Yuan](https://arxiv.org/abs/2604.14122). For that application one first takes a subsequential limit in law of the family of open left-right crossings of the critical triangular site model, conditioned on existence of a crossing in a rhombus and expressed in unit-square coordinates. The conclusions below are deterministic in a realized family satisfying (1). They do not require identifying different subsequential limits. Damböck's #10471, assessed in #16964, studies bounds on the resistance exponent using lattice flows.

## Uniform rows after conditioning

**Theorem.** For any $0<\eta<1$ there exists a compact $F\subset\mathcal C$ of $\mu$-mass at least $1-\eta$ such that for $\nu=\mu(\cdot\mid F)$,

$$
 \sup_{K\in F} H_m(K,\nu)\le m^{\beta+o(1)}\quad (m\text{ integer}),\qquad
 \inf_{K\in F} H_m(K,\nu)\ge m^{\beta-o(1)}\quad(m=2^j).
$$

Pei proves an almost-everywhere limit for all integers under $\mu$. Uniformizing that statement on a large set while leaving $\mu$ unchanged would not bound rows **after conditioning**. Low rows may appear afresh when other traces are removed. The main step here controls all rounds of such deletions together.

**Proof.** For dyadic $d=2^j$, let $h_B$ be the $\mu$-probability of hitting a $d$-cell $B$, and put

$$
 U_d(K)=16\sum_{B\text{ hit by }K}\ \sum_{B':\,\|\mathrm{ind}(B)-\mathrm{ind}(B')\|_\infty\le2} h_{B'} .
$$

As in the upper grid comparison in Section 7 of Pei, $H_m(K,\mu)\le U_d(K)$ for $d\le m\le2d$. Assign each hit $m$-cell to a $d$-cell containing a witnessing hit. Any second trace meeting the former cell meets a listed neighbor. At most sixteen cells are assigned to one coarse cell including boundary ties. The inequality $2xy\le x^2+y^2$ and at most 25 neighbors give $\int U_d\,d\mu\le400Q_d(\mu)$.

For $j\ge J$ exclude $U_d(K)>j^2Q_d(\mu)$. The total mass lost is at most $400\sum_{j\ge J}j^{-2}$. Take an initial compact subset $F_0$ of the remainder at additional loss below $\eta/3$, using regularity of the probability. Choose $J$ so large that $(400+2)\sum_{j\ge J}j^{-2}<2\eta/3$. Recursively set

$$
 F_{i+1}=\{K\in F_i:\ H_d(K,\mu|_{F_i})\ge W_d/j^2
             \text{ for every }d=2^j,\ j\ge J\}.
$$

Here $\mu|_{F_i}$ is **unnormalized**. Hitting a closed cell is a closed condition, so each row as a function of $K$ is a nonnegative finite combination of upper semicontinuous indicators. Thus each $F_i$ is compact.

Assign each trace removed at round $i$ to the least failing $j$. Call that Borel set $E_{i,j}$, and $E_j=\bigcup_i E_{i,j}$. For fixed $j$ write $q_j=\mu(E_j)$. Nonnegativity and symmetry bound the energy of all removed traces at this scale by charging each pair to the earlier removal, counting ties at most twice. With $d=2^j$,

$$
 W_d q_j^2 \le Q_d(\mu|_{E_j})
 \le 2\sum_i\int_{E_{i,j}} H_d(K,\mu|_{F_i})\,d\mu(K)
 \le 2 q_j W_d/j^2 .
$$

In particular $q_j\le2/j^2$ whenever $W_d>0$, as holds for large $d$ by (1). Taking $J$ large enough, $F=\bigcap_i F_i$ has the required mass. Continuity from above for each bounded kernel row gives the same lower threshold on $F$ in the limit. Normalization increases these rows and costs at most $1/(1-\eta)$ in the upper estimate. The factor $j^2$ is subpower, proving the theorem.

## Consequences for multi-trace tests

* Take a fixed finite tree $T$ with at least one edge. Draw independent $K_v\sim\nu$ at its vertices. Allow each edge $e$ its own dyadic resolution $m_e$. Then, as $\min_e m_e\to\infty$,

$$
 \log\mathbb E \prod_{e=uv\in T} k_{m_e}(K_u,K_v)
   =(\beta+o(1))\sum_e\log m_e .
$$

Indeed each integration at a leaf replaces its factor by a row bounded between the two uniform estimates. Iterate, even if the scales diverge at different rates. This gives the same threshold test for $\beta>91/96$ using products of overlaps on any fixed tree. It does not control cyclic products.

* At **all** integer scales, every fixed $q>0$ satisfies

$$
 \int H_m(K,\nu)^q\,d\nu(K)=m^{q\beta+o(1)}.
$$

The upper bound follows from the supremum. For the lower bound, for every probability $\lambda$ the event $E=\{H_m(K,\lambda)<W_m/2\}$ has mass at most $1/2$, since $W_m\lambda(E)^2\le Q_m(\lambda|_E)\le W_m\lambda(E)/2$. This one-scale argument is Pei's. It covers fractional powers too.

* The integral operator with kernel $k_m$ on $L^2(\nu)$ has norm $m^{\beta+o(1)}$ along all integers. Its quadratic form on the constant one is at least $W_m$ and the supremum row bounds the norm by symmetry and the Schur test.

These statements do not prove a strict inequality for $\beta$ or settle the value of the IIC spectral dimension. In particular, no independence between incident overlaps is assumed in the tree formula. The IIC interpretation requires the additional relation $d_s=2D/(D+\beta)$ with $D=91/48$.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
