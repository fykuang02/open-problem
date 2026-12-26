# PC-15801 · A two-sided bound on the loss of saturated order in the leading spin-ice Hamiltonian

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015801/) · [Research log](log.md)

**Result.** In the leading ice Hamiltonian with ring matrix element $-K$ and cost $D$ for each disagreement between neighboring tetrahedral patterns, the threshold for the six uniform ice states to minimize the energy obeys

$$
\frac4{27}\le\left(\frac{D}{|K|}\right)_{\rm sat}\le\frac23.
$$

The bounds cover either sign of $K$ on large periodic samples commensurate with the trial pattern. Above the upper bound the six ground states have a volume-independent spectral gap of at least $D-2|K|/3$ in this model. Below the lower bound a trial state beats them by an extensive energy. The result brackets saturation, not the liquid boundary. In particular the strictly gapped regime excludes a deconfined gapless photon in the leading model.

[Ross et al., supplementary discussion of the effective Hamiltonian](https://arxiv.org/pdf/1107.0761#page=27) derived the ferromagnetic interaction and identified the six states. [Benton, Sikora and Shannon](https://arxiv.org/pdf/1204.1325#page=6) report a numerical transition near $J_3/g=0.27$. [Gingras and McClarty](https://arxiv.org/abs/1311.1817) discuss the competing Coulombic ferromagnet. Here we use a local counting inequality and a variational upper bound on the competing energy.

## 1. What limit produces these parameters?

In the usual local spin-$1/2$ convention set $J_{zz}=J>0$ and

$$
J_\pm=\epsilon aJ,\qquad J_{\pm\pm}=\epsilon bJ,\qquad
J_{z\pm}=\epsilon^{3/2}cJ .
$$

The exchange is $-J_\pm(S_i^+S_j^-+\mathrm{h.c.})$, the pair term $J_{\pm\pm}(\gamma_{ij}S_i^+S_j^++\mathrm{h.c.})$ and the mixed term $J_{z\pm}[S_i^z(\zeta_{ij}S_j^++\mathrm{h.c.})+(i\leftrightarrow j)]$. Take $\zeta=-\gamma^*$, with the three opposite-edge pairs of a tetrahedron assigned the three cube roots of unity as $\gamma$.

Represent spins by signs $s=2S^z$ on diamond links, with four direction labels. An ice vertex $v$ has a pattern $\sigma_v$ of two plus and two minus signs in that fixed order. Across a link $\alpha$ both patterns agree on $\alpha$. Write $W$ for the number of links with different patterns, as a diagonal operator. On a sufficiently large torus, at fixed size the first nonscalar coefficient of degenerate perturbation theory, through order $\epsilon^3 J$, is

$$
H_* = D W-K\sum_h F_h,\qquad D=3c^2,\quad K=12a^3 ,
$$

where $F_h$ interchanges the alternating patterns of an elementary hexagon and annihilates other patterns. A vanishing coefficient is allowed. Here and below energies of $H_*$ are measured in units $\epsilon^3 J$. Thus $D/|K|=J J_{z\pm}^2/(4|J_\pm|^3)$ for nonzero $a$.

* The Ising cost at a diamond vertex is $J(\sum S^z)^2/2$ above ice. A single flipped spin costs $J$, an opposite pair sharing a vertex costs $J$, and an equal pair costs $3J$. Distinct ice states differ by closed alternating loops, the shortest of length six. First order vanishes. At second order in the pair operators only undoing the same pair returns to ice. The numbers of equal and opposite bonds per tetrahedron are fixed. One single flip together with pair moves has odd parity and cannot connect ice states.
* For a single flip on $\alpha$, let $p,q$ be the same-sign partners of $\alpha$ at the two ends. Summing the mixed-term amplitudes before squaring gives, up to sign and conjugation, $\zeta_{\alpha p}+\zeta_{\alpha q}$. Indeed the three phases sum to zero and each neighbor carries spin $\pm1/2$. Its modulus squared is four if the patterns coincide and one otherwise. The negative second-order energy therefore costs $3c^2$ per disagreement relative to uniform order.
* Three pair operations changing the ice state must use six distinct spins on an alternating ring. Both perfect pairings around the ring have six orders each, with two denominators of magnitude $J$. Every pair uses $J_\pm$, yielding $-12a^3$. A diagonal return by three bond flips requires a triangle. On its initial two-to-one pattern the two orders with the equal bond in the middle use three opposite exchanges, totaling $-2a^3$. In the four remaining orders one denominator has magnitude $3J$, and the two pair phases occur as a product of one root and the conjugate of a different root, with real part $-1/2$. Reversed orders are conjugates. This adds $2ab^2/3$, again constant per triangle.

These are fixed-volume coefficients. No uniform bound on the higher orders of the microscopic Hamiltonian is inferred.

## 2. A weighted count of flippable hexagons

Write $f$ for the number of alternating hexagons in one ice configuration. Then

$$
6 f\le4 W. \tag{1}
$$

A hexagon uses labels $\alpha,\beta,\gamma,\alpha,\beta,\gamma$ in some order with a fourth label $d$ absent. This follows since the three forward steps must have the same multiset of directions as the three backward steps, with adjacent directions distinct. For each incident vertex of each ring link, charge one when the sign on $d$ at that vertex differs from the ring-link sign. Each of the six vertices contributes exactly one on a flippable ring, since its two ring spins are opposite.

Fix a link $\alpha$ with same-sign partners $p,q$. The other adjacent ring links at the two ends must have signs opposite to the central one and distinct labels $\beta,\gamma$. For every ordered choice there is at most one such hexagon. If $p=q$, the two remaining labels must be used and $d=p$ gives zero charge. If $p\ne q$, write $u$ for the remaining label outside $\alpha,p,q$. The only candidates are

| $(\beta,\gamma)$ | Missing label | Total endpoint charge |
|---|---|---:|
| $(q,p)$ | $u$ | 2 |
| $(q,u)$ | $p$ | 1 |
| $(u,p)$ | $q$ | 1 |

Thus each wall receives at most four, proving (1). For each ring $|F_h|$ is the diagonal flippability indicator. Consequently $H_*\ge(D-2|K|/3)W$. The kernel of $W$ consists of the six constant patterns by connectedness, and none has a flippable ring. All other basis configurations have $W\ge1$. This proves the upper threshold and gap claim.

## 3. A state with an extensive energy advantage

Take all links of one direction $d$ positive. Removing them leaves honeycomb layers with one positive dimer per vertex. On tori supporting the three-coloring of hexagonal faces, select one face color in each layer. Exactly one selected ring touches each vertex, so $R=|V_{\rm diamond}|/6$ rings are disjoint in vertices and cover all vertices. On each ring superpose its two alternating dimer patterns with equal modulus and relative sign $\operatorname{sgn}K$. Every other in-plane link is negative. This is an ice state term by term. Each selected ring gives energy $-|K|$. An unselected six-edge move cannot connect two support states, as these differ on unions of whole selected rings.

In each basis term a pattern is specified by the positive label in addition to $d$. Each selected ring has three positive links with matching patterns and three negative ones with distinct patterns at the ends. The $3R$ other in-plane links join distinct independent rings. Both ends choose the extra positive direction uniformly from the same two labels, hence disagree with probability $1/2$. On the $3R$ interlayer links the two possible-label sets have at least one of three labels in common, giving disagreement probability at most $3/4$. Therefore

$$
\langle W\rangle\le R(3+3/2+9/4)=27R/4,\qquad
\langle H_*\rangle\le R(27D/4-|K|).
$$

This proves the lower threshold. At fixed nonzero $K$ the uniform states have zero energy for all $D$ and the minimum is nondecreasing in $D$. The threshold is therefore well defined in each such box, and the bounds persist for subsequential thresholds and for onset of zero thermodynamic ground energy density whenever the limit exists.

## Limits and reproduction

The intermediate regime may contain a partially ordered phase. The trial state gives no proof of a liquid or of a photon. Determining that region and controlling the expansion at fixed microscopic couplings in the thermodynamic limit remain open. In particular a large $J_{\pm\pm}$ outside this scaling need not be inert.

Run `python -B -I -X utf8 check.py` to reproduce [the local tests](check.py) and [output](check_output.txt). They cover the 72 compatible edge environments, all triangle placements, all short direction words and spectator signs, and the variational cost bound.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
