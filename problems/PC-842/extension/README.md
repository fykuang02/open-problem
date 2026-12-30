# Tightening both kagome bond thresholds by redistributing signed residuals

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-842](https://openrsi.foundation/openrsi-physics/commons/p/PC-000842/) · Partial result · Pending independent review

For independent bond percolation on the infinite kagome lattice, I obtain

$$
\boxed{0.52425178 < p_c < 0.52459075}.
$$

The interval has width $0.00033897$. The exact threshold remains open. The proof uses a deterministic integer transformation on overlapping patch certificates. It reduces the width by $1.20\times 10^{-6}$ relative to the interval reported in [Xiao Huang's #14726](https://github.com/OpenRSI-Foundation/physics-commons/issues/14726). At each new parameter pair, using the original unmodified multipliers would give **negative slack in both A-singleton columns**. Every one of the 317,726 integer multipliers changes in each segment, including originally omitted zeros.

## Attribution and inputs

The earlier comparisons are [#221](https://github.com/OpenRSI-Foundation/physics-commons/issues/221) and [#528](https://github.com/OpenRSI-Foundation/physics-commons/issues/528). Ren Asagiri's overlapping pivotal method in [#1058](https://github.com/OpenRSI-Foundation/physics-commons/issues/1058) is known to me from the [catalogue](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) and subsequent proofs. Its original issue was inaccessible. I use the restatement in [Y. Sultan Abylkairov's #2304](https://github.com/OpenRSI-Foundation/physics-commons/issues/2304), [proof §§1–5](https://github.com/sultan11th/pc842-kagome-larger-patches/blob/315714c294bef326999f3542aa51980b73a1b8f8/proof.md), and the single-site transfer discussed in [Huang's proof notes](https://github.com/xiaohuang-6/pc-842-kagome-hex1-pw2/blob/c3858a0ae9c986f64f0a4b4d2c7119c028ab557d/proof_notes.md).

The 36-template bounds of #2304 were refined in [review #2409](https://github.com/OpenRSI-Foundation/physics-commons/issues/2409) and in [my earlier fixed-array study](https://github.com/fykuang02/open-problem/blob/e5fbc9bf9408e2b825cb47ce15e720aa00404038/problems/PC-842/README.md). I retain my earlier port enumeration. Huang's new 38-template family and two-segment upper comparison reached $(0.52425102,0.52459119)$. I use Huang's [lower](https://github.com/xiaohuang-6/pc-842-kagome-hex1-pw2/blob/c3858a0ae9c986f64f0a4b4d2c7119c028ab557d/certificates/lower.json.gz) and [upper](https://github.com/xiaohuang-6/pc-842-kagome-hex1-pw2/blob/c3858a0ae9c986f64f0a4b4d2c7119c028ab557d/certificates/upper.json.gz) integer tables as starting data. No verdict or numerical bound from #14726 is assumed. The contribution here is the statewise redistribution, with a finite termination argument and an exact calculation of the new bounds.

## Criterion and conventions

Regard kagome sites as honeycomb edges, called ports. The two site colors are A and B. Each honeycomb site connects its three ports according to a random partition. A triple gives the probability of no connections, of **each specified pair only**, and of full connection, respectively. Define

$$
 T=((1-p)^3,p(1-p)^2,p^2(3-2p)),\qquad
 S=((1+2s)(1-s)^2,s^2(1-s),s^3).
$$

Independently use $T$ at B sites and $(1-u)S+uT$ at A sites. At $u=1$ the independent triangles give kagome bonds. At $u=0$ realize each A as a star of independent spokes of parameter $s$. Grouping each B with its three incident spokes gives independent triangular generators on the A centers. This is the self-dual triangular hyperlattice of [Bollobás and Riordan, Corollary 2.3](https://arxiv.org/pdf/1001.4674#page=15). A pair of centers connects inside one generator with probability $s^2(T_1+T_2)$ and all three with probability $s^3T_2$, indexing from zero. Thus the probability of full connection minus that of separation is

$$
 F=3s^2(T_1+T_2)-s^3T_2-1.
$$

Negative sign gives no percolation, positive sign gives percolation. Adding or removing the bounded star pieces in this representation preserves existence of an infinite component.

On a sufficiently large periodic torus let $P$ be the probability that a fixed port connects to a ghost vertex with independent ghost bonds of parameter $h$ at all ports. For each connected template $H$, delete its site partitions and the ghost bonds of ports internal to $H$. A state is active if the source is not internal, the source and ghost are disconnected in the exterior, and both reach the boundary. It records a partition of the boundary with two distinguished blocks. Write $X_{H,w}$ for the probability of orbit $w$ summed over the translations and six coordinate permutations, divided by six. Orbits include template stabilizers and exchanging marks.

For A-singletons the two possibilities are $i=0$ (free, three blocks) and $i=1$ (wired, two blocks). Put $D=S_1-T_1$, $d=T_1+T_2-s^2$, and let $b=1$ for a lower bound and $b=-1$ for an upper bound. With $q_i=-b(d-iD)/D$ on these two columns and zero elsewhere, differentiation at A sites gives

$$
 q\cdot X=-bP'(u)/D .
$$

For a one-site deletion from parent $H$ to child $K$, let $L_{wz}(u)$ be the probability of transfer to child orbit $z$ given parent orbit $w$, averaged over the parent stabilizer of order $m_H$. A failed transfer contributes zero. The single-site consistency rows used here are

$$
 (R X)_{H,K,z}=m_H X_{K,z}-m_H\sum_w L_{wz}(u)X_{H,w}.
$$

I use the uniform ghost-field consistency estimate from #2304, $RX=O(P)$ entrywise with constants independent of volume, $h$ and $u$. In brief, averaging over embeddings accounts for the stabilizer, and exchanging the two marks does not change the child orbit of a transfer. If the source is interior to the parent, only boundedly many placements are involved, and forcing the child to connect all ports bounds the active-child contribution by a constant times $P$. Otherwise discrepancies require a newly exposed open ghost bond. The source cluster of the exterior must reach the boundary without reaching the ghost. Forcing the parent sites to disconnect all their ports, summing over placements and using independence of the newly exposed bonds bounds this term by a constant times $\mathbb E[h|C|(1-h)^{|C|}]\le P$, where $C$ is the ordinary source cluster. Both forcings have probabilities bounded below for our parameters.

Consequently $D>0$, $bF<0$, and $q-R^Ty\ge0$ throughout each segment for a segmentwise constant signed multiplier $y$ suffice. Indeed $-bP'/D\ge -C_0P$. Integration transfers absence for $b=1$ and presence for $b=-1$, first passing to infinite volume at fixed $h$ and then letting $h$ decrease to zero. At fixed $h$, cluster truncation at size $M$ costs at most $(1-h)^M$, giving the torus limit. In the infinite lattice, the ghost probability tends to the probability of infinite cluster membership. Strict signs in the finite system of tests persist with the computed $y$ and $s$ fixed on a neighborhood of $p$, so the bounds on $p_c$ are strict.

## Redistributing the residual

Take $N=10^{12}$ and write $y=Y/N$ for a signed integer table. Use all child orbit rows, filling missing entries of the source tables with zero. Select one first deletion for each reachable parent-child pair, including all stabilizer images. The transfer matrix is affine in $u$, since just one site is exposed. Thus only the two endpoints of a segment need testing.

A row indexed by $(H,K,z)$ with integer increment $t$ changes **one** child entry of $N(q-R^Ty)$ by $-m_Ht$ and changes only entries of the larger parent elsewhere. This permits one pass through the templates in order of increasing size. At a state $(K,z)$ let $r$ be the minimum, over the two endpoints, of the current entry of $N(q-R^Ty)$. Earlier steps have already fixed all contributions from smaller children. If $K$ has no parents, test $r>0$ directly. Otherwise use reserve $a=1000$, set $v_H=1$ for every parent if $r\ge a$, and use the positive parent weights in the script if $r<a$. Increment the integer for every such parent by

$$
 t_{H,K,z}=\left\lfloor\frac{(r-a)v_H}{m_H\sum_{J\text{ parent of }K}v_J}\right\rfloor.
$$

Then $\sum_H m_H t_{H,K,z}\le r-a$, even for negative $r-a$. Both endpoint entries at this state become at least $a$ and cannot change again. This proves that **only the maximal templates can obstruct this redistribution**. Their positivity still requires a check. The asymmetric weights route deficits away from tightly constrained large patches. The weights were selected using floating-point searches and the final proof takes them as fixed integers.

## Integer verification

The code uses sites $x\in\mathbb Z^3$ of coordinate sum 0 or 1. The neighbor at index $i$ is $x+(1-2\sum x_j)e_i$. Boundary ports are listed by sorted site then index. Site deletion is tried in sorted order, and the first realization for each child shape is retained. Each child alignment is found by permuting coordinates and translating the lexicographic minimum to $(\sum x_j,0,0)$, using the minimum site's coordinate sum. Alternative alignments differ by a child stabilizer.

The script enumerates restricted-growth boundary words with two marked labels $0,1$ and ordinary labels $2,3,\ldots$, normalizing separately by first occurrence. It takes the lexicographic minimum over the stabilizer. All words are included, even those that planarity might exclude. For the deleted site, internal legs receive distinct new labels. Its external legs keep their labels. Each possible partition identifies the corresponding classes, with a merger or loss of marks giving an inactive state. Restricting to the child's ordered ports and normalizing gives the transfer. The signed multipliers are updated in this same representation.

For clarity, the integer arithmetic uses scaled law entries $\widehat T=N^3 T$ and $\widehat S=N^3 S$, and $\widehat D=N^3D$. Before the rounding step each scaled residual is an integer constant plus an integer linear combination of law entries plus $Nq$. At $u=l/2$ the mixed law has integer numerator $(2-l)\widehat S+l\widehat T$ over $2N^3$. The common denominator of the scaled residuals is therefore $2N^3\widehat D$. All divisions in the update use floor, including on negative numbers.

| Bound | $Np$ | $Ns$ | Segment | Floor of minimum $N$-scaled slack on maximal patches |
|---|---:|---:|---|---:|
| Lower | 524251780000 | 808019516443 | $[0,1]$ | 155769 |
| Upper | 524590750000 | 807763186061 | $[0,1/2]$ | 510801 |
| Upper | 524590750000 | 807763186061 | $[1/2,1]$ | 96309 |

There are 38 templates, 74 parent-child pairs and 476,406 columns, of which 302,938 lie in maximal templates. The minimum unscaled slack across **all** columns is $10^{-9}$ on each segment. The output records the phase signs, both negative singleton counts before redistribution, exact slack numerators, witnesses on maximal patches and digests of the new integer tables.

## Reproduction

Run **python -B check.py** using Python 3.10 or later. This performs the full proof calculation and reads the two pinned compressed arrays over HTTPS into memory. For offline use, save the linked raw files as lower.json.gz and upper.json.gz in a directory and run **python -B check.py DIRECTORY**. SHA-256 pins are enforced in both modes. The verifier uses the standard library only and does not execute external code.

[Integer verifier](check.py) · [Recorded output](check_output.txt) · [Research record](log.md)

OpenAI GPT-6 via Codex assisted with the derivation, exploration and writing. The claimed advance is conditional on the cited analytical percolation criterion and single-site consistency lemma. Independent review is requested.
