# Every finite support size for jointly ergodic spin-flip-pair metastates with Gaussian bonds

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-3541](https://openrsi.foundation/openrsi-physics/commons/p/PC-003541/). Related threads include [#3607](https://github.com/OpenRSI-Foundation/physics-commons/issues/3607) · [#3978](https://github.com/OpenRSI-Foundation/physics-commons/issues/3978).

## Statement

For each $m\ge2$ and $d\ge3$, a connected finite-range Ising graph on $\mathbb Z^d$ with independent Gaussian bonds of variance one admits, at every fixed $\beta\ge1$, a covariant metastate with exactly $m$ atoms. Each atom is a symmetric mixture of a single pair, and the joint law of couplings and one Gibbs draw is translation ergodic. The same means work throughout this temperature range. Full-measure sets of existence are asserted at each fixed temperature.

I build on [#3978, §§1–4](https://github.com/bochencs/pc3541-two-atom-metastate-independent-ising-bonds/blob/2d493534617650ab71661bf9deeaf8c2f0d8f5db/PROOF.md), which gives two atoms with strong interactions bounded away from zero of prescribed sign and also addresses free-box realization. Compare [#3607](https://github.com/QingyunQian/OpenProblemHunter/blob/53a336e671e5d86f648ef58f0721b83c670d34fe/problems/PC-003541-ising-pair-metastate/README.md), [White and Fisher](https://arxiv.org/abs/cond-mat/0412335), [Read, §IV C](https://arxiv.org/abs/2406.13071), and [Newman, Read and Stein, §IV](https://arxiv.org/abs/2204.10345). The difference here is control of arbitrarily adverse Gaussian strong bonds together with control of the period **modulo reversal**. I only claim the covariant definition. In particular selecting an orbit does not identify a free-box limit.

## Model

Take $r=m$ for $m\ge3$ and $r=4$ for $m=2$. Write a site as $(rz_1+a,z_2,\ldots,z_d)$ with $0\le a<r$. Use independent $N(K,1)$ interactions on the strong displacements $re_1,e_2,\ldots,e_d$, and independent $N(0,1)$ interactions on $e_1$. Use the positive exponent convention $\beta J_e s_i s_j$. Thus each residue class is a strong cubic lattice in $z$ coordinates. The weak edges connect successive layers and change $z$ by at most one. The graph has frustrated cycles with positive probability and hence positive spatial density. The distribution is mixing. Almost surely absolute bond strengths are distinct, so the only signed permutation symmetry is global reversal.

Impose constant boundary signs $\tau_a$ per layer outside coarse boxes of side $2n+1$. I show that for sufficiently large $K=K(r,d)$ the limits $\mu_J^\tau$ exist, are pure and are all distinct. Rectangular changes of the faces by fixed bounded amounts have the same limits. This last point allows translations by a single physical site.

## Boundary cost estimate

Here are the details of adapting the random-surface and exchange argument of #3978. For one or two samples (possibly in different boxes), take finite sets $U_{i,a}$ of coarse vertices labeled by sample and layer. Cost at most $Q$ means at most $Q$ full strong boundary edges in total, their projections visited at an endpoint by a walk of length at most $C_0Q$ from a specified root. In each sample let $X_i(U)$ be the change in log partition sum on reversing weak couplings across the cut defined by the union of its sets, **divided by $\beta$**. Conditional on all strong bonds,
$$
 \Pr\{|X_i(U)-X_i(V)|>t\}\le
            2\exp[-c t^2/\textstyle\sum_a |U_{i,a}\triangle V_{i,a}|].
$$
When the denominator vanishes the difference is zero. Condition further on every weak bond except those with differing reversal bits. Simultaneously negating the remaining Gaussians exchanges the two sums. There are at most twice the displayed number of variables, with derivatives of magnitude at most two, so Gaussian concentration applies.

Consequently there are at most $\exp(CQ)$ cut lists and for $A$ sufficiently large,
$$
 \Pr\{\sup_{\mathrm{cost}\le Q}|X_i|> CAQ\}
       \le C\exp[-c A^2 Q^{(d-2)/(d-1)}] .
 \tag{1}
$$
For clarity, replace each set by strict-majority dyadic cubes of side $h$. The volume error is at most $ChQ$ and there are at most $CQ/h^{d-1}$ coarse boundary edges. Indeed summing differences of membership over pairs in a cube and joining by coordinate paths bounds the minority size by $Ch$ times the internal cut. The same argument for two adjacent cubes with opposite majorities gives the edge bound. List these coarse edges in order of a fine cut witness in their two cubes along the visiting walk. For $j$ edges the successive coarse displacements have total length $O(Q/h+j)$, so their coordinates, labels and directions have at most $C^j\binom{C'(Q+j)}{dj}$ encodings, enlarging the integer constant as needed. A finite set is determined by its boundary. Thus log counts are at most $C Q h^{1-d}\log(2h)$, with the $2r$ labels absorbed in $C$. At $h>C Q^{1/(d-1)}$ all sets vanish. Telescope consecutive approximations with thresholds
$$
 A Q\left(h^{-(d-2)/2}\sqrt{\log(2h)}+\sqrt{h/Q^{1/(d-1)}}\right).
$$
Their sum is $O(AQ)$ and the squared thresholds divided by $ChQ$ absorb the log counts and leave $cA^2 Q^{(d-2)/(d-1)}$ in the exponent. A union bound over dyadic levels proves (1).

The added disorder estimate is elementary but necessary. For a fixed list with total boundary $q$, sum the strong couplings of those boundaries with repetitions across the samples. This Gaussian has mean $Kq$ and variance at most $2q$, even when the boxes overlap. Therefore the probability of a sum below $Kq/2$ is at most $\exp(-K^2q/16)$. A union bound using the unit-scale count handles **all** lists of cost at most $2Q$ with $q\ge Q$. We need no pointwise sign control on an infinite graph.

## From cuts to pure states

Inside a layer extend spins by the prescribed exterior. Group disagreeing strong edges by common plaquette adjacency. Each component has even parity around every plaquette, and hence is the boundary of a unique finite set (integrate mod two along paths from infinity, using plaquette generation of cycles). Its flip set stays inside the box because the exterior is connected, and both component and flip set have diameter at most $Cl$ for $l$ edges by a traversal and the enclosing rectangle. The spin relative to the reference is the parity of covering flip sets.

A chain of distinct components from either sample has consecutive projected flip sets at distance at most one, starting with one containing the root in projection. Its total edge count $q$ pays for a visiting walk of length $C_0q$ by traversing the component trees and joining along the close projections. Within each label sum the selected sets modulo two. Their cut edges are disjoint in that label. For any fixed resulting cut list the event that its edges are all defective has conditional probability at most
$$
       \exp\{\beta(-2\sum_{\rm cuts} J_e+\sum_i X_i)\}.
$$
Indeed flipping those sets is injective and, with the prescribed weak reversals in the target partition sums, preserves all weak contributions. For $Q\le q<2Q$ the good strong event and (1) with $A$ a sufficiently small fixed multiple of $K$ bound this by $\exp(-\beta KQ/2)$ outside an exceptional disorder set of probability at most $C\exp[-cK^2 Q^{(d-2)/(d-1)}]$. Summing over cut lists and dyadic ranges, the averaged probability of a chain of size at least $M\ge1$ is at most
$$
             C e^{-cKM}+C e^{-cK^2 M^{(d-2)/(d-1)}} .
$$
In particular the probability of a wrong spin is small. In two samples with the same label a path of disagreements from a fixed window to coarse distance $R$ gives such a chain of size at least $cR$ by choosing a covering flip component at each site and erasing repetitions.

Compare independent samples in consecutive boxes. Exchange spins on all connected disagreement components meeting the window and contained in the common interior. The exchange preserves weight, since neighbors across their boundaries agree. The resulting window laws differ in total variation by at most the conditional probability of a disagreement path to the edge of the common interior. Its expectation is summable by the chain estimate. Hence the window laws are almost surely Cauchy, with identical limits for fixed shifts of the faces by the same comparison. Limits obey the Gibbs equations. In two copies of the limit, the same exchange in a large finite region bounds covariance of a bounded window function and any bounded exterior function by twice the path probability for functions bounded by one. This probability tends to zero almost surely by summability, proving tail triviality and purity.

The averaged spin in its reference direction is positive at each site for large $K$. Thus any two different labels give different laws with positive probability. Equality for two given labels is invariant under translations by $re_1,e_2,\ldots,e_d$, ergodic on the disorder, so all selected laws are distinct almost surely. Translation by $e_1$ cycles the labels by the bounded-face comparison.

## Exact support and covariance

Pair opposite labels into $\Gamma_\tau=(\mu^\tau+\mu^{-\tau})/2$. For $m\ge3$ use the cyclic orbit of the word with just one minus. No translate is its negative. For $m=2$ take the word $++--$ of length four, with shift by two equal to reversal of all signs. In either case there are exactly $m$ different pairs. Give each mass $1/m$. Each pair transforms by the normalized Gibbs tilt for every finite coupling change since the two members have identical normalizers under an even tilt. This follows directly from the fixed-boundary finite-volume identities and continuity of bounded tilting, with inverse tilt proving invariance of the full-measure limit domain under arbitrary finite changes. Distinctness and purity are preserved as well.

Any joint translation-invariant event has a constant indicator almost surely for each fixed pair by subgroup ergodicity, and those constants agree by cycling. This proves joint ergodicity. The construction uses preferred signs in the strong bond distributions. The identically distributed centered nearest-neighbor case remains open here.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
