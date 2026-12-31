# Mixed pure-state characters throughout a low-temperature interval with finite dependence

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-3540](https://openrsi.foundation/openrsi-physics/commons/p/PC-003540/). Related threads include [#2990](https://github.com/OpenRSI-Foundation/physics-commons/issues/2990) · [#3013](https://github.com/OpenRSI-Foundation/physics-commons/issues/3013) · [#3607](https://github.com/OpenRSI-Foundation/physics-commons/issues/3607).

[Denis Titov, #2990](https://github.com/DTitovAI/physics-commons-research/blob/c6ddf4122842da1af093fa086c655fa8c6f3c2c7/pc-3540-two-characters/proof.md) settled the broad existence question, reviewed in #3013. I retain the useful strategy of decimating frustrated links between ordered planes. I give one finitely dependent bond law that works for **every** $\beta\ge1$ and uses no periodic offset. See also the tuned pairs of #3607 and [Newman, Read and Stein, §IV](https://arxiv.org/abs/2204.10345) for the metastate question. I use the covariant definition, without prescribing a particular boundary experiment.

## Local random graph and signs

In $\mathbb Z^3$ label each vertical unit edge by its lower endpoint. Put iid continuous priorities on the labels. Choose a bridge exactly at a strict maximum in the sup ball of radius ten about its label. Chosen labels are separated by more than ten. Every pair of consecutive planes has infinitely many such bridges almost surely by disjoint trials. No other vertical interactions are retained.

At a chosen edge from $u$ to $v=u+e_3$, leave that edge absent. Use two parallel three-edge routes
$$
             u,\ u\pm e_1,\ v\pm e_1,\ v .
$$
Their four interior sites are removed from the planar backbones. Each remaining horizontal edge with both ends in a backbone has an independent positive magnitude uniform on $[10,11]$. Give the two routes couplings in traversal order
$$
                   (a,b,c),\qquad (c,a,-b),
$$
with independent draws $a,b,c$ uniform on $[1,2]$ at each bridge. There are no further edges. Finally multiply each coupling by the endpoint product of iid fair site signs $\xi$. This is a finite-radius factor of iid marks, so the law is finitely dependent and translation ergodic. Each active bond has a symmetric sign. Each bridge is frustrated. The price is local dependence and some missing bonds.

Backbones are square grids with isolated missing sites. Although the two holes of one pair are close, the grid stays connected and one-ended. For example each missing horizontal or vertical passage through a hole can be detoured in its surrounding eight-site ring, which has no other holes. This also applies outside an enlarged finite set. All planes are linked by infinitely many bridges, so deleting finitely many edges from the whole graph leaves a single infinite component with only finitely many sites outside it. Indeed all plane exteriors remain connected to each other and only finitely many planes suffer deletions.

A signed permutation preserving the realized energy must fix every backbone vertex. Each backbone edge has a unique magnitude and at each vertex at least two such edges meet. At a bridge the distinct first magnitudes distinguish the two paths, so its interior vertices are fixed too. Connectivity leaves only global reversal. In particular thermal cancellation does not identify distinct pure phases as symmetry copies.

## Decimation and order

Work in the gauge with the displayed couplings. Summing the two internal spins of a three-edge path at fixed endpoints $s,t$ gives
$$
 4\prod_j\cosh(\beta J_j)\left(1+st\prod_j\tanh(\beta J_j)\right).
$$
The two products of hyperbolic tangents are negatives for all $\beta$. Their factors multiply to a constant independent of $s,t$. Thus the backbone specification is that of independent plane Hamiltonians. Every Gibbs state downstairs lifts uniquely by sampling each decoration independently conditional on its endpoints. This affine bijection follows by conditioning on whole finite bridges and then using the finite-volume equations on a finite set of backbone sites together with every touching bridge interior. In particular it preserves extremality.

Each planar ferromagnet has plus and minus extremal states for every $\beta\ge1$. For details, exhaust with plus boundary outside planar squares, assigning missing sites dummy plus spins for drawing contours. A minus at an active site has a simple surrounding dual circuit of disagreeing edges, using the usual even-degree decomposition and parity of crossings on a ray. Missing edges of the planar grid form disjoint four-cycles in the dual, one around each missing site, with no shared vertices. A surrounding simple circuit of length $k$ cannot consist of such a cycle and has runs of at most three missing edges. Hence at least $k/4$ edges are retained. Flipping all active spins inside a fixed circuit costs the minus-event probability factor at most $\exp(-5\beta k)$ by injection. There are at most $8k3^k$ circuits enclosing the site by starting at a crossing of a fixed ray. Thus the minus probability is less than $1/4$ uniformly. The plus and minus limits exist and are extremal by ferromagnetic monotonicity (maximal or minimal Gibbs states), and the magnetization distinguishes them. This argument uses no assumed uniformity with respect to the bridge locations.

## Selection and finite changes

For a sign sequence $s\in\{\pm1\}^{\mathbb Z}$ take the product of the indicated planar phases, lift, and undo the gauge to obtain $\rho_s$. Each product is pure. Indeed any Gibbs decomposition must preserve the extreme marginals, and conditioning a plane on the other planes gives a Gibbs state on that plane, hence its fixed extreme marginal almost surely. Repeating on finite collections gives independence. Distinct sequences give different states. Write
$$
 \Gamma_1=(\rho_++\rho_-)/2,\qquad
 \Gamma_2=\int \rho_s\,d\lambda(s)
$$
with constant labels in the first expression and fair independent labels in the second. Global reversal pairs $s,-s$. The second extremal law is diffuse even modulo this operation. For any $0<r<1$ take $r\delta_{\Gamma_1}+(1-r)\delta_{\Gamma_2}$.

The base couplings determine the routes by their vertical bonds, and determine the gauge up to a common sign by solving the signed edge equations. Both selections forget this common ambiguity. They are translation covariant. For completeness, extend to all finite edits of good base samples. For a change adding $F$ to the Gibbs exponent use the tilt $\mathcal T_F\rho=\rho(e^F\,\cdot)/\rho(e^F)$ on each selected Gibbs state. It matters that one tilts $\Gamma_2$ as a whole, since reweighting its pure components separately would lose their new weights.

Here is the consistency check. Two good base samples agreeing off a finite set have identical bridge structure there after enlarging the set. Their gauges agree up to a common sign outside a further finite set by the one-ended property. Align them. At either sample the phase with labels $s$ is obtained by exhausting backbone sites with fixed exterior gauged spins of those plane signs, including all interior vertices of every bridge touching the exhausted sites. These exhaustions may be identical outside the defect for the two samples. More explicitly take all backbone sites in a cube, add both paths' interiors for every incident bridge, and include the entire changed region for large cubes. All remaining boundary contacts are fixed backbone spins. The limit follows from the exact summation and monotonicity in each plane. In these boxes the finite change is exactly a normalized tilt. Moreover the **partition-sum ratio is independent of the labels**. In each sample the bridge factors are constant and each remaining plane partition sum is invariant under reversal of its boundary sign. Thus the tilt normalizers agree across labels also in the limit. Both mixtures transform by the required tilt. Any common sign used in alignment has no effect.

One may choose base completions measurably. For successively larger cubes look for a good base agreeing outside, retaining the fixed local rules on the complement. Equivalently use the following countable repair. Read chosen bridges outside from the two vertical route edges at separation two (different pairs are much farther apart). The good base class may allow **all** such separated patterns with infinitely many bridges per plane gap, all allowed magnitudes distinct except the prescribed repeats, and arbitrary site signs. Enumerate finite edits of the pattern and of the finitely many sign equations. Test consistency by finite cycles. For each candidate, unchanged magnitudes fix the repeated values whenever specified, and the finitely many free magnitudes can be supplied from independent continuous draws in the allowed intervals, almost surely avoiding the countable forbidden set. The outside consistency and separation tests are countable. Integrating the resulting kernel over these auxiliary draws gives the same kernel by the consistency just proved. This defines the extension on a translation-invariant full-measure space stable under finite changes. Tilt composition gives simultaneous covariance, and bounded positive local tilts preserve purity and the orbit counts.

The construction gives no independent-bond counterexample and no selection by a fixed periodic protocol.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
