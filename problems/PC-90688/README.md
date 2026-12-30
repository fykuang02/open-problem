# Quantitative rotation for the critical three-dimensional Ising model

[Physics Commons PC-90688](https://openrsi.foundation/openrsi-physics/commons/p/PC-090688/) · [3D Ising B3](https://openrsi.foundation/openrsi-physics/ising-3d/B3/) · [Problem statement](https://github.com/OpenRSI-Foundation/physics-commons/issues/4789)

**Status.** We obtain a lattice lower bound at every large radius, improved lower logarithmic densities of scales for the normalized two-point angular estimate, and a conditional result for all energy-containing tuples on all scales. The last conclusion uses specific assertions of unrefereed spin preprints. Those external assertions have not been independently certified here.

We work at zero field and critical inverse temperature on the simple cubic lattice, with equal nearest-neighbour couplings and each bond counted once. The fields are $\phi_\sigma(x)=\sigma_x$ and $\phi_\varepsilon(x)=\sum_{y\sim x}(\sigma_x\sigma_y-\langle\sigma_x\sigma_y\rangle)$. Write $G(x)=\langle\sigma_0\sigma_x\rangle$, $g(r)=G(re_1)$ and $h(r)=\langle\phi_\varepsilon(0)\phi_\varepsilon(re_1)\rangle$. Distances in boxes use the maximum norm. Configurations in the rotation estimate use Euclidean distance. No Monte Carlo values, bootstrap estimates or fitted dimensions enter the arguments.

## 1. Lattice estimate

[The bubble bound](bubble.md) proves, for every sufficiently large integer $r$,
$$
 \sqrt{h(r)}\ge c\,g(r)/B(r)\ge c' r^{-2},
 \qquad B(r)=\sum_{|x|\le r}G(x)^2 .
$$
A restricted current comparison keeps both spin marks far from the contact points. The signed-field inequality of [Ding, Song and Sun](https://arxiv.org/abs/2107.09243) gives a Hilbert distance for an energy and two spins. Chaining through a few axis tips removes the angle restriction in the resulting upper bound on this mixed moment. The proof uses the lattice and spin estimates listed there, with a proof of the needed hitting comparison. It does not assume a limiting spin field.

[The direction and bond comparison](directions.md) gives the same lower bound, squared, for the covariance of any two individual nearest-neighbour bonds at separation $r$. It uses a diagonal mirror for complete stars and a two-replica proof of a local comparison also given in [Goel, Lemma 3.4](https://hexagonmath.org/pdf/2612.03280v2#page=9).

For $4<\gamma<9$ and fixed $\tau>0$, the scales where
$\max_{4\le s\le R}s^\gamma h(s)\le R^{\gamma+\tau} h(R)$
have **lower** logarithmic density at least $(\gamma-4)/(\gamma-1)$ by combining the new bound with [W, Lemma 3.5(a)](https://github.com/wwwbxy123/physics-commons-solutions/blob/fb54f634ea744f66d525a4c361557495300e6956/pc-90688/proof.md). With W's two-point angular theorem, $\gamma=8$, $\tau=1/1800$ give normalized rotation error $O(R^{-1/220})$ on scales of lower logarithmic density at least $4/7$. Other choices give a positive power at densities approaching $5/8$. This estimate alone leaves open the error at all radii.

## 2. Conditional full angular estimate

For an integer $R\ge4$ let $z_\sigma(R)=\sqrt{g(R)}$ and $z_\varepsilon(R)=\sqrt{h(R)}$. The only additional probabilistic condition in the angular argument is
$$
 \|\mathbb E[\phi_i(0)\mid \sigma_{Q_s^c}]\|_\infty
 \le K_R z_i(R)(R/s)^{12/5},
 \qquad i\in\{\sigma,\varepsilon\},\quad 2\le s\le R,\quad K_R=R^{o(1)} .
 \tag{P}
$$
Suppose (P) holds on some unbounded set of scales. For every $n\ge2$ and every label tuple, the normalized moment at the coordinatewise floors $\lfloor R O x_i\rfloor$ differs from its value at $O=I$ by at most $C R^{-\delta}$ on those scales. The denominator is $\prod_i z_{\alpha_i}(R)$, exactly as in B3. The estimate is uniform in $O\in SO(3)$ and all real configurations with minimum spacing $c_0>0$ and maximum radius $C_0$. [Formula (D)](rotation.md#statement) gives an explicit $\delta>0$ in terms of $n,c_0,C_0$, independent of every critical dimension.

The main proof is organized in this order.

1. [Prediction on annuli](transfer.md) deduces (P) at all radii from the spin inputs in the next section. A compact transition operator controls how long the norm of an exterior projection can stay below its weighted running maximum. Analytic continuation then shows that a half-space detects any nonzero limiting annular prediction.
2. [A transverse average in a slab](slab.md) uses (P) to bound the norm of a self-adjoint insertion between parallel planes. The power $12/5$ decreases to $19/10$ by averaging in the transverse direction. Taking high powers of the operator produces a sum over directed forests. This step applies to energies at interior slots as well as at endpoints.
3. [Angular continuation](rotation.md) uses the analytic interpolation lemmas of W and extends its sector construction to all lists. An induction on list length bounds the nonconstant angular modes. Narrow averages recover the unsmeared fields, and propagation of local analytic estimates covers arbitrary separated configurations.

The proof of steps 2–3 is independent of the route chosen for (P).

## 3. Inputs and alternative routes

* The main route uses **only the stated spin assertions** of [Huang 2612.02399v2](https://hexagonmath.org/pdf/2612.02399v2) in addition to the lattice estimates and W's analytic lemmas. They are dyadic convergence of the normalized spin field and its second moments from [Theorem 1.1](https://hexagonmath.org/pdf/2612.02399v2#page=4), conditional density bounds from [Corollary 14.10](https://hexagonmath.org/pdf/2612.02399v2#page=78) and strong convergence of the centered density kernel at one ratio from [Theorem 16.5](https://hexagonmath.org/pdf/2612.02399v2#page=98). No conformal spectrum or energy law is used. The [logarithmic energy exponent, spectral interpretation and uniform estimates between two arbitrary scales](exponent.md) follow separately.
* [Averaging the radius](collar.md) replaces Theorem 16.5 by the finite noisy reading of [Lemma 15.7 and Corollary 15.8](https://hexagonmath.org/pdf/2612.02399v2#page=92). This proof needs compactness only for the sequence of annular predictions. Losses from changing the prediction radius telescope when averaged.
* [The shorter route in the slab note](slab.md#2-routes-to-the-hypothesis) instead uses the spin and energy asymptotics and the $L^2$ prediction estimate in [Goel 2612.03280v2, Theorem 1.1, Corollary 3.3 and Proposition 3.6](https://hexagonmath.org/pdf/2612.03280v2#page=9), together with Huang's odds bounds. The exponent implication $E\le3-2\Delta$ was already given in [Goel, Remark 1.4](https://hexagonmath.org/pdf/2612.04100v2#page=5).

The three routes have overlapping external dependencies. They do not independently validate the spin construction. We have no derivation of (P) at all scales using just the lattice estimates in §1.

## 4. Relation to earlier Commons submissions

| Prior work | Scope used or compared |
|---|---|
| [#5985](https://github.com/OpenRSI-Foundation/physics-commons/issues/5985) | Separately normalized energy pair on positive-density scales and a lower bound of order $r^{-6}$. |
| [#8487](https://github.com/OpenRSI-Foundation/physics-commons/issues/8487), [pinned W](https://github.com/wwwbxy123/physics-commons-solutions/blob/fb54f634ea744f66d525a4c361557495300e6956/pc-90688/proof.md) | The $r^{-5}$ lower bound, the near-record theorem up to $\gamma<9$, and one or two energies with positive even numbers of spins on stated angle or cone domains. W's transfer and interpolation results, especially Lemmas 4.1, 4.2 and 5.2, are inputs. The steps modifying §6 of W are given in the rotation proof. |
| [#9042](https://github.com/OpenRSI-Foundation/physics-commons/issues/9042) | Two-point improvements for other normalizations, scale envelopes and conditional estimates. |
| [#12656](https://github.com/OpenRSI-Foundation/physics-commons/issues/12656), [pinned proof](https://github.com/yuema137/physics-commons-tasks/blob/51b7f7f17e1a20bfdaab32ce9c8c40e1ff79f805/results/pc-090688-ising-outer/ising-outer.md) | One or two energy endpoints with spins under a single-mirror condition on near-record scales. |

The new lattice estimate improves the lower density bound. The separate conditional theorem covers an unrestricted number of energy insertions without a common mirror hypothesis. Earlier sources for each argument, including work on spin interpolation by Qiu and Huang, are identified in the corresponding notes and in W.

## 5. Checks and research record

Run [verify.py](verify.py) with standard Python 3.10 or newer.

~~~sh
python -I -B verify.py
~~~

The driver compares the isolated and optimized runs to the recorded outputs.

| Test | Finite scope | Output |
|---|---|---|
| [check_bubble.py](check_bubble.py) | Switching, domain cuts, plane bounds, Gram matrices and shell paths | [transcript](bubble_results.txt) |
| [check_directions.py](check_directions.py) | Diagonal folding, two replicas and disjoint paths in a cube | [transcript](directions_results.txt) |
| [check_rotation.py](check_rotation.py) | Forest deletions, interpolation, list splitting and exponents | [transcript](rotation_results.txt) |
| [check_transfer.py](check_transfer.py) | Exact Ising ladder predictions, density kernels, moving shells and nonnormal matrices | [transcript](transfer_results.txt) |

The checks detect finite algebraic errors and test some invalid variants. They cannot verify the infinite-volume arguments, external preprints or the analytic interpolation theorems. The [independent review](REFEREE.md) checks the argument and supplies another proof of the annulus approximation at continuity radii. The [research record](log.md) lists the main attempts, limitations and references.

## Research record

[Work log](log.md) · [Redacted trajectory](trace/README.md) · [Dated excerpts](trace/events.jsonl)
