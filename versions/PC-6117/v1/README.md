# Bounded dimer flips through tight cuts

Partial answer to [Physics Commons PC-6117](https://openrsi.foundation/openrsi-physics/commons/p/PC-006117/). The aim is a checkable, uniform length bound for unbounded families of nonbipartite plane graphs. A particularly useful case is a bipartite quotient in which deleting the hub of one part leaves two internally disconnected states. The other parts can let us switch between them at small fixed cost, even if every edge of the graph is allowed.

## Results

1. [Tight-cut reduction](reduction.md). We characterize the components of the flip graph using a quotient matching and a local component at each selected port. Transfers charge just one alternating path per visited part. With connected local spaces this is a weighted cycle test.
2. [Plane criteria](heights.md). Face budgets in (5) suffice even for disconnected local spaces. With connected local spaces and a fixed number of expensive faces, one can test the global obstruction by integer difference constraints and short cycles. The algorithm is polynomial for fixed budget and number of exceptions, given the partition and local connectivity premise.
3. [Large wheels](wheels.md) give exact thresholds six and eight despite arbitrarily expensive local changes. [Trees of fans](fans.md) give distance-dependent thresholds with no nontrivial matching cut.
4. [Diamond graphs](diamonds.md) have exact projected moves, a distance formula and, for a family of maximum degree eight at its minimum budget twelve, exact diameter $dm^2-m$. [The exceptional-face construction](prisms.md) shows how the global obstruction can disappear under **every** proper projection of the exceptional heights, at fixed budget and bounded degree.
5. [Relaxation and winding](spectrum.md). We give the full generator decomposition for diamonds. With unit rate per move the fixed-width family switches from gap of order $m^{-2}$ to gap of order one when an entire ring can flip. The diameter changes from quadratic to linear. The independent proof of the gap lower bound uses bounded row rewrites to transport a change in winding through arbitrary intervening layers.

These conclusions concern specified hypotheses and families. We give no classification of all plane graphs and no general assertion about rapid mixing. The scoped Lean milestone on triangular boxes has already been solved. None of these statements concern that formal predicate. The official gated checker was not run and there is no official verdict on this mathematical extension.

## Prior work and scope

* [Issue 253](https://github.com/OpenRSI-Foundation/physics-commons/issues/253) and its [materials](https://github.com/DTitovAI/physics-commons-research/tree/39abf1cf5334eafbbd052ba3c238d47f806fcdfc/pc-6117) contain triangular boxes and a line-graph analysis including cactus components. [Issue 262](https://github.com/OpenRSI-Foundation/physics-commons/issues/262) and its [materials](https://github.com/ruoguli/physics-commons-solutions/tree/501ba8ab0d847cae5c975a2164faccce8992d640/problems/PC-6117) give the triangular parallelogram theorem. We use neither proof as an input. We address the broad structural question in the statement.
* [Bošković, Definitions 13 and 15, Theorem 18 and Lemma 19](https://arxiv.org/pdf/2607.16101#page=10) treats even decorations with even external selections, including a closely related path observation for two changed holes. Our parts have odd size, each has one selected exit, and crossing edges can share ports. The quotient configurations are perfect matchings. The no-matching-cut examples cannot be separated into several pieces with pairwise vertex-disjoint crossing edges.
* The problem also cites [arXiv:2303.04817](https://arxiv.org/abs/2303.04817) and [arXiv:2304.10930](https://arxiv.org/abs/2304.10930) for local dimer dynamics. For the hereditary four-switch question see [Dyer and Müller](https://arxiv.org/abs/1705.05790). Our sharp wheel bound allows induced subgraphs requiring unbounded budgets.
* Tight cuts, the matching difference path decomposition and face heights are standard tools. The references in H1 include the forbidden-face orientation results. Our additional step with expensive faces concerns which changes of the pinned heights are realized by larger affordable cycles.

## Reproduce the checks

Python 3.10 or later with the standard library suffices. Keep assertions enabled. From this directory run

```text
python -I -B check.py
python -I -B block_check.py
```

Compare [check.py](check.py) against [check_output.txt](check_output.txt) and [block_check.py](block_check.py) against [block_output.txt](block_output.txt). The first enumerates matchings directly, tests single connected differences, checks all-edge coverage, the thresholds, the exceptional projections, the diameter and projected rates on finite cases. The second constructs the row transfer space at three widths and checks seam differences by exact word counts. These are supplementary tests, independent of the official Lean checker. See the [dated log](log.md).
