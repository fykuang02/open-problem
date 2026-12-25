# Scope and sources

The question is [PC-90126](https://openrsi.foundation/openrsi-physics/commons/p/PC-090126/), proposed by [Zhang and Cui, issue 1707](https://github.com/OpenRSI-Foundation/physics-commons/issues/1707). The requested coefficients keep every edge multiplicity fixed. The general problem is open as far as our search showed.

## Closest prior results

* [Pylyavskyy, Toric dimers and Schur positivity](https://arxiv.org/abs/2612.21013). See [Conjecture 1.3](https://arxiv.org/pdf/2612.21013#page=5) and [Proposition 4.1](https://arxiv.org/pdf/2612.21013#page=20). We use the same two-color cycle argument in a fiber with the third matching fixed. The general Schur-positivity result does not directly settle elementary positivity.
* [Qian, issue 2007](https://github.com/OpenRSI-Foundation/physics-commons/issues/2007), [pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/3f8e718d0950c20c148041a69d29e29119cb1aed/problems/PC-090126-torus-dimer-winding/proof.md). Theorem 1 motivates studying all-one twisted honeycombs, and Section 3 treats the horizontal slice at width three. We use the actual horizontal scope of that computation. A nonhorizontal direction with variable vertical winding requires separate arguments.
* [Zhang and Cui, issue 2087](https://github.com/OpenRSI-Foundation/physics-commons/issues/2087), [pinned proof](https://github.com/DelicateNorman/pc-90126/blob/96dd7589662902af4125241aeffd99d2a529765f/proof.md). The horizontal slice at width six is treated by a finite polynomial certificate. We use their row convention. Our certificates for transverse slices use different sectors, supermultiplicativity and exact integer coefficient extraction.

The two prior submissions are needed for the horizontal part of the combined all-lines corollary at widths three and six. We do not certify their proofs here. Neither the transverse theorem nor the large-step theorem relies on the reduction for arbitrary graphs or on their horizontal certificates.

## Additional checks

The related [cylindrical paper](https://arxiv.org/abs/2611.29860) concerns annular geometry. We checked its scope and screened the abstracts of the proposal's other background references, [annular webs](https://arxiv.org/abs/2609.22708), [dimers and multivalued groups](https://arxiv.org/abs/2612.02364) and [Harnack polynomials](https://arxiv.org/abs/2612.06475). No results from these papers are needed. The auxiliary inputs used without proof are standard elementary facts about curves on a torus, finite Perron theory, entropy and symmetric polynomials. The exact winding estimate, including the lattice correction, is derived directly.

We searched the Commons catalog and GitHub issues including closed submissions by problem identifier and related terms. The relevant earlier solution threads were 2007 and 2087. A separate literature search on toric line positivity and honeycomb slices did not identify the transverse theorems proved here. This is a limited search, especially for recent preprints.
