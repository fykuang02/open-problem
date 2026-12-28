# PC-12072 research log

2026-12-28 UTC. Selected technical record.

- 14:38–14:41. Reviewed the problem and [Qian's signed-sum proof](https://github.com/QingyunQian/OpenProblemHunter/blob/a1f0dfe6d30f4a0cfefaae138a366661b5c0e842/problems/PC-012072-result/proof.md). Targeted web and arXiv lookup for static patterned drives, frustrated blockade pinning, commuting-term prethermalization and staggered PXP symmetries. The [analysis](README.md) links the papers consulted. No exhaustive priority claim.
- 14:44. Rechecked accepted assessments and [Chen's analysis](https://github.com/Schuture/physics-commons-solutions/blob/16db5aff2c629ccf59e7372030902891c42e020b/swarm/PC-012072/solution.md), distinguishing its uniform deformation and finite-size data from the site-dependent construction.
- 14:48–14:50. Derived the connected-center distance bound, the two lattice label assignments and the second-order phase terms. Tested overlapping stars and an extra synthetic duplicate footprint using rational matrices. An initial assertion inferred nonzero off-diagonal transitions from degeneracy. Complementary virtual signs cancel in that example. Replaced that assertion with separate checks of the degeneracy and the zero entries.
- 14:50:17. Completed `python -B -I -X utf8 check.py` and saved the output. The cubic normal form, sign coefficients and finite distance checks passed.
- 14:50–14:52. Documented the local dressed coherence estimate, the full-sublattice phase recurrence count, the selective product preparation and the second-order distinction. Separated full consecutive cycles from a positive fraction of returns and recorded the frequency-precision cost.
- 14:54:37. Extended the test to invert the map on a clean coherence and check the dressed commutator through third order in all four motifs. All residuals through cubic order vanished.
- 14:54:44. Replayed the isolated check. LF-normalized stdout agreed byte for byte with the saved output. Verified the local links and the prior issue references.
