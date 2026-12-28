# PC-4566 research log

2026-12-28 UTC. Selected technical record.

- 13:34–13:35. Read the current problem card, accepted assessment and the texts of [#3808](https://github.com/OpenRSI-Foundation/physics-commons/issues/3808), [#5978](https://github.com/OpenRSI-Foundation/physics-commons/issues/5978) and [#4136](https://github.com/OpenRSI-Foundation/physics-commons/issues/4136). The challenge distinguishes a change in preparation from a change in bulk rate.
- 13:42–13:44. The direct raw URL for the earlier proof was unavailable through the web tool. Used the public issue texts and derived the spatial rules separately. Checked the restricted dressed-swap calculation and related temporal and loop settings.
- 13:47–13:49. Derived the balanced spatial transfer matrix, the reversal identity for first returns and a weak-refresh asymptotic. Looked up monitored dual-unitary spreading projectors, Majorana pairing and persistent walks. Checked arXiv 2207.00025, 2010.15840, 2404.14374, 2310.03078, 2503.00396 and 2305.18559.
- 13:49–13:50. Initial checks used two data qubits. Replaced the extra qubit by an exterior paired string using shift ergodicity. At 13:50:30, `python -B -I -X utf8 check.py` passed for the final six-dimensional example. Saved exact finite walk and variance comparisons with the local gate checks.
- 13:50–13:52. Wrote the local trajectory argument for arbitrary product inputs, the singular limit and scope. The negative conclusion is limited to the specified homogeneous family.
- 13:53:47. Replayed the isolated Python check and compared normalized stdout byte for byte with the saved file. It matched. At 13:54 added the finite scaled-refresh crossover by conditioning on the Poisson event times.
- 13:55–13:56. Retrieved the [fixed proof of #3808](https://github.com/hmyuuu/OP/blob/52a2117632f6d9bd0276c5066324867805874a74/problems/PC-004566-monitored-dual-unitary-transition/proof.md) through the public GitHub contents API. Checked the first-layer density, the conserved moving labels and the critical square-root formula. The new law instead covers ongoing flag refresh at every interior measurement rate.
