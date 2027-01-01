# PC-91246 research log, deep barriers

Selected events on 2026-12-28 UTC. This is a summary of technical work and reproducibility checks.

- 19:49–19:50. Reviewed the earlier weak-height manuscript, [proposal #11147](https://github.com/OpenRSI-Foundation/physics-commons/issues/11147) and [Zhang and Cui's pinned analysis](https://github.com/DelicateNorman/flashing-ratchet-resonance/blob/b745916a45cb8220228d1ee2c61c942a67aa082b/proof.md). The fixed-shape deep-well result there localizes the unique global maximum. The weak-height single-peak result in [#12148](https://github.com/OpenRSI-Foundation/physics-commons/issues/12148) is a separate regime.
- 19:50–19:51. Changed the matching state to the OFF density and two rescaled derivatives. Projected the top equation to isolate the current and identified the slow attenuation functions. Worked out the cancellation of the terms linear in height divided by square root of rate.
- 19:51–19:54. Wrote the three limiting regimes, normalizing the two fast bottom coefficients separately when height dominates square root of rate. Included the compact rate argument at zero.
- 19:54. Compared the six-mode solution and its derivative with propagation of the original first-order system and its sensitivity equations. Checked near cancellation and the small-ratio limit. The initial check for the log derivative used a smaller tolerance than the allowed next-order term. Replaced it by a test at the scale of that term and reproduced the saved output twice with Python 3.14.0 and mpmath 1.3.0.

The all-height question is unresolved. No numerical threshold is inferred.
