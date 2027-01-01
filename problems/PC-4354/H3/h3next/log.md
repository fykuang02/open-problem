# PC-4354 H3 research and verification log

Feng-Yuan Kuang · Huazhong University of Science and Technology

This record covers the density, collective-mass and momentum results in **one** study. The dated summaries below are based on progress notes and computation logs. Times are in UTC+08:00. The [original machine-output excerpts](excerpts.jsonl) retain the timestamps of 15 interval matches, their completion message and two auxiliary energy checks. The [new verification run](replay.jsonl) records six commands with executable script hashes and outputs. [Readable output](REPLAY.txt) includes the input digests. These are selected research records. User messages, private paths, session identifiers and unrelated work have been omitted. No full conversation transcript is included.

## Research on 30 December 2026

- **03:34.** We started from the coefficient tables of Jiewen Wang, [#7079](https://github.com/OpenRSI-Foundation/physics-commons/issues/7079). Substituting the improved variational energy [#13792](https://github.com/OpenRSI-Foundation/physics-commons/issues/13792) suggested a uniform ceiling below 0.218818897. The earlier [#6760](https://github.com/OpenRSI-Foundation/physics-commons/issues/6760) used a different method. The numerical update alone does not explain what happens at other densities.
- **03:49.** We retained the density coefficient in each certificate, added the high-field constraint from [#5902](https://github.com/OpenRSI-Foundation/physics-commons/issues/5902), and split the field range into rational intervals. The collective calculation keeps the density of each ergodic component as a variable. Its average is 7/8. This allows a quadratic correction in the long-wavelength charge mass.
- **04:02.** We removed the trial at density 1/2. The two remaining collective comparisons used 124 and 183 intervals. The separate [audit](../h3audit/AUDIT.md) used 2,499 and 2,841 rectangles respectively. A cellwise change of phase also gave the individual bound for slowly varying weights.
- **04:20–05:09.** The upstream matrix runs recovered the 19-file and 33-file coefficient tables. Exact auxiliary energy comparisons completed at 04:38:09 and 05:09:29 for densities 3/4 and 1 respectively. The [source and replay notes](SOURCES.md) explain the inputs and their limits. The 7/8 variational energy was taken from the earlier H13 work.
- **Small finite momentum.** A twist turns the selected Fourier mode into a uniform average with bond phases. At a fixed radius the twisted minimizer need not satisfy stationarity for the original Hamiltonian. The [second proof](../h3joint/PROOF.md) retains that error for each of Wang's multipliers. We checked the Clifford identities and direct Fock actions before rebuilding the integer costs. The final comparison uses one source row per field interval covering both endpoints of the radius range.
- **10:08.** The record of completed checks included the density, collective and finite-radius arguments. A disk estimate applies to an individual peak. The sum over a fixed disk is outside that result.

## Verification on 1 January 2027

We compared the claims with the recorded Commons issues and accepted results for H3. The earlier 0.21933 in #7079 uses the energy from [#7031](https://github.com/OpenRSI-Foundation/physics-commons/issues/7031). We use Wang's machinery with the subsequent H13 upper bound. We have kept the analytical and arithmetic dependencies explicit.

Use Python 3.11 or newer. Work from the parent H3 directory. Replace NEW and OLD below by the two byte-preserved H03-pair-order-ceiling directories pinned in [SOURCES.md](SOURCES.md), in that order. The first five commands require the two line tables and the NEW input manifest. The last also requires the 19 NEW certificate files. All six runs use the standard library.

~~~console
python -IB h3next/verify.py NEW/lines.json OLD/lines.json
python -B h3next/trade.py NEW/lines.json OLD/lines.json
python -IB h3audit/recheck.py NEW/lines.json OLD/lines.json h3next
python -IB h3joint/crosscheck.py
python -IB h3joint/verify.py NEW
python -IB h3joint/build.py NEW
~~~

Each command exited successfully with Python 3.14.0. The independent audit and the direct Fock-action test matched the earlier output. The finite-radius check covered eleven field intervals. All 19 reconstructed integer costs agreed with the saved table. This replay uses the upstream inputs as supplied. It does not establish the matrix positivity, the 7/8 trial energy, the lower affine bound or the analytic steps independently. No official checker or Lean verdict is claimed.
