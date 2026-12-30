# Final audit of saved H9 records

**Updated scope.** The [complete replay and rational certificate](../h9close/README.md) found 38 preliminary errors across ten chains, including four used for the main comparisons. It supersedes the incomplete first-disagreement count in this record.

This supplements the [initial review](README.md) after both sets of training and validation finished. The independent summary checks passed. **A first-sweep decision check failed in discarded validation warm-up.** The distinction matters when interpreting the energy differences. No chains were replaced or dropped in this audit.

## Warm-up and precision

The inverse diagnostic is the maximum absolute entry of $F[U,D]M-I$, where $M$ is the updated inverse. A reset explicitly recomputes the inverse. The first discarded sweep in [the validation sampler](../h9vmc/sample.py) ends in a reset without a tolerance test. Subsequent tests occur every 12 sweeps. A recorded small maximum covers only those checkpoints. It cannot certify every acceptance decision.

* **Training.** In unmixed repetition 1, Stripe worker 3 (zero based) with proposal seed 244769470 triggered the $10^{-5}$ guard at sweep 13. Resetting on each of the first sweeps instead triggered it at sweep 2. The [two failures](locate.txt) occurred before training observations. In the [saved replay](trajectory_excerpt.txt), all 2,612 and 296 tested decisions respectively agreed with fresh sorted, transposed log determinants and recomputed log weights. The largest discrepancy in the log decision statistic was 0.06743 to five decimal places.
* **Replacement training path.** [The training code](../h9vmc/relax.py) uses [direct determinants](../h9vmc/warm.py) during the first 13 discarded sweeps of all branches of unmixed repetition 1, keeping seeds and sweep counts. The same replay checked all 13,512 decisions of those sweeps across the five workers for **Stripe**. All agreed. The check did not cover every subsequent sweep or the other branches.
* **Validation.** In a separate [diagnostic of all 240 starts of unmixed repetition 0](risk0.txt), 63 of 80 Stripe starts exceeded the tolerance immediately after sweep one, with a maximum near 7.69. At sweep 13 the largest residual across all states was below $3.81\times10^{-7}$. The [proposal replay](trajectory_excerpt.txt) stopped in this repetition's first group, Early Stripe, at proposal index 24, sites 81 to 97. Its incremental replay gave $-2.60862$ for $2\Delta\log|\psi|-\log u$ while the independently recomputed value was $+0.24829$. The signs imply opposite decisions. The check stopped before confirming the final sweep state and did not print the chain index. The trace cannot determine a mismatch rate or certify the other starts. Both calculations used floating point.

This discrepancy concerns the first discarded sweep, followed by 768 more warm-up sweeps before measurement. It does not directly identify a wrong measured value. Equilibration could erase a change in the initialization, but the records do not bound any remaining bias. In particular, the observed agreement of the two training repetitions and the statistical errors below do not quantify this source of uncertainty. The earlier [archived-start comparison](../vmcaudit/first.txt) concerns a different group of 192 starts.

## Verification of the completed records

| Read-only check | Scope | Result |
|---|---|---|
| [Protocol](audit_protocol.txt) | All 36 training paths, 24 comparisons with the shared early trajectory, 18 deletion vectors | Correct masks, endpoint averages and matched early histories |
| [Main records](audit_records.txt) | 1,248 chains across seven sets, 99,840 thinned second-moment samples, 2,688 signed table entries including overlaps | Largest discrepancy in recomputed summaries below $3.0\times10^{-14}$ |
| [Replication](audit_compact.txt) | 576 additional chain means, local energy variances and 27 contrasts from the initial, replication and pooled tables | Largest discrepancy below $1.15\times10^{-11}$ |
| [Pair removal](audit_compact.txt) | 192 reused validation chains, 12 Release endpoints | Largest discrepancy in summaries below $3.34\times10^{-16}$ |

The first two checks use the methods in the [initial review](README.md). The last two use [compact.py](compact.py). The replication uses the archived CSV means, second moments and half-chain energies. The pooled estimate gives weights $1/7$ and $6/7$ to the two stages. For pair removal the audit recomputes leave-one-chain-out ratios and compares both unmasked estimates with the original means and errors. The recorded largest chain discrepancy with the full Gram estimates is below $9.72\times10^{-17}$. The saved diagnostics report zero of 4,374,216 mask evaluations within the numerical threshold of $10^{-12}$. These are mask evaluations, including initial configurations and repeated masks, not independent draws.

In each of the two archived-start and two unmixed repetitions the Uniform to Release reversals of Stripe minus dBCS and Coex minus dBCS survive all 256 ways of deleting one validation chain at each endpoint. For unmixed starts Coex minus Stripe also reverses under this check. For archived starts its released difference is small relative to the uncertainty. Across the seven main sets the largest monitored split statistic is 1.011849 rounded, and the largest absolute half-chain drift divided by its standard error is 3.35 in unmixed repetition 0, released Coex, charge at index $(4,0)$. These are descriptive checks of fixed records. They give no rigorous guarantee of mixing, numerical accuracy or true ground-state ordering.

## Reproduce the checks

From this folder run the commands below. The first needs the saved training histories and manifests. The second needs the compact CSV, JSON and joint NPZ tables. The third requires the full chain moments and individual square arrays regenerated by the sampler.

~~~text
python -IB protocol.py ablation0 ablation1 pure0 pure1
python -IB compact.py
python -IB records.py frozen+ test0+ test1+ ablation0+ ablation1+ pure0+ pure1+ results/fixed results/matched0 results/matched1 results/factorial0 results/factorial1 results/pure0 results/pure1
~~~

The warm-up evidence above comes from previously saved diagnostics. The [failure locator](locate.py), [residual replay](risk.py) with argument 0, and [proposal replay](trajectory.py) with arguments train and 0 rely on the original data and random stream implementation. The latter includes a check that failed as documented. The [trace](trajectory_excerpt.txt) retains the failure and removes local directory prefixes. No Monte Carlo trajectories were generated during this final check.
