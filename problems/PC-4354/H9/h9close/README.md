# H9 · Audit of the first discarded sweep

**The incremental sampler made 38 incorrect decisions at the replayed preliminary configurations.** All occurred on ten Stripe chains among the 480 validations from [unmixed starts](../h9vmc/PURE.md). Nine occurred on four chains in the main Uniform and Release comparison. The corrected scope supersedes the initial observation of a single discrepancy in [the earlier audit](../h9methodaudit/FINAL.md).

The [reported orderings](../h9vmc/README.md) survive removing those four chains as a diagnostic. The original means and uncertainties retain every observation. We neither replace measurements nor simulate alternative chains. A corrected initialization can lead to different trajectories, and this audit cannot certify equilibration.

## Replay and scope

[decisions.py](decisions.py) uses each original seed to compare two acceptance decisions on the **same** configuration. One uses the incremental inverse and fields. The other uses a fresh determinant of a sorted, transposed minor and a recomputed Jastrow sum. At a disagreement the audit advances with the original decision. It checks the final slots, occupations, fields, inverse, acceptance counts and generator against the sampler, then the next sweep's counts and energy against the saved data. [The sweep table](first_sweeps.csv) contains 72,656 comparisons of eligible moves across 30 endpoints. [The transcript](decisions.txt) identifies all ten chains.

| Run | Early | Uniform | Magnetic | Density | Release |
|---:|---:|---:|---:|---:|---:|
| 0 | 11 on chain 7 | 1 on chain 15 | 12 on chain 5 | 1 on chain 3 | 0 |
| 1 | 2 on chain 9 | 6 on chains 2 and 10 | 3 on chains 0 and 9 | 0 | 2 on chain 0 |

Indices start at zero. These are counts of conflicting decisions along the original path. The two calculations agreed in both other branches. The comparisons on the other 72,618 eligible moves use floating point. Agreement alone cannot rule out a common error.

## Integer verification of the disputed decisions

[events.json](events.json) stores the disputed **preliminary** slots, proposals and uniforms. [certify.py](certify.py) checks the normalized file hash, the source matrix and an ordered hash of all eight relevant binary64 parameter triples $(F,h,W)$. It treats the reconstructed entries and drawn uniforms as exact dyadic rationals. The integer part is conditional on those data. The extraction of a trajectory from a seed remains a replay of floating-point software.

All 38 disputes are single-particle moves. For a column move transpose the minor. Let $A$ be the old minor and $b$ its proposed replacement row, both scaled by $2^{88}$ with exact divisibility checks. The determinant ratio is entry $a$ of $y=bA^{-1}$, by row multilinearity. Form an integer preconditioner $B$ by scaling a floating inverse of the unscaled minor by $2^{112}$ and checking divisibility. Set $T=2^{200}$. For the row-sum norm, the integer residual $E=\|TI-AB\|_\infty<T$ proves invertibility and
$$
 \|A^{-1}\|_\infty\le\frac{\|B\|_\infty}{T-E}.
$$
Indeed $A^{-1}=B(AB)^{-1}$ and the inverse on the right has a convergent geometric series. Start with $p=bB$, $d=T$. With $w=db-pA$, each component of $y-p/d$ has absolute value at most
$$
 \frac{\|w\|_1\|B\|_\infty}{d(T-E)}.
$$
Replacing $(p,d)$ by $(Tp+wB,Td)$ refines the estimate. Only integer and rational arithmetic enters the enclosure after selecting $B$. Taking absolute values gives $l\le |y_a|\le h'$.

Compute $\Delta J$ exactly from the changed on-site entries and all ordered pair terms involving either changed site, including the half factor. For $0\le x\le16$ enclose $e^x$ by the sum through term 80 and that sum plus $(x^{81}/81!)/(1-x/82)$. For negative arguments take reciprocals with endpoints reversed. Since $0<u<1$, the sign of
$$
 |y_a|^2\exp(2\Delta J)-u
$$
decides acceptance even when the ratio exceeds one. [The certificate](certified.csv) encloses this untruncated difference in units of $10^{-12}$. Every enclosure excludes zero. The smallest guaranteed distance is $0.000224329608$. The correct rule accepts **26** that the incremental test rejected and rejects **12** it accepted. For example the first reported proposal from site 81 to 97 has a strictly positive difference between 0.192918546377 and 0.192918546378. Every certified decision agrees with the fresh determinant calculation. See [the verification output](certified.txt).

## Reset and subsequent records

[The initialization proof and audit](init_review.md) verify by modular elimination that all 480 post-sweep configurations have nonzero minors. The reset discards the old inverse and fields. The positions and generator state remain. A free choice of initial distribution on the support is compatible with the ideal equilibrium limit, while a finite burn of 768 more sweeps has no quantitative mixing guarantee here.

[after.py](after.py) follows the original trajectories after this reset. On the ten affected chains the counts, energies and double occupancies for all 2,688 later sweeps, all 19,200 measured spin configurations and the final slots reproduced the records. A narrower decision-level comparison used fresh determinants on these sweeps, counting the preliminary sweep as number 1.

| Coverage | Sweeps | Eligible comparisons | Disagreements |
|---|---:|---:|---:|
| Sweep 2 for every chain | 480 | 77,982 | 0 |
| Sweeps 3–13 for the ten affected chains | 110 | 22,266 | 0 |
| First and final production sweeps for those ten chains | 20 | 4,651 | 0 |

All 104,899 follow-up comparisons are floating-point checks. The largest absolute difference of log acceptance statistics exceeded one during warm-up. Thus a matching decision need not mean accurate log amplitudes. For the two selected production sweeps the maximum was below $3.43\times10^{-5}$. [Affected chains](after_flagged.csv), [remaining chains](after_others.csv) and [transcript](after.txt) give the scope. No assertion is made about the untested decisions between the two production sweeps.

## Effect on the ranking

Omitting the four flagged main-comparison rows only for a diagnostic gives these per-site differences from the remaining saved chain means. S is Stripe, C is Coex and D is dBCS. Each C and D mean still uses 16 chains.

| Run | Arm | S chains | S−D | C−D | C−S |
|---:|---|---:|---:|---:|---:|
| 0 | Uniform | 15 | +0.016726082 | +0.014244049 | −0.002482033 |
| 0 | Release | 16 | −0.010107172 | −0.002963490 | +0.007143682 |
| 1 | Uniform | 14 | +0.017147039 | +0.014170163 | −0.002976876 |
| 1 | Release | 15 | −0.011174126 | −0.003942230 | +0.007231896 |

[Exact subset checks](SENSITIVITY.md) show that keeping **any seven or more** chains at each endpoint preserves all twelve signs. Keeping six can reverse one of them. This concerns deletions among the saved entries. It gives no corresponding guarantee under replacement by new trajectories, and cannot rule out shared bias.

## Reproduction

Use a scratch copy of the sibling directories. The following checks read only the supplied records and use the Python standard library. Compare to [counts.txt](counts.txt) and [sensitivity.txt](sensitivity.txt).

~~~console
python -IBS audit_counts.py
python -IBS sensitivity.py
~~~

For the next commands use the [original environment and external input instructions](../h9vmc/REPLAY.md). The first needs the L1 Stripe model and weights and the two included parameter manifests. The second needs all three L1 starts. Neither requires raw measurement files.

~~~console
python -IB certify.py
python -IB support_after.py
~~~

The complete replay requires the original or identically regenerated pure0 and pure1 raw records. In the scratch copy use the commands below. Compare generated tables with the supplied ones before checking their arithmetic. Different library versions or floating-point kernels can give different paths. The checks deliberately stop on mismatches with the archives.

~~~console
python -IB decisions.py
python -IB after.py flagged others
python -IB certify.py
python -IB support_after.py
python -IBS audit_counts.py
~~~
