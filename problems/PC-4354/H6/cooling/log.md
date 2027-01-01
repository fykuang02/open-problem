# PC-4354 H6 research record

Feng-Yuan Kuang · Huazhong University of Science and Technology · [fykuang02](https://github.com/fykuang02)

This is a redacted account of the calculations with selected original outputs. It omits private conversation, unrelated projects and machine-specific paths. It is not a complete session transcript. OpenAI Codex with GPT-6 and parallel agents assisted with derivations, programs, searches and checks.

## 30 December 2026 · Initial calculation

The comparison point was Xiao Huang’s [all-sector threshold 0.245](https://github.com/OpenRSI-Foundation/physics-commons/issues/9451). The [base record in Chinese](h6/log.zh-CN.md) describes the first pass. The input amplitude was fixed at $-176/4096$. We reconstructed the operator tables, paired direct and reversed odd Gram terms, and reduced the remaining slope costs to five-site operator estimates. The [rebuild output](h6/rebuild.txt) and [endpoint contractions](h6/run1.txt) precede the sharper treatment of the two critical vertices in [peak.txt](h6/peak.txt).

The first strip checks gave 0.24480, 0.24472 and 0.24471 with successively smaller exponent margins. A second calculation used arbitrary-precision integers to recheck the critical contractions and a different occupation-state implementation to bound the slopes. See [the second pass](h6/audit.txt). An attempted continuation to 0.20 using only operator estimates at fixed original coefficients is obstructed by the vacuum test in [Section 6](h6/PROOF.md). That obstruction leaves open different choices of the thermal inequalities.

## 30 December 2026 · Changing the field regions

The [first displacement](h6audit/SHIFT.md) extended one strip with an additional thermal test. That brought the threshold to 0.244707. For the final extension we instead projected the critical residuals before bounding them on small supports. [The original extraction output](h6star/residual.txt) includes timestamps and the two vacuum coefficients. Each expansion has 189299 terms. The [two-site channel calculation](h6staraudit/channels.txt) controlled all 41 long-range displacement orbits for each spin together.

The [last four slope comparisons](h6star/joint.txt) used the joint cost of temperature change and field displacement. On cooling from 0.245 by $\delta$, two shared boundaries move by $2\delta$ and $5\delta$. The limiting upper bound is 1.246214660312 at the new left endpoint of strip 4. The resulting admissible exponent is at least 1250001/5000000.

## 1 January 2027 · Replay before release

The available PC-4354 issues and accepted entries still gave #9451 as the lowest directly comparable H6 threshold. We checked the 35 stored upstream objects against the local copy of the pinned tree. The data and the computational routines used for the replay matched the accompanying files. Three unused standalone diagnostics that read a private scratch array were omitted from the published helper modules. See [reproduction instructions](REPRODUCE.md).

* With the earlier operator caches, the base verifier and the two-corner arithmetic audit passed. The angular checker reproduced component sums $(12,224),(8,208),(8,208),(12,224)$.
* Independent field and thermal checks reproduced 15 cells, 24 finite vertices and 3285 field blocks. The first displacement verified at 0.244707.
* Recomputing the two corner expansions in memory from the earlier operator tables matched both stored denominators and every coefficient. The projected residual checks passed both caps. The intermediate check reached 0.244700. The four joint comparisons and all three independent projection and hopping checks passed. The final exact line was recorded in [joint.txt](h6star/joint.txt).

This replay used previously built tables and retained integer factors. We did not repeat the entire operator-table reconstruction or optimize the factors again. The two-field thermodynamic reduction, angular argument and passage to physical correlations still need expert review.
