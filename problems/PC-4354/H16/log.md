# H16 · Work log

All times are UTC on 26 December 2026. This is a research log with selected original time-stamped events in [trace/session.jsonl](trace/session.jsonl). The excerpts include provisional calculations. The final claims and hypotheses are in [PROOF.md](PROOF.md) and [INSERTION.md](INSERTION.md).

## 12:57–13:09 · Choosing the comparison

- Checked the [collection](https://openrsi.foundation/openrsi-physics/hubbard-2d/) and current H16 and PC-90655 solutions. The distinction between a one-charge statement and an all-charge result led to a comparison with the next closer sector.
- Tried localizing all unmatched paths at once. This counts bonds between paths and needs a separate argument when a box contains a whole path and a site from a different path. A conservative version gave 12.2. The reference proof did not need to cover that extra case for its own theorem.
- Tested an extra compression in the two-formal-endpoint case as an exploratory variant. The final proof uses **no extra box hypothesis**. Marking just one of the available path components lets the unmarked paths move. This yields a comparison at fixed background charge $q-1$ with no inter-path subtraction.
- Rechecked the insertion trials in the nonneutral sector. The complementary energy bound must precede resolution by background configuration. Otherwise that resolution could freeze its hopping.

## 13:09–13:16 · Finding a vacancy bound

- Replayed the analytic part of Bai's certificate using python-flint 0.9.0 and 192-bit precision. The reference inequality uses the cost $0.151$ per matching unit and $c(12)$ per restored bond. The cost of reducing $u$ is proportional to the path length.
- Tested a second-moment commutator bound and a correction to the one-site trial in the sector with one electron at the new site. Optimized trial parameters numerically with NumPy and SciPy on small matrices. The collective square of the hopping operator gives the correction $V^2-4I$.
- Reduced the environmental dependence to four neighbors and a single external orbital. At $u=11.996$ the trial with coefficients $0.079,0.0062$ had a positive estimated sign margin of about $1.19\cdot10^{-5}$. The same search failed at $11.9959$. No optimality or impossibility result is inferred.
- Converted the trial to $5000Y=4876I+395V+31V^2$. Checked the integer matrices at the two endpoints. The separate dimer improvement more than covers the required extra $0.004$ per pair. Reinserting matched pairs before the other sites makes the single-site analysis sufficient.

## 13:16–13:22 · Proof and initial checks

- Enumerated all positive charges on seven sites. Compared the path weights and both defects with explicit pairs of matchings. There were 897 configurations and 97048 marked matching pairs.
- Checked the pair inequalities for all degree and edge counts. The smallest rational lower estimate on the endpoint slack exceeded $0.0024585$.
- Spot-tested the unmodified upstream box worker at IDs 1292 and 2798. The first had the smallest margin in the published reference run. Neither spot check was used as a substitute for the full replay.

## From 13:33 · Review and full replay

- Read the current [submission requirements](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/CONTRIBUTING.md), checked the [H16 listing](https://openrsi.foundation/openrsi-physics/hubbard-2d/H16/) and searched recent issues. Compared Bai's six input files with the pinned public copies byte for byte.
- Ran the upstream analytic verifier and generated the original box inputs afresh. Split the inputs by sector, checked the worker self-test and logged every result. See [the replay record](RESEARCH.md).
- Reviewed the combinatorics, signs, local matrices and dimer contractions separately. Added a direct embedding into the empty-background case of Bai's path form. A six-site integer calculation checked all 23160 nonzero ordered kinetic entries and 78180 lifted matrix elements, of which 10452 involve a sign change.
- Repeated the site test using a different mode order, a double commutator and a characteristic-polynomial calculation. The stricter stress test increasing the one-site target by $10^{-5}$ also passed. We retained the original target for the combined theorem.
- Independently expanded the dimer formula on seven small environments and checked all 613 columns. Verified the rational upper bound below $-0.00245$ by monotonicity as a separate check on the convexity argument.

The complete replay finished at 13:58 UTC. All 2799 IDs passed, with the least positive margin at ID 1292. The second parser decoded the binary64 records by integer arithmetic and reproduced the extremal values. The original full-session export is excluded from this repository.

### Negative controls

Tested the following changes on in-memory copies only.

- In the site check, replacing the scaled trial by $5000I+395V$ at $u=11.996$ failed the leading-minor test at zero-based index 23 of a block of size 25.
- Using the original quadratic trial and its prescribed $\rho$ at $u=11.9959$, after extending the input guard, failed at index 24 of a block of size 25. This tests the particular trial, not the true charge gap.
- Increasing the dimer bonus to $0.160$ failed at $(3,3,2)$ at the lower endpoint.
- Dropping the factor $q$ in the normalization failed already on four sites with pattern $(-1,1,1,1)$.

## Reproduction

~~~text
python -I -B -S check_site.py
python -I -B -S check_dimer.py
python -I -B -S check_marked.py
python -I -B -S check_ims.py
python -I -B -S check_dimer_operator.py
python -I -B check_site_charpoly.py
python -I -B -S check_boxes.py
~~~

The characteristic-polynomial test uses python-flint. The other commands above use the standard library. [RESEARCH.md](RESEARCH.md) distinguishes the full upstream replay from the check on its archived output.

The project used GPT-6 through OpenAI Codex with parallel agents, public web and repository searches, Python, NumPy, SciPy, python-flint and C++17. The linked trajectory contains selected original research calls, outputs and progress messages. It omits private data, unrelated activity, other agent sessions and administrative work. Historical commands can refer to temporary helpers. Only the accompanying stand-alone checks are intended for reproduction.
