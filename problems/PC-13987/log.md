# PC-13987 revision log

24 December 2026. Times below are UTC. The [original submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/6437) remains available with [version 1](https://github.com/fykuang02/PC-13987/tree/v1). The original argument separated endpoint propagation, the unrestricted cavity return and reinjection. The [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/6437#issuecomment-8031167251) asked for quantitative thresholds and a precise separation of the limits from finite sizes.

* 13:32–13:34. Re-read the statement, review, original proof and saved source text for the normalization of hopping and the jumps. The finite-size calculation projects the detection amplitude onto the closed eigenvectors without propagating each band separately. A scalar convolution treats the rank-one drain and another sums reinjection.
* 13:34:19. Tested the implementation first on two small full-density evolutions at the long times of the question and on single draws at the three larger sizes. At 13:34:33 started a 40-draw pilot per size.
* 13:35:35. Started the 100-draw calculation. This repeats the first 40 seeds per size. They are not extra independent observations. The later table uses only the 100-draw file. The finite-size classifications were part of the script before the pilot.
* 13:36:42. Checked the explicit propagation constants and the separate thresholds for positive denominator, probability below one and comparison with inverse size. The end-row estimate can be refined by a weighted propagator and the drain's integrated dissipation. The lower bound can use the first crossing of each successive bond. Its physical interpretation is a late initial injection, even for the window average.
* 13:37:03. The pilot summary showed large outliers and interference between spatial subsets at size 1000. At 13:38:01 a separate refinement script was written to check large open signals and large signed interference against a finer time mesh and a direct complex matrix exponential.
* 13:39:23. Checked the complete 300-row sample summary. At 13:39:28 started the direct comparison. At 13:40:10 examined the largest open and closed observations at size 1000, selected after the scan to illustrate the difference between the diagnostics.
* 13:40:29 onward. Re-ran the original local check against its saved output and assembled the revision. Re-ran the difficult-sample comparisons from the release directory. At 13:42:20 added the finite-size interpretation, separate from the theorem.

The numerical work used Python 3, NumPy 2.4.3, SciPy 1.17.1 and threadpoolctl. It is exploratory. The analytic inequalities do not depend on sampling error or the physical representativeness of the selected realizations.

[Selected tool excerpts](trace/README.md) record the runs and their intermediate checks. No new experimental data were used.
