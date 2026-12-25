# PC-90623 research record

23 December 2026. Times in UTC+08.

* 16:23-16:25. Checked the open statement and issue #5010, with no solution in the accepted list or matched issues. Opened Sudijono's linear variance bound. Confirmed that the ordinary two-sided model has a delayed dual next-arrival construction.
* 16:46-16:49. Read Penrose's equations (4.12)-(4.19), including the conditional holding-time variance and Berry-Esseen argument. Compared Sudijono's remaining-time martingale, equation (17). Neither ingredient on its own supplies an exponent. Selected two targets measurable in this model, a quantile lower bound and a quantitative variance comparison excluding the holding-time contribution at every polynomial scale.
* 16:49-16:50. Used a compensated point-process sum for a bounded second moment of the conditional-variance error about half log n. Used the future of a single maximizer to control increments of the conditional mean. This permits a Gaussian quantile comparison and a separate bound for individual atoms.

* 16:50:15-16:50:16. Executed check.py. The flat and reversed strip histograms agree on all 390625 equiprobable clock words in aggregate. The threshold recursions agreed exactly on the variance split and the centered drop formula at heights 2, 3 and 4. Saved check_output.txt.

* 16:50-16:52. Recorded the quantile argument, transfer of the variance constant by integrating quantile pairs, and a uniform high-probability comparison over all time intervals in a fixed deterministic window. The comparison yields the equivalence for every positive polynomial exponent. The squared deviations in equation (10) still need an asymptotic estimate for the proposed two-thirds exponent.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090623/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T16:57:59+08:00 to 2026-12-23T16:58:00+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [check_output.txt](check_output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0. [Tool excerpts](trace/README.md).
