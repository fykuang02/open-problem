# PC-12566 research record

23 December 2026. Times in UTC+08.

* 16:23-16:25. Reviewed the public question, catalogue and issue search. The statement asks both for one-update convergence above criticality and a lower bound below criticality.
* 16:37-16:43. Reviewed Levine and Silvestri's wake-chain question and the retained-mass estimate of Hoffman, Johnson and Junge, Theorem 8.4. Identified a way to transfer deterministic retained-mass tails to one-update mixing by freezing a marked particle until a first visit, then solving an approximate harmonic equation.

* 16:43-16:45. Checked the uniformity over starting placements in Theorem 8.4 and the identity of thresholds at the beginning of Section 8.4 of arXiv:2406.01731v2. Checked arXiv:2210.04779, Sections 2 through 4 and Appendix A.1. The intermediate bound in the proof of Lemma 2.1 is uniform in deterministic placements. It counts null sleep attempts too. The proof below handles this convention explicitly.

* 16:45:00-16:45:02. Executed check.py under Python with SymPy 1.14.0. All 116 exact harmonic checks passed. For L=5, k=3 and lambda=1/5 the maximal replacement distance was 422632200056/19347891350111 and its hitting-time bound was 105156696/436801705. Saved the full console results to check_output.txt.
* 16:45 onward. Wrote the finite-graph transfer, the punctured-cycle application and the high-density implication with its exact input from Appendix A.1.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-012566/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T16:57:59+08:00 to 2026-12-23T16:58:01+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [check_output.txt](check_output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0. [Tool excerpts](trace/README.md).
