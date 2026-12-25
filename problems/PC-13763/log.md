# PC-13763 research log

* 2026-12-23 11:38–11:40 UTC · Inspected the catalogue, contributions and initial papers. Issue 4966 sets a linear-time relaxation baseline.
* 2026-12-23 11:50:23 UTC · Compared issue 4966 with a joint distribution of spectral packets. A random translation of sharp bins converts the squared leakage of all packets to one sinc-squared time integral. Combining this with local defect evolution gives a subexponential Schmidt rank bound and simultaneous tests on arbitrary subsets of participating energies.
* 2026-12-23 11:53:51 UTC · Verified the packet theorem, the moving-level extension and an exact L=10 discrepancy. The direct image-space formula was slow, so the final check uses the smaller rational nullspace and validates both orthogonality conditions.
* 2026-12-23 12:05:43 UTC · Reviewed scope and reproduced check.py. Selected command results and web heading excerpts, with times from the tool session, are recorded in trace/events.jsonl. The research chronology may overlap this extract.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013763/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T20:02:49+08:00 to 2026-12-23T20:02:50+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
