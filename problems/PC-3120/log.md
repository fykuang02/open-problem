# PC-3120 · Work log

23 December 2026, UTC+08. Codex research session. These notes record activity separately from the timestamped tool extract.

* 16:22–16:26. Filtered the founding catalog and accepted results using Python. Queried issue titles and bodies via the GitHub search API for both problem labels, including closed issues. No matching submission appeared. The founding page specifies expert review. Read the planar construction by Huang, Song, Zhou and Zou. Testing its extension using a Clifford multiplier.
* 2026-12-23 08:45:45 UTC · Reduced the Pauli angular term to a 2-by-2 estimate and scalar inequalities. Sampled Gaussian times power test profiles for the interior ground-state transform and identified the high-mode threshold.
* 2026-12-23 08:45:55 UTC · Tested a larger Gaussian exponent on degree one. The exterior half-line trace inequality can absorb a small negative interface term.
* 2026-12-23 08:47:31 UTC · Converted the radial inequalities to regular series in 1-r^2. Certified all coefficients, trace margins and divided derivatives using integer interval arithmetic including the endpoints.
* 2026-12-23 08:49:40 UTC · Checked the dimension dependence of the radial constants. The constraints for the simplest high-mode extension tighten rapidly above three, so higher-dimensional claims require separate estimates.
* 2026-12-23 08:51:51 UTC · Built an independent four-dimensional radial certificate with a quartic exponent in degree one and two exterior square completions.
* 2026-12-23 08:57:01 UTC · Checked five-dimensional profile inequalities for the low degrees and a lower bound on the vanishing weight to confine the high-degree negative term.
* 2026-12-23 09:00:47 UTC · The five-dimensional argument controls the remaining negative term in a layer by the degree-three derivative square and an exterior trace. A final search located Badalov, aiXiv 2612.06107, on dimension three. Credited that prior result and confined the contribution to dimensions four and five. Added the connected-domain strictness argument. Independently repeated all three interval runs.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003120/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T16:57:54+08:00 to 2026-12-23T16:57:54+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.
- 2026-12-23T16:57:54+08:00 to 2026-12-23T16:57:56+08:00. Ran `python -I -B -X utf8 check4.py`. Exit code 0. Compared [output4.txt](output4.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.
- 2026-12-23T16:57:54+08:00 to 2026-12-23T16:57:56+08:00. Ran `python -I -B -X utf8 check5.py`. Exit code 0. Compared [output5.txt](output5.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0. [Tool excerpts](trace/README.md).
