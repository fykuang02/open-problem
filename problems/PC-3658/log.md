# PC-3658 · Research record, 23 December 2026 UTC

* 2026-12-23 10:11:45 UTC. Read the card and fetched #3246. Need a construction that goes beyond prescribing chiral correlations.
* 2026-12-23 10:20:41 UTC. Checked the XX counting determinant and the leading pure-jump Fisher–Hartwig theorem. The phase mismatch is eliminated on a sphere of gate parameters. Composite vertices with two occurrences per block also give a family of multi-point limits. Include an independent quench with initially coherent spins to separate a dynamical exponent from initial correlations.
* 2026-12-23 10:22:39 UTC. Extended to all finite products by replacing the half-filled XX proof with a dilute spin ring construction. The squared Vandermonde on common particles becomes a circular Fisher–Hartwig determinant. A sequence of nested scales avoids nonuniform estimates near coinciding singularities. Check the endpoint phases, neutrality, random ring cuts and the massless Thirring identification.
* 2026-12-23 10:24:25 UTC. All 4096 finite gate dressing tests and 24 independent discrete four-point determinant comparisons passed. The full arbitrary-order argument covers separated products in the Thirring mass sector. This is also a Gaussian vertex sector, so it does not determine the full interacting CFT.
* 2026-12-23 10:36:36 UTC. Cross-checked bibliographical identifiers. Corrected the link to Klassen and Melzer to hep-th/9206114. Re-ran check.py and rings.py separately to produce two independent output files.

[Tool events](trace/events.jsonl) record selected web lookups, source edits and local verification with UTC times. Commands are relative to this directory. Personal paths were removed. Research notes are marked log. The trace is a selection and does not cover every action.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003658/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T18:48:41+08:00 to 2026-12-23T18:48:42+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.
- 2026-12-23T18:48:41+08:00 to 2026-12-23T18:48:42+08:00. Ran `python -I -B -X utf8 rings.py`. Exit code 0. Compared [rings-output.txt](rings-output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0. [Tool excerpts](trace/README.md).
