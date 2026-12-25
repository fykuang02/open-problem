# PC-3307 · 23 December 2026 (UTC+08)

- 18:09–18:11. Checked previous submissions and read the posted question. The review item on issue 3307 concerns another card.
- 18:14–18:16. Compared the vector equations (11)–(12) of the review with the scalar Burgers reduction and recent counting-statistics work. The microscopic SU(2) representation on the doubled chain gives positive transfer weights. Test simultaneous validity along all axes, keeping common channel directions fixed before measurement.
- 18:16. The fourth tensor is a weighted fourth design, but the arbitrarily high even orders force every fixed channel to vanish. Also check what can survive if decompositions may depend on the axis.
- 18:23:15. Finished the exact open-chain check and the independent-channel exclusions. A random frame or dependent channels remain outside the theorem.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003307/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T18:48:43+08:00 to 2026-12-23T18:48:44+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0. [Tool excerpts](trace/README.md).
