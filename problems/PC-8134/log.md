# PC-8134 · Work log

23 December 2026, UTC+08. Codex research session. These notes record activity separately from the timestamped tool extract.

* 16:22–16:26. Filtered the founding catalog and accepted results using Python. Queried issue titles and bodies via the GitHub search API for both problem labels, including closed issues. No matching submission appeared. The founding page specifies expert review. Read the fifth-order formulas in Sorrentino and Baracco–Bernardi–Fierobe. Chose the radius of curvature as variable and ellipse axes as the reference for Fourier moments.
* 2026-12-23 08:28:16 UTC · Evaluated the Euler derivative of the fifth invariant at an ellipse using SymPy. Verified cancellation of all modes above four.
* 2026-12-23 08:28:54 UTC · Explored the seventh Birkhoff invariant by symbolic differentiation in the turning angle. Tested the harmonic weights after elimination of order four.
* 2026-12-23 08:29:49 UTC · First exact check stopped at a structural equality between an expanded and a factored polynomial. Expanded both sides and corrected a manual coefficient from 1629 to 1627. The exact Euler and gap checks then passed.
* 2026-12-23 09:00:47 UTC · Cross-checked the seventh invariant against Vig, equation (12) and Example 3.27. Audited the Fourier signs and the separate and joint scopes. Reproduced the stored algebraic checks.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008134/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T16:57:56+08:00 to 2026-12-23T16:57:56+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0. [Tool excerpts](trace/README.md).
