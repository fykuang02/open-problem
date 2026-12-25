# PC-9445 · 23 December 2026 (UTC+08)

- 18:08–18:12. Checked the problem and earlier issue 5071.
- 18:25–18:27. Compared the earlier transport bounds with the target profile. Apply the spin Yangian to a product of two initial and one final spin. The ordered early pair gives an extra sign. Average over a common spatial shift to control the short-range current commutator in trace norm. The diagonal trace of the scaled identity should recover the square of the cumulative profile.
- 18:28:34. Checked the finite-box endpoint term with both the connected response and all spin pairings. The cumulative inversion uses a one-sided diagonal after weak convergence, with positivity needed only for the sign of the square root.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-009445/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T18:48:44+08:00 to 2026-12-23T18:48:45+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0. [Tool excerpts](trace/README.md).
