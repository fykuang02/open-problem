# PC-90517 · 23 December 2026 (UTC+08)
- 19:45:03. Compared #4515 and #5195. Avoid the maximal excursion-fibre size entirely. If a word contains an adjacent flat followed by another flat or a down letter, slide that flat around the ring. Its old neighbour is one of only d possibilities. Every exposed legal peak creates such a pair, while a mismatched peak costs the diagonal penalty. Average the winding proof over all starts.
- 19:48:50. Used only lengths 1 through N minus one so endpoint reconstruction is one-to-one given the two marks. Checked multiplicities and every loop on rings of three to ten sites.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090517/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T20:02:50+08:00 to 2026-12-23T20:02:51+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
