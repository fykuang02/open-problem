# PC-14082 development log

24 December 2026, UTC. Public problem statement and literature sources are linked in the proof. Selected tool records are in [the trace](trace/original.jsonl). Timestamps indicate stages of the work. The local test command is `python -I -B -X utf8 check.py` from this folder.

* 13:49:46. Read the even-time transfer constraints and the pairing discussion. The real form permits a determinant-sign calculation on each dihedral multiplicity space.
* 13:54:54–13:54:59. Tested the integer raising and lowering generators and their wall conjugates modulo 1009. Ranks 3, 21, 187 matched the connected orthogonal products after splitting off the antipodal line. The rank computation is independent of the moment order.
* 13:55:18–13:55:58. Checked the Schur-character integral in Theorem 1.1 and revisited the published small-time mode counts.
* 13:56:10–13:56:18. Testing the determinant in just the bracelet sector did not give a negative sign at every even time. For example the positive rank was even at time ten. Checking momentum sectors suggested using the quarter momentum at powers of two. The resulting proof counts primitive necklaces by period.
* 13:57:04–13:57:21. Implemented the partition formula and traces of the permutation projectors. The fourth moments at six kicks gave 507 positive and 144 negative modes. The latter exceeded a published numerical count of 132. Independent counting gave 132 in the two-singleton and one-pair pattern, eight more in singleton slots and four in the volume pattern.
* 14:00:00. Wrote the exact formulas, parity obstruction and scope of the comparison with linearly independent pair tensors.
2026-12-24T14:14:38.7007834Z Compared Table VII directly with the momentum-3 block dimensions 3, 6 and 1. The ordered (0,3,3,3) sector has seven explicit negative tensors per ordering, locating the full discrepancy of twelve.
2026-12-24T14:15:23.047+00:00 Added a direct integer check of the signed singlets and both pair metrics, including spin steps, wall sign and momentum. Earlier output lines are unchanged.

## Independent check

At 2026-12-24T21:49:01+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-014082/), contribution index and GitHub searches were checked. The search returned 0 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T22:15:25+08:00 to 2026-12-24T22:15:26+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).
