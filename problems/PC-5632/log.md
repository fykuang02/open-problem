# PC-5632 research log

Selected technical record, 2026-12-28 UTC.

- 12:39–12:43. Read the problem, accepted record, issue search and the [pinned proof of #6922](https://github.com/QingyunQian/OpenProblemHunter/blob/dba8d0fd5affc5b1024d52418549f91a2deaea84/problems/PC-005632-solution/proof.md). Identified the distinction between a total parent count and the dimension represented by individual local annihilators. Searched for “spin 1 XY chain separated cage scar states parent Hamiltonian” and the identifiers [2511.14878](https://arxiv.org/abs/2511.14878), [2611.00203](https://arxiv.org/abs/2611.00203) and [2601.14206](https://arxiv.org/abs/2601.14206). This was a targeted literature check.
- 12:44–12:45. Counted the local support by contracting the complement. Tested the remaining range-three equations split by hole and plus counts. The exact run at 12:45:20 gave 21 extra directions at separation two and three at separation three.
- 12:46. Inserted two explicit hops and the compressed spin current as the first three representatives. Reran the quotient calculation. The short-separation extras include twelve hole-changing directions.
- 12:47:41–12:47:44. Ran `python -B -I -X utf8 check.py` including independent compressed equation tests. Nullities including the scalar were 1, 2, 5, 8, 13, 18, 25 for ranges two through eight. Saved the exact sparse representatives in `check_output.txt`.
- 12:47–12:50. Recorded the arbitrary-range argument for r ≥ 2R and the separate classification of the local subspace. Checked the overlap telescope, finite-degree requirement and the use of Hermiticity for the gauge. The finite tests supplement the arbitrary-range proof.
