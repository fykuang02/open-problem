- 2026-12-24T05:51:06.1260723+08:00 Read PC-2167, the downloaded index, same-problem issue and Qian–Yu #3576 at commit 5a86ff8. Their spin intertwiner depends on multiplicity bases. Checked JLM arXiv:2606.20168, §§2–4 and C, and opened the original Strong–Talstra and transport papers. Plan to use the Yangian itself to fix the multiplicity spaces.
- 2026-12-24T05:51:06.1326165+08:00 The ordered evaluation coproduct is non-Hermitian. Compare it and its reverse by polar decomposition, retaining ordinary spin covariance. For the orientation of rapidity use the frozen monodromy expansion. Reversing the ring flips the rapidity and preserves the energy. Test this directly on three runs.
- 2026-12-24T05:51:31.3718235+08:00 Built lattice H, rapidity and both auxiliary actions independently in NumPy. Testing five motifs with repeated spin multiplicities and unequal runs via python -I -B -X utf8 check.py.
- 2026-12-24T05:51:48.4690924+08:00 All five tests passed below 1e-9. Condition numbers 1.414214, 1.673320, 2, 2.5 and 1.581139 confirm that simply imposing unitary Yangian covariance would fail. Derived the exact two-run ratio from the neighboring-spin matrix elements of [S^2,S_1]. Add a case with two equal long runs and compare it.
- 2026-12-24T05:52:57.0781127+08:00 Rechecked cyclic extensions including runs (3,3), where cond(F)=3.741657. Wrote the derivation, with the spectral-origin correction from the ferromagnetic multiplet and limitations of the construction.
- 2026-12-24T06:09:38.1445049+08:00 Cross-review caught a missing half in the pairwise share of the Dunkl constant. Corrected it to 1/2 and added the explicit cancellation in the pair sum. Reran python -I -B -X utf8 check.py. All six cases passed.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002167/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T06:10:53+08:00 to 2026-12-24T06:10:56+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0, threadpoolctl 3.6.0. [Tool excerpts](trace/README.md).
