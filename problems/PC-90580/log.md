# PC-90580 · 23 December 2026, UTC+08

18:53–18:58  Read the new project instructions, catalogue and contribution lists. Checked the public issue search snapshot. Read the problem and looked up the infinite-order transition argument of Sarkar, Sly and Zhang. Aim to quantify the dependence in a multiscale bound.
19:12:10  Read Theorem 3.5 and Lemma 4.2 of Sarkar–Sly–Zhang, including precise width and defect hypotheses. Use one event simultaneous over subintervals instead of a nested union bound. Integer cubes preserve lattice barriers. Variable scale ratios give a candidate asymptotic constant 1/228 in logarithmic units.
19:14:37  Completed the scale schedule K≈(1−2δ)A/(76 log A) with A=log(1/ε), using a single homogeneous good event. The asymptotic coefficient for log(1/Δ) log A / A² is bounded below by 1/228. Ran python -I -B -X utf8 check.py, including 1,300 exact replacement checks.
19:21:13  Final replay matched five lines. Checked the SSZ bounds in the endpoint-inclusive convention, nonaligned terminal interval argument and strict n^0.99<m constraint.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090580/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T19:20:03+08:00 to 2026-12-23T19:20:03+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
