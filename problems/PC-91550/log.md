# Research summary for PC-91550

31 December 2026, China Standard Time (UTC+8). This is a dated summary of Codex-assisted work. A complete session trajectory is not included.

17:47–17:49. Read the problem statement, proposal, linked sources and available same-problem submissions. Relevant links and dependencies are in the manuscript.

17:49–17:51. Reviewed the continuum limit in #15677. Investigated how much of an optimized superposition is forced onto the right of the origin. Combining the right-hand variation estimate with the negative energy constraint retained a mean inverse decay length in the bound.

17:55–17:56. A Python and SciPy numerical search over unequal weights and separation suggested the trial near (0.631, 1.369, 1.629) in the proof's units. Rounded to a two-decimal design. Wrote the two scalar root brackets and the convex tangent estimate for the independent upper bound.

17:57:14. Ran the local Python 3 check with assertions enabled. See [check.py](check.py) and [recorded output](check_output.txt). This check does not establish the full analytical proof.

### 31 December 2026, UTC+8, evening update

Compared the public issue and decision history with the archived draft. Updated attribution and scope. The original targeted computation is unchanged. Reproduction command in this directory is `python -B -X utf8 check.py`. This is a summary only.
