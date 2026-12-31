# PC-91398 work summary

Times in UTC+08:00. This redacted summary omits private session details. A complete trajectory is not attached.

2026-12-31T17:48:33+08:00 · Read the problem, same-number issue search and scope information. Candidate references include #15639, #14720.

2026-12-31T17:50:10+08:00 · Read the statements in #14720 and #15639, which already address the cube-root question. Considered which accuracy regime remains beyond the independent-pair lower bound.

2026-12-31T17:54:19+08:00 · Read the high-precision theorem and the band-test passage of #15639. A direct insertion-count bound leaves an ordering loss. For commuting cuts the number of supported Pauli strings replaces the number of ordered histories. A Duhamel version works when imaginary-time crossing terms keep bounded support on one side.

2026-12-31T17:55:05+08:00 · Ran python -B check.py. [Output](check_output.txt) reproduced the stated finite checks. The analytical proof requires independent review.
