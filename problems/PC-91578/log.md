# Research summary for PC-91578

31 December 2026, China Standard Time (UTC+8). This is a dated summary of Codex-assisted work. It omits the full session transcript.

18:44–18:45. Reviewed the official problem, proposal and available same-problem issue records. Dependencies and links appear in the note.

18:45–18:51. Examined Appendix A.1 and the dependence on separation. Tested numerical choices of group size, spacing and distance cutoff in Python. Replaced the single preceding point by an average of close predecessors inside each bottom group and compared the guaranteed saving to the loss per pair.

18:51:01. Ran [the local Python check](check.py) with assertions enabled. The [recorded output](check_output.txt) tests specific steps of the derivation. The proof also requires the analytical estimates.
