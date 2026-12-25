# PC-3770 · Research log

26 December 2026, UTC+8.

- 05:54–05:56. Read the critical transport question and Sec. VII B of the source. Selected the regularly spaced extended state. A conservation-law estimate alone leaves the susceptibility in a single component unknown.
- 05:56–05:58. Replaced the three-site toppling picture by a prefix-sum test on ordered particles. To handle general windows I centered a cyclic path, corrected its mean modulo the path length and inserted two endpoint displacements.
- 05:58–06:00. Ran `python -B -I -X utf8 check.py` with independent graph exploration. The seven component sets matched the predictions. The three-site partial coefficient through mass 40 was 0.2222222201. Restricted the theorem to scales and origins where conditioning errors are controlled. [Output](check_output.txt)

[Selected public tool records](trace/selected.jsonl)
