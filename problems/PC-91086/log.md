# PC-91086 research log

2026-12-27. Read #9578 and the pinned note, checking the difference between its pointwise cutoff expansion and its averaged block formula. Used a bounded inverse of the Fibonacci recurrence to localize all contributing size blocks. Derived relative-scale error control and a dimension bound on zero lower carry density. Checked the inverse by exact arithmetic and compared finite counts at two precisions. The required limiting assertion for the Gibbs energy remains open.

Checked the Physics Commons status table, current problem page, contribution list and all-state GitHub search by problem number. The cited sources were used for context or explicit inputs as specified. This record summarizes the work. A full redacted AI trajectory is not attached. Run `python -I -B -X utf8 check.py` in this folder to reproduce the [output](check_output.txt).

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
