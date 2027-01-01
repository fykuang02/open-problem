# PC-15750 verification record

Reviewed the survey and fixed versus vanishing radius assumptions. The obstacle law is part of the result. To avoid selecting a barrier after conditioning the trajectory, I used a whole starting square and an invariant flux upper bound for each fixed array. The finite checks compare the geometric failure probability to its exponential bound and integrate the angular weight.

Checked the official problem page, the project status and contribution snapshots, and an all-state GitHub search for PC-15750. No earlier exact-number submission was found at preparation. This record summarizes research and validation. There is no supplied checking program. Run `python -I -B -X utf8 check.py` and compare with [the output](check_output.txt).

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).

## Revision on 2027-01-01 (UTC+8)

Following [community review #16791](https://github.com/OpenRSI-Foundation/physics-commons/issues/16791), compared the numerical description with each assertion in check.py. Clarified the distinction between the mean angular factor, the two elementary inequalities and the trajectory-level estimate in the proof. The mathematical statement and script are unchanged.
