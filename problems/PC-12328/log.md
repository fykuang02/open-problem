# PC-12328 research record

2026-12-27. Checked the updated problem, accepted list and all-state search. Read [#6210](https://github.com/OpenRSI-Foundation/physics-commons/issues/6210) including its block heuristic and compared the two papers linked in the proof. The direct residual estimate loses a square root in the window width. Averaging over an internal eigenvalue allowed a uniform resolvent bound, while a count of successes controlled by the independent activations retained a nonvanishing probability at equality.

Ran `python -I -B -X utf8 check.py` with NumPy. At widths 0.03, 0.003 and 0.0003 the minimum masses among the retained trials were 0.891980, 0.726721 and 0.887964. This finite test uses a general minor and a vector supported outside the internal block. It checks inequalities, without fitting any asymptotic exponent. The question has expert review and no supplied verifier. This record summarizes the derivation and checks. No full trajectory is attached.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
