# PC-90722 research record

The dyadic identity in the proposal does not stay on perfect squares. I used the one-sided curvature argument of Lu, then derived a sparse upper bootstrap and a separate lower bootstrap by putting a sampled point a quarter of the way along a chord. The tests verify binomial factors, the chord sign, exact short counts and centering constants. No asymptotic fit is used.

I checked the problem statement, the project status and accepted contributions, and searched open and closed GitHub issues by problem number. This record summarizes the research and verification. The manuscript awaits expert review.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
