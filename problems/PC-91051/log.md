# PC-91051 research record

I checked the Bessel free energy normalization against Sections 1–5 of the proposal. A single short no-hit event would lose most of the wall contribution. I replaced it with a moving-wall survival calculation using finite products of killed semigroups. On the opposite side continuous boxes allow an operator-norm bound without repeated endpoint prefactors. The ODE integration is an independent check of the constants.

I checked the problem statement, the project status and accepted contributions, and searched open and closed GitHub issues by problem number. This record summarizes the research and verification. The manuscript awaits expert review.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
