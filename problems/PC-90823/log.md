# PC-90823 research record

I used the centered product convention of [#4467](https://github.com/OpenRSI-Foundation/physics-commons/issues/4467) and compared the bound with the unweighted spin pressure. I checked the single-site tilt on the three possible local charges, the positive dual-norm argument and the inverse-transpose transformation with both seam signs. The script provides finite checks of the identities. It does not extrapolate sign decay.

I checked the problem statement, the project status and accepted contributions, and searched open and closed GitHub issues by problem number. This record summarizes the research and verification. The manuscript awaits expert review.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
