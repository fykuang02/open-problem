# PC-91023 research record

I reviewed the fixed Gevrey construction and local changes of basis in [#9058](https://github.com/OpenRSI-Foundation/physics-commons/issues/9058). The new argument tracks both the derivative norm and the initial off-diagonal cost through a finite number of steps. I checked the Pauli conjugation signs and the high-frequency norm estimate on a finite one-dimensional chain. The tests do not estimate the asymptotic constant.

I checked the problem statement, the project status and accepted contributions, and searched open and closed GitHub issues by problem number. This record summarizes the research and verification. The manuscript awaits expert review.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
