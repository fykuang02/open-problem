# PC-90795 research record

I checked the global-plaquette tail and the geometric proof of Lemma 4.11 in [the joining paper](https://arxiv.org/abs/1808.09032), and the slots in [the pattern paper](https://arxiv.org/abs/1808.09597). I compared the target with [#5822](https://github.com/OpenRSI-Foundation/physics-commons/issues/5822) and looked for related walk-counting work, including [Lu](https://arxiv.org/abs/2612.12470). No unproved scaling exponents are used. The script checks the shifted perimeter arithmetic, binomial support edges and the two-mark convention.

I checked the problem statement, the project status and accepted contributions, and searched open and closed GitHub issues by problem number. This record summarizes the research and verification. The manuscript awaits expert review.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
