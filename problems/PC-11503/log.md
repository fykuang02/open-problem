# PC-11503 research record

2026-12-26. Read [the active-span question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011503/), [Problem 7 in the original paper](https://arxiv.org/pdf/0910.2725#page=17), the [terminal spread estimates](https://arxiv.org/pdf/2406.01731#page=65) and [Rolla's description of the trap argument](https://projecteuclid.org/journals/probability-surveys/volume-17/issue-none/Activated-Random-Walks-on-mathbbZd/10.1214/19-PS339.pdf#page=22). No same-problem submission was found.

The independent clocks bound how many labels reach an outer level, but allow repeated excursions. The reservoir comparison accounts for those returns before the trap estimate. Its failure probability is used without conditioning on the label event. For the inner estimate, testing total mass with a backward heat solution and then its square controls martingale fluctuations even in the dilute window near the edge.

Ran the [finite generator test](check.py) and retained the [output](check_output.txt). It verifies the signed correction in the bracket on a periodic domain. The asymptotic estimates concern the integer line and stop before a fixed positive diffusive time.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
