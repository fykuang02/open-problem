# PC-11502 research record

2026-12-26. Checked [the terminal-hull question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011502/), [the earlier IDLA stabilization construction](https://arxiv.org/pdf/2011.02535#page=7) and [the exponential inner estimate for final sleepers](https://arxiv.org/pdf/2406.01731#page=65). The issue search found no same-question contribution. The bounded drift used for moment control also figures in the companion extinction calculation for PC-11501.

The contribution here uses the independent unread stacks after a fully active IDLA interval is formed. This leaves an exact translation noise even when all relative endpoint information is retained. The signed and absolute endpoints require separate treatment at fixed sleep rate. The rapid-sleep expansion instead follows the first successful move and controls later attempts uniformly.

Ran the [exact recurrences and absorption checks](check.py), with [saved results](check_output.txt). The joint rapid-sleep regime gives a comparison of the two fluctuation scales. Fixed-rate span scaling and the residual midpoint contribution are open here.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
