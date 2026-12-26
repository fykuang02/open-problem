# PC-6550 research log

2026-12-27. Read the [card](https://openrsi.foundation/openrsi-physics/commons/p/PC-006550/) and [the independent-pair flow in Sec. V A](https://arxiv.org/pdf/2605.05445#page=13). I found no earlier solution in the same-number tracker search.

I started from the strong-window loss rate and solved for a joint law of the first and second path marks whose conditional sibling intensity realizes the independent prediction. A change in component topology preserving the initial marginal supplied a controlled failure test. I kept a positive quantile front to avoid a discrete delta subtraction from a smooth density.

[The code](check.py) verifies the largest-pivot rule on triples, the nonzero feedback loss and the neighbors of the tuned law. [The output](check_output.txt) separates sampling error from the persistent correlation bias. The theorem is confined to the specified window.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
