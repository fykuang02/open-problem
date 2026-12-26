# PC-90755 research record

2026-12-26. Checked [the question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090755/), [Aizenman's definition](https://arxiv.org/pdf/cond-mat/9609240#page=31), [the bounded-crossing conjecture](https://arxiv.org/pdf/2611.30115#page=5) and [the single-site estimate](https://arxiv.org/pdf/2612.24674). No earlier same-question submission was located in the issue search. The proposal supplies the necessity argument using disjoint occurrences.

The converse studied here assigns one identifier to a cluster no matter how many times it returns to a node. Failure needs to remove each identifier from at least one child. Distinct identifiers may be missing from different children. Derived the weighted random-branch estimate before averaging over configurations and checked the geometry separately for full-space and finite-box labels.

Ran the [finite counting check](check.py) and retained its [output](check_output.txt). The one-label construction saturates the contraction, so improving that step needs more geometry. Uniform crossing tightness and the common-cluster probability gap are still additional hypotheses.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
