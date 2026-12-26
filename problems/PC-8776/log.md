# PC-8776 research record

2026-12-26. Read the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008776/) and checked the comparison, existence example and shape results in [Ahlberg, Damron and Sidoravicius](https://arxiv.org/pdf/1311.4058). Compared the target with [Question 38 of the survey](https://arxiv.org/pdf/1511.03262#page=142). The same-problem issue search had no matches.

The interface upper bound is subadditive. The main problem was to replace both unknown homogeneous speeds by finite lower certificates with no loss of strict cases. Sampling at exact sup-distance increments prevents a cell-size loss. The event starting anywhere in a cell handles repeated entries after loop erasure. A bounded grid of centres yields completeness without a concentration rate. The separate integrability check handles admissible infinite one-edge means.

Ran the [exact example and path checks](check.py) and retained the [output](check_output.txt). This is a countable necessary and sufficient test on laws, with a witness for every strict instance. It need not terminate on equal speeds.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
