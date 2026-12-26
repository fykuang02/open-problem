# PC-11505 research record

2026-12-26. Read [the question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011505/), [the sequential avalanche process](https://arxiv.org/abs/2008.05783) and [the physical-time particle-hole theorem](https://arxiv.org/pdf/1307.4450#page=11). The same-problem issue search found no previous submission.

The stabilization recurrence gives spatial coalescence probabilities. To use them in physical time, compare ordered instruction counts in finite intervals and separately control boundary influence via unmatched level-clock jumps. Instantaneous occupations need not preserve order. For the opposite inequality, the directed input allows a conditional sleeper bound even after the full initial field is revealed. Combining conservation on a longer interval with the second moment of current gives a positive arrival probability in every fixed ratio window.

Ran the [comparison checks](check.py) and saved their [output](check_output.txt). The exponential truncation and stabilization estimates are analytical. Neither the experiment nor the inequalities identify an ageing limit.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
