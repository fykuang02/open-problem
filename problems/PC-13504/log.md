# PC-13504 research log

2026-12-27. Read the [card](https://openrsi.foundation/openrsi-physics/commons/p/PC-013504/), [Spivak and Kivelson](https://arxiv.org/pdf/cond-mat/0510422) and [Levitov and Shytov](https://arxiv.org/pdf/cond-mat/9501130#page=6). No same-problem submission appeared in the batch search.

I used a neutral transfer at a single time to distinguish spatial spreading from the original temporal bounce. Independent multiplication of hopping penalties fails when simultaneous currents cancel. The replacement is a randomized hierarchy of charge imbalances bounding the least costly matching, followed by a tree sum over all event orders. Conditioning on one site requires first fixing the minimum within its occupied branch. The analogous quantum block comparison gains a second small factor in the flux response. The [checks](check_output.txt) test the kernel, counting and ground-state inequalities without extrapolating a many-body transition.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
