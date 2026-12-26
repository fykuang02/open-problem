# PC-2960 research record

2026-12-27. Read the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002960/) and [Peled and Spinka](https://arxiv.org/abs/2010.03177). The inequivalent dominant classes require a comparison beyond the symmetric-pattern theorem. No prior same-problem contribution was identified in the batch search.

Checked [Jenssen and Keevash](https://people.maths.ox.ac.uk/keevash/papers/ToriJournal.pdf), specifically the TV approximation, Eqs. (10.1) and (10.3), Lemma 10.2 and Theorem 11.1. Checked the unnormalized reflection comparison in [Hadas and Peled](https://arxiv.org/pdf/2603.27144). The additional steps here are the period-sensitive transfer by marked free boxes, the center defect estimate, and the two-dimensional comparisons yielding a tail label. I used a side-eight tile so the pressure error times its volume still vanishes.

Ran `python -B -I -X utf8 check.py`. The finite calculations test the pressure gap and geometry of the label comparisons. DLR extremality and uniqueness within a label are not inferred from the result.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
