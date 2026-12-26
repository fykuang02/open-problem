# PC-8773 research record

2026-12-26. Checked [the question](https://openrsi.foundation/openrsi-physics/commons/p/PC-008773/), [the FPP survey](https://arxiv.org/pdf/1511.03262#page=97), [the sublinear estimate](https://arxiv.org/pdf/2208.11576#page=4), [the geodesic-density paper](https://arxiv.org/pdf/2204.02332) and [the December 2026 preprint](https://hexagonmath.org/pdf/2612.02098v1), particularly Theorems A, 14.1 and 20.1 and Sec. 18. I found no prior same-question submission. The external preprint is a proposed result. I use its stated estimates and have not audited its full proof.

The lower bound uses all long paths to cover the direction circle. For the upper bound I checked that two circle hits on one path may be separated by backtracking. Straightness on dyadic scales starting at the earlier hit bounds this multiplicity and permits a disjoint crossing count.

The [test](check.py) uses finite trees to check the extraction, including a sample with repeated crossings. The [output](check_output.txt) supplies no asymptotic fitting or validation of the external inputs. The finite exponential moment assumption is retained.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
