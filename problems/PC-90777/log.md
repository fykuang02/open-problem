# PC-90777 research log

2026-12-26. Checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090777/) against the unfrustrated hopping convention, projected double-hexagon moves and variational states of arXiv:cond-mat/0505257, cond-mat/0505258 and 0809.1667. No same-number solution appeared in the issue search.

The independent-set state gives a certified variational comparison across number sectors. Counting equal bonds anywhere on the boundary of a move gave weak exclusions. The improvement was to separate the two endpoint types and use the unique possible partner at the degree-two endpoint. To transfer the sector exclusion to finite coupling, charged every bad edge to one defective configuration. A projection of the exact ground equation controls the probability near the edges of the winding range without assuming that winding survives perturbation exactly.

Ran python -B -I -X utf8 check.py. Exhausted the two adjacent rings for opposite central spins and evaluated the comparison state with integer weights at L=6. Neither the test nor the proof establishes a ground-state order parameter.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
