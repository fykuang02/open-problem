# PC-13989 research log

2026-12-27. Read [the problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013989/) and the [experimental preprint and supplement](https://arxiv.org/pdf/2511.03569#page=14). Compared the separate [strictly 2D impurity work](https://arxiv.org/abs/1907.01533). The published journal PDF could not be retrieved directly, so the equation numbers and diagonal approximation refer to the preprint. No same-problem submission was found in the batch search.

I derived an observable peak-slope test from pair recoil and kept it separate from a narrow-pole statement. In the second calculation the outgoing identical-particle factors and the near-threshold $1+1$ channel both matter. The [checks](check_output.txt) compare integral slopes, direct peak motion and Gaussian matrix elements. The strong-coupling origin of the observed turnover in relative enhancement remains unresolved.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
