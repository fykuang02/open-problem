# PC-13625 research record

2026-12-27. Checked [the question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013625/) and [Hadas and Peled](https://arxiv.org/pdf/2603.27144), including the conjecture and the transfer from small tori in Secs. 12–13. No earlier same-question submission was identified.

I used conditional independence on one parity and a low-rank spectral projection to encode the neighborhood availability field. The projection makes its self-dependence negligible in the entropy bound. A two-variable variational problem then gives the alternating local phase.

The [test](check.py) checks both conditional expectations and the pressure lower trial by summing over the small torus. Branch values in the [output](check_output.txt) illustrate the variational result. The proof controls growing distances as the dimension grows. It does not prove nonuniqueness in any single fixed dimension at the conjectured scale.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
