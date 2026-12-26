# PC-11501 research record

2026-12-26. Checked [the finite-pile problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-011501/), [the original questions](https://arxiv.org/pdf/0910.2725#page=17) and the [total-odometer estimate](https://arxiv.org/pdf/2011.02535#page=10). No earlier same-question submission was identified. The question gives the basic confinement exponent and numerical small-particle analysis.

Derived a drift for a bounded pair potential that pays for waking adjacent sleepers. In the other direction a sine tilt keeps the dynamics in a short interval. Counting active particles in its likelihood ratio makes the sleeper fraction relevant. A stationary symmetric kernel identity controls crowding without assuming product weights for the interacting system.

The [checks](check.py) compare the returning-cycle equation with a killed separation generator and test tilted occupation identities on small finite spaces. Saved the numerical [output](check_output.txt). The small saving in the analytic confinement bound is uniform in particle number at fixed sleep rate. It does not settle the leading power.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
