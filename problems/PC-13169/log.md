# PC-13169 research record

2026-12-26. Checked [the question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013169/), [the Potts partition paper](https://www.numdam.org/article/AIHPB_2001__37_6_643_0.pdf) and [Cerf and Pisztora's definition and convexity of FK surface tension](https://sites.math.northwestern.edu/~auffing/papers/CerfPistora.pdf#page=32). No prior same-question submission was identified.

A crude animal count gives an order-one error even for tiny slopes. To control that region I recorded only exceptions to flat continuation on plaquettes. The same patterns bound the change in component count under opening the cut. Removing finite components by parity keeps the projected area lower bounds and allows a subarea boundary description.

The [test](check.py) checks the local encoding and rank bound on a cube, as recorded in [the output](check_output.txt). It does not test the large-box limit. Both endpoints of the angular interval still have uncovered neighborhoods.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
