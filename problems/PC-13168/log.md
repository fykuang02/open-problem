# PC-13168 research record

2026-12-27. Read the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013168/) and checked the slab formulation in [Cerf and Pisztora, Proposition 4.1](https://sites.math.northwestern.edu/~auffing/papers/CerfPistora.pdf#page=32). The batch search found no prior same-problem contribution. The argument reuses the parity reduction and component accounting developed in my PC-13169 calculation, adding a run encoding to handle a coordinate-plane diagonal.

The [Cerf and Kenyon paper](https://www.imo.universite-paris-saclay.fr/~raphael.cerf/papers/k.pdf) already supplies the order-one angular term. Its scope includes integer q greater than two. I used it for the mixed-sign lower bound and proved a separate exponentially accurate estimate on one diagonal, since a qualitative uniform remainder does not give that rate.

Ran `python -B -I -X utf8 check.py` to test the combinatorial charging and Hessian calculations. The global lower bound remains open.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
