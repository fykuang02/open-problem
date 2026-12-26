# PC-11345 research log

2026-12-26. Read the [card](https://openrsi.foundation/openrsi-physics/commons/p/PC-011345/), [branch spectra](https://arxiv.org/pdf/2602.14892), [sector comparison](https://arxiv.org/pdf/2603.08650), [anisotropy study](https://arxiv.org/abs/2612.23143) and [earlier spectral calculation](https://arxiv.org/abs/2209.00739). No earlier tracker solution for the same problem was found.

I asked whether a difference at nonzero frequency could survive equality of all local reduced states. Odd moments are local commutators. Bounding their growth gave an exponential moment and hence uniqueness of the weighted spectral limit. This also yielded a convergent polynomial lower-edge test. I kept the positivity and stationarity hypotheses explicit because they are not automatic for a metastable variational state.

[The code](check.py) checks direct moments, a full-star identity and an orthogonalized six-step hierarchy. [The output](check_output.txt) highlights the strong dependence of the accessible M intensity on shape at fixed area. These small tori test the method without assuming that their ground states reproduce either cylinder branch.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
