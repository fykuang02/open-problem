# PC-91029 research record

Compared [#9177](https://github.com/OpenRSI-Foundation/physics-commons/issues/9177), including its homogeneous benchmarks in the source TeX, and checked Reeb and Wolf's [dimension-bound setting](https://arxiv.org/abs/1304.0036). The probability constraint is specific to the three-spin ring. The test uses Taylor bounds with a geometric tail, including the split-root case.

The project statement, status table, proposal and all-state issue search were checked. Local tests run with `python -B -I -X utf8 check.py` in the study directory. This work log summarizes the review and is not a full agent trajectory. External review is pending.

The final all-state search located [Qian, #10058](https://github.com/OpenRSI-Foundation/physics-commons/issues/10058) after the triangle analysis. I therefore restrict the claim to the new all-size box. I checked [Barahona and Mahjoub, Corollary 3.10](https://www.lamsade.dauphine.fr/~mahjoub/Papers/BM86.pdf) against the wheel and derived the gradient test, pair cancellation and homogeneous symmetrization. The added tests exhaust the elementary cut identities on small rings and check the energy derivative on an asymmetric example. They are independent of the analytical bound.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
