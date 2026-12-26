# PC-15757 research record

2026-12-27. Read the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015757/), [Dettmann's Eq. (35)](https://arxiv.org/pdf/1402.7010) and [NSV Theorem 1 and Sec. 8](https://arxiv.org/pdf/1210.2231). No same-problem submission was identified in the batch search. NSV state the predicted following-flight scale as Conjecture C and discuss the expected penetration depth. The present proof combines a tangential Fourier bound with a stationary flux bound on shallow grazing collisions and a compactness argument past the opposite slab boundary.

Ran `python -B -I -X utf8 check.py` using NumPy with a fixed seed. A straight continuation at a selected positive-width slab samples the exact conditional velocity law in dimension three. The code records first impacts within a finite search distance and reports scaled medians only on hits. It tests the depth and reflected normal velocity, without estimating full transport. Higher-lag contributions and a central limit theorem are not inferred from this experiment.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
