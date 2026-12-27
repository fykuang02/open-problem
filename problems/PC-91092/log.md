# PC-91092 research record

The [official question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091092/) lists expert review. The all-state search found [proposal #9606](https://github.com/OpenRSI-Foundation/physics-commons/issues/9606). Its [fixed proof](https://github.com/DelicateNorman/entire-chern-projector/blob/4a9bb5a062fb5e7679ae53340e05bdc1acf0d829/proof.tex) constructs a twisted frame and gives a threshold by curvature. The [new argument](README.md) instead derives a quadratic-growth frame from any putative Gaussian projector by removing an entire scalar gauge.

The literature check included [Bezrukavnikov and Kapustin](https://arxiv.org/abs/1808.07602), [Toft on Zak transforms](https://arxiv.org/abs/1705.10619) and the [line-bundle Oka principle](https://users.fmf.uni-lj.si/forstneric/papers/2020Approximation.pdf#page=41). An abstract nowhere-zero frame alone leaves the size of its imaginary translates uncontrolled. The trace of the Levi matrix gives tempered forcing and the antisymmetric mixed entry excludes all transverse dependence of the non-tempered Fourier remainder. A separate argument uses the integer marginal condition to exclude finite Gaussian packets. The unrestricted orthonormal-window problem remains open.

Run `python -I -B -X utf8 check.py` with SymPy. The [script](check.py) verifies the two Fourier differential identities, and a two-shift example where cancellation of the first harmonic leaves a nonzero second harmonic. [Output](check_output.txt) gives the values from Gaussian integration compared with numerical periodization. These checks do not prove the general analytic estimates. No full session transcript is included.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
