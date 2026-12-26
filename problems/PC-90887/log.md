# PC-90887 research record

2026-12-27. I compared the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090887/) with [Cancès et al.](https://arxiv.org/pdf/2611.21431#page=23) and the manuscript in [Haoyu Sun, #8582](https://github.com/OpenRSI-Foundation/physics-commons/issues/8582). That manuscript supplies the exponential regularity input. I checked the operator class, moving coordinates and vector-valued analyticity in [Jecko and Noûs](https://arxiv.org/pdf/2104.14181#page=19) and [semianalytic curve selection](https://www.numdam.org/article/PSMIR_1986___4_29_0.pdf#page=13).

I compared weighted and unweighted twisted slices along analytic arcs to avoid a uniform lower bound on the density. Multiplying the slice by a quadratic polynomial before twisting is enough to integrate the unrestricted second coordinate. The proof localizes potential failure to infinity and nuclear sites of zero density. The constants are local, so this is not a global compactness proof.

The [test](check.py) checks arc orders, finite conditional marginal identities and the integrability threshold. See the [output](check_output.txt) and the [proof](README.md).

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
