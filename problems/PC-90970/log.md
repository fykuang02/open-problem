# PC-90970 research record

2026-12-27. Checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090970/) and the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8670). No independent same-question submission was identified. Read the related optimization settings in [2101.05396](https://arxiv.org/abs/2101.05396), [2310.19622](https://arxiv.org/abs/2310.19622) and [2501.19124](https://arxiv.org/abs/2501.19124).

The starting loss identity suggested testing the determinant current near its ideal hot and cold values. The stiffness bounds force opposite signs of acceleration on the two mismatched tails. Periodic testing then confines the determinant, which produces the lower bound with no restriction on the temperature schedule. An inverse construction with two fixed-duration ramps gives the other direction.

Ran `python -B -I -X utf8 check.py` with NumPy. Gauss-Legendre quadrature tests the reconstructed stiffness and compares the exact loss identity with the original power functional. These checks do not identify a sharp coefficient or compare the two optima at any particular damping.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
