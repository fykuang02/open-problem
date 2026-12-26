# PC-7151 research record

Checked the normalization of the full-chain equation, the independent data assumption and the resonant operator in Vassilev and Wu. The proposed invariant mixtures address sensitivity to input statistics. To avoid losses near acoustic aliases I kept the final discrete difference in the cubic term. The logarithmic choice of wave amplitudes balances normalization and weak nonlinearity, including polynomial volume scalings. Rechecked the small-divisor inequality by its geometric-sum identity and the inverse on odd, even and highly composite rings. The numerical profile is truncated and is only a diagnostic of the analytic construction.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
