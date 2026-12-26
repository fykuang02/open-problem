# PC-15758 research record

2026-12-27. Read the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015758/), [Dettmann's survey](https://arxiv.org/pdf/1402.7010), [Krapivsky and Redner](https://arxiv.org/abs/cond-mat/9612037), and the scope of the [finite-horizon](https://arxiv.org/abs/1812.01174) and [thermostatted](https://math.umd.edu/~dolgop/LorLog3.pdf) results. No prior same-question submission was identified.

I separated the contribution of a small angular set of unscattered starts from the fixed-speed collision ensemble. In the latter, the perpendicular projection of an outgoing arc gives a simple area measure. The first neighboring disk and the far wall of its corridor determine the leading triangle in angle and offset. Reversal of the continuous flux gives a weak one-step estimate without assuming independence.

Ran `python -B -I -X utf8 check.py` with NumPy. The grid covers a specified positive-angle window near one oriented tip. Direct minimization of the parabolic distances tests the predicted scaled area. It does not test complement bounds or a long-run velocity law.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
