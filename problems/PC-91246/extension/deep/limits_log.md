# Shape endpoint extensions to the deep-barrier result

Selected technical record, 28 December 2026 UTC, supplementing the [fixed-shape log](log.md).

- 19:54–19:56. Separated the constant contribution to the reciprocal current and investigated shrinking uphill widths. Reduced the limiting top and bottom projections. Checked the algebra of the limiting rational expression in the attenuation and the positive long-branch root using SymPy.
- 19:56–19:58. Derived the [crossover law and the endpoint scalings](shrinking.md), with separate derivative estimates for vanishing and divergent products of height and uphill width.
- 19:58–20:00. Treated [nearly symmetric potentials](symmetric.md) by cancellation in the difference of the two slow-mode contributions and, for bounded rates, differentiation in branch coordinates.
- 20:00. Ran [check_limits.py](check_limits.py) with Python 3.14.0 and mpmath 1.3.0. Repeated the run twice and compared the [saved result](limits_output.txt). The script imports [check.py](check.py) from the same directory. Use `python -B -I -X utf8 check_limits.py` there.

The checks compare the reciprocal-current law at two inputs, track a local stationary point in the small-product scaling and test derivative signs at very small asymmetry. They do not provide numerical certification of a uniform threshold. The all-height question remains open.
