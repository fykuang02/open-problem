# PC-15761 research record

2026-12-27. Read the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015761/) and [Dettmann's survey](https://arxiv.org/abs/1402.7010). The batch search identified no prior same-problem contribution. [Demers on small holes](https://faculty.fairfield.edu/mdemers/research/2013.06.28.IH.holes.3.pdf) treats a different opening. I used the unbounded gas up to exit.

Checked the functional limit in [Dolgopyat and Chernov](https://math.umd.edu/~dolgop/LorLog3.pdf), branch constancy and moment bounds in [Melbourne, Pène and Terhesiu](https://arxiv.org/pdf/2108.13748), and two-sided continuity estimates in [Pène and Terhesiu](https://arxiv.org/pdf/2302.04254). The additional argument uses words at returns, clock truncation only for the upper survival bound, and a central endpoint condition for the opposite inequality. It distinguishes the two long-time exponential envelopes from the window-scale Brownian approximation.

Ran `python -B -I -X utf8 check.py` with NumPy and SciPy. For independent axial jumps with specified signed length probabilities proportional to the inverse cube, the truncated covariance per coordinate through cutoff n is asymptotic to log(n) divided by twice zeta(3). The Gaussian covariance at the square-root n log n normalization is consequently 1/(4 zeta(3)) per collision and 1/(4 zeta(2)) per unit time. The tilted finite transition matrix tests the resulting factor of two in the escape law. This benchmark does not test the dynamical inputs. Exact fixed-size exponents in the positive-curvature gas remain open here.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
