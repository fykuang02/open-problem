# Work log · PC-7510

- Reviewed the Randomstrasse statement, Wang's all-fields estimate and the rank-one perturbation approach. The global operator-norm bound in the two-spin summation stops at one half. High uniform field estimates alone leave open deterministic fields with many zero entries.
- Retained the local variance in the denominator of the Dirichlet form. Conditioning a signed vector of Gaussian fields on its common scalar gave simultaneous small-interval count bounds. A single threshold only yielded a small gain. Sorted several thresholds in a Gaussian comparison with a deterministic penalty set. This allows the sites carrying the penalty to depend on the matrix.
- Ran `python -B -I -X utf8 check.py`. The 110 rational thresholds gave a gain of 0.0002728483 rounded, larger than the required 0.000272. The smallest relative excess in the binomial test was about 0.00305. The five-spin heat-bath normalization check passed. See [output](check_output.txt).
- Included a clipping and coupling step because a bound on the stationary minimum mass with the original unbounded fields would not give the claimed time.
