# PC-9116 research record

I checked [the integral estimator](https://arxiv.org/pdf/1803.02264) and [the local pair moments and unbiased replica combinations](https://arxiv.org/pdf/2306.04591). The latter motivate a cost bound robust to the distribution of conditional correlations. I first optimized a fixed replica count using the conditional variance. A law with a small fraction of strongly correlated environments makes that allocation expensive. Using independent batches for screening and multiplication gives telescoping expectations and confines the main variance to a few nearby thresholds for each signal size.

The deterministic calculation evolves the full 64-state generator of a small open ladder and checks estimators against exact binomial summation. The ladder is a test of the estimator and sign convention. No three-dimensional late-time data have been generated. Proof budgets include large worst-case constants, and the calculations sum over the distributions without running those budgets. The lower bound uses a sign-only experiment and need not describe a simulation with many pairs per box. The issue of extrapolating through the Josephson crossover is separate from this measurement bound.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
