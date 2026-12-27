# PC-8534 verification record

I checked the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-008534/) and the all-state issue search, which returned no same-number submission. I compared [Klausen and Kravitz, Section 5](https://arxiv.org/pdf/2602.12261) and the [stationary-arrow dichotomy](https://arxiv.org/abs/1612.00434) and [entropy results](https://arxiv.org/abs/1909.04816) of Chaika and Krishnan. The independent web in the source permits coalescence by a direct random walk argument. Here the finite dependence may extend across many rows.

I separated support in the past and future before comparing counts. The transport through the intervening gap need not be independent. I checked that the marked endpoint count works after arbitrary deletions of starts, that one-sided discrepancy alone gives a bounded transfer function, and that finite termination in an infinite basin is excluded by an expectation argument.

Run `python -I -B -X utf8 check.py`. The 7,164 partial maps give 150,444 interval tests. The extra endpoint is needed in 22,044 tests. The finite test does not show that general configurations admit the local choice required for uniqueness.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
