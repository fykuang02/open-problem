# PC-14221 research log

2026-12-27. Compared [the problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014221/) with [Table I, Fig. 4 and the supplement](https://arxiv.org/pdf/2410.07355), [high-resolution SHG](https://arxiv.org/pdf/2111.13062) and [the later prompt versus delayed comparison](https://arxiv.org/pdf/2601.05372). No same-problem submission found in the batch search.

I noticed the starred widths and separate spectrometer configurations. I derived a time-width exclusion using only log-concavity, then bounded how much extra selected light can defeat it. A separate lifetime-subtracted rate budget tests unsaturated mechanisms without borrowing the external linewidths. The [numerical check](check_output.txt) uses nominal conditional thresholds and a second sensitivity scenario. The turnover times were not estimated from plot pixels. Microscopic assignment needs matched measurements.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
