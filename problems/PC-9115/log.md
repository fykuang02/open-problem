# PC-9115 · Research record

The starting point was the difference between a smoothed pooled conditional mean in [Janus, Eq. (9)](https://arxiv.org/pdf/1003.2569) and the sample-first ensemble in the question. Conditional variance alone does not force a particular curve. A link field can favor competing states without a fluctuation at the central point. The pressure test in [Itoi, Mukaida and Tasaki](https://arxiv.org/pdf/2310.04775) motivated separating the roles of the source and the hard constraint. The [recent excitation analysis](https://arxiv.org/pdf/2606.07197) concerns another order of limits.

The main hurdle was a lower bound on small-bin partition functions without assuming that the spin distribution is continuous. Following one replica through a prefix sweep gives a finite surface cost to reach each smaller absolute overlap. A positive spin-field secant and the replacement inequality then supply an adequate high-overlap starting set, including in samples with small bin weights. The susceptibility argument needs these bounds at both endpoints in the zero sector. The Gibbs interpretation uses random joint states under stationarity and does not assume that all realizations arise in a specified periodic metastate.

The test explicitly inverts the prefix map using its length, checks a finite partition-function inequality and integrates the exact conditional variance independently. Larger cubes are used only for geometric checks. I have no thermodynamic numerical estimate of the jump, and no proof that a link-field discontinuity implies a nonconstant zero-field curve.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
