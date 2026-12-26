# Local research record for PC-15369

26 December 2026. Read the batch21 Commons statement and [Rampp, Moessner and Claeys](https://arxiv.org/pdf/2210.13490) for the light-cone convention, MCS and paths. I checked [Huang et al.](https://arxiv.org/pdf/2308.16179) for the full transfer picture, and compared the earlier local PC-15368 generalized-eigenspace calculation. The present result controls the whole channel in trace norm including feedback outside the MCS. It does not assume minimal algebraic multiplicity of a subleading eigenvalue.

I tested two possible sources of error in a second-order treatment. In each direction of coupling the folded pairing forces a product of two one-replica escape amplitudes. A sum over a common initial distribution has lifetime at most width divided by the escape probability. This removes explicit duration growth from the feedback estimate. Conditional vacuum tests give geometric jump tails to leading order. The one-step truncation consequently loses a finite local-dimension factor.

The code independently builds the Pauli transfer by successive collisions. It checks both same-side channel norms against reshuffling, all endpoint tests and normalized endpoint mixtures at width three, jump tails and saturation for each allowed starting point. At width two it compares unprojected propagation at a kinetic time with a compressed matrix power and verifies the latter using the two relevant renewal probabilities. These are checks of normalization and the mechanism. No finite sample certifies maximal chaos at all widths, a uniform gap or uniform convergence in the infinite-time limit at fixed perturbation. The displayed limits in README.md specify where the result applies.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
