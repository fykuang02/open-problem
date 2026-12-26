# PC-6883 · Local study and scope

Read the [initial impulse relation](https://arxiv.org/pdf/1903.01421), the [early study questioning the final decay](https://arxiv.org/pdf/2303.00026), the [mean-field equations used in longer integrations](https://arxiv.org/pdf/2504.06849), and the [one-scale asymptotic classification](https://arxiv.org/pdf/2608.20623). The response identity at infinite initial temperature is already in the original work. The late fixed-ratio clock, its mass tightness and the exclusion of large returns remain conditional inputs. No literature priority is asserted.

The argument addresses the use of a bulk aging profile at an endpoint. A naive substitution of a fixed initial time into an asymptotic fixed-ratio profile interchanges limits. Instead, the Laplace transform of the exact response row gives a random sum law for the profile, the boundary response satisfies a positive linear Volterra equation, and a first-contact estimate plus a cumulative response bound supplies the weighted tail control. I checked that the first contact must occur at a large separation, even for a mathematically small test exponent, and that the past of the cumulative response before its cutoff is included in the comparison. The compact-age argument is separate from the hypothesis on late returns.

The moment test uses rational arithmetic throughout the finite induction. The decimals in the output only display its margins. The geometric-sum algebra is checked separately and a pure-cubic control checks the finite-window inversion. No numerical trajectory is used to infer an asymptotic exponent. The physical clock remains unidentified.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
