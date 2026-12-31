# Research summary for PC-91373

Compared the proposal and the related Commons work linked in the [note](README.md). A radius bound for the terminal portion of a stationary avalanche.

For each fixed $k$, the probability that any of the last $k$ waves reaches $r$ is $O_k(r^{-1-\delta_k})$ with $\delta_k>0$. Thus any fixed reverse wave index gives a negligible share of the expected number of crossings.

This does not prove existence of the full avalanche exponent. The constants and exponents depend on the number of terminal waves. See the [finite test](check.py) and [its output](check_output.txt).
