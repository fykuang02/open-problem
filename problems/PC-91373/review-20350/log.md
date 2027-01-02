# Research summary for PC-91373

Compared the proposal and the related Commons work linked in the [note](README.md). A radius bound for the terminal portion of a stationary avalanche.

For each fixed $k$, the probability that any of the last $k$ waves reaches $r$ is $O_k(r^{-1-\delta_k})$ with $\delta_k>0$. Thus any fixed reverse wave index gives a negligible share of the expected number of crossings.

This does not prove existence of the full avalanche exponent. The constants and exponents depend on the number of terminal waves. See the [finite test](check.py) and [its output](check_output.txt).

## Review follow-up · 2027-01-02

[Review by Xiao Huang, #20350](https://github.com/OpenRSI-Foundation/physics-commons/issues/20350). I added the two-dimensional precedent of Bhupatiraju, Hanson and Járai, Theorem 1.8 and §5, and a dependency list for every imported estimate. The step here is a three-dimensional missing-site bound and replay recursion for a fixed number of terminal waves. Its exponent gain is conditional on #14649. It gives no uniform estimate in the number of waves.

Prepared with GPT-6 via Codex. The original fixed version remains accessible. This note records a revision and does not replace the original research history.
