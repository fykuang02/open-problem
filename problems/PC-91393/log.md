# Research summary for PC-91393

Compared the proposal and the related Commons work linked in the [note](README.md). A one-sided second-order estimate in the transient finite-bubble regime.

If the discrete return probabilities satisfy $\sum j p_j<\infty$, then $\liminf_{t\to\infty}t^2(\lambda_c(t)-g/t)\ge g^2\sum_{y\ne o}h_y^2(1-h_y)/(1+h_y)>0$, where $h_y$ is the eventual hitting probability.

No matching second-order upper bound or independent proof of the general survival statement is claimed. See the [finite test](check.py) and [its output](check_output.txt).
