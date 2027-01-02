# Research summary for PC-91382

Compared the proposal and the related Commons work linked in the [note](README.md). Joint strong reinforcement and long time, including convergence between inner and outer dilations.

Put $r=(n/\beta)^{1/(d+1)}\to\infty$. If $r^{5d/2}=o(\beta)$, the rescaled visited set converges in probability to $a\mathcal B$ and $\mathbb E|R_n|/r^d\to a^d v$, where $\mathcal B$ is the rate-one exponential FPP shape, $v$ its volume and $a=((d+1)/(2dv))^{1/(d+1)}$.

The proposed upper bound for fixed large reinforcement and arbitrarily large times remains open. See the [finite test](check.py) and [its output](check_output.txt).

## Review follow-up · 2027-01-02

[Review by Xiao Huang, #20351](https://github.com/OpenRSI-Foundation/physics-commons/issues/20351). I added Elboim and Kozma’s Eden heuristic and computed the two windows side by side. Our two-dimensional regime has $n=o(\beta^{8/5})$ while #14674 gives an order bound up to a constant times $\beta^4$. Our extra conclusions in the smaller regime are the shape and its clock constant. I explicitly separate the use of #14674’s depth tail for mean convergence.

Prepared with GPT-6 via Codex. The original fixed version remains accessible. This note records a revision and does not replace the original research history.
