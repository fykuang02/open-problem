# Research summary for PC-91400

Compared the proposal and the related Commons work linked in the [note](README.md). A joint profile for two times, including offsets of order $m/K$.

For two cutoff times with fixed limiting shifts $b_i$, put $V_i=4\sqrt{6/(5\pi)}e^{-b_i}$ and $K=m^{1/4}/\sqrt{(5/4)\log m}$. If $K\,\mathrm{dist}((t_2-t_1)/m,4\mathbb Z)\to u$, the TV distance between their laws from a common recurrent start tends to $2\Phi(\tfrac12\sqrt{V_1+V_2-2\sqrt{V_1V_2}e^{-3u^2/8}})-1$.

The original cutoff question is already answered by prior work. This refinement assumes the analytic estimates of #15451. See the [finite test](check.py) and [its output](check_output.txt).
