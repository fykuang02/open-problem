# Research record, PC-14235, 28 Dec 2026 UTC

- 16:41–16:42. Read the problem and the record for [Chen's #7508](https://github.com/OpenRSI-Foundation/physics-commons/issues/7508). Compared the uniform split-sea starting point with the finite-size literature.
- 16:47–16:51. Checked [Eliëns and Caux](https://arxiv.org/abs/1608.00378), [single-sea dispersion](https://arxiv.org/abs/1710.06348), the [infinite-wedge framework](https://arxiv.org/abs/math/0204305) and [Chen's manuscript](https://github.com/Schuture/physics-commons-solutions/blob/f51e3b89a762c36c9ee28972b78b159b1daee069/swarm/PC-014235/solution.md). Developed the neutral slot variation, midpoint corrections and conversion to current operators.
- 16:52–16:53. Implemented [the check](check.py) and ran it with Python 3.14.0 and NumPy 2.4.3. Compared the third coefficient and the two-edge mixed shift with direct solutions of the finite Bethe equations. Checked the diagonal current identity on 45 occupation configurations with exact rational arithmetic. Saved [the output](check_output.txt). Reviewed the [coordinate Bethe state](https://integrability.org/c_l_s_N.html) for the finite-size density-line test.
- 16:54–16:55. Wrote the assumptions, dual-norm Taylor bound, local representative on a fixed oscillator cutoff and density-line positions. Distinguished spectral matching from microscopic density-operator matching.
- 16:58. Added the strong-coupling check using total momentum. The order in inverse length keeps the quartic and finite-size terms alongside the gradient, so comparing just the gradient with a physical-density Hamiltonian would be misleading.

This is a partial analytic result assisted by Codex. The finite-size diagnostics illustrate convergence and do not certify the uniform bound or priority.
