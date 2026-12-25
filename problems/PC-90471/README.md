# Continuous occupation monitoring at every positive rate

Partial answer to [PC-90471](https://openrsi.foundation/openrsi-physics/commons/p/PC-090471/). We improve the known general upper bound for the expected trajectory entropy by removing a logarithm. **A bound independent of interval length at every fixed rate remains open.**

## Statement

Use the exact normalized Itô process of the problem, with real independent standard Wiener processes, hopping strength $J>0$, monitoring coefficient $\sqrt\gamma$, $\gamma>0$ and the alternating occupation state on an even ring $L\ge4$. More generally any half-filled occupation vector works. Take a nonempty proper interval and let $\ell$ be the smaller of its length and that of its complement. Put
$$
 T=1+\gamma t,\quad M_T=1+\log\min(\ell,T),\quad M_*=1+\log\ell .
$$
At every deterministic time, writing $S_\alpha$ for its trajectory Rényi entropy with natural logarithms and $S_1$ for its von Neumann entropy, we prove
$$
 \mathbb E S_\alpha\le C_{\alpha,J/\gamma}
 \begin{cases}
 M_T &\alpha>1/2,\\
 M_T^2 &\alpha=1/2,\\
 \min\{\ell^{1-2\alpha}, T^{1-2\alpha}(1+\log T)^{2\alpha}\} &0<\alpha<1/2.
 \end{cases}
$$
For $\alpha>1/2$ let $\beta=\min(\alpha,1)$. We also give the upper tail
$$
 \Pr\{S_\alpha>C[M_T+q\min(M_*,M_T+q)^{1-\beta/2}]\}\le e^{-q},\qquad q\ge1 .
$$
Here $C$ has the same parameter dependence. This tail is measured above an upper envelope. It is not an estimate of variance about the actual mean. All expectations concern entropy **after conditioning on the record**. No time limit or interchange of limits is required.

## Proof guide

* [Frames](frames.md) derives the stochastic equation and the corrected window. [Dissipation](dissipation.md) computes the drift of a regularized log determinant. The cancellation of the term linear in the commutator error uses all sites.
* [Windows](windows.md) proves the support inequality via a moving graph projection. The resulting differential inequality has a maximum principle in the regularization parameter. This controls a whole range of Schatten norms below two.
* [Intervals](intervals.md) proves the single logarithm by a bounded-overlap sum. For the lower orders an oblique projection gives an additional time-dependent bound on the singular-value tail. Section I5 uses the elementary matrix inequality proved in Section 5 of [Tails](tails.md), before (T13). That file gives the stronger probability bounds by jointly controlling the noise of windows at different scales.
* [A static obstruction](obstruction.md) shows that even the sharp scale dependence of the individual-window bound allows logarithmic von Neumann entropy and squared-logarithmic half-order entropy. It does not give a lower bound for the actual trajectories.

## Scope relative to previous work

[Qian and Yu, issue 4228](https://github.com/OpenRSI-Foundation/physics-commons/issues/4228) introduced the corrected density used here in [Section 4](https://github.com/QingyunQian/OpenProblemHunter/blob/610963dbb28ee43cac2f3c23165feba5c4c56074/problems/PC-090471-monitored-fermions/proof.md) and gave an all-rate late-time bound of order $\log^2 L$. [Titov, issue 4251](https://github.com/OpenRSI-Foundation/physics-commons/issues/4251) developed the [finite-time smooth-charge estimate in Section 3](https://github.com/DTitovAI/physics-commons-research/blob/7d4680a01c0878e8107f5ec1f7d69f772cc8a64a/pc-90471-marked-returns/proof.md). That argument controls variance on a scale and incurs a second logarithm in the entropy conversion. Both submissions also prove constant bounds for strong monitoring. The present result does not improve their strong-rate thresholds. We use a singular-value potential to bound the entropy at each scale, retaining the time cutoff.

For the monitored model see [Cao, Tilloy and De Luca](https://arxiv.org/abs/1804.04638), the [original problem submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/3696) and the related [Open Quantum Problems B21](https://openquantumproblems.com/p/B21). The field-theory prediction and the difficulty of distinguishing an extended crossover from a critical regime are discussed in [Niederegger et al.](https://arxiv.org/pdf/2510.19459#page=2). See also [Fava et al.](https://arxiv.org/abs/2407.08045) for the role of conserved charge, and [Alberton, Buchhold and Diehl](https://arxiv.org/abs/2005.09722) for an earlier interpretation. The proof does not assume a field theory.

## Checks

With Python 3 and NumPy run `python -I -B verify.py` in this directory. The [script](verify.py) checks the frame drift against the projector equation, expands the potential drift two ways, tests the localization lemma on supports of different lengths and checks the singular values and oblique projection identities. It includes exactly diagonal states and rank-deficient windows. The [reference output](verification.txt) records the residuals, which may vary slightly with linear algebra libraries. These finite checks are supplementary to the proof. There is no official checker for this problem. See the [work log](log.md).
