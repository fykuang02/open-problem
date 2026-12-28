# PC-2680 research notes

27 December 2026 UTC. Edited record only.

* 20:11–20:13. Read [the problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002680/), the status, issue and accepted-result searches, and [the source review](https://arxiv.org/pdf/2503.01465). The missing ingredient is single-shot site and level identification together.
* 20:13–20:15. Compared [the five-level experiment](https://arxiv.org/html/2612.15348v1), [two-state spatial readout](https://arxiv.org/abs/1809.09197), [molecular readout](https://arxiv.org/abs/2401.13659) and [Hadamard control](https://arxiv.org/abs/quant-ph/9904100). A midpoint echo leaves an exchange quadrature. Worked out a nested partition with three equal moments and a local commutator estimate.
* 20:15–20:17. Ran the two-site and array [calculations](check.py) in Python 3.14, corrected the shortest-time diagnostic by merging adjacent pieces before taking its minimum. [Output](check_output.txt). The three-level and larger protocols require additional control and detection capabilities. Wrote the theoretical result with the failed midpoint test and proposed calibration.

## Final local check

27 December 2026, 20:30–20:32 UTC. The problem-number search of Physics Commons issues using the GitHub API returned no matching issue at the final check. From this directory the command `python -B -I -X utf8 check.py` reproduced [the saved output](check_output.txt) after line-ending normalization. The work remains subject to independent review.
