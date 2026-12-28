# PC-90563 research log

2026-12-28 UTC. Selected technical record for an extension of the fixed-density theorem.

- 12:39–12:40. Read the proposal, direct issue search, accepted summary and pinned [proof of #4263](https://github.com/DTitovAI/physics-commons-research/blob/7ba8e5e2f10f3a188b8cf7e97a592d9479ac8ac5/proposal-4132-open-pxp/proof.md). The prior work explicitly separated simultaneous edge limits from iterated limits. Searched the web for “PXP leakage forward scattering shell residual open boundaries scaling Pandey Bar Lev 2026” and the identifiers [2611.36263](https://arxiv.org/abs/2611.36263) and [1806.10933](https://arxiv.org/abs/1806.10933). Retried display as plain text. This targeted search was non-exhaustive.
- 12:40–12:41. Defined the marked coefficient test at both ends. At the dense edge the terminal series shares the singular column of the ordinary transition matrix. The check uses exact move counts for small chains and a separate sum over last cuts.
- 12:41:12. A direct check caught a factor of two in the test's expected value of the first nontrivial residual. Corrected it using the second shell weight M(M−1)/2+1/4. Reran `python -B -I -X utf8 check.py` at 12:41:19 and recorded stdout. All exact tests passed through 18 sites.
- 12:41–12:42. Wrote the coefficient recurrence and the single- and double-cut expansions. Checked the terminal contribution separately and specified the square-root fluctuation laws. No time-dependent observable was extrapolated.
- 12:58:51. Extended the check to the penultimate residual by summing all two-cut configurations and the exceptional vacancy. Reran the same command and saved stdout. The estimate at 800 cells was 0.31948 against the predicted limit 0.32120.
