# Work log · PC-11835

Times are UTC+8, 25 December 2026. This is a public task log, not a full session export.

- 16:53. Read the live founding entry and searched the community issue tracker for PC-11835. No corresponding accepted or prior result found.
- 16:54–16:55. Checked Pathak's defect-chain data and the energy-window mechanism of Zhang and Zhang. Selected the signed equal-time ratio. The variance of a row alone is insufficient because the repeated endpoint must be excluded. Plan an exact decomposition with both terms and test it by direct matrix multiplication.
- 16:56. Selected lengths 8 and 12 to keep both probe positions integral. Use the sector trace and a uniform exponential-moment bound to control how much the diagonal subtraction can screen the energy projection.

- 16:58. Ran python -B -I check.py. For L=12, Delta=0.55 the exchange-probe signed deviations at d=0 and d=1 are -0.00961366 and +0.0142091. All 16 sector/probe tests passed. Kept a conditional asymptotic statement because small sizes do not establish suppression of the collision term.
