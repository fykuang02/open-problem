# Work log

2026-12-25T16:53+08:00 — Screened Physics Commons using Python. Read the full Founding Collection statement and its source list, checked the current contributions index and found no accepted entries for this number. Selected the expert-review problem to test for an analytic early-time pairing signal.

2026-12-25T16:56:40+08:00 — Opened the project page (HTTP 200), Yang, Anand & Nielsen and Nielsen's two-hole reference. No prior issue appeared in a search of all issue states. Tested the shortest-path terms by hand. In the ordered spin representation the same and opposite first hops have different connected rung costs. A single-site pairing observable misses the outer tail, so the calculation now also targets arbitrary fixed separation cutoffs.

2026-12-25T17:00:48+08:00 — Derived the opposite-hop correction from the variance of the interval in which both initially empty sites carry spins. It predicts B₂ = 1/18 and B₃ = 43/1440. Wrote a separate five-rung fixed-site calculation using powers of the integer matrix 4H, with hopping set to one. Ran python -I check.py. At J = α = 1, the three cutoff excesses gave leading coefficients 1/16, 1/48, 43/3840, as predicted. Also checked the Ising limit, α = 1/2 and J = 2 with α = 3/2.

2026-12-25T17:03:07+08:00 — For the weak-exchange interval, a direct norm sum over spin-flip terms grows linearly with the box length. Projecting onto the initial core pattern makes different flip outputs orthogonal and gives a quadratic probability error of order (α J s)²(R+1). Checked that one extra slot beyond either edge covers every changed Ising bond, and used the hopping-series tail for the box error. This yields an o(α^(-2/3)) time window at fixed couplings.
