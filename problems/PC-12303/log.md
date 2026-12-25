# Work log for PC-12303

22 December 2026, UTC+8. Work overlapped with the rectangle problem on the same research run.

- 04:38–04:44. Identified the finite-width question and checked the posted statement and prior submissions. The free ends require an identification of the physical pressure. The sign of a single arbitrary torus Pfaffian would not suffice.
- 04:45–04:51. A parallel investigation developed a way of treating arbitrary fixed orders by comparison to a pair of currents with smooth transfer cutoff at an intermediate scale. The same reference is required on the two cylinders. Selected the four-node convention and identified the need for a separate uniform analyticity argument.
- 04:51–04:55. Checked the cancellation for higher current loops, the two-point multiplier and its sine correction, and the absence of a zero mode with horizontal antiperiodicity. A separate review located the isotropic plane inputs in Section 6 of the 2014 preprint by Giuliani, Mastropietro and Toninelli. The flux projection and finite-order matching were drafted in parallel.
- 04:55–04:59. Wrote the current comparison and the proof of a single analytic disk from plane bounds. To avoid requiring an unstated weighted estimate, grouped a fixed number of shells and propagated diameter moments using strict contraction of the rescaled external fields. Compared finite and infinite shell integrals by unfolding a spanning tree. Prepared a diagnostic using Wick probabilities and independent integer transfer matrices, and checked the kinetic normalization in the field norm.
- 04:59–05:02. Assembled the fixed-coupling proof. Reviewed independent checks of the signed flux construction, shell matching and loop cancellations, and checked the original sources for the problem. The issue search did not turn up an earlier submission for this problem. Checked both presentations of the Gaussian measure and made the constant rephasing explicit.
- 05:02–05:05. Replayed the two finite-width derivatives and the integer free-end transfer check. The saved output matched. Added exhaustive tests of the flux sign and run expansion on four small tori. Clarified which complex analyticity statement of the plane theorem is used and checked the independent first-derivative expansion. Prepared material for external review. No machine verification of the analytic part is claimed.

- 06:34–06:39. Reopened the analytic argument for a critical review. The scale-uniform analyticity language on p. 66 of GMT left room for ambiguity concerning absolute bounds on complex parameters. The real ratio estimates alone would not justify all the complex bounds. Rechecked the formulas for the field normalization, quartic coordinate, massless limit and real convergence. Repeated the all-state submission check.
- 06:39–06:49. Developed and cross-checked a second version using only the real positive running-coupling convergence estimate (6.78) as the infinite-trajectory input. Proved a contraction over a fixed number of steps for prescribed quartic histories, then used interpolation from a real segment. Checked the position moments of the two diagonal blocks, species phases, linear response of the increment and support restrictions. Replayed both finite tests. The recorded outputs were unchanged.

## Revision · 23 December 2026

[Plane recursion](plane.md) §§1–2 specifies the zero-mass input and gives the weighted-space proof of the multi-step contraction. [Uniform estimate](uniform.md) §§1, 2 and 5 specify both cutoffs, the first three integrations, the normalization and the comparison with GMT. The programs and recorded outputs are unchanged.

The [tool extract](trace/README.md) was selected from the original research run. This revision note was written separately during the response to review.
