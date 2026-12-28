# PC-90872 research record

28 December 2026 UTC. Technical milestones and tests.

- 15:41–15:43. Checked [Ma's proposal #7235](https://github.com/OpenRSI-Foundation/physics-commons/issues/7235), [the fixed paper from #7990](https://github.com/DavetheSlayer/physics-commons-solutions/blob/0b316d4faa5c7a158d19a94d7e854ffc771f4dfc/pc-90872/proof.md) and [the lattice anisotropy study](https://arxiv.org/abs/2503.14466). [#9712](https://github.com/OpenRSI-Foundation/physics-commons/issues/9712) is an unrelated cross-mention.
- 15:50–15:51. Developed the nonlinear flux estimate, one-block Gaussian approximation and local order comparison. Formulated the stationary charge recursion and the stopping rule at first support contact.
- 15:51–15:53. Explored weight tables with NumPy 2.4.3 and SciPy 1.17.1. Rounded the four charges and checked the rational inequalities in the supplied script. An initial intercept of 0.7735 was too low at the active endpoint. The corrected intercept 0.774 passed both endpoints at 15:52:50. The script also checked 2,888 rational edge identities.
- 15:53–15:55. Compared the [equilibrium complex shift](https://haltasaki.github.io/OL/ATSP/pdf/ATSP_2DXY_4.pdf) and used stationarity to estimate its error by a single-site score bound. Recorded the two stationary results and the finite-time estimate. No long-time or low-temperature simulation enters the claims.
