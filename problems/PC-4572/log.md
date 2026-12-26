# PC-4572 research record

2026-12-26. Checked the expert statement, accepted list and GitHub history. No earlier same-problem entry was found. I used the zero-density pendulum orbit of arXiv:2401.06848 and consulted the abstract of arXiv:2504.12472 on TDVP leakage.

I first considered comparing a point on the orbit to the global density of states. A comparison only with that density cannot detect an on-orbit versus off-orbit difference. In the bright and dark basis I found an equal-energy comparison family near the dark state and included symmetry projection. The resulting contrast comes from the broad energy envelope. It does not diagnose a tower or prove local ETH.

The controls were then moved arbitrarily close to the bright crossing by varying a relative phase, which preserves the mean energy. To convert the Gaussian shell mass into an eigenstate count I used a two-parameter Gram estimate. I checked the difference between an individual diagonal bound and a trace bound on a degenerate eigenspace. Only the individual bound scales as the inverse length here. For local observables I combined the extensive count with an exponential rarity bound, leaving a conditional thermalization result.

Ran `python -B -I -X utf8 check.py` with NumPy on rings at ranges 1 to 5. At range 4 the bright and unprojected control variances per site were 0.31250000 and 0.26250000, the trace value was 0.22222222 and the projective velocity Gram determinant was 0.01562500. The script also shows the size of finite-volume parity corrections. A second review checked the exact scope of the statement on distinct energies.
