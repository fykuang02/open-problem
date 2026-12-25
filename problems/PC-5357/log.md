# Research log
UTC+08, 25 December 2026. These are public work records for an AI-assisted partial result.

- 16:55:55 — Screened the three-site process against the live collection and prior-issue search. Checked the filling-transition and freezing papers. The target is a sign change, so a bound on the small-wave-number relaxation alone is insufficient. Testing the signed correlation with compactly supported weights and a conserved low-frequency mode.
- 17:02:32 — The low-frequency test now uses a compact C^1 polynomial bump and its first two coordinate moments. The upper estimate combines reversibility and the exact mobility coefficient 1/8. A crossing estimate needs a lower bound on positive offsite mass, obtained from the one-site spectral defect. Checked the first-zero convention against Pozderac et al. Fig. 6 discussion.
- 17:03:47 — Ran python -B check.py. Exact one-site Dirichlet form 3/4 and squared drift norm 27/32. The proof only uses the coarser bound 4. Verified window estimates for M through 128, and checked the two-frequency inversion needed to condition the two conserved totals before taking the infinite-volume limit.
