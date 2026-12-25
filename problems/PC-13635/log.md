# Work log for PC-13635

- 2026-12-25T18:35+08:00 Reviewed the open statistical-physics catalog, the finite-range pair question and its references. The batch issue search for this number at 18:35:51 returned no matches.
- 2026-12-25T18:36+08:00 Consulted the KLS question and the papers on extension of finite marginals. Focused on finite dependence and exact preservation of zero pair entries.
- 2026-12-25T18:40+08:00 Ran `python -I -B check.py` for five window sizes. At side 11 the vertical pair coefficients were 15/26 and 27/338. Exact inversion gave 1/3 density and 1/5 vertical joint probability.
- 2026-12-25T18:41+08:00 Wrote the finite tests and the thinning radius bound. Checked that the half-filling alternating case is excluded and deterministic endpoints are retained. General longer-range boundary feasibility remains open.
