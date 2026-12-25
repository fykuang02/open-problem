# PC-13930 · Research log

26 December 2026, UTC+8. Selected public work record.

- 04:52–04:54. Compared the posed threshold lifetime with the autocorrelation and the two-regime fit. The low-temperature Gibbs chain is a reversible spatial Markov chain. Selected a question about the duration of the early part of the signal that any proposed fit must accommodate.
- 04:54–04:56. Read McRoberts and Moessner, especially the limitations of the fit at low temperature, and checked related spin-wave literature. Derived a smooth-block estimate using equilibrium bond currents and tested whether orienting the linearization along the initial spin introduces a dependence error. Separated the frozen direction from the instantaneous spin at the origin to preserve spatial martingale cancellation.
- 04:56–04:59. Derived the scaling window by cutting off large wave numbers before taking the low-temperature limit. Checked the linear reference using a second Bessel integral. Refined the small-R quadrature mesh when the first comparison missed the 1e-9 agreement target. The two resolutions now agree throughout the reported range.

## Reproduction record

The linear ratio at R=256 was 0.79788344 compared with 0.79788456 in the scaling limit. The comparison does not diagnose soliton decay. Run `python -B -I -X utf8 check.py` in this directory. See [numerical and algebraic output](check_output.txt) and [selected tool records](trace/selected.jsonl).
