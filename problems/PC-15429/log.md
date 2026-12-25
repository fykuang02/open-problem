# Research log · PC-15429

26 December 2026, UTC+8. Selected work record.

- 04:55–04:59. Checked the spin and field normalization, the product ensemble and the two signed signals against the accepted manuscript. Examined the energy projection and slow Fourier modes.
- 05:04–05:05. Separated first passage at early time from a possible late return and derived the curvature and plateau estimates. Implemented the oscillating-product correction.
- 05:06–05:08. Checked the trace variance and both signals by direct evolution and spectral sums. Tested two energy selections and added the separate mode bracket. Limited the numerical claim to sign changes.

## Reproduction record

Run `python -B -I -X utf8 check.py`. At length 10 the central selection gives roots near 0.48482 and 7.13114 in the two signals. The search checks sign changes and does not certify first passage on a continuous interval. See [recorded output](check_output.txt) and [selected tool records](trace/selected.jsonl).
