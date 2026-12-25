# Research log · PC-8864

26 December 2026, UTC+8. Selected work record.

- 04:53–04:59. Compared the seeded geometry with avalanche studies and derived the central-bond comparison and truncation argument.
- 05:01–05:03. Checked the 50-level spectral-midpoint convention. Ran the gap, triangular filter, entropy and local evolution tests. Added a correction for static polarization within each field realization.
- 05:03–05:05. Audited the sector trace penalty, the fully polarized obstruction and the distinction between a submaximal entropy and failure of local thermal predictions.

## Reproduction record

On the 12-site chain with a 4-site weak segment, the sample mean entropy ratio 0.22339 lies below the 0.71763 ceiling. Added the single-gap convention for a spectral endpoint and kept the narrow-shell condition for interpreting the variance. Run `python -B -I -X utf8 check.py` in this directory. See [numerical and algebraic output](check_output.txt) and [selected tool records](trace/selected.jsonl).
