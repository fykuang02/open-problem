# PC-10132 · Research log

26 December 2026, UTC+8. Selected record.

- 05:55–05:56. Checked existing submissions and the Pauli and spin normalizations in the question and source. Chose a charge-only comparison to isolate changes of sign between sizes.
- 05:56–05:57. Timed the shift-invert solver. A 16-site test was too expensive for a comparable sweep. Kept 8–14 sites with two exactly commensurate sizes.
- 05:57–06:02. Ran the field grid and added a second paired bootstrap for direct contrasts. At sizes 8 and 12 the full root was 2.290, compared with 2.790 for the block charge.
- 06:53 onwards. Audited the sign change at 2.5, size rounding and the interpretation of the percentile bands.

Run `python -B -I -X utf8 check.py` for the [stored results](check_output.txt).
