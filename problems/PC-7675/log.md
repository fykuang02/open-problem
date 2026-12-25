# PC-7675 · Research log

26 December 2026, UTC+8. Selected record.

- 05:57–05:58. Reviewed Appendix C and Sec. S8. Used the squared-amplitude countdown and occupation equations to make reflection explicit. The first empty site at a block endpoint has zero availability, so direct inversion in angles would be singular.
- 05:58–06:01. Located a sign change numerically after varying the central-to-edge amplitude ratio. Changed independent variable to the square root of the vacancy probability and derived a unified reflection reduction for radii 3 and 4. Tested interval boxes. Replaced a coarse initial bound on the first empty amplitude by a quadratic barrier.
- 06:54–06:55. Finished the integer enclosure and verified both endpoint signs and a cover of each parameter interval. Periods enclosed near 2.59 and 2.22.
- 06:55 onwards. Audited the phase and angle continuation, the first-step inclusion and the per-cell overlap interpretation.

Run `python -B -I -X utf8 check.py` with assertions enabled for the [certificate output](check_output.txt).

[Selected public tool records](trace/selected.jsonl)
