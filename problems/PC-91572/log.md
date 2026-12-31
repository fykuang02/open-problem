# PC-91572 · Work summary

31 December 2026, China Standard Time. This redacted summary records the main steps. The full session is not included.

17:47–17:49. Retrieved the problem, related issues and available proofs.

17:57:43 — Compared the word and loop approaches. Encoding the final turn run of a simple path excludes a hexagon closure. A small constrained search suggested weights for five types. Rounded the ratios and tested the bounds by exact fractions. Used the word coefficients in #15854 as an independent normalization check.

Reproduce with Python 3 and assertions enabled by running python -B check.py in this directory.


2026-12-31T17:58:04+08:00 — The local check passed. The printed values are saved in check_output.txt.
