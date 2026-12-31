# PC-91585 · Work summary

31 December 2026, China Standard Time. This redacted summary records the main steps. The full session is not included.

17:47–17:49. Retrieved the problem, related issues and available proofs.

17:53:30 — Compared the three mean-law arguments and the higher-dimensional preprint. Factored the conditional crossing generating polynomial using Jacobi zeros, then used the span-two Fourier interval to control the local error after mixing over random pools. Checked the factors in the normalization and wrote an exact identity test.

Reproduce with Python 3 and assertions enabled by running python -B check.py in this directory.


During checking, a zero-length rising factorial was changed from integer one to rational one to avoid a floating division in the independent coefficient expansion.

2026-12-31T17:58:04+08:00 — The local check passed. The printed values are saved in check_output.txt.
