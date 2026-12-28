# Revision record for issue #10287

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10287#issuecomment-8119701923) originally posted at 2026-12-27T11:55:29Z. Read in the 28 December 2026 review pass. See the manuscript for assumptions and references.

Changed the interpretation to a negative test. Used a common positive time filter for the four-leg model and for the trimer. Only the 24-boson comparison has the indicated integer error certificate. The signed Wigner projections and larger-size spectral calculations are diagnostics.

## Local reproductions

Python 3.14, one BLAS thread. Each entry is the start of a rerun of the revised script. The saved output agreed after normalizing line endings.

- 2026-12-28T16:46:10+08:00  `python -B -I -X utf8 certificate.py`
- 2026-12-28T16:46:49+08:00  `python -B -I -X utf8 kernel.py`
- 2026-12-28T16:46:50+08:00  `python -B -I -X utf8 matched.py`
- 2026-12-28T16:48:13+08:00  `python -B -I -X utf8 windows.py`
