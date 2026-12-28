# Revision record for issue #10249

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10249#issuecomment-8126228667) originally posted at 2026-12-27T17:28:45Z. Read in the 28 December 2026 review pass. See the manuscript for assumptions and references.

Replaced extrapolated dimensions by width-by-width scores and independent record contrasts. Reused the original simulated records and separated the deterministic finite-time ceiling from record sampling.

## Local reproductions

Python 3.14, one BLAS thread. Each entry is the start of a rerun of the revised script. The saved output agreed after normalizing line endings.

- 2026-12-28T16:46:09+08:00  `python -B -I -X utf8 fit.py`
