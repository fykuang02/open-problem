# Revision record for issue #10274

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10274#issuecomment-8130642121) originally posted at 2026-12-27T21:15:15Z. Read in the 28 December 2026 review pass. See the manuscript for assumptions and references.

Removed the mixed-duration point at the looser tolerance. Recomputed both the three paired-box thresholds and the separate worst-case sensitivity test. No new measurements are claimed.

## Local reproductions

Python 3.14, one BLAS thread. Each entry is the start of a rerun of the revised script. The saved output agreed after normalizing line endings.

- 2026-12-28T16:46:10+08:00  `python -B -I -X utf8 kink.py`
