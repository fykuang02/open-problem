# Revision record for issue #10360

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10360#issuecomment-8130643196) originally posted at 2026-12-27T21:15:18Z. Read in the 28 December 2026 review pass. See the manuscript for assumptions and references.

Restricted the edge test to the band center and proved strict slack off center. Constructed a staggered defect crossing with a random exterior. Checked finite cubes, selection in the minor gap and scalar pole estimates. The proof is analytic.

## Local reproductions

Python 3.14, one BLAS thread. Each entry is the start of a rerun of the revised script. The saved output agreed after normalizing line endings.

- 2026-12-28T16:46:10+08:00  `python -B -I -X utf8 defect.py`
