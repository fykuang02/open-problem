# Research notes for C1 · PC-646

30 December 2026, Beijing time. Consolidated from the working record. Earlier trials are included to document changes of method.

03:34–03:46. Compared the slab and step proofs of #8404 and #12729. Instead of assuming each mixed difference had the required sign, expanded the two boundary weights against each other. The old check failed at base word 4 while the two-copy signs survived a pilot at 0.4364. A linearized search for six couplings gave a candidate at 0.4362784. The transfer bound needed subdivision for the nine rectangles.

03:47–04:10. Replaced the numerical screening by integer exponential enclosures. All 304128 required patch coefficients passed, the weakest at masks 1633 and 4071. The torus had positive surplus. The full integer rectangle pass gave a smallest scaled floor of 1425930 at scale 10^12. A five-layer checkerboard extension lost about six percent at an adverse displacement and was discarded.

04:10–04:32 and final check. Independently enumerated patch energies and torus histograms with alternate conventions. The 0.43 torus control failed as intended. See [review](REFEREE.md).

## Reproduction

First obtain the pinned input as described in [arithmetic.md](arithmetic.md). The complete integer pass is the slow step. See [checks.txt](checks.txt).

~~~text
python -I -B -OO verify.py certificate.json
python -I -B -OO integer_boxes.py certificate.json
python -I -B -OO check_referee.py . certificate.json
~~~

The finite tests have no official checker status. See [the manuscript](README.md) for the analytic assumptions and [dated excerpts](trace/events.jsonl) for the development record.
