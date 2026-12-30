# Research notes for N8 · PC-90692

30 December 2026, Beijing time. Consolidated from the working record. Earlier trials are included to document changes of method.

03:13–03:40. Compared the N8 page, #10616, #13270 and #13389. Retained the signed source and nearest-neighbour term together. A square disagreement split improved the scalar susceptibility derivative estimate. The two shell tables were independently recovered, 6456 entries per table.

03:40–04:35. Intermediate Bernstein trials with constants 4390000 and 4387000 were superseded by 4383300. Exact integration then gave the lower floor recorded in endpoint.md. Separate work on the upper certificate kept the expensive coefficients fixed and budgeted changes in the remaining terms. The first alternative contraction had positive residuals but a different digest because summing after spin reversal changed the rounding order.

04:37–05:09 and completion after 11:46. A second contraction using the original summation order matched the upstream digest across all 3220 residuals. The independent reference-point replay evaluated all shell words through 271632 representatives. A 43-bit run missed a diagnostic interval. A 44-bit run passed that same test with a certified margin above 3/40000. The upper argument still needs Liu's analytic reduction. The lower certificate has separate dependencies.

## Reproduction

First obtain the three pinned lower-bound inputs from [proof.md](proof.md). The full upstream replays are described in [AUDIT.md](AUDIT.md) and [upper/replay.md](upper/replay.md). See [checks.txt](checks.txt) and [ordered.txt](ordered.txt).

~~~text
python -I -B verify.py
python -I -B direct.py
python -I -B rank.py
python -I -B -OO endpoint.py
cd upper
python -I -B acquire.py
python -I -B -OO continuation.py
~~~

The finite tests have no official checker status. See [the manuscript](README.md) for the analytic assumptions and [dated excerpts](trace/events.jsonl) for the development record.
