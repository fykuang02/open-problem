# Research notes for C5 · PC-90272

30 December 2026, Beijing time. Consolidated from the working record. Earlier trials are included to document changes of method.

03:15–03:35. #4331 and the successful challenge #9421 rule out claiming the original variance estimate as new. Started instead from a short pair and tested whether one binary observation at a time could join distant endpoints. The heat expansion gave a logarithmic loss of order eight. Exact checks through fourth order rejected missing cross terms. To allow an exterior chosen after seeing the fields we replaced a fixed-boundary test with a local test using two covariance rows.

03:36–04:45. Grouping separated patches gave the second moment and a Gaussian tail. A separate cumulant calculation brought the convolution loss down to a cubic logarithm. For a stronger estimate we used a positive two-copy measure on functions of the agreement spins, counting at the mesoscopic scale R divided by the cube root of the moment order. A winding path, also realizable with positive pins, prevents a uniform constant in the general class.

04:45–04:50 and final check. Reweighting the two copies gave the gradient estimate. Kept sensing a spin separate from adding an independent random field. The 64 tests of the observation drift all detected the omitted term. The spatial preprint estimates remain external inputs.

## Reproduction

Run the finite tests from this directory with Python 3.11 or newer.

~~~text
python -I -B -OO check_joining.py
python -I -B -OO check_overlap.py
python -I -B -OO check_gradient.py
~~~

The finite tests have no official checker status. See [the manuscript](README.md) for the analytic assumptions and [dated excerpts](trace/events.jsonl) for the development record.
