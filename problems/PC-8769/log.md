# Research log · PC-8769

Read #16136 and review #16845, the strict convexity statements and the pinned planar source, especially the orientation and switch lemmas. The earlier logarithmic exponent gap enters twice. Merely dropping a log-log factor in the entropy count does not provide the directional estimate needed later.

Using passage-time parametrization gives vanishing dyadic energy from qualitative strict convexity. Integer second differences permit a smaller list of covers. To overcome the remaining angle sum, use disjoint translates inside a strip and trim a route at two inexpensive separating barriers. This retains norm accuracy for its triangle defects even when a particular endpoint has a costly exit.

The first perimeter check incorrectly required the reachable set to lie strictly inside the radius. When the strip face coincides with the clipped side, a path can touch that side, but cannot leave through it. The corrected test checks inability to reach the exterior. Ran `python -I -B check.py` and obtained 6,561 energy tests and 511 separation cases. The checks are finite diagnostics. The dependence on the long response argument remains as in #16136.

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2027-01-01 01:31:13 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
