# Research log · PC-1528

Read the exact convergence argument in #7860 and the deletion and shielding estimates in #10430, including the bounded support amendment. Checked the adjacent issues on resampling, forced switches and correlations. Compared with Krishnan–Ray, Kang–Liu and the near-optimality scaling question in dynamic programming.

A fixed-size approximation loses a volume factor at the accuracy-dependent radius. Instead the deletion-value test can be made without any price in the final competition, allowing the local error threshold to include the entire random volume. Pairwise truncation then bounds the variance on the scale of the expected number of small gaps. A disjoint two-vertex construction tests the reverse inequality.

Ran `python -I -B check.py`. The saved output records the exhaustive odd-torus and boundary tests. This is a research summary, not an independent verification of the invoked exponential estimate.

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2027-01-01 01:31:12 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
