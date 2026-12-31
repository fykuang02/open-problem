# What the finite checks cover

Run `python -B verify.py` with Python 3.10 or newer. No packages or data files are needed. The finite checks are diagnostics.

* The constants in the Peierls bounds are checked with rational majorants from $e>8/3$ and $\sqrt e<2$. All $4\times4$ face masks of size at most eight are checked against the relative perimeter bound.
* All $2^8$ states with plus on the three lower faces and minus on the three upper faces are examined. Sixteen give nonempty $P\setminus C_+$.
* For free interiors $3\times2\times2$ and $4\times2\times2$ with just the left end positive, enumerate every state, retaining the last layer unexplored. Group by exposed sets and signs. The script checks completion counts, last-exposed-point connectivity, and the conditional comparison against resetting all exposed spins to minus. It sums integer weights with $e^{2\beta}=2^{18}$. There are 175 and 1,976 histories. Of these, 159 and 1,801 respectively give a strict increase relative to the reset law.

An earlier corner test pinned only the three sites touching the corner to plus. It produced zero nontrivial fillings, and the nonvacuity test failed. The current geometry gives other plus sources, so the check actually exercises hole filling. The finite runs do not certify asymptotic rates, the LP recursion, the CP inputs or the optional upstream calibration results.
