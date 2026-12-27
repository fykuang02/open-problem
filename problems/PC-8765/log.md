# PC-8765 verification record

I checked the [axial problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008765/), the [source survey](https://arxiv.org/pdf/1511.03262), the same-number issue query (no matches), [directed boundary asymptotics](https://doi.org/10.1214/009117904000000838), [Brownian directed last passage](https://arxiv.org/pdf/1811.01894) and a recent [exponential-law bounds preprint](https://www.preprints.org/manuscript/202612.1707). I searched for first-passage results on weak disorder and slowly varying edge times. The comparison in the proof allows both signs of row motion and counts only the first barrier crossings for its lower bound on travel cost.

I checked that discarding backtracking preserves the order of selected crossings, that the unrestricted switching problem has a summable truncation error at fixed time, and that block endpoint entropy is controlled before taking the weak-disorder limit. I verified the separate fixed-law concentration calculation for the lower tail, where the replacement cost must be above the minimizing cost.

Run `python -I -B -X utf8 check.py`. The seeded test compares integer shortest-path costs with both directed dynamic programs on 128 environments and exhausts nine small height-list counts. See check_output.txt. These are consistency checks. The target of an exact closed-form constant at a nontrivial fixed law is still open.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
