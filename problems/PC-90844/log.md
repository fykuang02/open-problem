# PC-90844 research log

2026-12-26. Checked the two-hole discussion in Glittum et al. (Nature Physics 21, 1211) and the construction in arXiv:2507.10471, Appendices A–B. Reviewed the problem and #8416, especially the extra hypotheses in its Theorem 6. The question's determinant weights make a transverse spin matrix element an exchange count with signs. Retaining the unsummed exchange condition is crucial.

First considered ends of trees in weak limits. Replaced that approach by a finite counting argument to avoid any assumption on limiting components. Checked that cutting two edges before the exchange gives the same middle vertices as cutting one edge afterward. Overcounting after the swap is controlled by the fact that exactly one positive edge in the selected direction starts at a given vertex. Before the swap a chain endpoint cannot be an interior vertex of a retained interval. The cost of discarding marks near branches is summable with harmonic weights.

Ran python -B -I -X utf8 check.py. The bipartite sign test includes a positive disjoint-edge correlation. The square-torus tests use deterministic initial trees followed by seeded valid exchanges, and count even both directions of each core edge for the interval test. These tests check combinatorics and give no numerical estimate of the decay exponent. The exponential question remains open.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
