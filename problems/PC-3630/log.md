# PC-3630 research log

2026-12-26. Compared the problem with Yixiong Chen's #7628, especially the honeycomb theorem, the striped cubic construction and the volume-growth question in §8. Checked the slab identification against arXiv:2304.08468v2, Proposition 4.2.1 and the distinction from planar move sets against arXiv:2303.04817.

The initial attempt concerned only saturated flux. Multiplying honeycomb component polynomials and optimizing the boundary layer proportions gives a rate on these facets. Fixed flux per area leaves the literal fixed-per-length question open, so revisited zero winding. Correlating the phases in §6.1 of the earlier work protects a positive density of independent cube hexagons against the creation of any occupied opposite plaquette sides. Two extra-width gaps suffice for all even size residues. Independent line changes cost only a surface number of switches at linear winding.

Ran python -B -I -X utf8 check.py. For sides 18 through 32 in steps of two the script checks coverage, winding, disjoint six-site supports and the union of every possible edge. It also enumerates the one-slab flip graph independently at sizes four and five. The six-cycles used for the volume bound directly connect the family when the cutoff reaches six.

An independent nonzero-winding test exposed a factor of two in the initial line count. At side 18, reversing 18 positive lines produced winding −18, while the first calculation predicted −36. Each line contains only half as many dimers as sites. Reversing a line changes the signed step sum by one side length, hence the winding by one. This also allows odd target windings. The zero-winding cancellation and the two other flux components are unaffected.

After correcting the count I added 39 seeded tests at even sides 18 through 42 with target winding −2L, 1 or 2L along the first axis. They recompute all coordinate-cut crossings, check the loss of switches against the three-line bound, and test the full union of old and permitted new edges. The updated program passed all cases.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
