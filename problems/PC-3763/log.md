# PC-3763 · Local proof and replication record

2026-12-26. I used the archived question and its stated covariance criterion on the constrained Hilbert space. The matching public discussion search in this batch returned an unrelated Euler-equation question. The source comparisons in the note include the commutant formulation, the recent Floquet examples, the maximal-register and Singer-cycle constructions, Cohen's nested-coefficient input as used by Ippoliti and Long, and the time-dependent locality bound.

The unmodified register has a degeneracy at eigenvalue one. I checked that a fixed one-site phase splits it and that the Plancherel sum is unchanged even when the orbit eigenvectors acquire position-dependent phases. I separately checked why a fixed-depth dressing would fail and why the graph-state witness need only be reachable with unrestricted strength before taking the analytic continuation into weak controls.

I ran `python -B -I -X utf8 check.py` with the Python standard library and saved its stdout in `check_output.txt`. Direct enumeration gave a single nonzero orbit for each of the three nested active sizes 1, 4 and 16. Direct phase recursion and all 255 nonidentity Pauli expectations at four active sites passed the stated tolerance. Distinct binary syndromes on a 16-site graph gave exactly 184 orthogonal vectors including the identity, covering every one- and two-site interval. This tests a finite determinant witness. The simultaneous weak control is an existence argument, without a numerical conditioning guarantee. The 64 small cuts test uniqueness of the activity mask, including cuts exactly at markers.

The pinned exterior value and fixed inhomogeneous constraint are substantive assumptions. The physical thermal trace is over active sites, with a unique frozen suffix. The construction alone does not furnish an unrestricted qubit chain for every positive integer length, a spatially homogeneous drive, or immunity to quasi-local parents.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
