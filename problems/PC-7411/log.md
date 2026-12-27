# PC-7411 verification record

I checked the official statement, the contribution and status snapshots and all-state issue search. No same-number issue was located. I checked Sec. I of the Randium preprint for the symmetric interaction table, the distinct-label implementation and the unit of time, and compared the separate distinguishable-particle lattice gas setting.

A local calculation with tilted energies leaves a normalization problem for a single quenched table. To handle it I bounded overlaps of two relabelled lattices via matchings, checked the variance of a clipped log partition function, then transferred a bounded local observable from the weighted disorder law. I used accepted moves only as an upper bound on the loss of initial labels since reversals need not relax the overlap. Fixed-size scaling would invalidate the disorder-tail argument, so I kept the thermodynamic limit first.

Running `python -I -B -X utf8 check.py` checked 50 square and 375 cubic torus edges and gave the Gaussian acceptance probabilities 0.0005320055051 and 0.000007744216431 at inverse temperature two. The binary test checks the exponential-moment inequality separately. See [output](check_output.txt). There is no official checking program.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
