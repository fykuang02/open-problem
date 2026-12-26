# PC-2947 · Local research record

I checked the order of the disorder and replica averages in [Read, Eqs. (3.37)–(3.41)](https://arxiv.org/pdf/1407.4136), the [later discussion of the overlap law](https://arxiv.org/pdf/2204.10345), and the [short-range replica fluctuation analysis](https://arxiv.org/pdf/cond-mat/9705215). I used the zero-field two-group block, where the source has the same two replica labels at all external sites. An ordinary single-group longitudinal source would require a different calculation.

The first counting check caught a depth-order issue. In a finite integer tree one accepts the smallest blocks first. The corresponding continued sizes are the largest numbers. Counting both internal labels independently on the fish and then continuing the resulting products shows why the short internal edge may connect the vertices before any external edge. This changes the leading fish estimate and avoids assigning separate external constraints at its two vertices.

I compared the first-active-level formula with a discrete hierarchy for a capped quadratic eigenvalue and verified all edge subsets on small connected quartic graphs satisfying the cut condition. These tests use only integer counts and one-dimensional heat factors. Run `python -B -I -X utf8 check.py`. The graph proof handles arbitrary fixed valence and order within its hypotheses. The numerical enumeration tests no conjecture about the intragroup propagator, the renormalized variance or the physical existence of continuous RSB.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
