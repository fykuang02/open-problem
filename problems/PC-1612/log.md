# PC-1612 research record

2026-12-26. I compared the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-001612/) with [Matthew Rosenzweig's theorem and concluding questions](https://arxiv.org/pdf/2608.17155#page=20). In particular, the strict comparison is already proved there. The new estimate is a finite approximation with control from above and below. I found no same-number submission in the search provided.

An upper bound from a single compact mesh would require control of the optimizers' diameters. Randomly shifted large cubes permit an upper bound through laws with at most N particles in one cube. Removing close-pair events before rounding permits a lower comparison by lifting without a singularity. Finally a diffuse completion returns to exactly N particles. The explicit approximation errors make the positivity test effective for computable parameters. The [script](check.py) tests rounding, conditioning and the exponents. See [output](check_output.txt) and [proof](README.md). It does not give a practical bound on search complexity.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
