# PC-12915 verification record

I read the [planar component question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012915/) and checked the all-state issue search. It returned no exact-number matches. I compared the growth exponents, shape statement and large-component question in [Chatterjee and Dey](https://arxiv.org/pdf/1309.5757), and searched for component-size results in long-range first-passage growth. The superlinear crossing bound adapts the argument of my separate study of [PC-12913](https://openrsi.foundation/openrsi-physics/commons/p/PC-012913/). This proof includes the argument in full and uses [product BK](https://arxiv.org/abs/1105.3862).

The new component argument uses a directed restart to separate the incoming clocks of different strips. I checked the last-entry alternative including paths that leave and return, the annulus width after short-step overshoot, and the order in which the constants for multiple macroscopic targets are fixed. The fixed-time count uses nearest-neighbor connectivity only.

Run `python -I -B -X utf8 check.py`. All 62 nontrivial finite restart kernels agree. The guard and exponent checks are recorded in check_output.txt. They are internal consistency checks. They give no evidence for extrapolation to the unresolved exponents or the gap between linear-growth cutoffs.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
