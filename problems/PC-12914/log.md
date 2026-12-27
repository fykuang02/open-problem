# PC-12914 verification record

I read the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-012914/) and checked the all-state issue search, which returned no matches. I checked [Chatterjee and Dey, Theorem 1.7 and question (e)](https://arxiv.org/pdf/1309.5757), looked for linear-regime fluctuation results and compared the [one-dimensional stable and Gaussian limits](https://arxiv.org/abs/2610.37180). The proof uses the positive time constant in the stated higher dimensions. It does not use regeneration in one dimension.

A variance lower bound from a single exceptional shortcut would leave the typical scale undecided. I therefore split an arbitrary concentration interval by whether its geodesic uses a deleted edge. I checked that all shortcut balls are selected only from the revealed short edges and that a conditional offset for a fixed deleted edge does not involve its own cost. I verified the geometric-length estimate with a first-factor saving on the dyadic probability sum. For the upper bound I used variance tensorization and colored the exceptional nearest-neighbor detour marks to avoid an independence assumption across overlapping paths.

Run `python -I -B -X utf8 check.py`. The saved checks cover 2,449 rational exponent balances, 270 conditional minimum identities by enumeration and 9,700 deterministic budget inequalities. They do not establish sharp powers or convergence of the normalized law.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
