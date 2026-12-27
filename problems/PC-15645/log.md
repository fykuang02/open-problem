# PC-15645 research record

27 December 2026. I checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015645/), its status, the contributions index and all-state GitHub issue search by number. I compared the required hypotheses with the full-volume versus restricted-volume distinction in localization proofs. I retained the same torus law by resampling the exterior of each principal block. I checked the expectation deficit, the two-site determinant estimate and the independent rounding argument. The finite matrix diagnostic covers only the deterministic inequalities.

The record summarizes the work and its checks. It does not contain a full session trace.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
