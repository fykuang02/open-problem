# PC-15653 research record

27 December 2026. I checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015653/), its status, the contributions index and all-state GitHub issue search by number. I checked the bandwidth conditions of Fan and Zou (arXiv:2609.23389). Formula (2.39) alone is ineffective at criticality. I used their comparison at nonzero imaginary part and the derivative estimate instead. I checked the two-parameter Gaussian entropy and the displacement introduced by dilation of moving windows. The finite test counts independent coordinates, verifies the affine identities and checks the entropy scale. It does not simulate a crossover.

The record summarizes the work and its checks. It does not contain a full session trace.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
