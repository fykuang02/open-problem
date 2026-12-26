# PC-90901 research log

2026-12-26. Compared the unrestricted asymptotic constant in Choi's record with the unrestricted and local-bath results in the references, including #8553 and the separate positive construction #8700. The goal here is a width loss uniform over all coefficients at fixed local architecture.

Bounded the unlikely low-energy subspace under normalized trace by colouring, while bounding its complement under thermal weights using disjoint trial states. Checked all-unitary spectral sorting independently of the cooling permutation. For one commuting orbit, removing a seam permits the extremal-site trace test. Ran python -B -I -X utf8 check.py. Neither the strict coefficient penalty nor the commuting-orbit exclusion rules out the proposed multi-qubit construction.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
