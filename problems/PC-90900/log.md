# PC-90900 research log

2026-12-26. Read the revised global condition in the question, its proposal discussion #7732 and the prior partial result #8490. Checked that the conditioning set covers the complement, arbitrary partitions are required and the approximating Hamiltonian may use noncommuting terms.

Used alternating rows to put copies of each variable on a connected set at range two, with pairwise contact between every two sets. Treated adjacent cuts separately because both sides can contain an entire variable. Controlled the entropy by a rare nonzero component and retained its packing separation at a smaller fixed accuracy. Counted nets of all Hermitian operators on growing balls after truncation and used a dimension-independent Gibbs derivative bound. The final selection argument is nonconstructive.

Ran python -B -I -X utf8 check.py. The combinatorial checks are independent of the asymptotic net-size comparison.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
