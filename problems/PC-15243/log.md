# PC-15243 research record

27 December 2026. I checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015243/), its status, the contributions index and all-state GitHub issue search by number. I compared the sparse modification result with the hypotheses of arXiv:2609.11630, Theorem 1.3, and checked Theorem 2 of arXiv:1509.01799 and the concentration input in Meckes. I separated the fresh and removed parts of the perturbation. I checked that conditioning on the entire basis would invalidate concentration for the removed part, so only the selected columns are fixed. The deterministic test checks near-degeneracy handling. No dense replacement claim is made.

The record summarizes the work and its checks. It does not contain a full session trace.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
