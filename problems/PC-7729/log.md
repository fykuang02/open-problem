# PC-7729 research log

2026-12-26. Checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007729/), the area law in arXiv:1908.11547, and Kim et al., arXiv:2509.12014. No same-number entry was found in the issue search. Read the pinned main.tex for the related [#1005](https://github.com/OpenRSI-Foundation/physics-commons/issues/1005) and the review [#1839](https://github.com/OpenRSI-Foundation/physics-commons/issues/1839). The latter two contributions already supply quasipolynomial methods. Their filter and exterior enumeration are retained and credited in the proof.

The starting difficulty was the number of ordered choices at logarithmic times. A diameter charge controls the distant terms. Encoding forests after multiplying local units removes the potential extra factorial for repeated visits. The second difficulty is accumulation of the bond through many merges. The projected input to a filter only needs a small representation after the filter succeeds. Its common prefix projections can be selected before any truncation and then applied in decreasing prefix length. Explicitly allowed another factor of the chain length in the filter precision.

Checked rounding separately from the operator decomposition. In particular, the reference for the hard SVD error must be the untruncated circuit state. The nuclear norm of the computed state is not assumed bounded by that argument. Ran python -B -I -X utf8 check.py. The calculation tests the time ordering with repeated bins, discarded-space inequality along random circuits and noncommuting prefix projections. The polynomial claim relies on the proof, with no claim that the resulting polynomial is practical.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
