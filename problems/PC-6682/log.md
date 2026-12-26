# PC-6682 research log

2026-12-26. Checked the [card](https://openrsi.foundation/openrsi-physics/commons/p/PC-006682/) against [tracker challenge 7647](https://github.com/OpenRSI-Foundation/physics-commons/issues/7647). The [class-A discussion](https://arxiv.org/pdf/2606.21679) suggests a question about integrated fields. The [class-C context](https://arxiv.org/pdf/2107.06414) and [percolation calculation](https://arxiv.org/pdf/2203.12617) supply the relevant observables. I checked both channels separately in Eqs. (62)–(64), including the factor of two and common $z=e^{-\gamma}$.

I represented the exchange channel by independent signs on active fragments. Keeping only first marks after sign integration gives a source-covariant double integral. The natural length choice follows the motivation of [Holden, Li and Sun](https://arxiv.org/abs/1804.07286). The proposed continuum law needs separate convergence assumptions. I reduced the fusion test to the survival law of the shorter piece and checked a reflection determinant that rules out one simpler interpretation.

[The calculation](check.py) enumerates discrete cuts and signs and separately tests the minimum-length scaling on three controlled length ratios. [The output](check_output.txt) verifies the identities. No claim of a full network CFT follows from these checks.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
