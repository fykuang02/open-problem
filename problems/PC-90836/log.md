# PC-90836 research log

2026-12-26. Read the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090836/), [#8382](https://github.com/OpenRSI-Foundation/physics-commons/issues/8382) and the relevant portions of its proof, the zero-interaction saturation discussion in Hexagon 2612.04243v2, the author's abstract for 2612.06186v1, and the continuum comparison math-ph/0002014. The question asks for order at fixed parameters. The obtainable scale-dependent bound can instead help distinguish this from near-edge coherence on finite windows.

A first path estimate controlled a weak attractive tail but did not by itself fix the density scale. Resolving the vector after site annihilation into all remaining records produces an exact pinning site for each nonempty record. The only unpinned contribution is the probability of exactly one initial particle. A logarithmic cutoff in a positive-amplitude variational state matches the resulting lower energy bound up to constants.

Ran python -B -I -X utf8 check.py. Checked worst pin positions on open grids, the omitted-record identity in a mixed local state via purification and the shell gradient cost by direct enumeration. No extrapolation to long-range order at fixed density was used.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
