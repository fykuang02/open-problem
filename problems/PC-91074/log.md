# PC-91074 research record

The [official page](https://openrsi.foundation/openrsi-physics/commons/p/PC-091074/) specifies expert review. The same-number query returned [proposal #9497](https://github.com/OpenRSI-Foundation/physics-commons/issues/9497). Its [fixed transport note](https://github.com/DelicateNorman/heat-footprint/blob/2a7ab1b8519037ad4ea35f59c424d92738d253ee/proof.md) gives the action comparison used in equation (2) of [this study](README.md). Section 14 of that note deduces a perimeter bound assuming the full conjecture. The new argument obtains a strict perimeter estimate independently of that conjecture. The transfer to the original Brownian radius uses the proposed reduction, which is not independently certified here. Background checked included [Le Doussal](https://arxiv.org/abs/2612.36338), [Munoz](https://arxiv.org/abs/2404.02623) and [inner parallel curves](https://arxiv.org/abs/2311.18413).

The signed-distance map gives a contraction of both terms in the action but creates a persistent central hole. Strictness at each finite horizon alone could disappear on subtracting the leading cost. The second part constructs a uniform gain by waiting in the hole and randomizing the entry time. Fixing a single departure time would make the simple squared inverse-scale estimate divergent near departure.

Run `python -I -B -X utf8 check.py` with SciPy. The [check](check.py) samples a rectangle, integrates the moving-law scale factor after a change of variables, and verifies numerical margins in the estimates. The [output](check_output.txt) supports the arithmetic, while the proof of the uniform bound is analytic. The very large finite horizon makes this a qualitative strictness result in practice. This is a technical record, with no complete session transcript.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
