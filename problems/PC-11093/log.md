# PC-11093 research record

2026-12-26. Reviewed [the question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011093/), [saturated RSA simulation](https://arxiv.org/pdf/1402.4883), [true and ghost RSA](https://arxiv.org/pdf/cond-mat/0608402), [the replica method](https://arxiv.org/pdf/2204.08979) and [stabilization at saturation](https://arxiv.org/pdf/math/0610680). Found no prior same-question submission.

I used temporal ancestry for finite-time errors and finite-box coverage as a computable certificate for all later times. Monotonicity applies to the unnormalized pair density. I derived separate intensity bounds by counting a proposal with one rejected predecessor and a uniquely chosen earlier blocker.

The [checks](check.py) use rational arithmetic for small-time enclosures and the extra saturation contribution. The [output](check_output.txt) does not evaluate the full high-dimensional saturation integral. The main limitation is the lack of an effective pointwise error for the jammed radial density.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
