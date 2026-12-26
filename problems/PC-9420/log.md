# PC-9420 research log

2026-12-26. Read the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-009420/), [low-density expansion](https://arxiv.org/pdf/2010.11184), [thermal equal-time result](https://arxiv.org/abs/1211.4200), [GGE spectra](https://arxiv.org/abs/2508.17908) and [GHD perspective](https://arxiv.org/abs/2311.03438). No earlier same-number tracker result was found.

I used the two-body Robin kernel to isolate the activity coefficient on the infinite line. Keeping both branches of the relative-coordinate integral was necessary. The nonconstant part of the length sum produces a logarithmic phase at the stationary rapidity, with a coefficient independent of fixed positive coupling.

I tested an independently integrated length kernel and the residual log slope after subtracting the linear term in [the script](check.py). [The output](check_output.txt) records three velocities and couplings. The low-activity and ray limits have not been interchanged.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
