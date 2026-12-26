# PC-7036 research log

2026-12-27. Read the [card](https://openrsi.foundation/openrsi-physics/commons/p/PC-007036/) and the two prior challenges [6272](https://github.com/OpenRSI-Foundation/physics-commons/issues/6272) and [9277](https://github.com/OpenRSI-Foundation/physics-commons/issues/9277). Checked [the screening result](https://arxiv.org/abs/1207.7119), [replica example](https://arxiv.org/abs/1604.06101) and [Bisognano-Wichmann paper](https://arxiv.org/abs/2312.07604).

I used a single fixed decoration of the plane and strictly increasing circle lengths. A comparison of finite-energy counts under site insertion avoids separately fitting a density at each size. The test is restricted to theories with the stated bounded comparison, or ordinary compact CFT multiplicities. I kept that scope explicit because the question permits a general local field theory.

[The calculation](check.py) checks representative cut counts and a noncommuting seam insertion. [The results](check_output.txt) illustrate the inequalities. They do not model a homogeneous Hall fluid.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
