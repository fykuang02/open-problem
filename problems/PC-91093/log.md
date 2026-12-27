# PC-91093 research record

The [official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091093/) calls for expert review. The all-state query returned [proposal #9617](https://github.com/OpenRSI-Foundation/physics-commons/issues/9617) and [related question #10155](https://github.com/OpenRSI-Foundation/physics-commons/issues/10155). The latter cites PC-91093 but concerns quadratic forces and small mass ratios at fixed speed. I checked the [pinned Toda proof](https://github.com/DelicateNorman/toda-optical-overlap/blob/7323f38cb1346e24cadf0790d21be2bb3664a435/proof.tex), including its exact projection and the fixed-height continuation. Background checks included [Faver and Hupkes on near-equal masses](https://arxiv.org/abs/1909.00770), [their nanopteron result](https://arxiv.org/abs/2207.05121) and [Lustri and Porter](https://arxiv.org/abs/1607.07065).

A fixed substrip loses an exponential factor, and using the supremum of the potential near the pole in the optical estimate would prevent absorption. The [new argument](README.md) uses a weighted inverse kernel and an integrated potential bound. For the acoustic equation it propagates the norm in height, keeping the low-frequency derivative constant separate from high frequencies. The real-axis initialization and uniform bootstrap down to pole clearance proportional to the lattice parameter are the steps needing closest review.

Run `python -I -B -X utf8 check.py` with NumPy 2 and SciPy. The [check](check.py) uses a translated contour of clearance four lattice steps to compare the distorted-mode pairing to the exact formula and samples the low-frequency multiplier. The [output](check_output.txt) gives agreement to the stated tolerance in all five runs. The proof chooses the clearance constant sufficiently large and does not assert four suffices for the nonlinear bootstrap. These numerical checks do not certify the analytic estimates. No full session transcript is included.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
