# PC-90757 research record

2026-12-26. I checked [the formulation](https://openrsi.foundation/openrsi-physics/commons/p/PC-090757/) and [the original proposal #5792](https://github.com/OpenRSI-Foundation/physics-commons/issues/5792). I read [Chandra and Dasgupta](https://arxiv.org/abs/0705.0601), [Hu and Charbonneau](https://arxiv.org/abs/2012.09747), [Keiser and Machta](https://arxiv.org/abs/2606.00882) and [Rieger and Uimin](https://arxiv.org/abs/cond-mat/9604051) on the phase question and the effective wall picture. The compressed free-fermion spectrum has a long history. The comparison here starts directly with the classical isotropic weights.

Expanding at fixed width would leave the thermodynamic limit uncontrolled. Splitting into strips uses the sign of the discarded defect penalties and fixes both endpoint spins for the reverse inequality. I varied word weights separately to transfer local limits to arbitrary translation-invariant Gibbs states. The last calculation tests the spectral measure after taking the scaling limit. This order of limits is essential. The finite checks retain the high-cost row configurations in the transfer comparison and enumerate all fixed-wall sectors and decoded minor probabilities for separate tests.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
