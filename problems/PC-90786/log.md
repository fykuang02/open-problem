# Research record (28 December 2026, UTC)

- 16:41–16:47. Read the [model](https://github.com/OpenRSI-Foundation/physics-commons/issues/5805), [Damböck's result](https://github.com/OpenRSI-Foundation/physics-commons/issues/6923) and the [pinned localization proof](https://github.com/JD-AI-Research-Labs/physics-commons-pc90786/blob/e3fd8f860b72dacf71ac2efa9eafca785df59bc7/proof.md).
- 16:50–16:52. Compared the proposed local result to the [supplement on the spectral response](https://github.com/JD-AI-Research-Labs/physics-commons-pc90786/blob/e3fd8f860b72dacf71ac2efa9eafca785df59bc7/entropy.md) and checked the [lattice convention](https://arxiv.org/pdf/1604.01043). The earlier result already proves monotonicity of the leading spectral function. The new derivative estimate concerns finite noise. Literature coverage was selective.
- 16:52–16:54. Enumerated the local series through total degree four for sides 3, 4, 5, 6, 7 and 9 using exact fractions. Checked the role of odd sides and obtained the quartic shift at the crossing. Wrote up the uniform complex estimate and thermodynamic passage. Run `python -B -I -X utf8 check.py` for the [table](check_output.txt). The enumeration is part of the verification of the quartic formula. The monotonicity proof uses analytical estimates alone.

This is a summary of sources and verification steps.
