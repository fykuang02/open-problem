# PC-91066 research record

* Compared the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091066/) and [proposal #9150](https://github.com/OpenRSI-Foundation/physics-commons/issues/9150), the only matching GitHub issue returned at this check. Read [Zhang and Cui's linked proof](https://github.com/DelicateNorman/long-sphere-swimmer/blob/360d3d900b11b1f57db3227845614bd01ae0a958/proof.tex). §§3–9 supply the RPY prediction asymptotic, small-stroke reduction and positive limiting norm. §§10–13 already compare the drags. I retain those inputs and do not infer a speed comparison from drag.
* Checked related small-stroke and chain swimming treatments of [Felderhof](https://arxiv.org/abs/1504.05794) and [Wang](https://arxiv.org/abs/1909.12952), and the two analytic tools [operator Wiener inversion](https://arxiv.org/pdf/2407.16416#page=23) and [localized divergence correction](https://arxiv.org/pdf/2504.17136#page=7). I did not locate the two-ended transfer to differentiated exact Stokes mobility in these sources. This is a targeted comparison.
* First tried to compare the drag in the force norm. That does not control the maximum towing force near either end. Instead lifted the constraints, used a zero-resultant representation to get summable tails, passed bounded towing forces to local limits, and only then localized the antisymmetric form. Full Gram coordinates preserve the norm on embedding finite chains.
* Ran `python -I -B -X utf8 check.py` with NumPy and SciPy. The Toeplitz and auxiliary checks exercise indexing, sign, differentiation and reflection. The auxiliary test is a model, with no error certificate for exact Stokes entries.
* Remaining risks include the dependence on the cited prediction lemmas, the infinite auxiliary space and compactness argument. No external mathematical review, strict ratio estimate or certified numerical enclosure is claimed.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
