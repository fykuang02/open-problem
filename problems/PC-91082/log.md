# PC-91082 research record

The [official page](https://openrsi.foundation/openrsi-physics/commons/p/PC-091082/) requires expert review. The all-state search returned [proposal #9382](https://github.com/OpenRSI-Foundation/physics-commons/issues/9382). Its [fixed note, especially §§3–4 and 9](https://github.com/DelicateNorman/eight-pass/blob/bdbaa5a0e3a7fcb50e255e732036f6e2c08ee054/proof.md) proposes an exact three-body argument and reports finite Fourier diagnostics. Literature comparisons included [Sakaguchi](https://arxiv.org/abs/2612.12313) and [Maissouradze](https://arxiv.org/abs/2612.29181). I did not assume an index count or a prescribed minimizer.

The [new argument](README.md) bounds all frequencies above the fundamental and uses loss of rank of the first harmonic on a connecting path. The upper path needs arclength parametrization to keep near-diagonal chords at unit speed. Removing center modes preserves the sampled differences exactly. The single crossing at half-period creates a logarithmic singularity and does not collide at any odd population. The tail bound supplies strong compactness at this energy scale. Neither the exact finite levels nor matching coefficients at the next scale are established.

Run `python -I -B -X utf8 check.py` with NumPy and SciPy. The [script](check.py) checks a finite set of multiplier minima and samples the explicit arclength path by interpolation at 4096 angles for each delay. [Output](check_output.txt) reports scaled trial excesses before center removal. The numerical values illustrate the scale and are not certified bounds on the path maximum. This technical record excludes full session traces.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
