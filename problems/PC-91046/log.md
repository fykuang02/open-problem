# PC-91046 research record

The [official question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091046/) requires expert review. The all-state issue search returned [proposal #9369](https://github.com/OpenRSI-Foundation/physics-commons/issues/9369). It asks for actual attainment of the Lieb dual and identifies the loss of boundedness of general three-dimensional H1 orbitals as an obstacle.

Literature checks included [Corso on the circle](https://arxiv.org/abs/2501.13513), [OpenAI on a noncompact Coulomb example](https://github.com/openai/math/blob/main/preprints/A-Coulomb-Ground-State-Density-without-Kohn-Sham-Ensemble-Representation-September-25-2026/build/main.tex) and [FormalChem, Theorem 8B(2)](https://aixiv.online/abs/2612.09705). The last preprint claims a result encompassing the smooth three-dimensional question via finite-temperature inversion. This record makes no judgment on its proof. The direct construction in [the note](README.md) covers continuous positive densities at critical spatial integrability and dimensions above three as well. Neither molecular decay nor vanishing densities are addressed. [Interior elliptic estimates](https://www.math.stonybrook.edu/~cschnell/pdf/notes/nashmoser.pdf) are used only on lifted scalar equations.

The Euler equations alone would permit excited filling. The active Gram tangent map loses its trace direction for a projector, which is why the proof treats a projector separately and assigns the compensating loss to a highest occupied level. A bounded test orbital of amplitude proportional to the square root of the variation parameter introduces a first-order correction from the Schur complement. This is the main step for review, together with using absolute values before invoking any regularity of the multiplier.

Run Python with NumPy using `python -I -B -X utf8 check.py`. The [test](check.py) uses a circle shell of constant density, both fractionally filled and a projector. The tangent ranks are 1 and 5. The predicted slopes 1.367500 and 2.031250 agree to within 0.00001 at step 0.000001, and both full Gram constraints hold at each tested step. [Output](check_output.txt) checks local algebra only. The infinite-dimensional estimates require expert scrutiny. This is a technical record, with no full session transcript.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
