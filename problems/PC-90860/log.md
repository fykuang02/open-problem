# PC-90860 research log

2026-12-26. Read the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090860/), the metal and glass scenarios of cond-mat/0112151 and arXiv:2010.16072, and the separate strong-disorder study arXiv:1110.3338. Compared Haoyu Sun's [#8096](https://github.com/OpenRSI-Foundation/physics-commons/issues/8096) with the present argument, particularly the charge-sector bound and the diluted-cluster theorem in the linked proof.

The aim was a rigorous bulk consequence of unbounded favorable couplings. One cheap charged state in an entire torus does not exclude an extensive plateau. Counting independent square events gives positive density, and charging every successful square beats the cost of removing and then restoring its boundary. The estimate also works at sufficiently low positive temperatures by an explicit block entropy bound.

Ran python -B -I -X utf8 check.py. Verified the open-path spectral constant, the block charge budget and the trial normalization in a separate two-rotor sector calculation. The chemical-potential interval shrinks while the quantitative lower bound vanishes very rapidly, so the central susceptibility and transport conditions are unresolved.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
