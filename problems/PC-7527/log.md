# PC-7527 research record

2026-12-27. Checked the problem page, contributions and all-state issue search. Read the stated result in [#5488](https://github.com/OpenRSI-Foundation/physics-commons/issues/5488). The other search hits concern different problem numbers. Compared Cho's sufficient conditions and the references linked in the proof.

A direct continuity estimate on the entire cut carries a volume factor. I used a mixed Hamiltonian time evolution with one ground vector at each endpoint, then conditioned dyadic shells on the farther sites and counted ordered pairs. The Fourier cutoff version isolates transition weights in the two opposite directions.

Ran `python -I -B -X utf8 check.py` with NumPy. The three Gaussian errors were below the spectral bounds, including 0.000147 against 0.001116 at width 15. All twelve finite cut counts passed. No supplied verifier applies. This text records the method and checks, with no full trajectory attached.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
