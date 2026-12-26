# PC-90930 research log

2026-12-26. Compared the supplied arbitrary-control definition with the two cited pseudomode and time-discrete influence papers. A diagonal matrix of small cross terms alone would give a weak finite-error rank bound. Used a delayed spectral modulation and entire binary words across a shared cut instead. Checked that the finite collection of pulse sequences is fixed before taking the time-step limit. For passive modes the rank argument applies directly to the real cross kernel, with duty cycling used after selecting a single competitor.

Ran python -B -I -X utf8 check.py. Compared a second primitive of the squared sinc with direct quadrature, checked 4, 8 and 32 cells per half and enumerated short binary words. The proven row-error budget is below 0.01. The PM construction uses positive spectral quadrature and an explicit ordered-integral bound. The fixed bandwidth and deliberate echo are restrictions of the example. The originating question supplies the comparison target. No same-number solution was found in the public checks.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
