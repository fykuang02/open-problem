# Research notes · PC-15447

The target is analyticity of the disorder average. I separated the gauge characters before estimating rare regions. A single long spanning path would charge too many strongly coupled edges. The octant construction makes the squared logarithmic cost extensive. The ferromagnetic comparison uses the corrected proof cited in the note. No comparison crosses the signed boundary. Integrating a polynomial instead of bounding small changes in every derivative keeps the surface loss subextensive.

An exact finite test uses subtree parities for moments and an independent moment-to-cumulant recursion. A second test projects a direct five-spin pressure expansion in the gauge signs. These are algebra tests. Equation (1) concerns centered fluctuations. The all-even multiplicity sector, which survives averaging, requires a separate argument.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
