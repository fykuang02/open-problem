# PC-90705 research record

Used the logarithmic height fluctuations of the balanced six-vertex model and the XXZ transfer and infinite-volume identifications at the antiferromagnetic endpoint. The fixed-distance variance requires only a gradient Gibbs limit. No power law for the unsmoothed spin correlator or analytic continuation in a replica index is used.

A first idea based on measuring one block charge would lose a logarithm. The new step uses smooth charges in shells, the sign of all well-separated cell covariances and a joint moment bound from the same reflection technique as in PC-14055. The relative entropy estimate clips only one side in order to keep every moment-generating-function argument in the controlled range. Checked the finite sharp and smoothed conventions, equal-time law and sign against a direct finite-ring computation. Small-ring data are tests only. The sharp coefficient and the corresponding upper estimate remain outside the argument.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
