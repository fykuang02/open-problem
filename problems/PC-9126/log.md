# Research log for PC-9126

2026-12-26, local time UTC+8

- 07:56. Read the official question and empty prior matches. Consulted the bilocal examples of Surace and Motrunich, finite-size AGPs in Vanovac et al., and the free-fermion calculation of Pozsgay et al. In particular their second-neighbour density example has an upper bound of order L to the seventh and a numerical fit near 3.2 for the squared norm.
- A minimum-denominator estimate loses the phase space and the antisymmetric form factors. I separated the total momentum near pi from the relative-momentum diagonal. The first singularity can disappear entirely for a bilocal perturbation. A generic vertex that vanishes only on the intersection needs a separate off-diagonal contribution. Worked out its positive coefficient and a bound on the mixed sum. Decided to test both parity subsequences and to compare against direct many-body matrices in a momentum sector.
- The AGP omits the flat pair block. To check what that omission means for actual levels I evaluated the restricted perturbation and found an occupation-switching symmetry of its slopes. Switching changes momentum, so I counted all switch classes before intersecting with the desired block. This avoids assuming equidistribution within each class.
- 08:02. Ran `python -B -I -X utf8 check.py`. Five real-space matrices passed in sectors of dimensions 9, 12 and 66. For L = 2048 the bilocal and second-neighbour ratios to the leading terms were 0.997073 and 0.994152. The odd-length sequence also passed its separate coefficient check. See [output](check_output.txt).
- Distinguished the fixed-size perturbation series from the joint limit required for the crossover. The unperturbed degeneracy rules out a naive identification of first-order mixing with level repulsion.
