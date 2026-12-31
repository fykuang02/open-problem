# Research summary

Used #14793 to identify where a pair's clearance test lost probability. Replaced its fixed slope comparison by the actual distance to the protected particle. A preliminary quadrature suggested that allowing longer terminal pieces could move the upper bound below two fifths. The first implementation reversed interval endpoints in the type I clear term and failed the threshold check. Correcting the order and checking the collision levels gave the two integer numerators recorded in the output. Only the integer calculation is used in the theorem.

Reproduction command in this directory is `python check.py`. See [recorded output](check_output.txt) for the numerical results. The calculation is a consistency check. The argument is in [the note](README.md).
