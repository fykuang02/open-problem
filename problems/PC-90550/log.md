# PC-90550 research record

2026-12-27. Checked the problem page and [proposal #3873](https://github.com/OpenRSI-Foundation/physics-commons/issues/3873), all-state issue search and accepted contributions. Read the mobility-edge background and comparison works linked in the manuscript. I use the original entry law throughout and do not evaluate the edge or rely on uniqueness of its defining root. I found no same-number submitted solution.

Scaling all coordinates incurs a cost from order N squared small entries. Keeping only large coordinates helps the cost but a fixed truncation leaves exceptional rows. I selected an incident-entry cutoff after excluding the coordinate being differentiated and tested the resulting discarded row bound. The deletion weight makes a second counting estimate possible. Correlation between the cutoff and the minor count is handled first by a coarse second moment and then by a cutoff depending on the interval length. The energy-shift comparison uses an independent argument with a deterministic threshold.

Ran `python -I -B -X utf8 check.py` with NumPy and SciPy. Sixty tests of the row and compressed trace inequalities passed, including fifty-five with two or more levels. These deterministic inequalities were tested on symmetric Cauchy matrices and do not depend on the entry law. Conditional Gaussian integration by parts was checked for three scales with error below 1e-9. The problem has expert review and no supplied checker. This record summarizes the work without a full trajectory.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
