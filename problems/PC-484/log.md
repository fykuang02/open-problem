# PC-484 research record

Read the official item including its partial status. Cross-checked geometry against Braumüller et al., the vector budget against LaForest and de Sousa and the recent electromagnetic coupling analysis of Kruti and Riwar. Compared with random-spin dynamics and diffusion work, including [Lanting et al.](https://arxiv.org/abs/1306.1512). The present result constrains what part of the variance can move under longitudinal conservation. It does not fit a diffusion constant or select a defect species.

Checked trace normalization using two oriented flips, exact dimer saturation and multi-site spectral projections. Compared the optimized bound with both endpoints and tested the matrix witness. The sheet kernel integrates to the specified field factor. Changing the smoothing length by a factor of two in each direction gives a substantial spread. The necessary diameter is neither sufficient nor a fitted size. The product polarization state assumes a uniform chemical potential for longitudinal spin. A spatially varying equilibrium polarization need not commute with the exchange Hamiltonian.

The second review tightened the oscillation constant by using the midpoint of the cluster range. Recomputed all strip bounds.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
