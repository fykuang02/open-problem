# PC-11482 research record

I checked the metastate definitions and the universality expectation in [Newman, Read and Stein](https://arxiv.org/pdf/2204.10345) and the single-temperature susceptibility analysis of [Billoire et al.](https://arxiv.org/pdf/1704.01390). The construction addresses what can be inferred from covariance alone. It deliberately separates the law selecting signs of ordered layers from the bulk interactions. A gauge made of independent fair site signs would leave an unobservable relative sign per layer. The triple statistic fixes that ambiguity while retaining pairwise fairness.

The numerical check integrates the cross-layer contribution divided by the fourth power of the layer magnetization. For a displacement along a coordinate axis it averages the partition phase exactly, then integrates the normal orientation by quadrature. With scaled projection t above two, replacing the separation by t plus or minus one gives the printed analytic brackets. The power-law proof needs only the brackets. The temperatures in the check refer to auxiliary mark bias, without estimating any bulk critical point. The example cannot adjudicate universality for the conventional independent-disorder periodic ensemble.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
