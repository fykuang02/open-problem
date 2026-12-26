# PC-5696 research record

Read the d=5 paper and the d=6 field paper, in particular the replicon definitions, crossing tables, overlap histograms and inverse-propagator construction. I did not find the joint disorder-resolved replica moments required to measure the signed clipping correction in those sources. I therefore separated the estimator identity, a histogram-only bound and two tests of restricted crossing explanations.

A search over weighted finite spin laws produced two small witnesses. The included script verifies them directly by exact four-replica sums and spin covariances. It also enumerates the binomial check and computes the sensitivity ranges from the printed temperature entries. The comparison does not replace a joint bootstrap and the witnesses are only tests of identifiability from marginals.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
