# PC-7388 research record

2026-12-26. I checked [Read on complexity](https://arxiv.org/pdf/2108.11849), [Read's account of the Newman–Stein atom theorem](https://arxiv.org/pdf/2406.13071#page=42) and the [one-dimensional ground-state work](https://arxiv.org/abs/1709.05270). The present result is at positive temperature. It covers a mixed model in which the variance method cannot be applied directly, including a pair law of infinite variance. The estimate conditions on a basis of the inside parities before averaging the weak terms. For the derivative it matters that each sampled Gibbs state is tilted and normalized separately.

The first entropy argument by itself would leave countably many pure components possible. The collision argument completes this step by using the invariance of the tail-state equality event. The finite check includes a mixture whose initial mean weights are equal, so a derivative evaluated only at the unperturbed weights would miss the obstruction. No general realization or general exclusion is claimed.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
