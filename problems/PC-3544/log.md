# PC-3544 research record

2026-12-26. I checked [Newman, Read and Stein](https://arxiv.org/pdf/2204.10345#page=19) for the endpoint definitions and [Read](https://arxiv.org/pdf/2406.13071#page=59) for the gap between the minimum average overlap and the minimum individual pair. The upper endpoint in the indecomposable mixed setting follows from Read. The finite-tilt step uses a support argument also used for PC-7387, related to [Titov's earlier work on PC-4160](https://github.com/OpenRSI-Foundation/physics-commons/issues/1810). Here there is no reliance on a cascade classification.

I first considered subtracting the whole MAS magnetization. A finite change of couplings need not leave that predictor unchanged far from the perturbation. Local disorder predictors resolve this issue and their squared error enters the bound explicitly. I used [Panchenko's Theorem 1](https://arxiv.org/pdf/0708.2453#page=2) to handle centered unit vectors at finite volume, keeping the perturbation strength fixed as the window grows. The exact finite checks distinguish the support assertion from a mean inequality. The proof requires the additional coupling and extremality hypotheses recorded in the text.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
