# PC-13184 research record

[The SOS source](https://arxiv.org/pdf/2409.08745#page=14) identifies the staircase degeneracy. [The interface work](https://arxiv.org/pdf/2611.16943#page=12) also distinguishes this slope. I kept the full two-sided SOS energy and let temperature fall with size so that a column has order-one opportunities for vertical jumps. The intermediate maximum of a neighboring path difference is the minimum initial drop that avoids horizontal violations. A fugacity turns the remaining sum into a geometric series with an explicit error for backsteps. It is important to center the finite-size transfer using its own slope before extracting the winding.

The independent check sums restricted rooted heights on a small torus and compares two exact integer-weighted quantities against a trace. The first draft of the check restricted the second base height directly, excluding some legal sums of two drops. The corrected bound follows from two successive drops. A separate truncated excursion kernel tests the derivative at zero activity with fixed slope. Its mesh is immaterial for the first coefficient because every single excursion has range one. No fixed-temperature or 3D Ising conclusion is inferred.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
