# PC-3832 research record

2026-12-27. Checked the problem page, contribution list and all-state search. Two search hits concerned unrelated topics. Read Simon's formulation in the [author's PDF](https://math.caltech.edu/papers/bsimon/r40.pdf#page=2), the weak-coupling abstracts linked in the proof and the classical Tauberian statement. The weak-coupling results are context only.

A positive transform controls cumulative displacement, while finite velocity alone leaves a resolution problem at large time. The covariant trace controls increments starting at arbitrary times. A central difference gave higher moments without assuming a distribution for the evolved state. I used reflected trigonometric kernels so their expansions require only positive real Laplace arguments, and restricted their degree to a small multiple of log time.

Ran `python -I -B -X utf8 check.py` with NumPy. The finite chain uses a normalized all-column trace. The cocycle and moment comparisons passed for orders 4.1, 5 and 6. Kernels of degrees 4, 8 and 12 reconstructed an explicit test integral within 1e-6. There is no supplied verifier. This summary does not include a full trajectory.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
