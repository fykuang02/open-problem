# PC-3536 research record

I separated exact information after quotienting from finite-resolution complexity. Read's discussion motivated the distinction. A recursion based on collinearity of each spin and its molecular field gives at most two choices per update for nonzero forward couplings. A uniform singular-value bound for that recursion would fail at a double root. I therefore counted grid sections by pulling the constraints back to a quadratic system, using Milnor's real-variety bound and a direct dimension argument. I checked the exceptional rank cases, the generic grid shift and the neighborhoods of aligned patterns. The calculation tests propagation on fixed random nonzero bonds and independently measures the rank of the surface Gram chart. Whether the true zero-temperature metastate puts continuous mass on any such chart is still unknown.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
