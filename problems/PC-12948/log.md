# PC-12948 research record

2026-12-27. The problem page, accepted list and all-state issue search showed no same-number solution. I compared the statement with the indexed publisher abstract and excerpts and [Moini's earlier preprint](https://arxiv.org/abs/2010.06092). The full publisher page could not be retrieved directly. The proof uses no estimates from it.

The raw velocity factor is unbounded uniformly in the initial position. Changing to the angle arctan t turns it into a derivative along an ellipse. A quadratic bootstrap based only on the weighted supremum would leave a continuity gap, so I used a weaker Gaussian for comparison on finite time intervals.

Ran `python -I -B -X utf8 check.py` with SciPy. Near-extremizing rays gave normalized values 0.9999000, 0.9998182 and 0.9998020. The empirical quadrature is supplementary. Expert review applies. This record omits the full trajectory.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
