# PC-15756 research record

2026-12-27. Read the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015756/), [Dettmann's survey](https://arxiv.org/pdf/1402.7010), [the free-path theorem](https://arxiv.org/pdf/1210.2231), [Young's Theorem 2](https://math.nyu.edu/~lsy/papers/towers-billiards.pdf) and the relevant definitions and corollaries in [Bálint, Butterley and Melbourne](https://arxiv.org/pdf/1710.02671). No same-question submission was identified.

I used a primitive singular at zero normal speed to make a smooth-in-time observable whose integral only sees the endpoints. The upper bounds are separate conditional results. In checking them, estimating each leg error individually would lose a return-length factor. The convex support inequality bounds every accumulated error by its two endpoint offsets. A dyadic count bounds the repeated large-flight contribution if a logarithmic range of joint tails is controlled. The final flat-tip qualification adapts the geometric mechanism of my PC-15761 example to map correlations via a norm estimate and Baire's theorem.

Ran `python -B -I -X utf8 check.py` with NumPy. The finite checks test the slab lower-bound region and polygonal comparison only. They do not supply the tower, nonresonance or joint-tail hypotheses.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
