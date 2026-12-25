# PC-12295 • The universal torus term for weakly interacting Ising spins

The [solution](solution.md) derives the entire fixed-shape term on the massless branch. Its main outside input is the **decaying plane interaction** from a 2026 OpenAI research preprint. The input and its status are specified at the start of the proof. We derive the scalar and finite-volume estimates needed to convert it to a statement about log partition functions. We do not assume that convergence of local correlations alone determines an additive constant.

## How to check the proof

1. Review the map in [local.md](local.md) against the cited preprint. Check especially that singleton occurrences are averaged only when isolated, that the logarithm precedes the expectation, and that the scalar removed uses independent uniform spins.
2. In [solution.md](solution.md), verify the plane hypothesis (10) against Proposition 6.2. Check the factor of inverse area in (14) and the three terms in (15). All comparisons use periodic spin measures.
3. For the pure model see [signs.md](signs.md) and [free.md](free.md). The extra formulas for deleting zero modes document the difference between removing one null pair and an entire constant Fourier block. Only (F10) is needed for the interacting result.

## Checks

Run in this directory with Python 3.10 or newer and the standard library.

```sh
python -B check.py
python -B scalar_test.py
```

- [check.py](check.py) and [output](check.txt) test small-torus signs with rational weights, the zero-mode insertion and convergence of the free products. The numerical rows use floating point and may vary slightly across systems.
- [scalar_test.py](scalar_test.py) and [output](scalar_test.txt) check the scalar identity by exact enumeration in a nearest-neighbor Markov example. This tests the combinatorics in one dimension. Neither script tests the infinite-plane renormalization hypothesis.

## Sources and scope

- [Physics Commons PC-12295](https://openrsi.foundation/openrsi-physics/commons/p/PC-012295/) and [Giuliani, Section 5, pp. 24–25](https://arxiv.org/pdf/2110.09372#page=24).
- [Giuliani and Mastropietro, Theorem 1.1](https://arxiv.org/pdf/1211.3030#page=4) and [Berg on modular invariance](https://arxiv.org/pdf/2302.01185).
- [OpenAI, Conformal universality of bulk Ising correlations under weak interactions, September 2026, Theorem 1.1 and Sections 5–6](https://github.com/openai/math/blob/adc7f1241b42e322a6451854ab7e4b4c146bf78a/preprints/Conformal-universality-of-bulk-Ising-correlations-under-weak-interactions-September-23-2026/paper.pdf) and [repository context](https://github.com/openai/math/blob/main/README.md).

The first source poses the shape problem. The long-cylinder theorem in the second bullet identifies a central charge under more restrictive interaction hypotheses. Its ordered limits do not evaluate the finite term for every aspect ratio. The modular formulas for the pure model provide context. We compute its normalization directly. The third bullet supplies the critical trajectory and the method of local comparison. The manuscript PDF used here has SHA-256 `8a815e7845436e07e663f9bc98ebc45fc642932a83bc9a0d35953ba32e5616c5`. Its results are being used as preprint theorems and warrant independent scrutiny.

See the [dated work log](log.md) for the search, changes of approach, checks and limitations.
