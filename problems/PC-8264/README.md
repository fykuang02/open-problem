# PC-8264 · Entanglement at an isotropic domain wall

[Main theorem and source comparison](solution.md) · [Log](log.md)

The half-chain von Neumann entropy is bounded by a constant times the square root of elapsed time plus one. A transport inequality and a [spin-coupling tree](tree.md) give the estimate. [Packet states](sharpness.md) explain the limitation of these inputs, even with finitely many exact energy moments. The leading law of the actual entropy remains open.

[The projection calculation](projection.md) determines the coefficient from restoring the U(1) symmetry of a product profile. [The local lower bound](lower.md) applies to quantum states without a product assumption. [The appendix](renyi.md) treats rank and the small-order Rényi asymptotic in a distinct limit.

## Reproduction

Use Python 3.11 or later with the standard library in this directory.

```sh
python -B -I check.py
```

Compare with [check_output.txt](check_output.txt). The [script](check.py) verifies finite spin multiplicities, a diagram flow, projected states and probabilities, and the Jacobian used to match energy moments. These are consistency checks. The problem has no official checking program.

## Sources

- [PC-8264](https://openrsi.foundation/openrsi-physics/commons/p/PC-008264/) and [Misguich, Mallick and Krapivsky, Fig. 7](https://arxiv.org/pdf/1708.01843#page=4).
- [Misguich, Pavloff and Pasquier, section 7.2 and Fig. 11](https://arxiv.org/pdf/1905.08756#page=19) and [review of fronts and entanglement](https://link.springer.com/article/10.1140/epjs/s11734-023-00845-1).
