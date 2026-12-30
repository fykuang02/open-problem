# Dependency checklist

**Only scaling hypothesis.** [README](README.md) states (C), the separated spin limit of the critical nearest-neighbor Ising ferromagnet in zero field. The result is conditional. It excludes threshold atoms and makes no uniform gap claim.

**External mathematical inputs.**

* [Aizenman–Duminil-Copin](https://arxiv.org/pdf/1912.07973#page=27), Proposition 5.1, Theorem 5.6 and Corollary 5.8, supply axial comparison and two-scale susceptibility bounds. [Ding–Song–Sun](https://arxiv.org/pdf/2107.09243#page=2), Corollary 1.3, supplies the signed-field covariance bound. The Gaussian branch uses [Lee–Yang in Newman's formulation](https://fig.if.usp.br/~marchett/rg/inequalities-ising-models-field-theories-which-obey-lee-yang-theorem_newman.pdf#page=1) and Hadamard factorization.
* [Bai #8668, pinned proof](https://github.com/wwwbxy123/physics-commons-solutions/blob/587d86d031fe69d92e23f7e29b370c3ae7f7bd1e/pc-90691/proof.md), Theorem 3.1 supplies filtered positivity. Proposition 5.1, Lemma 5.2, Theorems 5.3–5.4 supply the radial representation, domain and spectral bounds, and the replica inequalities under (C). We do not take Bai Theorem 6.1 or any part of (M) as input.
* [Huang v2](https://hexagonmath.org/pdf/2612.02399v2), §§2, 3, 4, 5 and 7, and [v1](https://hexagonmath.org/pdf/2612.02399v1#page=15), Proposition 2.1, are sources of the plane, current and collision arguments. Proofs of the parts used are included. [Goel](https://hexagonmath.org/pdf/2612.07009v1#page=8) and Bai §6 motivate the cone approach.

**Internal order.** [Collision §1](collision.md) → [Bubble](bubble.md) → Wick conclusion or (L). In the latter case [Collision §§2–4](collision.md) → (N) → [Spectral §§2–4](spectrum.md) → one-dimensional invariant threshold projection. [Spectral §5](spectrum.md) → [Fourfold](fourfold.md) → strict angular sign. Independently (L) and Bai's folding → [Radial](radial.md) → bounded phase insertions. [Threshold](threshold.md) combines the last three conclusions. Spectral §1 is used throughout.

**Checks.** [Check report](checks.md) lists three standalone scripts. They use the Python standard library and no input files. [Research log](log.md) is a chronology. The search scripts, reference snapshots and exploratory probe are unnecessary for review.
