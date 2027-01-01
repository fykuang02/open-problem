# PC-4354 H3 · A bound on individual pair peaks at small nonzero momentum

Feng-Yuan Kuang · Huazhong University of Science and Technology

**Partial result for PC-4354, H3.** See the [combined research log](../h3next/log.md) and [reproduction output](../h3next/REPLAY.txt). This extends the [H3 density calculation](../h3next/README.md) to momenta that can stay a fixed distance from zero. The original [H3](https://openrsi.foundation/openrsi-physics/hubbard-2d/H3/) threshold of 0.20 remains open.

On periodic square lattices set $t=1$, $t'=0$, $U=8$ and $N/L^2\to7/8$. Take any sequence of fixed-total-number states whose energy per site converges to the thermodynamic minimum at this density. This includes every choice of exact ground state at fixed total number. A spin constraint that leaves positive excess energy density is outside the conclusion.

Let $q_L$ be any allowed momentum, using its shortest representative modulo $2\pi$. Write $Q=\limsup_L |q_L|$ in radians per lattice spacing with the Euclidean norm. With the [normalized d-wave singlet](../h3next/PROOF.md), define
$$
 D_q=L^{-2}\sum_x e^{-iq\cdot x}\Delta_x,\qquad
 A=2\limsup_L\sqrt{\langle D_{q_L}^\dagger D_{q_L}\rangle}.
$$

For $0\le Q\le0.04$ the bound is
$$
 A < 0.218818897+0.406\,Q.
$$
The same certificates give the following disk bounds.

| Maximum $Q$ | Strict upper bound on $A$ |
|---:|---:|
| 0 | 0.218818897 |
| 0.025 | 0.228294 |
| 0.040 | 0.235055 |
| 0.060 | 0.245858 |

These bounds include the largest single peak in each disk, by choosing a maximizing momentum at each size. They do not control the sum of the weights in a disk of fixed radius. See the [separate shrinking-neighborhood result](../h3next/README.md) for collective weight.

## Argument and checks

The [proof](PROOF.md) transfers the pair momentum into a constant bond phase. This gives a minimizing state for a twisted Hamiltonian. We retain the stationarity defect relative to the untwisted Hamiltonian in Jiewen Wang's [#7079](https://github.com/OpenRSI-Foundation/physics-commons/issues/7079) reductions. A Clifford expansion and bounds on cubic and quintic forms control that defect. All arithmetic added here uses integers and rationals. The upstream plane-wave positivity tests and the improved trial energy at filling 7/8 retain their bounded floating-point error hypotheses. See the [pinned energy and matrix sources](../h3next/SOURCES.md).

Use Python 3.11 or newer with its standard library. Replace NEW by a byte-preserved copy of [H03-pair-order-ceiling at d2e8216b](https://github.com/wjw12/hubbard-2d-certificates/tree/d2e8216be7214436e6b59752c5c8da72d0a76362/H03-pair-order-ceiling). Run in this directory.

~~~console
python -IB crosscheck.py
python -IB build.py NEW
python -IB verify.py NEW
~~~

* The [cross-check](crosscheck.py) tests both Clifford identities by direct multiplication, and compares 64 columns with direct Fock action on a $3\times3$ torus. [Recorded output](crosscheck.txt) is included.
* The [reconstruction](build.py) uses [costs.py](costs.py) to regenerate [costs.json](costs.json) from the 19 source files. Each row records the file SHA-256, two current numerators, the hopping numerator and their common denominator. All 19 matched in the replay. The code here does not repeat the upstream plane-wave matrix tests.
* The [scalar checker](verify.py) uses the saved integer costs and the two pinned files inputs.json and lines.json. It verifies the stated strict comparisons on all eleven field intervals, including the endpoint test for the linear bound. It requires no matrix files. To check that the saved costs belong to the input certificates run the reconstruction as well.

The checks establish the finite comparisons. The analytic argument and upstream assumptions remain part of the result.
