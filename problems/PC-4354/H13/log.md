# H13 research notes · 29 December 2026

## Starting point and search

We reproduced [Wang's #7031](https://github.com/OpenRSI-Foundation/physics-commons/issues/7031)
on the pinned v7 strip with bond dimension 2,000. The original
program gave about $-0.731167071441$ before the allowances and
$-0.731144$ with its certificate. We then computed the strip
windows independently. The largest Frobenius difference for the
eight even matrices was $3.70\cdot10^{-14}$ rounded up. As a
separate diagnostic, on the eight original matrices we used the
first-layer energy routine in
[check_strips.py](https://github.com/wjw12/hubbard-2d-certificates/blob/c6812cb9dd83b0c5e3c5d40c1b7a9d349813a23e/H13-energy-bounds/strips/check_strips.py)
and our [base.py](base.py) with identical gates.

| Gates | Original routine | This implementation |
|---|---:|---:|
| Identity | −6.214878617246805 | −6.214878617246807 |
| Original | −6.957726537912813 | −6.957726537912814 |
| New first layer | −6.954586478221062 | −6.954586478221063 |

We proposed second-layer gates in each spin sector by optimizing
the rotated local observables on the real orthogonal group. The
penalized objective is still quadratic on this group. For a mode
with $C'=V^\top cV$ expand the square as
$$
 (C'-c)(C'-c)^\top=V^\top cc^\top V+cc^\top-C'c^\top-c(C')^\top.
$$
Thus the first two terms modify a central Hamiltonian and a
constant. The others modify the exterior matrices. We used a
Cayley parametrization with occupation-dependent scaling. For
joint optimization we differentiated the two strip contractions
in reverse, varied the first layer along skew generators with
a local density preconditioner, and reoptimized the second layer.
These search steps are unnecessary for verification.

| Search stage | Per-site value before the arithmetic and state allowances |
|---|---:|
| Add only the gate at columns 1 and 2 | −0.731675597 |
| Both offsets with unit weights | −0.731776944 |
| Reciprocal weights 3/2 and 2/3 | −0.731786896 |
| Joint first and second layer search | −0.731896252 |

The first row has no overlapping bonds between changed gates.
The last three rows include an **upper estimate** of the mixed
correction. They do not give the exact energy of the circuit.
The final first-layer energy alone is about $-0.730970818$.
The net gain appears only after combining the layers.

## How much can a six-column contraction recover?

The mixed term on a shared bond is also bounded **below** by
the negative of its penalty. In the square of [MIDDLE.md](MIDDLE.md)
use a plus in place of a minus. This gives the corresponding
lower estimate for the *same stationary trial state* by changing
both penalty signs. The absolute error analysis in
[BUDGET.md](BUDGET.md) is unchanged.

In the [recorded run](check_output.txt) the two computed penalties
before dividing by 16 sum to less than $0.004027$ (each printed
to 14 decimal places). The exact pre-allowance upper sum is $A$,
the first signed fraction in [BUDGET.md](BUDGET.md). Therefore
the energy density $h$ of this fixed translated trial state obeys
$$
 -0.732404 < A-\frac{0.004027}{8}-0.000004
             <h\le A+0.000004<-0.731892.
$$
This lower estimate concerns only the circuit, before the
canonical tiling argument. It gives **no lower bound on the
ground-state energy**. An exact evaluation of shared bonds on
this fixed state cannot by itself reach the next window.
Improving the strip state or improving the independent lower
bound has greater potential.
