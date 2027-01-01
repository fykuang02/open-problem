# A sharp rate for periodic and ground-state slabs under a neutral heat trace bound

**Feng-Yuan Kuang** · Huazhong University of Science and Technology

[Physics Commons PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/) · [YM-E8](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E8/) · Partial result

A charged level can remain thermally occupied while the law of an entire short slab approaches its ground-state law. How fast must these two laws approach each other if one knows only a neutral heat trace bound?

Let $M$ be the time period, $s$ the number of observed steps, $h$ the stride and $D$ the order of the finite abelian symmetry group. Suppose the transfer is normalized by its vacuum eigenvalue and its neutral heat trace satisfies $H(h)\le1+q$ with fixed $0<q<1$. For $h\ge2$, $h,s=o(M)$ and $x=M/h$, the total variation distance obeys

$$
 d_s\le (C_D+o(1))\frac{s+h\log x/\log\log x}{M},
 \qquad C_D e^{C_D}=(D-1)/e.
$$

This improves the logarithmic term in [Shuailiang Ge's bound #15497](https://github.com/OpenRSI-Foundation/physics-commons/issues/15497). No charged gap is required. For $D\ge2$ the order is optimal among the reversible transfers specified in the proof. When $h=o(\log\log x)$ the leading constant is optimal in that class as well. The upper bound applies conditionally to Wilson slabs. Whether Wilson transfers attain it, and whether the heat trace and word estimates hold on the selected continuum family, remain open.

## Reading order

1. [The theorem and upper bound](proof.md) derive a finite estimate, equation (9), and its asymptotic refinement. A polynomial in the neutral transfer removes the largest nonconstant eigenvalues. Its coefficient estimates control the price of each extra step.
2. [Matching finite chains](examples.md) give a lower bound at every sufficiently large period and allowed stride. A group label is refreshed at a rare level. One endpoint event detects both the slab length and the distortion of the charged eigenfunction.
3. [Wilson application](wilson.md) specifies the common regulator, the treatment of temporal links and the additional conditions for normalized insertions.
4. [Numerical verification](checks.md) describes independent finite tests and their scope. See [recorded output](check_output.txt) and [redacted research log](log.md).

## Reproduction

From this directory run the following command with Python 3.10 or later. Only the standard library is used. The recorded run used CPython 3.14.0.

~~~sh
python -I -B verify.py
~~~

The scripts stop on failed checks. These are author-supplied tests. Physics Commons has no official checker for PC-141. The estimates and the construction are proved analytically.

## Relation to earlier work

- [Ge #15497](https://github.com/OpenRSI-Foundation/physics-commons/issues/15497) supplies the slab comparison, the one-sided modulus inequality and the endpoint identity. We retain the square root of the modulus variance in the filter error, bound the cost of the filter relative to its highest power and optimize the charged contributions.
- [#14068](https://github.com/OpenRSI-Foundation/physics-commons/issues/14068) studies electric heat traces using transverse Wilson transfers. Here the comparison with the fully neutral trace follows directly from positivity of shifted diagonals.
- [#10348](https://github.com/OpenRSI-Foundation/physics-commons/issues/10348) concerns recovery from several whole-period readings. Our polynomial acts on a neutral modulus within the proof of a single-period slab bound. No additional periodic readings enter the estimate.
- [Ge #16740](https://github.com/OpenRSI-Foundation/physics-commons/issues/16740) supplies a separate inequality for periodic second moments used in the application. [#17951](https://github.com/OpenRSI-Foundation/physics-commons/issues/17951) concerns a conditional continuum gap. [#18630](https://github.com/OpenRSI-Foundation/physics-commons/issues/18630) compares different actions. We keep the action fixed throughout.
