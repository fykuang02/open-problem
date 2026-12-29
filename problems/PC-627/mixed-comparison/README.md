# Distant mixed correlations at two fixed coupling ratios

[Physics Commons PC-627](https://openrsi.foundation/openrsi-physics/commons/p/PC-000627/) · [3D Ising B6](https://openrsi.foundation/openrsi-physics/ising-3d/B6/) · Partial results for review, 30 December 2026

**Open question.** Does $\log(W_A^{\rm rev}/W_B^{\rm rev})=o(\log M)$ hold for every pair of fixed positive coupling ratios? We derive stronger necessary conditions for a counterexample. We do not prove that these conditions are impossible.

For spins $\pm1$ on $\mathbb Z^3$ use zero field and one term $\beta J_i\sigma_z\sigma_{z+e_i}$ per bond in the log weight. Tune each shape separately below its transition to susceptibility $s=\chi_J(\beta)=t^2$. Write
$$
 e_0=\tfrac12\sum_i J_i\sigma_0(\sigma_{e_i}+\sigma_{-e_i}),\qquad
 R_J(t;x,y)=\operatorname{Cov}(e_0,\sigma_x\sigma_y),\qquad
 m_J(t)=\sum_{x,y}R_J(t;x,y)=\chi'_J(\beta).
$$
Let $\mathcal A_J(s)=m_J(t)/(2s^2)$, $g_J(t)=t\mathcal A_J(t^2)$ and
$$
 W_J=\int_1^\infty\frac{ds}{2(M^2+s^2)\mathcal A_J(s)},\qquad
 \pi_{J,M}(ds)=\frac{ds}{2W_J(M^2+s^2)\mathcal A_J(s)} .
$$
The [reverse width](../width-ratios/windows.md) uses the total current return in place of $\mathcal A_J$. It is comparable to $W_J$ for each shape. The questions and results below require no additional critical superlevel count hypothesis, numerical critical couplings, Monte Carlo estimates or bootstrap dimensions.

## What a width discrepancy would require

Suppose $W_A^{\rm rev}/W_B^{\rm rev}\ge M^\lambda$ along a sequence with $\lambda>0$. For example put $\epsilon=\lambda/10$. At each sufficiently large $M$ on the sequence, one can select one product $U\times V$ of two lattice boxes, each of whose six sides has at least $M^\epsilon$ sites. The ranges of the two boxes are separated from zero and from one another in **each coordinate** by at least $M^\epsilon$. There are at least $M^\epsilon$ disjoint center intervals $[t-M^\epsilon,t+M^\epsilon]$ such that on each of them
$$
 \min_{b\ \text{in interval},\,x\in U,\,y\in V} R_B^\perp(b;x,y)
 >
 M^\epsilon \max_{a\ \text{in interval},\,x'\in U,\,y'\in V} R_A(a;x',y').
$$
Here $a,b$ are square roots of susceptibilities. $R^\perp$ is a nonnegative part of $R$ defined below. All four positions can vary independently. The boxes stay the same even as the interval changes. This follows from [Rectangles §1](rectangles.md) and [Contacts §5](contacts.md) with $\rho=\alpha=\nu=2\epsilon$ and $\kappa=\lambda/2$. The selected centers can be taken from a set of original $\pi_{A,M}$ mass at least $c/(1+\log M)^C$.

There is also a comparison that allows the two spatial scales to be completely different. Multiply each response by $D(x)D(y)$ where $D(x)=\prod_i(1+|x_i|)$. The minimum at $B$ still dominates when the maximum for $A$ ranges over **all** site pairs with $|x'_i-y'_i|\ge\max(|x'_i|,|y'_i|)/3$ in every coordinate. See [Probes (6)](probes.md). The weights are geometric. They are part of this second test only.

## What can be removed

* [Contacts](contacts.md) uses the exact spin identities at both ends of a bond to put the Hilbert vectors on a sphere. The projection onto the diameter and the transverse lengths are fixed by the two-point row. Aligning the transverse directions gives $R^\parallel$ and the remainder $R^\perp=R-R^\parallel$ measures the variation of their directions. Both are nonnegative. The proof shows $\sup_{x,y}D(x)D(y)R^\parallel(t;x,y)\lesssim_J s(1+\log s)^9$ and a loss of at most $C_J(1+\log s)^3/s$ from $\mathcal A_J$. Using the transverse part alone at high levels changes the **ordinary** width by a relative $O_J(M^{-1/3}(1+\log M)^3)$.
* [Persistent](persistent.md) rules out separation supported only by pairs that change as the two temperatures vary. Its one-sided version uses the corrected fourth-cumulant monotonicity theorem. [Shape](shape.md) derives the two-sided version's extra derivative estimate through an all-orders contraction with a prescribed pairing. This removes the former lower threshold on $\lambda$ for backward intervals.
* [Rectangles](rectangles.md) passes from entries to boxes by transfer matrices, polynomial approximation and a counting argument. [Probes](probes.md) gives a separate test using one prescribed first spin in its own correlation corner and $O((1+\log s)^9)$ individual partners. The resulting square-level quadrature has $O_J(\log\log M)$ additive error on the log width, given the infinite-volume inputs.
* [Spatial](spatial.md) bounds the thermal derivative by energy covariances away from a growing neighborhood of the origin. [Field](field.md) uses a rooted specialization of Huang's inequality, improves the lower bound on the sixth-cumulant deficit from $c A_i^{5/2}$ to $c A_i^{7/4}$, and gives an obstruction to a positive-association shortcut on general graphs.
* [Obstruction](obstruction.md) gives artificial lattice arrays with a common varying two-point row, the centered Gram inequality, monotone cross-product remainder, the exact forward displacement identity and a reversible completion. They can have different width powers. They violate spin identities. For $d>0$ they also violate the full uncentered signed-field bound. They test the logical reach of the indicated reductions.

## Missing step and scope

An upper bound preventing the fixed-box discrepancy in both orderings would suffice. Neither the scalar slope estimates nor the alignment calculation restricts how fast the remaining directions decorrelate in two different models. The next comparison has to control that part, possibly using further consistency among the four choices of spin labels or the Gibbs structure of the two currents.

At $M=2^{n+1}$ the [signed identity](../thermal-weight/comparison.md) is
$$
 2n\log 2\, D_n=\log(W_A^{\rm rev}/W_B^{\rm rev})+O_{A,B}(1).
$$
The sought width comparison would give $D_n\to0$. By [thermal scales](../critical-comparison/thermal-scales.md), an existing susceptibility exponent at one shape would then transfer to the other. Other exponents require further arguments. None of these general universality statements follows yet.

## Checking the results

Five partial results share this material. The first three concern [susceptibility derivatives](shape.md), [persistent spatial separation](rectangles.md) including [sparse probes](probes.md), and [the contribution fixed by bond identities](contacts.md). The other two give [energy estimates](spatial.md) and [sixth-cumulant estimates](field.md). [Persistent](persistent.md) and [Obstruction](obstruction.md) provide supporting arguments. There is no official checker. See the [review and source comparison](AUDIT.md), [research log](log.md), [redacted trajectory](trace/README.md) and [recorded outputs](check_output.txt).

Run from this directory with Python 3.10 or later. The first ten programs use the standard library. The last two independent comparisons also require NumPy. We used Python 3.14.0 and NumPy 2.4.3.

```sh
python -I -B check_contacts.py
python -I -B check_field.py
python -I -B check_persistent.py
python -I -B check_rectangles.py
python -I -B check_shape.py
python -I -B check_spatial.py
python -I -B audit_controls.py
python -I -B audit_direct.py
python -I -B audit_parity.py
python -I -B audit_sensitivity.py
python -I -B audit_arrays.py
python -I -B audit_transfer.py
```
