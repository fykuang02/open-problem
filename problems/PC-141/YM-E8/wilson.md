# Application to YM-E8

We use the finite-regulator comparison of [Shuailiang Ge, #15497](https://github.com/OpenRSI-Foundation/physics-commons/issues/15497). Fix the spatial three-torus, mesh, coupling and time cuts in both readings. Let the compact connected simple gauge group have finite center $C$, and take a faithful finite-dimensional unitary representation $R$ and plaquette weight $\exp(b\,\mathrm{Re}\,\mathrm{Tr}\,R(U_p))$, $b>0$. All transfer powers count lattice steps.

## Why the comparison applies

On the compact space of spatial links use product Haar probability. Give each end of one time step half of its spatial plaquette weight, and integrate the temporal links. The kernel is continuous, strictly positive and symmetric, by time reversal and Haar invariance.

The purely temporal plaquette terms at identity temporal links give a product convolution with one-link factor $\exp(b\,\mathrm{Re}\,\mathrm{Tr}\,R(g))$. This factor is of positive type. Expand the exponential of the sum of the character and its conjugate, each with coefficient $b/2$. Every term is a nonnegative multiple of a character of a tensor product, and convergence is uniform. Each character gives a positive semidefinite convolution by the matrix coefficient identity for the character of $g^{-1}g'$. Integrating the temporal links averages a vertex gauge transformation of one spatial slice. This is an orthogonal projection commuting with the product convolution, by simultaneous gauge invariance of the latter. Sandwiching by the two equal spatial multiplication factors preserves positive semidefiniteness. The nonzero transfer spectrum lies on the gauge-invariant subspace.

Divide by the largest eigenvalue to obtain $T$ and normalize its positive top vector $\Omega$ in $L^2(dx)$. Compactness and positivity improvement give a simple top eigenvalue and a continuous strictly positive version of $\Omega$. With $\pi(dx)=\Omega(x)^2dx$, set $Pf=\Omega^{-1}T(\Omega f)$. This unitary change of Hilbert space gives precisely the reversible Markov operator in [the theorem](proof.md). Multiplying links crossing each spatial seam by a central element preserves both the action and the measure. These translations give the abelian group $\Gamma=C^3$, so $D=|C|^3$. Uniqueness of the normalized positive top vector implies its invariance.

In a periodic product of transfer kernels the ground factors cancel. On a stationary path they leave exactly a ground vector at each end. Conditional temporal links on each observed step have the same normalized Wilson law in both readings. Thus the distance treated in the theorem applies on the entire spatial volume, including those temporal links. Discarding coordinates can only decrease total variation.

For example, in the defining SU(2) theory $D=8$. Under (1), the coefficient $C_8$ in the asymptotic upper bound is between 0.97313875286660 and 0.97313875286661 by [the rational check](verify_sharp.py). The construction attaining this coefficient uses abstract reversible kernels with an order-eight symmetry. It does not model the local SU(2) plaquette action.

## Words, reflected products and limits

For a bounded slab word $F$, the reading error is at most $2d_s\|F\|_\infty$. With $G$ as in the theorem this suffices whenever $\|F\|_\infty G\to0$. For general words, clipping at height $A$ adds at most the two first-moment tails above $A$. This accommodates separately specified lattice normalizations provided the tails are controlled.

There is also a conditional consequence using only periodic moments. We invoke [Ge, #16740, inequality (1)](https://github.com/OpenRSI-Foundation/physics-commons/issues/16740) for the Wilson setting, with $s\ge1$. For $2ms\le M$, it bounds the error divided by the periodic $L^2$ norm of a nonzero test by

$$
 2\sqrt{d_s}+\sqrt{Z(M)/m}+\sqrt{2Z(M)(m-1)d_s}.
$$

Here $Z(M)\le D(1+q)$. Take $m=\min(\lfloor M/(2s)\rfloor,\lceil G^{-1/2}\rceil)$. Since $s/M\le G$, eventually the second choice is available. We get error $O_{D,q}(G^{1/4})\|F\|_{L^2(W_s)}$. Single-slice tests may use one step. This corollary is the only use of the first-occurrence estimate of #16740.

Apply the estimates to the normalized word or translated reflected product itself. For separately centered products also control the two means individually and require them to remain bounded. For instance, the difference of products of the means is bounded by the first mean error times the second periodic mean in absolute value, plus the second mean error times the first ground mean in absolute value.

The order of limits in [YM-E8](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E8/) matters. A sufficient use of this argument requires (1) with a common $q<1$ on the late regulators, with the mesh limsup taken first at fixed outer index. The subsequent outer limit of the mesh limsup of $(s+h)/M$ must vanish for each required slab. Then the same holds for $G$, using $\log x/(x\log\log x)\to0$ at large $x$. For the periodic-moment version one further needs the ordered limsup of $G^{1/4}\|F\|_{L^2(W_s)}$ to vanish for each relevant insertion. This transfers limits when the reference limits exist. These estimates do not establish the heat trace hypothesis, the required coverage and moments of the full generating family, existence of the ordered limits or a continuum mass gap.
