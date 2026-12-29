# Nonperturbative correlation bounds in thermal dipole-conserving Bose lattices

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-5171](https://openrsi.foundation/openrsi-physics/commons/p/PC-005171/).

## Universal bounds at fixed positive temperature

Use the two species with independent number symmetries and a shared dipole symmetry as in the question. Assume a fixed finite local occupation cutoff, interaction range $R_0$, bounded term norms and a bounded count of terms per site. In the bulk each allowed matrix element has zero total charge change for each species and zero first moment of the summed charge change, in local unwrapped coordinates. On open boxes one can take this termwise form by averaging over the symmetries. Allow arbitrary boundary terms outside the support of the test rotation. Take Gibbs density matrices at fixed finite $\beta>0$, with chemical potentials allowed, and then thermodynamic limits with the test sites deep in the bulk. The argument works in fixed number sectors when the Hamiltonian preserves them.

For $r=|x-y|\ge1$, the following bound holds for the absolute two-point function of each displayed field, with positive constants $c,C$ independent of the separation and exterior.

| Field | Dimension | Bound |
|---|---|---|
| $b_a$ | 1, 2 | 0 |
| $b_a$ | 3 | $C e^{-cr}$ |
| $b_a$ | 4 | $C(1+r)^{-c}$ |
| $b_1 b_2^\dagger$ | 1 | $C e^{-cr}$ |
| $b_1 b_2^\dagger$ | 2 | $C(1+r)^{-c}$ |

In particular the vanishing below dimension three is a bound on the correlator at each fixed nonzero separation, even for a limit selected by boundary terms.

## Complex rotation

For the one-body bound take $G=\sum f(z)(n_1+n_2)_z$ and set $s=2$. For the relative bound take $G=\sum f(z)n_{1,z}$ and $s=1$. Write $B$ for the selected field. The conjugate of $B_x B_y^\dagger$ by $e^G$ is $e^{-f(x)+f(y)}B_x B_y^\dagger$. On a bulk transition attached at $z$, the exponent change is bounded by $C h_z$, where $h_z$ is the supremum of the absolute order-$s$ derivatives of a smooth real profile on the radius-$2R_0+1$ ball. Indeed constant Taylor terms cancel for both choices, and the linear terms cancel for the common charge. Choose $\sup_z h_z\le1$. The Hermitian part of $e^GHe^{-G}$ differs from $H$ by norm at most $C\sum_z h_z^2$, by the bound on $\cosh u-1$ for bounded $u$ and the fixed local dimension.

For completeness let $e^GHe^{-G}=D+iK$ with $D,K$ self-adjoint. Trotter splitting and Schatten Hölder with exponent $m$ on the $m$ positive factors and infinity on the unitaries give $\|\exp[-\beta(D+iK)]\|_1\le\operatorname{Tr}e^{-\beta D}$. The eigenvalue perturbation bound and conjugation inside the trace therefore yield

$$
 |\langle B_x B_y^\dagger\rangle|
 \le \|B\|^2\exp\left[-f(x)+f(y)+C\beta\sum_z h_z^2\right].
$$

No bound on the magnitude or first derivative of $f$ is needed for the common rotation, only its curvature.

## Four profile estimates

Translate $x$ to the origin. Fix a smooth cutoff $\chi$ equal to one on the ball of radius $1/2$ and zero outside the unit ball. Use profiles supported strictly in the bulk. The implicit constants below do not depend on the exterior.

* For $d=2s-1$, use $f(z)=a r\chi(2z/r)$, taking $r$ larger than a fixed multiple of the range. The gain is $ar$, and the cost sum is at most $Ca^2r^{d+2-2s}=Ca^2r$. A sufficiently small fixed $a>0$ proves exponential decay.
* For $d=2s$, take the sum of $a\chi(z/L)$ over radii growing by factors of four from a fixed large multiple of $R_0+1$ up to $r/2$. Each annulus contributes $a$ to the gain and at most $Ca^2$ to the cost sum. The enlarged derivative annuli are disjoint by the choice of starting scale. There are $\log_4 r+O(1)$ terms. Choose $a$ sufficiently small to get a positive power.
* For $s=2$, $d=1$, let $v=y/r$ and take $f(z)=-a(v\cdot z)\chi(z/L)$ with $L>2r$. Its gain is $ar$ while the cost is $O(a^2/L)$. Fix any $a>0$ and send $L$ to infinity after the volume limit. The derivative restriction holds eventually. Then let $a$ diverge.
* For $s=2$, $d=2$, sum the preceding linear-cutoff profile over $m$ radii increasing fourfold starting above $4(r+R_0+1)$, replacing $a$ at each scale by $a/m$. The total gain is $ar$, and the sum of costs is $O(a^2/m)$ because the enlarged curvature annuli are disjoint. Take the volume limit first, then $m\to\infty$ at fixed $a$, then $a\to\infty$. This proves exact vanishing.

These bounds tolerate boundary symmetry breaking since every finite test profile can be placed away from the boundary before sending its support to infinity.

## Relation to earlier work

Qingyun Qian [#7121](https://github.com/OpenRSI-Foundation/physics-commons/issues/7121) gives thermal infrared exclusions, spin-wave rates and a vortex analysis. I turn the dimensional correlation-rate predictions into bounds on a class of quantum Hamiltonians. The identical vanishing in d = 2 extends to boundary-selected limits, without an average over tilts.

[Wang, Chen and Ye](https://arxiv.org/abs/2412.10280) motivate the common dipole charge. I adapt the quantum complex rotation method of [Benassi, Fröhlich and Ueltschi](https://arxiv.org/abs/1612.02478) to profiles with cancellation of their affine part.

## Scope and verification

These are upper bounds with constants depending on temperature and the local bounds. I do not prove positive order in higher dimensions, remove the occupation cutoff or settle the vortex transitions. The script checks the pointwise second-difference costs of radial profiles on a two-dimensional lattice and the affine cancellation for arbitrary finite displacements satisfying the dipole constraint. Run `python -B -X utf8 check.py` with Python 3 (standard library) and compare with [check_output.txt](check_output.txt).
