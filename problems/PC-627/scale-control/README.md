# Joint axial decay bounds and thermal widths for unequal Ising couplings

[3D Ising B6](https://openrsi.foundation/openrsi-physics/ising-3d/B6/) · [PC-627](https://openrsi.foundation/openrsi-physics/commons/p/PC-000627/) · Partial results for review, 29 December 2026

Consider the nearest-neighbour ferromagnet on $\mathbb Z^3$ with log weight $\sum_{x,i}\beta J_i\sigma_x\sigma_{x+e_i}$, spins $\pm1$, fixed $J_i>0$ and zero field. Every bond occurs once. Evaluate the critical free row $G_c$ at this shape's own $\beta_c(J)$. The question is whether changing $J$ changes any critical power.

## Main result

Let $a_i=\liminf_{n\to\infty}-\log G_c(ne_i)/\log n$ and $a_*=\max_i a_i$. Then
$$
 1\le a_i\le71/27,\qquad
 \boxed{\quad D:=\sum_{i=1}^3 1/a_i\ \ge\
 2+\frac{(a_*-1)(a_*-2)_+}{2a_*} .\quad}
$$
In particular the harmonic mean of the three decay powers is at most $3/2$. This does not require their existence as limits or any symmetry interchanging the axes.

If $D=2$, all three decay limits exist. With $R(x)=\max_i |x_i|^{a_i}$ we obtain
$$
 G_c(x)=R(x)^{-1+o(1)},\qquad
 \gamma=1,\quad \delta=3,\quad \beta_{\rm mag}=1/2,\quad \nu_i=1/a_i .
$$
Here $\gamma$ measures disordered susceptibility, $\delta$ the critical isotherm, $\beta_{\rm mag}$ spontaneous magnetization and $\nu_i$ the disordered exponential correlation length. These are implications at an equality threshold. **We do not prove that any coupling ratio reaches the threshold.**

The argument in [Slabs §§1–4](slabs.md) uses one reflecting plane. At susceptibility $s$ the exponential length $\xi_i$ obeys
$$
 \xi_i^2\le C_J s\sum_{0\le k\le\xi_i}(k+1)G_s(ke_i).
$$
Compare this bound with the [correlation box lower bound](../width-comparison/profile.md) along one common sequence of levels. [Slabs §§5–6](slabs.md) treat bounded amplitudes and give weighted axial sum bounds at arbitrary trial powers on the surface $\sum_i1/p_i=2$.

## What this says about comparing two ratios

At a common height $v$ count the sites on each axis with $G_c\ge v$ and multiply the three counts to get $L(v)$. For two fixed shapes $A,B$, if **each** has $L(v)\le v^{-2-o(1)}$ as $v\downarrow0$, then
$$
 \log\frac{W_A^{\rm rev}(M)}{W_B^{\rm rev}(M)}=o(\log M).
$$
The signed thermal average therefore tends to zero. If $L(v)=O(v^{-2})$ for both, the log difference is $O(\log\log(3M))$. [Widths](widths.md) also gives a bound for the density of the original thermal law over all levels. The simultaneous count hypothesis holds in the equality case above. It remains unproved for arbitrary pairs, and **universality in B6 remains open**.

## Additional results

| Note | Result and scope |
|---|---|
| [Contrast](contrast.md) | On every ray $(a,a,c)$ the pressure response to splitting the equal couplings has a finite positive limit from below. The critical covariance has absolute tail $O(R^{-1/2}\log^2(2+R))$. Its signed sum changes by at most $C\epsilon^{1/8}\sqrt{\log(2+1/\epsilon)}$ at distance $\epsilon$ from a fixed critical vector in this plane. Splitting the pair is distinct from moving along the family of critical ratios. |
| [Curvature](curvature.md) | A two-component current identity gives a one-sided bound on mixed thermal derivatives. It excludes polynomially narrow concentration on fixed level bands when $M W(M)=o(\log M)$. |
| [One conditional step](short.md) | Inverse moments for a single row, a change of the smoothing law, and a truncated reciprocal return probability estimating the reverse thermal width up to logarithms. The conditional kernel still depends on the chosen shape. |

## Sources and checks

The original question is [Coley, BS8 B](https://arxiv.org/pdf/1710.02105#page=15). The main proof adapts [Duminil-Copin and Panis, Lemmas 2.3–2.5 and (2.28)](https://arxiv.org/pdf/2404.05700#page=10) to a single half-space and uses the earlier [plane estimates](../fixed-ratios/planes.md), [growth inequality](../layer-comparison/growth.md) and [field comparison](../layer-comparison/field-counts.md). The separate contrast proof builds on [Jinchen He, #13269](https://github.com/OpenRSI-Foundation/physics-commons/issues/13269). See the [work log](log.md) for distinctions from other submissions, dependencies and checks.

PC-627 has no official checker. Run these local tests from this directory in the central repository with Python 3.10 or newer. They use only the standard library. The short-step test reuses the adjacent [finite-torus routines](../width-comparison/check_spatial.py). The final command tests the four component programs with deliberate errors in memory. The torus enumeration independently checks the mixed derivative inequality.

~~~text
python -I -B -OO check_slabs.py
python -I -B -OO check_contrast.py
python -I -B -OO check_curvature.py
python -I -B -OO check_torus.py
python -I -B -OO check_short.py
python -I -B -OO check_controls.py
~~~

[Recorded output](check_output.txt). Finite identities and sign checks do not certify the infinite-volume proofs. No Monte Carlo, bootstrap data, numerical critical point or assumed exponent enters the estimates.

See the [independent audit](AUDIT.md), [work log](log.md) and [redacted research timeline](trace/README.md).
