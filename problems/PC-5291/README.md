# A far-tail restriction on swap-slab facilitation in a soft-sphere liquid

The empirical saturation fit in [Herrero and Berthier, Eq. (5)](https://arxiv.org/pdf/2310.16935) uses a finite distance range. The distinction between this fit and an infinite-distance exponential rate matters. In an equilibrium continuous-time version of the slab dynamics with a finite-range inverse-twelfth core, **a nonzero pure exponential cannot be the leading far tail at fixed temperature**, provided the bulk bond correlation crosses the chosen level regularly. The argument below also gives spatial control over a growing time window. It does not determine the fitted length in the measured regime.

## Setup and result

Use a two-dimensional periodic box at fixed number density, in units of mean diameter. Start with the same canonical sample in two copies, including velocities and any thermostat. Use unit mass. In A, mix molecular dynamics with diameter swaps confined to the fast slab. B runs translation-covariant bulk molecular dynamics everywhere. Assume both processes retain their canonical marginals at every deterministic time. Use a schedule fixed in advance or independent of the evolving state, with finitely many swap blocks on compact time intervals at finite volume, with each block preserving the canonical law, leaving positions and velocities unchanged and modifying only diameters of particles then in the slab. For example, proposals symmetric at fixed positions with the Metropolis acceptance rule have this property. The diameter multiset is fixed, assignments uniform before Boltzmann weighting. Take pair scales bounded above and bounded away from zero.

The potential class includes [Berthier et al., Eq. (1)](https://arxiv.org/pdf/1811.12837) with the spatial dimension set to two. It is nonnegative, twice continuously differentiable away from zero, zero beyond a fixed $r_c$ (an upper bound over pair types), and has $U(r)\ge c_0r^{-12}$ at sufficiently small $r$. Its force and force derivative are bounded by $C(1+r^{-13})$ and $C(1+r^{-14})$ inside range, uniformly in type. For the cited cutoff formula, in $y=(r/\sigma_{ij})^2$ the interior potential is proportional to $y^{-6}$ minus its quadratic Taylor polynomial at the cutoff. The third derivative is negative, giving the required sign on the left.

Between blocks take Newton dynamics, or add a global force $-\zeta v_i$ in each copy with stationary canonical marginals and $\mathbb E\zeta^2=O(1/N)$. For instance the exact Nosé–Hoover equations $Q\dot\zeta=\sum_i |v_i|^2-2NT$ with $Q$ proportional to $N$ and canonical extended initialization have this property. The extra Gaussian energy $Q\zeta^2/2$ gives invariance because the extended energy derivative is $-2NT\zeta$ and the flow divergence is $-2N\zeta$, in units $k_B=1$. At finite volume the extended energy grows at most quadratically in elapsed time between blocks, excluding collisions. No ergodicity of this thermostat is assumed.

For a fixed initial bin centered at distance $x$ from the nearest fast slab take the expected sum over initial tags of their fractions of retained initial neighbors, divided by the expected tag count. Use a fixed convention in $[0,1]$ when there are no neighbors, the same in both copies. The initial and final tests use bounded pair-type distance cutoffs, possibly different, with either initial or current types for the final test. This includes the initial $1.35\sigma_{ij}$ rule and the threshold 0.7 in the slab work. Write $C_A,C_B$ for these two mean profiles, tagging at time zero. A fixed rectangle suffices, since the estimate is uniform along the slab and extends by averaging to a full strip.

For fixed $T>0$, $0<t_0<\infty$, $0\le a<5/12$ and every $0<c<(5/12-a)/r_c$ we obtain, for all sufficiently large $x$,
$$
 \limsup_{N\to\infty}\sup_{0\le t\le t_0 x^a}
 |C_A(x,t)-C_B(t)|\le \exp[-c x\log x].
 \tag{1}
$$
Both box lengths grow and the distance $x$ is held fixed in the volume limit. Constants can deteriorate severely at low $T$. This differs from locality for fixed [oscillator lattices](https://arxiv.org/abs/0902.0025) in that the contact graph moves, arbitrarily close encounters occur, and the observable is discontinuous.

## Local equilibrium bounds

At any one time, for any $k$ specified particle labels and fixed diameter assignment, the joint position density is bounded by
$$
 (C/V)^k\exp\left(-\beta\sum_{i<j\le k} U_{ij}\right),
 \tag{2}
$$
where $V$ is area. Dropping interactions with the other particles gives the numerator bound. For the denominator, inserting one missing particle at a time contributes at least $V/C$. Indeed remove small disks of fixed radius around the existing particles totaling at most $V/2$. The insertion energy averaged over the remaining area is bounded by a constant by finite range, the excluded short distance and bounded number density. Apply Jensen's inequality there. This argument works for every assignment. The ring of uncertainty of thickness $h$ around any fixed pair cutoff thus has expected pair count at most $C|D|h$ when the first particle must be in a region $D$, for $0<h<1$. Counts in a fixed initial bin have bounded second moments.

For later use consider any disk $D$ of radius $O(x+1)$ around the initial bin, enlarged by a fixed margin. In either copy let
$$
 H=\max_{i:q_i\in D}\sum_{j\ne i} B_{ij},
 \qquad B_{ij}={\bf1}_{r_{ij}\le r_c}(1+r_{ij}^{-14}),
 \qquad V_*=\max_{i:q_i\in D}|v_i|,
$$
with empty maxima zero. Take the maximum over both copies. For $p\ge1$,
$$
 \|H\|_p\le C(p+\log(2+x))^{7/6},\qquad
 \|V_*\|_p\le C(p+\log(2+x))^{1/2}.
 \tag{3}
$$
To see the first bound, put $b_{ij}={\bf1}_{r_{ij}\le r_c}(1+r_{ij}^{-12})$. Then $\sum_j B_{ij}\le C(\sum_j b_{ij})^{7/6}$. The expectation of
$\sum_{i:q_i\in D}\prod_{j\ne i}[1+(e^{\theta b_{ij}}-1)]$
is at most $C|D|$ for small fixed $\theta>0$. Expand into subsets of neighbors, use (2) and retain just the central pair energies. The integral of $(e^{\theta b_{ij}}-1)e^{-\beta U_{ij}}$ is uniformly bounded. The $m$-neighbor contribution is at most $C|D| C_1^m/m!$. This gives an exponential tail for the maximum local sum with polynomial prefactor in $x$. The same argument using Gaussian velocities gives a Gaussian tail for $V_*$. Integrating these bounds proves (3). In particular the time averages of the maxima satisfy the same estimates by Minkowski, without any temporal independence.

## A comparison in two moving geometries

Fix $0<\epsilon<1$, a small positional tolerance, and $0<\nu<1/4$. Use a disk of radius $R=(1-\nu)x$ around the bin center, writing $r(q)$ for distance to that center. For parameters $\kappa>0,\lambda\ge1$ define
$$
 w(q)=(e^{-\kappa r(q)}-e^{-\kappa R})_+,\quad
 W_i=w(q_i^A)+w(q_i^B),\quad S=\sum_i W_i e_i ,
$$
$$
 e_i=\min\left\{1,\frac{\mathrm{dist}(q_i^A,q_i^B)+|v_i^A-v_i^B|/\lambda}{\epsilon}
 +{\bf1}_{\sigma_i^A\ne\sigma_i^B}\right\}.
$$
Here $\sigma_i$ denotes the particle diameter. Initially $S=0$. A swap cannot increase $S$ for large $x$. If a changed label has $W_i>0$, its B position must be at least $\nu x$ from its A position in the swap slab, so its error is already saturated.

For a pair of labels let $F^A_{ij},F^B_{ij}$ denote pair forces. We use
$$
 |F^A_{ij}-F^B_{ij}|
 \le C(B^A_{ij}+B^B_{ij})(e_i+e_j).
 \tag{4}
$$
If either error is saturated this follows by bounding both forces separately. Otherwise types agree. With $d$ the sum of the two positional differences, compare it with half the smaller pair separation. Above this threshold the absolute-force estimate costs at most $C d(1+r_{\min}^{-14})$ when one pair is in range. Below it the connecting displacement segment stays away from zero by at least $r_{\min}/2$, giving the derivative bound. Periodic images can be chosen consistently near an interacting pair in large boxes.

The key point is that one can transfer the weight to $j$ along an edge in **either** copy without paying for the total travel of both labels at each step. Only unsaturated $i$ contribute to an increase of $e_i$. For these $i$ and a contact in copy $P$,
$$
 W_i\le 2 e^{\kappa(r_c+\epsilon)}
       (w(q_j^P)+e^{-\kappa R}).
 \tag{5}
$$
Indeed the two positions of $i$ are less than $\epsilon$ apart. If also $W_i>0$, the contact in $P$ lies in the disk enlarged by $r_c+\epsilon$. Use this enlarged disk for (3). Symmetry of each $B^P$ controls the sum over incoming edges by the same maximum row sum.

For clarity let $M$ be the combined particle count in the enlarged disk, $Z=|\zeta^A|+|\zeta^B|$, and $E=e^{\kappa(r_c+\epsilon)}$. Almost everywhere between swaps, with constants allowed to depend on $\epsilon$,
$$
 \dot S\le G S+e^{-\kappa R}J+K,\qquad
 G=C(\lambda+\kappa V_*+E H/\lambda),
$$
$$
 J=C M(\kappa V_*+E H/\lambda),\qquad K=C M Z V_*/\lambda.
 \tag{6}
$$
Indeed the weight derivative is bounded by $\kappa |v|(w+e^{-\kappa R})$ inside its support. For nonsaturated errors the velocity difference contributes at most $\lambda e_i$. The force difference contributes (4) divided by $\epsilon\lambda$. Its $e_i$ term is bounded by the row sum directly, and (5) handles the $e_j$ term and the cutoff remainder. Thermostat accelerations enter as a source even when they differ globally. Saturated errors have zero derivative almost everywhere on the saturation set. This proves (6) using no derivative of a swap acceptance probability.

## Choice of scales and the bond observable

Put $t_*=t_0x^a$ and take
$$
 \kappa=\eta\log x,\qquad
 \lambda=x^{7/12+\eta(r_c+\epsilon)/2},
 \qquad 0<\eta(r_c+\epsilon)<5/6-2a .
$$
For any prescribed $A>0$, except on an event of probability at most $\exp(-A x\log x)$, the time averages of $H,V_*$ through $t_*$ are bounded by constants times $(x\log x)^{7/6},(x\log x)^{1/2}$ respectively. This follows by Markov's inequality at moment order $\lceil(A+2)x\log x\rceil$ in (3), increasing the constants. Thus $\int_0^{t_*}G\,dt=o(x\log x)$ on this good event. By (2), (3) and Cauchy–Schwarz, $\mathbb E\int J$ is at most polynomial in $x$ and $\mathbb E\int K$ is at most polynomial in $x$ times $N^{-1/2}$, using $\|M V_*\|_2$ from fourth moments. Gronwall now gives
$$
 \limsup_{N\to\infty}
 \mathbb E[{\bf1}_{\rm good}\sup_{t\le t_*}S(t)]
 \le \exp[-(\eta(1-\nu)+o(1))x\log x].
 \tag{7}
$$
This order of limits is essential to the thermostat step.

Let $R_0$ bound the initial distance of all tags and their initial neighbors from the bin center. A B-copy label initially there could reach radius $\nu x$ by $t_*$ only if $\int_0^{t_*} V_*\,dt\ge\nu x-R_0$, since its entire pre-exit segment lies in the enlarged disk. On the good event the integral is $O(x^{a+1/2}\sqrt{\log x})=o(x)$, so this cannot happen for large $x$. On discarded events Cauchy–Schwarz against the tag count costs at most a square root in probability.

On the remaining event, for any such label $i$, $W_i\ge e^{-\kappa\nu x}/2$ for large $x$. For $0<h<1$, a tag whose own error or that of any of its initial neighbors exceeds $h$ can be charged to a label of error above $h$. To control repeated charges, additionally discard the event that the fixed initial disk contains more than $x^2$ particles. Its probability is at most $\exp(-c_2 x^2\log x)$ by (2) and the factorial-moment bound. Hence the number of charged tags is bounded by $2x^2 e^{\kappa\nu x}S/h$. Among the uncharged tags, type assignments agree and both endpoints have moved by at most $\epsilon h$ between copies. Any changed final bond then lies in a B-copy cutoff strip of thickness $2\epsilon h$. At each fixed time its expected count is at most $C(1+x^2)h$ by (2), dropping initial restrictions and counting in the disk of radius $\nu x$. This expectation estimate is uniform in time and does not require a simultaneous strip estimate.

Choose $h=\exp[-\eta(1-2\nu)x\log x/2]$. Equation (7), the strip estimate and the negligible exceptional events prove (1) after choosing $A$ large, then $\nu,\epsilon$ small and $\eta$ sufficiently close to its upper limit.

## Interpretation for saturation times

Suppose the thermodynamic profiles exist, and the bulk profile is continuous, strictly above 0.7 before its finite first crossing $\tau_\alpha$, and has derivative strictly negative there. Bracketing the crossing with (1) at $a=0$ shows that the first threshold time differs from $\tau_\alpha$ by at most $C\exp(-c x\log x)$ for any $c<5/(12r_c)$. One may define the time as the infimum where the profile is at most 0.7. Continuity and the derivative supply a linear margin near the crossing and a positive earlier margin on compact intervals.

Thus the limiting inverse exponential length defined from $-x^{-1}\log|\tau(x)/\tau_\alpha-1|$ diverges, with zeros treated as infinite. A fitted nonzero $\xi_d$ over experimentally or numerically accessible distances can coexist with this result. The argument uses exact stationary dynamics, takes volume first and does not bound the onset distance uniformly in temperature. It does not analyze finite-step integration error, provide an Arrhenius law, or establish why the finite-window length changes by the measured factor.

## Research record

[PC-5291](https://openrsi.foundation/openrsi-physics/commons/p/PC-005291/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Verifies the Taylor cutoff algebra on a rational grid, exponent constraints for three time scales and the two-geometry weight transfer on 30,000 random contacts. These checks do not estimate a measured length.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
