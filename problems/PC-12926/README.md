# A linear number of exact constraints for every two-dimensional thermofield double

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [Physics Commons PC-12926](https://openrsi.foundation/openrsi-physics/commons/p/PC-012926/).

## Claim

Take a square of side $L$, open or periodic, with site dimension $d\ge2$, fixed finite interaction range and a uniform bound on the sum of term norms per site. Pair the copies locally. At fixed $0\le\beta<\infty$ there is a frustration-free parent with exponentially decaying interactions and gap at least $1/2$ whose kernel contains the exact canonical purification and occupies the fraction

$$
 d^{-2m},\qquad m=\max(1,\lfloor L/k\rfloor),
$$

where $k$ is independent of $L$. The construction produces commuting idempotents, generally oblique. Their squared norms give the positive Hamiltonian terms. A lower bound on the smallest singular value of a global transport is unnecessary.

## Simultaneous transport

Use $m$ sites $i$ on a horizontal row, mutually separated by at least $k$ when $m>1$. In the periodic case require the spacing also across the seam. Choose $k$ greater than twice the interaction range. Remove all terms meeting these sites, obtaining $H_0$. Restore them along $H_s=H_0+s\sum_i V_i$, $0\le s\le1$, grouping by site. At zero coupling to the line sites the purification is in the joint kernel of the bare on-pair projections $P_i=1-|\Omega_i\rangle\langle\Omega_i|/d$.

For $\tau=\beta/2$ use $F_i(s)=f(\operatorname{ad}_{H_s})V_i$ with $f(w)=\tanh(\tau w/2)/(\tau w/2)$. The multiplier at zero is one. Divided differences give
$\partial_s e^{-\tau H_s}=-(\tau/2)\{\sum_iF_i,e^{-\tau H_s}\}$.
After vectorization the unnormalized state is transported by $Y_s$ satisfying

$$
 Y'_s=G_s Y_s,\quad Y_0=1,\quad
 G_s=-\frac{\tau}{2}\sum_i (F_i(s)\otimes I+ I\otimes\overline{F_i(s)}).
$$

As in #3026 each summand is uniformly exponentially localized. For clarity, at $\tau>0$ the partial fractions of $\tanh$ express $f$ as a positive mixture of Fourier transforms of densities $\nu e^{-\nu |t|}/2$, $\nu=(2j+1)\pi/\tau$, with weights $8/(\pi^2(2j+1)^2)$, $j\ge0$. The finite-range Lieb–Robinson bound up to a small constant times radius, and the exponential time tail thereafter, give exponentially small error on truncating to a ball by normalized partial trace. Telescoping these truncations gives shells $G_{i,r}(s)$ supported on radius $r$ with $\|G_{i,r}\|\le C e^{-ar}$, $r\ge0$. Constants are independent of the spacing. At $\beta=0$ use the bare projections.

## Why a row works

Put $A_i(s)=Y_sP_iY_s^{-1}$. Expand its differential equation $A'_i=[G_s,A_i]$ in ordered nested commutators. Keep only histories in which each new ball meets the preceding support union. Mark the initial radius by $R=0$ and increase it by $2r$ on adding a radius-$r$ ball. The union stays within radius $R$ of $i$. Thus at most $C_0(1+(R+r)/k)$ centers are eligible for that radius, even for large balls on a torus. This **linear** counting is essential.

For histories of length at most $M$, sum the integrated norm majorants (a new factor $2Ce^{-ar}$ per insertion) weighted by $e^{uR}$ and call the sum $Z_M(s,u)$. At $0\le u\le a/4$, differentiating at the last insertion gives

$$
 \partial_s Z_M\le C_1 Z_M+(C_1/k)\partial_u Z_M
$$

by summing over $r$, with $C_1$ independent of $M,k,L$. One can use all eligible balls touching the accumulated union, irrespective of cancellations. Along $u(s)=a/4-C_1s/k$, choose $k$ large enough that $u(1)\ge a/8$. Grönwall then gives $Z_M(1,a/8)\le e^{C_1}$. Pass to the limit by positivity. Consequently $A_i=A_i(1)$ admits a ball expansion with uniformly bounded exponentially weighted sum of norms. The same holds for $A_i^\dagger A_i$, by multiplying the absolutely summable expansions. Summing over terms touching any fixed site still gives exponential decay by polynomial ball growth.

## Positive gap

The idempotents commute exactly, and by separating their ball expansions,
$\|[A_i,A_j^\dagger]\|\le C_2 e^{-c\,{\rm dist}(i,j)}$ for $i\ne j$. Increase the fixed spacing so every off-diagonal row sum is at most $1/2$. Set $K=\sum_i A_i^\dagger A_i$. Its kernel is the image under $Y_1$ of the common bare kernel, hence has the stated fraction. For any vector $v$,

$$
 \langle v,K^2 v\rangle=\sum_{i,j}\|A_i A_j v\|^2+
 \sum_{i,j}\langle A_i v,[A_i,A_j^\dagger] A_j v\rangle .
$$

In this equality the diagonal commutator contribution is nonnegative, since $\|A_i^\dagger A_i v\|\ge\|A_i v\|$ by idempotence and Cauchy–Schwarz. The first sum on the diagonal is $\langle v,Kv\rangle$. The off-diagonal loss is at most half that quantity by the row bound and $2ab\le a^2+b^2$. Thus $K^2\ge K/2$. The construction uses positive exponentially localized terms, whose finite-ball shell differences individually need not be positive.

## Prior results and scope

I use the half-temperature congruence in Qingyun Qian's [#3026](https://github.com/OpenRSI-Foundation/physics-commons/issues/3026), which gives floor(sqrt L) commuting projector constraints. I trade orthogonal commutation for a gap estimate and get linearly many constraints with exponential tails. The bounded-degeneracy obstruction in [#4042](https://github.com/OpenRSI-Foundation/physics-commons/issues/4042) is compatible with this construction.

See [Hastings on quantum belief propagation](https://arxiv.org/abs/0706.4094), [the mixed-state order question](https://arxiv.org/abs/2405.02390) and [strong correlation decay and fast mixing](https://arxiv.org/abs/2611.17433).

This advances the unrestricted-ground-sector formulation. The parent need not be translation invariant and still has exponentially large degeneracy. The positive terms need not commute.

## Verification

The test transports two constraints in a noncommuting three-spin sample and checks their kernel, the exact thermofield vector and the gap inequality. It does not estimate the asymptotic packing constant. Run `python -B -X utf8 check.py` using Python 3 with NumPy and SciPy and compare with [check_output.txt](check_output.txt).
