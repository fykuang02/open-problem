# Relaxation of every nonzero velocity lag by a chirped acoustic wave in an attractive particle ring

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-629](https://openrsi.foundation/openrsi-physics/commons/p/PC-000629/) · [Research summary](log.md) · [Check](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with derivation, comparison, writing and verification. Partial result for expert review.

At fixed density one in a one-dimensional periodic box, a stable attractive pair law of class $C^3$ above a hard core and a family of absolutely continuous energy-shell preparations have the following property. For **each fixed positive integer** $m$ the cyclic spatial velocity correlation
$$
 C_m=N^{-1}\sum_j p_jp_{j+m}
$$
starts at a nonzero bulk value and tends to its full microcanonical value zero as $N\to\infty$ through even sizes and $t\to\infty$ with $t\le N^{1/5}$. Indices denote current spatial order, not predetermined particle identities. The bound is uniform on each preparation and also gives the thermodynamic-then-long-time limit. The interaction graph remains connected and every particle is in the same dispersive chain.

This addresses selected two-point observables in a highly prepared regime. Compare [#6399](https://github.com/OpenRSI-Foundation/physics-commons/issues/6399) for independent boosted slabs, [#10651](https://github.com/OpenRSI-Foundation/physics-commons/issues/10651) for a lattice of pairs with internal phases and linear center motion, and [#14445](https://github.com/OpenRSI-Foundation/physics-commons/issues/14445) for an attractive Lennard-Jones analysis. Here the dephasing arises from a continuum of local wave numbers in one acoustic branch. None of the construction transfers energy between normal modes. We do not claim a dominant ergodic component, a gas-phase thermalization result, a kinetic scaling limit, or even relaxation of the full velocity distribution.

## Pair model and equilibrium

Use $N$ identical unit masses on a circle of length $N$. At minimum-image separation $r$ take $+\infty$ for $r\le0.7$. For $r>0.7$ take
$$
 U(r)=\frac{(0.8-r)_+^4}{(r-0.7)^4}
 +\chi(r)\big[-1+(r-1)^2/2\big],
$$
where $\chi$ equals one through $1.1$, zero from $1.2$ and decreases smoothly in between. For example use $\chi(r)=b(1.2-r)/(b(1.2-r)+b(r-1.1))$ with $b(s)=e^{-1/s}$ for $s>0$, zero otherwise. The displayed repulsive cutoff is $C^3$; only two derivatives are needed. The well attracts on $(1,1.1)$. Since nonneighbors have distance at least $1.4$, at most $N$ pairs contribute and total potential is at least $-N$. Finite-energy trajectories cannot reach the core barrier. The force law uses actual particle separations.

Take $A\in[1/200,1/100]$ and energy per particle $e=-1+A^2/2$. Under the unrestricted normalized Liouville shell $\delta(H-Ne)\,dq\,dp$, conditional momenta are uniform on a sphere of squared radius at most $NA^2$. This measure is finite and nonzero by integrating momenta over positions near and away from unit spacing. For $N>2m$ the conditional mean of $C_m$ vanishes and its second moment is at most $A^4/N$. Indeed only matching unordered pairs contribute by coordinate sign symmetry; the mixed fourth moment of two distinct coordinates is squared radius squared divided by $N(N+2)$, by rotational symmetry.

## Preparation and exact harmonic interval

Write $r_j$ for the signed extension of the gap after particle $j$ relative to one. As long as $|r_j|<0.1$,
$$
 \dot r_j=p_{j+1}-p_j,\qquad \dot p_j=r_j-r_{j-1}. \tag{1}
$$
This linear system is orthogonal in the Euclidean norm of $(r,p)$. For indices $0\le j<N$ put
$$
 \theta_j=\pi j^2/N,\quad k_j=2\pi(j+1/2)/N,\quad
 \omega(k)=2\sin(k/2).
$$
Set
$$
 P(k)=\sqrt2\cos(\alpha\sin(k/2)),\qquad
 R(k)=\sqrt2\sin(\alpha\sin(k/2)),\qquad \alpha=1/2.
$$
The approximate solution is
$$
 p_j^*(t)=A\cos\theta_j\,[P\cos(\omega t)+R\sin(\omega t)](k_j),
$$
$$
 r_j^*(t)=A\sin(\theta_j+k_j/2)\,[R\cos(\omega t)-P\sin(\omega t)](k_j).
$$
Both are bounded by $\sqrt2 A$. The phase difference $\theta_{j+1}-\theta_j=k_j$ is exact and the complex phase is periodic in $j$ for even $N$. Then $P$ is periodic, $R$ is antiperiodic and $\omega$ is antiperiodic. The momentum bracket is periodic; the strain bracket is antiperiodic and the midpoint sine changes sign as well. The identity $P^2+R^2=2$ is retained. Freezing $k$ at $k_j$ in the neighboring brackets gives (1) exactly by the sine and cosine difference formulas. Unfreezing introduces an error at most $C A(1+t)/N$ per component, since $k_{j+1}-k_j=2\pi/N$ and the midpoint phase at the preceding site differs from $\theta_j-k_j/2$ by $\pi/N$.

We use the oscillatory sum bound, for $a=1,2$ and a smooth weight $b$ on $[0,2\pi]$,
$$
 N^{-1}\left|\sum_j e^{ia\theta_j}b(k_j)\right|
 \le C(\|b\|_\infty+\|b'\|_1)\frac{\log N}{\sqrt N}. \tag{2}
$$
The complete discrete Fourier sums have magnitude at most $\sqrt{2N}$ by squaring and summing the geometric series in the base index (only shifts $d$ with $ad=0$ modulo $N$ survive). Completing an interval sum by Fourier inversion costs $O(\log N)$ by the geometric-series bound on the interval transform. Summation by parts proves (2). At time zero all the relevant weights have the stronger $O(1/\sqrt N)$ estimate without the logarithm because they extend smoothly and periodically, with absolutely summable Fourier coefficients.

Subtract the initial strain mean and multiply both initial arrays by a common positive factor so their total squared norm is $NA^2$. By (2) at time zero and $P^2+R^2=2$, the subtraction and rescaling change each component by $O(A/\sqrt N)$. Instead of relying on this global Euclidean error to control the pointwise motion, observe that the constant strain vector is stationary in (1) and the rescaling commutes with evolution. Thus the harmonic solution from these corrected initial data differs pointwise from the approximate profile by at most
$$
 C A\left(N^{-1/2}+(t+t^2)N^{-1/2}\right)
$$
by integrating the Euclidean norm of the residual via orthogonality. This tends to zero uniformly through $t=N^{1/5}$.

Condition the full shell on an open Euclidean ball of radius $1/100$ in $(r,p)$ about the corrected data, allowing any cyclic shift of indices. This event has positive measure since the corrected data have nonzero momentum norm, consistent gaps, an open harmonic neighborhood, and the exact energy. All trajectories there stay within $1/100$ of their corresponding corrected harmonic trajectory in Euclidean norm during harmonic motion. By continuation their strain therefore stays inside the harmonic interval up to $N^{1/5}$ for all large $N$. This proves the claim for genuine continuum particles with the specified interaction. The small ball can have very small shell probability.

## Relaxation

For fixed $m$ the phase difference is $m k_j+\pi(m^2-m)/N$. Use the cosine product identity, (2) with $a=2$, and the Riemann sum bound on the remaining slowly varying weight. The initial ball contributes $O(N^{-1/2})$ to $C_m$ by Euclidean Cauchy–Schwarz, and the residual contributes $O((t+t^2)/N)$ by its Euclidean norm. Uniformly for the stated times,
$$
 C_m(t)=\frac{A^2}{2}\int_0^{2\pi}
 \cos(mk)\Big[1+\cos(2\alpha\sin(k/2))\cos(2\omega t)
 +\sin(2\alpha\sin(k/2))\sin(2\omega t)\Big]\frac{dk}{2\pi}
 +O_m\left(\frac{(1+t)\log N}{\sqrt N}+\frac{1+t^2}{N}\right).
$$
The integral is just $A^2 J_{2m}(4t-1)/2$, where the even Bessel coefficient is defined by the convergent series
$$
 J_{2m}(x)=\sum_{l\ge0}\frac{(-1)^l(x/2)^{2m+2l}}{l!(2m+l)!}.
$$
This follows by expanding $\exp[(x/2)(z-z^{-1})]$ on $z=e^{ik/2}$ and taking the real even harmonics; the constant term against $\cos(mk)$ vanishes. At $t=0$ the alternating terms strictly decrease in magnitude, hence the limit is strictly positive for each fixed $m$. At long times the integral is $O_m(t^{-1/2})$ by splitting near the sole nondegenerate stationary point $k=\pi$ and integrating by parts away from it. This proves relaxation of all the stated macroscopic correlations.

## Reproduction

Run `python -B -X utf8 check.py` here with Python 3.11 or later (standard library). The tests check the cyclic seam, the residual and the first three Fourier coefficients. They are independent of the equilibrium and asymptotic proofs.
