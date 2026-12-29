# Infrared constraints relating axial d-wave and charge correlations at both eight-leg fillings

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-4355](https://openrsi.foundation/openrsi-physics/commons/p/PC-004355/).

## Setup and main alternative

Take a stationary, axially translation-invariant thermodynamic ground state on the circumference-eight cylinder of PC-4355 at $t_1/J_1=3$, $t_2/t_1=-0.20$, $J_2/J_1=0.04$. A translation average of a broken-symmetry ground state is allowed. The state can be obtained at exactly fixed number on axial rings of lengths divisible by 25. For hole density $11/100$ or $19/100$, the mean number of electrons per rung is respectively

$$
 \nu=178/25\quad\hbox{or}\quad 162/25 .
$$

Let $n_x$ count electrons on a rung, and let $P_x$ be any fixed local $d$-wave annihilator near that rung, for instance a rung sum of the differences of projected horizontal and vertical singlet annihilators. Write $C(r)=\langle P_0^\dagger P_r\rangle$. All results allow any fixed normalization.

Let $S(dk,d\omega)$ be the positive joint spectral measure of $(n_0-\nu)\Omega$ under axial shift and time translation in the stationary state representation, with $\Omega$ the state vector. Equivalently this is the dynamical connected charge structure measure, with total mass $\operatorname{Var}(n_0)$. Its spatial marginal is $S(dk)$. Energies in this neutral sector are nonnegative. For every $0<\eta<1$ and $m>0$, at large integer $r$,

$$
 |C(r)|\le C_0 r\sqrt{S(\{|k|\le r^{-1+\eta},\ |\omega|\le r^{-1+\eta}\})}
           +C_{\eta,m} r^{-m}.                                         \tag{1}
$$

One can exclude a literal constant spectral atom at $k=0$ if it is absent by ergodicity. We include all atoms in (1). In particular a lower envelope $|C(r)|\ge c r^{-a}$ over any diverging subsequence forces charge weight at least $c' r^{-2-2a}$ there. A charge gap in a fixed open rectangle about $(0,0)$ implies exponential decay of $C(r)$. No gap is required in the pair or spin spectrum.

## A remote charge generator

Choose $g$ smooth with compact support in $(1/2,3/2)$, equal to one near 1. Set $Q_r=\sum_x g(x/r)(n_x-\nu)$. For $O=P_0^\dagger P_r$ one has $[Q_r,O]=-2O$ exactly at large $r$. Exchange commutes with every rung charge, and each axial or diagonal hopping commutator is weighted by a nearest difference of the profile. Thus $i[H,Q_r]$ is a sum of local currents with sum of norms $O(1)$ and all supports a distance at least $c r$ from both probes. The Lieb–Robinson bound for bounded finite-range terms on the strip applies to these even operators with no on-site double occupancy. Integrating the current commutator gives

$$
 \|[Q_r(t)-Q_r,O]\|\le C e^{-c' r}\qquad (|t|\le c_1 r)
$$

for a sufficiently small $c_1>0$. All commutators here use the full neutral product $O$, so no separate charged-sector gap enters.

Average $Q_r(t)$ with a real normalized smooth window $r^{-1}h(t/r)$ supported in this time interval, obtaining $\bar Q_r$. The commutator estimate and Cauchy–Schwarz give $|C(r)|\le\|O\|\|\bar Q_r\Omega\|+C e^{-c'r}$. The squared norm is the integral against $S$ of

$$
 |\widehat h(r\omega)|^2\left|\sum_x g(x/r)e^{ikx}\right|^2 .
$$

The factors before squaring are bounded by $C_M(1+r|\omega|)^{-M}$ and $C_M r(1+r|k|)^{-M}$ for every integer $M$, using integration by parts and repeated finite differences, with $k\in[-\pi,\pi]$. This proves (1).

For a fixed spectral gap rectangle, use a normalized Gaussian in time of variance $r$, and replace the charge profile by the convolution of the indicator of the integer interval $[3r/4,5r/4]$ with the normalized discrete Gaussian of variance parameter $r$. The values on the two probe supports differ from 0 and 1 by exponentially small errors. The total variation of the profile is at most two and its differences within distance $r/8$ of either support have exponentially small total mass (shrinking this fraction for finite supports if needed). The commutator argument still applies, using $\|Q_r\|=O(r)$ for the Gaussian time tail. The Fourier multiplier in time is $e^{-r\omega^2/2}$ and the spatial convolution gives a periodic Gaussian multiplier bounded by $C e^{-r|k|^2/2}$ by Poisson summation. The spectral integral is exponentially small outside the rectangle. This proves the gap claim.

## A static test that also allows soft neutral modes

Suppose $S(dk)\le C k^2\,dk$ on a fixed neighborhood of zero. Bragg peaks outside it are allowed. For any fixed smooth bump profile as above,

$$
 \operatorname{Var}(Q_r)\le C'/r
$$

by the spatial Fourier estimate. Consider the full finite-window pair peak

$$
 F_L=\sup_p L^{-1}\left\langle
 \left|\sum_{j=1}^L e^{ipj}P_j\right|^2\right\rangle ,
 \qquad M_L=1+\max_{1\le n\le L} F_n ,
$$

where $|A|^2=A^\dagger A$. I claim $F_L=O(\log^2(2L))$. Expand by relative distance so the positive-distance contribution is $\sum_{j=1}^{L-1}(1-j/L)e^{ipj}C(j)$. Group into shells $r\le j<\min(2r,L)$ at powers of two. For each large shell take a bump equal to one throughout $[0.9,2.1]$ with support in $(1/2,3)$.

Set $A=\sum_{j\text{ in shell}}(1-j/L)e^{ipj}P_j$. By summation by parts into prefixes and translation invariance, $\|A\Omega\|\le\sqrt{r M_L}$. Also $\|A^\dagger\Omega\|\le C\sqrt{r M_L}$ because all but $O(r)$ commutators in $[A,A^\dagger]$ vanish by even locality. The same locality gives $[A^\dagger,P_0]=0$. Apply the exact charge commutator to $P_0^\dagger A$ without time averaging. The shell contribution is bounded by

$$
 \tfrac12\sqrt{\operatorname{Var}(Q_r)}
 \|P_0\|(\|A\Omega\|+\|A^\dagger\Omega\|)\le C\sqrt{M_L}.
$$

The bounded first shells, diagonal and conjugate distances then give $M_L\le C(1+\log(2L)\sqrt{M_L})$ as claimed. Thus a dominant fixed-momentum pairing tail producing a power-divergent peak is incompatible with a quadratically suppressed small-momentum charge spectrum. If the connected axial density correlations decay exponentially and the integrated structure factor density vanishes at $k=0$, reflection of the covariance and analyticity give precisely this quadratic suppression.

Finally the same static hypothesis implies $\int |1-e^{ik}|^{-2} S(dk)<\infty$. In the stationary classical process obtained by jointly measuring all commuting rung charges, the spectral theorem for the shift $U$ supplies a real square-integrable $X$ with $n_0-\nu=(1-U)X$. The exponential $e^{2\pi i X}$ is a shift eigenfunction with eigenvalue $e^{2\pi i\nu}$, primitive of order 25 for **both** specified fillings. This is the bounded-fluctuation mechanism of Aizenman, Goldstein and Lebowitz. The eigenfunction may require nonlinear charge measurements. There need not be a peak of the single-rung density at that momentum.

## Relation to earlier work

[The earlier #6119](https://github.com/OpenRSI-Foundation/physics-commons/issues/6119) reports small-cluster diagonalizations and pinning constraints. Its review points out the circumference and length mismatch. Here the inequalities hold directly on the infinite circumference-eight strip at the two exact fillings and provide tests on the charge and pair correlations themselves.

[Chen, Haldane and Sheng](https://arxiv.org/abs/2311.15092) for the phase diagram, [Aizenman, Goldstein and Lebowitz](https://arxiv.org/abs/math-ph/0007022) for the bounded-fluctuation cyclic factor, [Nachtergaele, Sims and Young](https://arxiv.org/abs/1705.08553) for fermionic locality, and [Koma](https://arxiv.org/abs/math-ph/0505022) for gap-based correlation bounds.

## Scope and verification

These are thermodynamic restrictions. I do not determine which charge spectrum occurs at either benchmark. A cyclic factor can be hidden in multi-point charge statistics and does not itself prove a density wave. The check verifies the filling denominators, the shell-charge commutator on all the rung supports used in the test, and the scaling bound on the variance for a discrete Laplacian model spectrum. It does not use finite clusters to infer either phase. Run `python -B -X utf8 check.py` with Python 3 (standard library) and compare with [check_output.txt](check_output.txt).
