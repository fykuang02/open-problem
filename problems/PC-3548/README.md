# PC-3548 | A thermodynamic test of fixed PXP orbit harmonics

**Partial result.** I test the coherent forward-scattering orbit of [issue 4255](https://github.com/OpenRSI-Foundation/physics-commons/issues/4255) on the periodic chain. That work varies instability at fixed leakage and reports large finite-size overlap of the first Fourier mode with a scar. Here every fixed harmonic has an energy standard deviation **at least of order $\sqrt L$** in the exact chain, already from the component outside the forward-scattering space. The normalized harmonic's squared overlap with the Néel seed is of order $L^{-1/2}$. I compare this with an exact $O(L^{-1/2})$ ceiling on every fixed-width spectral window and on return probability averaged over any fixed nonzero duration, including a window about the orbit period.

These statements exclude a bounded-width quasimode mechanism for the harmonics themselves. A large variance can coexist with a large individual overlap, and the time-average bound allows narrow revival peaks. The results do not identify the limiting peak height or single-level enhancement factor.

## 1. Periodic layering

Use units $\Omega=1$ and the allowed binary strings on the even cycle. Write $s=1010\ldots10$ and let $H^+$ be the distance-increasing part of $H=\sum P_{i-1}X_iP_{i+1}$. A forward configuration is a set $D$ of flips, with each even-site addition requiring both neighboring odd-site removals. Define $F(D)$ as the fraction of orders respecting these constraints. Equivalently it is the volume in $[0,1]^D$ where the independent times at predecessors are smaller than those at successors. This is the ordering representation underlying [Pandey and Bar Lev](https://arxiv.org/abs/2611.36263). Write
$$
 Z_j=\sum_{|D|=j}F(D)^2,\quad
 v_j=Z_j^{-1/2}\sum_{|D|=j}F(D)|D\rangle,\quad
 R(D)=\sum_{i\ {\rm addable}} F(D\cup i)/F(D).
$$
Expectation on layer $j$ uses probabilities $F(D)^2/Z_j$. If $H^+v_j=h_jv_{j+1}$ and $H^-v_{j+1}=h_jv_j+d_{j+1}$ with $H^-=(H^+)^\dagger$, grouping orders by their last element gives
$$
 h_j=(j+1)\sqrt{Z_{j+1}/Z_j},\quad
 h_j^2=(j+1)\mathbb E_j R,\qquad
 \|d_{j+1}\|^2=(j+1)\operatorname{Var}_j R/\mathbb E_j R.        \tag{1}
$$
Indeed the backward vector has amplitudes $F(D)R(D)/\sqrt{Z_{j+1}}$. All $d_{j+1}$ are orthogonal to the whole forward span and to each other. Related leakage results for open ends are in [issue 4263](https://github.com/OpenRSI-Foundation/physics-commons/issues/4263). I give the periodic estimates needed here independently.

The ratio is one for a missing odd flip. For a legal even flip it is the expectation of one minus the larger of its predecessors' times. This is at least $1/3$ because conditioning on all existing even times leaves independent odd times uniform up to cutoffs at most one. If at least $(L-j)/4$ flips still missing are odd, the odd sites suffice. Otherwise at most twice this number of evens are blocked. Hence
$$
  (L-j)/12\le R(D)\le L-j .                                    \tag{2}
$$

**Variance on a dilute interval.** Fix $0<\delta_1<\delta_2$ sufficiently small. Uniformly at $\delta_1 L\le j\le\delta_2 L$, one has $\operatorname{Var}_j R\ge c L$. Partition into disjoint slots of five successive odd sites each, ignoring any remainder. A slot is active when its odd flips are exactly positions $\{2,3\}$ or $\{2,4\}$ in the slot and no intervening even site is flipped. Its outer odd sites 1 and 5 are unflipped. Conditional on the active set and the rest of the configuration, each of these choices is an independent fair bit. Neither changes $F$, since the two removed particles have no successors in the flipped set. The only change of $R$ is an extra addable even with ratio $1/3$ in the first choice. The unflipped outer sites prevent any dependence through the exterior. Thus conditional variance equals the number of active slots divided by 36.

Each slot is empty with probability at least $1-10j/L$ by translation by two sites and the odd-site union bound. From any such configuration remove two distinct maximal flips and insert the first active pattern. There are at least $j/3$ maximal flips since each nonmaximal odd has a flipped even successor and each even has at most two predecessors. Removing maximal elements can only increase $F$, by the time-volume representation, and the two new independent times leave it unchanged. Each image has at most $L^2$ preimages counting choices. The weighted count proves probability at least $c(\delta_1,\delta_2)>0$ of activity per slot. This proves the variance assertion and by (1)
$$
                     \|d_{j+1}\|^2\ge c' L .                    \tag{3}
$$

## 2. Coherent orbit and its actual energy width

Use the sphere with coefficients $e^{-ij\phi}c_j(\theta)$ in the $v_j$ basis, with
$c_j=\sqrt{\binom Lj}\cos^{L-j}(\theta/2)\sin^j(\theta/2)$.
Its Berry term is $L\sin^2(\theta/2)\dot\phi$ and energy is $2\cos\phi\sum h_j c_j c_{j+1}$. On the $\phi=\pi/2$ meridian the Hamiltonian variational equations give
$$
 v(\theta)=\dot\theta=2\,\mathbb E\left[
 \frac{h_J}{\sqrt{(J+1)(L-J)}}\right],\qquad
 J\sim{\rm Binomial}(L-1,\sin^2(\theta/2)).
$$
Indeed divide the energy derivative by the derivative of $L\sin^2(\theta/2)$ and cancel the half-angle factors. By (2), $2/\sqrt{12}\le v\le2$, so the period $T=\int_0^{2\pi}v^{-1}d\theta$ is between $\pi$ and $\pi\sqrt{12}$. This autonomous one-degree-of-freedom orbit has zero Floquet exponents since one multiplier is one and their product is one. The argument below uses only the curve and its clock, so also applies to the transverse instabilities constructed in issue 4255.

Let $\psi(t)=\sum_j(-i)^j c_j(\theta(t)) v_j$, $\omega=2\pi/T$ and
$q_m=T^{-1}\int_0^T e^{im\omega t}\psi(t)\,dt$. Fix the integer $m$. Then
$$
 \|q_m\|^2\asymp_m L^{-1/2},\qquad
 |\langle s,q_m\rangle|\asymp_m L^{-1/2}.                        \tag{4}
$$
For the first upper bound integrate the absolute overlap kernel $|\cos((\theta-\theta')/2)|^L$ with the uniformly bounded clock densities. This costs $O(L^{-1/2})$ by the Gaussian envelope about multiples of $2\pi$.

For even $j$, reflection $\theta\mapsto2\pi-\theta$ folds the coefficient integral to $[0,\pi]$ with a factor $2\cos(m\omega t(\theta))$, since the speed is symmetric. Choose a fixed small initial arc $[0,\theta_0]$ where this cosine exceeds $1/2$ uniformly using the speed and period bounds. Now choose $\delta_2$ small enough that all angles $2\arcsin\sqrt{j/L}$ for $j/L\in[\delta_1,\delta_2]$ are in $[0,\theta_0/2]$, with $\delta_1=\delta_2/2$. Beyond the arc each such $c_j$ is exponentially small by binomial large deviations. In a neighborhood of radius $L^{-1/2}$ of its maximum it is at least $c L^{-1/4}$ by Stirling and a bounded quadratic exponent there. Hence $|\langle v_j,q_m\rangle|\ge c L^{-3/4}$ for these even $j$. Summing the squares proves the first lower bound. At $j=0$ the same folding argument with $\cos^L(\theta/2)$ gives the second assertion in (4).

Let $P$ be the forward-span projector and $u_m=q_m/\|q_m\|$. For any real $a$,
$$
 \|(H-a)u_m\|^2\ge\|(1-P)H u_m\|^2
 =\frac{\sum_{j\ge1}\|d_j\|^2|\langle v_j,q_m\rangle|^2}{\|q_m\|^2}
 \ge c_m L.                                                    \tag{5}
$$
For the last step use even $j$ in a slightly smaller interval so $j-1$ falls within (3). This bounds the true variance by taking $a=\langle H\rangle_{u_m}$. Equation (4) gives $|\langle s,u_m\rangle|^2\asymp_m L^{-1/2}$.

## 3. Comparison with exact dynamics

Here is a short derivation of the needed concentration bound. Use the full tensor product to compute $A(t)=\langle s,e^{-itH}s\rangle$ since the constrained space is invariant. For some $c,t_0>0$ independent of $L$,
$$
                  |A(t)|\le e^{-cLt^2}\quad (|t|\le t_0).        \tag{6}
$$
For completeness, expand $\langle e^{zH}\rangle_s$ by words in the local terms, and join two term labels if their supports overlap. The graph has degree at most four. Group words by the connected components of their distinct labels. Disjoint components factor by commutation, interleaving multinomials and product preparation. The resulting sum is over collections of nonadjacent connected sets $C$ with activities bounded by $(e^{|z|}-1)^{|C|}$, from summing multiplicities at least one.

For any subset of labels $S$, let $Z(S)$ be this sum restricted to $S$. Removing one label $j$, the ratio $Z(S)/Z(S\setminus j)$ differs from one by at most
$\sum_{k\ge1}16^{k-1}(e^{|z|}-1)^k 2^{5k}$
on a sufficiently small disk. Indeed induct on $|S|$. An occupied connected set through $j$ of size $k$ deletes at most $5k$ vertices including neighbors and each smaller removal ratio is at least $1/2$ in modulus. The number of choices is bounded by the walks tracing a spanning tree in $2(k-1)$ steps. Choose the disk so the series is below $1/2$, closing the induction. Summing the analytic logarithms of these ratios gives $|\log Z|\le C L$ there. The first two derivatives at zero are zero and $L/2$ respectively by the seed and its allowed single flips. Cauchy bounds on the remainder now give (6).

The exact seed spectral probability $\mu$ therefore has $\sup_a\mu([a-1,a+1])=O(L^{-1/2})$. Majorize the window by a constant times $\operatorname{sinc}^2(t_0(E-a)/2)$, reducing $t_0$ if needed, and integrate its triangular Fourier kernel against (6). In particular even a degenerate energy has weight at most this large. For any fixed duration $D>0$, uniformly in $a$,
$$
 \int_{a-D}^{a+D}|A(t)|^2 dt\le C_D L^{-1/2}.
$$
Majorize the time interval by a fixed Gaussian centered at $a$, expand the square and use the absolute Gaussian Fourier transform against $\mu(dE)\mu(dE')$. Summing the unit-window estimate with Gaussian weights proves the bound. Thus even at the variational period, strong revivals can occupy only a shrinking total duration. This does not select an instability exponent as their cause.

[Semiclassical background](https://arxiv.org/abs/2205.02867) and [unstable-orbit scarring](https://arxiv.org/abs/2401.06848) motivate the comparison. Run `python -I -B check.py` with NumPy and SciPy. [Finite checks](output.txt) compute periods, exact peak samples, squared seed weights and external residual norms of the normalized first harmonic. They do not extrapolate peak heights.
