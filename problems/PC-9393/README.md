# PC-9393 · A momentum-squared marker bound on square arrays and a weak-hopping limit

I use the synthetic **neighbor** swap of [Dasgupta et al., Eq. (1)](https://arxiv.org/pdf/2307.16269). [Sundar et al., Sec. IV, Eq. (10)](https://arxiv.org/pdf/1812.02229) already exhibit mixed width-three ground states degenerate with width-two states on open one-dimensional chains via spin-half hard-core bosons. The marker is a spin wave of the two outer colors on this manifold. At zero momentum it belongs to the ground manifold. Their excitations to four or more synthetic levels in Sec. IV.3 and Appendix B are a different process. The present results include square lattices, where a one-dimensional ordering of the particles is unavailable. For background on finite-size membrane observations see [Feng et al.](https://arxiv.org/pdf/2202.08540) and on real-time preparation see [the recent freezing study](https://arxiv.org/abs/2612.15348).

**Claims.** On even periodic arrays of dimension $D=1,2$ with fixed even synthetic size $q\ge6$ there is a width-two ground state at $J=0$ with a width-three marker trial state of energy at most quadratic in small nonzero real momentum. For attractive exchange I further prove that, in **any** joint thermodynamic and $J/|V|\downarrow0$ ground-state limit, the local synthetic support is a star of two or three consecutive colors, allowing mixtures. In these limits the spectral measure of explicit endpoint probes has low-frequency weight at nonzero small momenta. This last result is uniform in the sense of excluding a fixed positive gap throughout a punctured small-$J$ interval. It does not decide gaplessness at a fixed $J>0$ or give a dispersion lower bound.

## 1. Binary comparison and a marker on a square lattice

Use $v=|V|$ as energy unit and write $H=-P-jT$ for attraction, $j=J/v$. Here $P$ sums partial swaps of nearest synthetic colors across real-space bonds, and $T$ sums single-site ring adjacencies. Enlarge $P$ to $F$ by allowing all swaps of colors of **opposite parity**. At zero hopping, repulsive exchange on a bipartite real graph is unitarily equivalent by a factor $(-1)$ on odd colors on one real sublattice. This gauge commutes with our same-parity probes. The positive-$j$ statements below use attraction only.

For each parity pattern take the norm of a vector over its color assignments. A swap between two resulting patterns is a partial permutation. Cauchy–Schwarz bounds both $P$ and $F$ from above in expectation by binary hopping
$$
 K=\sum_{\langle xy\rangle}(|01\rangle\langle10|+|10\rangle\langle01|)_{xy}
$$
on the vector of norms. Using just two neighboring colors $a,b$ realizes $K$ exactly. Hence $\lambda_{\max}P=\lambda_{\max}F=\lambda_{\max}K$ on every such graph.

Take a maximizing binary ground vector $\psi$ with fixed number $M$ of color $b$, chosen $M\ge|\Lambda|/2$ by color exchange. Both colors are present since the energy gain is positive. It can be taken positive and translation invariant by connectivity of binary exclusion in that number sector. Let $c$ be the other synthetic neighbor of $a$. Define
$$
 \phi_k=M^{-1/2}\sum_x e^{ik\cdot x}|c\rangle\langle b|_x\psi.
$$
These states have norm one and a marker outside the original two colors. For $M>1$ they have all three colors present. They transform with momentum $k$ up to the Fourier sign convention. The entire sector of words with one marker and the indicated fixed counts of the other colors is invariant. In a hopping matrix element either the marker stays put or it moves over the hopping bond. Therefore
$$
 \langle\phi_k,(H-E_0)\phi_k\rangle
 =\frac1M\sum_{\langle xy\rangle}\langle\psi,K_{xy}\psi\rangle
 (1-\cos(k\cdot(x-y)))\le 2\sum_{\nu=1}^D (1-\cos k_\nu). \tag{1}
$$
Here $H=-P$. At zero momentum the marker state is also a ground vector. At nonzero momentum (1) bounds a spectral threshold, permitting exact degeneracies. At least half of the marker spectral weight lies below twice this upper bound. This is an internal color mode at fixed parity count. The construction neither adds nor removes a binary particle. In the open-chain description of Sundar et al., this corresponds to flipping one outer-color pseudospin, and at $k=0$ it lies in their degenerate family. The positive-momentum estimate here uses the real-space bond form and also works on periodic square arrays.

## 2. Local confinement persists in a joint limit

One must not select a convenient zero-field ground vector when studying a weak positive $j$. The following estimate avoids such a choice. At any fixed distance $d\ge1$, for the positive-hopping ground state on large tori,
$$
 \Pr\{\text{opposite parities but nonadjacent synthetic colors at }x,y\}
 \le C_{d,D}\,j^{1/[d(d+1)]},\qquad 0<j\le1 . \tag{2}
$$
This concerns projective measurements in the color basis. Constants are independent of the torus size. At positive $j$ irreducibility makes the finite-volume ground vector unique and positive.

**Loop insertion proof.** Use traces $Z_P,Z_F$ at dimensionless inverse temperature $\beta$ with the same $jT$ included. Expand the exponential as a sum over closed continuous-time words of moves. Each allowed exchange has weight one and each microwave step has weight $j$, integrated over ordered jump times. All weights are nonnegative. The expected number of moves incident on a fixed set of sites in a time interval of length $h$ under the $P$ trace is at most $C h$ times its size. Indeed a marked insertion of each bond or site term gives $h$ times its thermal expectation by cyclicity, bounded by $h$ times its operator norm.

Fix a simple shortest real-space path between the two sites. Whenever their colors are as in (2), there is a loop using $F$ with at least one move forbidden by $P$. Retain the two tagged endpoint colors. Sort the interior by parity using adjacent exchanges, putting the right parity first and never exchanging two sites of equal parity. At most $(d-1)(d-2)/2$ adjacent exchanges sort the interior, then $d-1$ moves bring the two tags together. Swap them and reverse every step. The total is at most $d(d-1)+2\le d(d+1)$. Fix a deterministic list for each starting word.

Pack translates of this path at density bounded below depending only on $d,D$, with disjoint vertex sets. Divide the time circle into slots of length $0<h\le1$, ignoring the remainder. A slot on a path is eligible if the event occurs at its start and no original move touches the path in that slot. In each eligible slot independently leave the path alone or insert its loop. Its time integral has weight at least $h^m/m!$ for $m=d(d+1)$. The original word and choices can be recovered. Forbidden exchanges flag precisely the inserted slots, in which one deletes all path moves. Moves elsewhere may interleave but do not touch those sites. Thus with $G$ the number of eligible slots,
$$
 Z_F/Z_P\ge \mathbb E_P (1+h^m/m!)^G .
$$
The mean eligibility fraction is at least the probability in (2) minus $C_{d,D} h$. Take logarithms, use Jensen, and send $\beta\to\infty$ at fixed volume. By §1 and $\|T\|\le2|\Lambda|$, the limiting log ratio per unit time and volume is at most $4j$. It follows that the probability is at most $C_{d,D}(h+j h^{1-m})$. Take $h=j^{1/m}$.

In any translation-invariant local weak limit at $j\downarrow0$ and size tending to infinity, every pair of opposite parities is therefore compatible almost surely, by countability. Each such limit minimizes the zero-hopping energy density since the perturbation per site is bounded by $2j$. The limiting maximum of $K$ per site exists by tiling and is positive, already by the uniform binary product vector.

## 3. Conditioning on the synthetic support

The classical color measurement has a random set $S$ of colors present somewhere. In a translation-invariant measure each color present occurs infinitely often almost surely, by stationarity. We may decompose the quantum state into translation-invariant states indexed by this set. For a local observable use an indicator of the set of colors seen in a large box outside its support. As the box grows this converges to the indicator of $S$ in the measurement law. The expectation with any fixed local observable converges by Cauchy–Schwarz, independently of removing any further finite set. These positive conditional functionals sum with the corresponding probabilities to the original state. They retain nonnegative entries on local matrix units, because the finite-volume ground vectors and the conditioning projections do. A color absent from $S$ has zero one-site probability, so the local reduced states are supported on $S$.

Each positive-weight conditional state minimizes the energy density since the average does. In particular a component with only one parity, which has zero exchange, is impossible. The complete bipartite compatibility relation on the synthetic cycle of length $q\ge6$ is then a star. One parity is a singleton $a$, the other consists of one or both neighbors $b,c$ of $a$. Two distinct same-parity vertices have at most one common neighbor. For a pair of colors, either can be chosen as the center.

For clarity, a translation-invariant energy density minimizer here is a ground state in the local spectral sense. Apply a channel on a fixed finite region and repeat it at widely separated translates so no Hamiltonian term meets two copies. A negative local energy cost would lower the energy density after translation averaging. Infinitesimal local unitaries therefore give stationarity. Taking channel Kraus operators $\sqrt{\epsilon}A$ and $(I-\epsilon A^\dagger A)^{1/2}$ for any local $A$ gives $\omega(A^\dagger[H,A])\ge0$ by differentiation using stationarity. Equivalently the generator on local vectors in the ground-state representation is nonnegative. Finite-range bounded dynamics makes these vectors a core, as is also seen by the nested-commutator bound $C_A^n n!$.

## 4. Low-energy weight for states selected from positive hopping

In a star component the dynamics stays inside the three levels $a,b,c$, even if one endpoint is initially absent. Let $X,Y,Z$ be Pauli matrices on the two endpoints and zero on $a$, and let $p=\omega(X^2)>0$. The restricted exchange commutes with simultaneous endpoint rotations since it transports an endpoint color past $a$ without changing it. All three total endpoint spins are conserved at zero hopping. For any one of them, denoted $B$, the energy-weighted structure factor obeys
$$
 \int E\,dS_B(k,E)\le C\sum_\nu (1-\cos k_\nu)\,dk, \tag{3}
$$
as an inequality of measures with normalized Haar measure $dk$. The joint positive spectral measure has total mass $\omega(B^2)$, with energy measured from the ground state. To see (3), sum $B_x$ with real finitely supported coefficients $f_x$. Its first moment is half the double commutator with $H$. Each bond costs at most $C(f_x-f_y)^2$ by simultaneous rotation invariance and commutation of copies of the same generator on different sites. The bound for complex coefficients follows by splitting into real and imaginary parts and doubling the constant. Fourier transformation proves (3).

A first moment alone would miss a possible collapse of all static weight to zero momentum. The following two cases rule this out. Let $m^2$ be the mass at $k=0$ of the static $X$ measure, the limit of the mean square of the spatial average $\bar X_L$.

* If $m^2=0$, all $\omega(X_0 X_x)$ are nonnegative by positivity on matrix units. Use the test $\chi_K(k)=\prod_\nu(1-|k_\nu|/K)_+$ for $K<\pi$. Its Fourier coefficients are nonnegative. Thus the static $X$ weight in the punctured cube $0<|k|_\infty\le K$ is at least $p\int\chi_K\,dk=p(K/(2\pi))^D$.
* If $m^2>0$, set $Y(f)=\sum_x f_xY_x$ and similarly for $Z$. For real finite $f$, multiply $[Y(f),Z(f)]=2i\sum f_x^2 X_x$ by $\bar X_L$ on the left and take the expectation. The limit of $\omega(\bar X_L X_x)$ is $m^2$ by the spatial mean ergodic theorem. Commuting $\bar X_L$ past the first local factor costs $o(1)$ in norm, and $\|\bar X_L\|\le1$. Cauchy–Schwarz therefore gives
$$
 \omega(Y(f)^2)+\omega(Z(f)^2)\ge 2m^2\sum_x f_x^2 .
$$
The equal-time correlations of each of these Hermitian single-site probes are even. Thus the combined static measure dominates $2m^2\,dk$, also off zero.

In both cases the sum over the three probes has mass at least $c K^D$ in that punctured cube. By (3) its integrated first moment there is at most $C'K^{D+2}$. Hence at least $cK^D/2$ lies at $0\le E\le 2C'K^2/c$. This is a window bound, not a pointwise magnon dispersion. It involves endpoint rotations or endpoint population imbalance, rather than just the conserved binary density.

Finally sum the three probe measures over every possible center $a$ so the test is independent of which component occurs. For the selected component the corresponding probes stay in its three-color space, and all other contributions are positive. Finite-volume measures converge along each locally convergent sequence to the limiting ones: the spatial Fourier coefficients and time Fourier transforms are local two-point functions, which converge at every fixed time by finite-range locality, and the first moments are uniformly bounded by local commutators. Thus low-frequency weight in the indicated punctured windows survives with slightly enlarged open windows along that sequence, for each **fixed** small $K$. In particular no fixed positive lower gap for all these nonzero momentum probes can persist uniformly down to $j=0$. A gap tending to zero with $j$, an additional crossover length, and zero-energy weight in the limiting measure are all allowed. No comparison with the delocalized phase at intermediate hopping is proved.

## Checks

The [code](check.py) compares color and binary optima, the dispersion sum rule, the insertion paths and a nonzero-hopping confinement diagnostic on small arrays. [Output](check_output.txt).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
