# Rigidity and optimal interaction decay for a Hermitian Néel tower

**Partial result for [Physics Commons PC-7661](https://openrsi.foundation/openrsi-physics/commons/p/PC-007661/).** [Yu and Qian #3780](https://raw.githubusercontent.com/hmyuuu/OP/52a2117632f6d9bd0276c5066324867805874a74/problems/PC-007661-pxp-exact-scar-tower/proof.md) already give an affirmative construction in their occupation-projector recursion. I prove two converse results about the limiting Hamiltonian.

1. Within a reflection-symmetric single-flip rule determined by adjacent occupied runs, **the magnitudes are forced** by exact closure on all even rings. This holds even allowing complex coefficients and zeros a priori. The remaining freedom is exactly a diagonal gauge given by phases assigned to run lengths.
2. For the positive reference Hamiltonian the optimal diameter-weighted local interaction norm diverges as $(\log 3-\lambda)^{-5/2}$ at the sharp exponential rate $\lambda=\log 3$ in physical sites. The lower bound allows arbitrary supports and term decompositions. It excludes an exactly finite-range realization in this class.

These do not classify deformations depending on a more general environment or containing multi-spin flips. See [Bull, Desaules and Papić](https://arxiv.org/abs/2001.08232) on the recursion, [Choi et al.](https://arxiv.org/abs/1812.05561) on high-fidelity deformations, [Omiya and Müller](https://arxiv.org/abs/2203.00658) on projector embeddings and [Pandey and Bar Lev](https://arxiv.org/abs/2611.36263) on the unmodified forward-scattering problem. We take the link between the canonical construction and available residual terms from #3780. The converse proof below does not use availability.

## 1. Exact class and reference ladder

Write $N=2M$. Use spin units with $\Omega=1$, so $A$ increases Hamming distance from the odd-occupied Néel state by one, $H=A+A^\dagger$, $Z=[A,A^\dagger]/2$. At a legal flip inspect the **occupied** endpoint. The amplitude of physical annihilation is $f(l,r)=f(r,l)$, where $l,r$ count consecutive occupied sites on the same sublattice to either side before the first vacancy. If the whole sublattice is occupied use $f_*$ instead. There is one table independent of $M$. Physical creation has the complex conjugate amplitude. Thus forward flips are annihilation on odd sites and creation on even sites.

Exact closure with lowest weight $-N/2$ implies for $W_s=A^s W_0/s!$,
$$
 A W_s=(s+1)W_{s+1},\qquad A^\dagger W_s=(N-s+1)W_{s-1},
 \qquad \|W_s\|^2=\binom Ns .
 \tag{1}
$$
Indeed $[Z,A]=A$ gives $ZW_s=(s-N/2)W_s$ and commuting $A^\dagger$ through the powers yields (1). In particular $|f_*|=\sqrt2$ by the first norm.

For a self-contained comparison recall the **prior** construction of #3780. Put each odd site below its even neighbors in a partial order. Legal flipped sets $I$ are its ideals. Let $v(D)$ denote the fraction of permutations respecting the induced order on $D$, and set
$$
 w_I^2=\frac{v(I)v(I^c)}{v(\mathrm{all})},\qquad
 f^0_{J,I}=\sqrt{\frac{v(I)v(J^c)}{v(J)v(I^c)}}\qquad(I\lessdot J).
$$
These positive amplitudes satisfy (1) with entries $w_I$. Count permutations by the last member of $J$ and first member of $I^c$ to get $\sum_{I\lessdot J}v(I)=|J|v(J)$ for fixed $J$ and $\sum_{J\gtrdot I}v(J^c)=|I^c|v(I^c)$ for fixed $I$. Disconnected pieces have independent relative orders. At odd removal the center is isolated in $J$ and its deletion splits the alternating component in $I^c$ into paths of lengths $2l+1,2r+1$. At even addition interchange the two sides. Consequently
$$
 F(l,r)=\sqrt{\frac{T_{l+1}T_{r+1}}{T_{l+r+2}}},\qquad F_*=\sqrt2,\qquad
 T_1=1,\quad (2n-1)T_n=\sum_{a=1}^{n-1}T_a T_{n-a}\quad(n\ge2).
 \tag{2}
$$
Here $T_n$ is the volume of an alternating path of $2n-1$ vertices. The recursion removes the last, maximal site with both endpoints minimal. On a fully occupied sublattice the affected component is the cycle with $M$ equally likely first or last sites, giving the ratio $N/M=2$. This includes $M=1$.

## 2. The two-hole Gram matrix forces the whole table

At rank two for $M\ge2$ the basis consists of all unordered pairs of distinct removed odd sites. No even site can yet be occupied. For a pair whose two intervening gaps have $l,r$ other odd sites, the two possible orders give the **same** product by reflection. Thus
$$
 (W_2)_{\{i,j\}}=f_* f(l,r),\qquad l+r=M-2.
 \tag{3}
$$
For $M=2$ the unique component and (1) force $|f(0,0)|^2=3$.

Induct on $M\ge3$, assuming the reference magnitudes on all diagonals $l+r\le M-3$. Let $B$ be $A$ between ranks two and three, $B_0$ its positive reference. Every further odd removal occurs in a run of at most $M-2$ occupied sites. Every possible even creation is the first one on its sublattice and uses $(0,0)$. Therefore $|B|=B_0$ entrywise, **before** determining diagonal $M-2$.

The nonnegative Gram matrix $B_0^\dagger B_0$ is irreducible. Any two pairs sharing one element have a common successor consisting of three holes, and these links connect the graph of pairs. Its positive eigenvector $W_2^0$ has eigenvalue $3(N-2)$ by (1). Perron simplicity and (1) now give
$$
 3(N-2)\|W_2\|^2=\|BW_2\|^2\le\|B_0|W_2|\|^2
 \le 3(N-2)\|W_2\|^2 .
$$
Thus $|W_2|=W_2^0$ by the fixed norm. Equation (3) gives every missing magnitude. This completes the induction without assuming positivity.

### Phases

The bottom-to-top entry of $A^N$ has modulus $N!$ by (1) and the unique top configuration. The sum of the absolute weights of all legal full paths is also $N!$ by the positive reference. Every path is nonzero. Equality in the triangle inequality forces identical phase on all full paths. In particular every legal two-step diamond has matching phase, since a prefix and suffix can be chosen identically.

Write $a(l,r)=f(l,r)/F(l,r)$. In an occupied run of length $m\ge2$ on the odd sublattice remove the leftmost and the $(j+1)$st sites in either order, $1\le j\le m-1$. This run is accessible by deleting other odd sites while leaving the even sublattice empty. The diamond gives
$$
 a(0,m-1)a(j-1,m-1-j)=a(j,m-1-j)a(0,j-1).
 \tag{4}
$$
The equations do not fix the boundary values. Their general solution is
$$
 a(l,r)=u_{l+r+1}/(u_lu_r),\qquad
 u_0=1,\quad u_{n+1}=a(0,n)u_n .
 \tag{5}
$$
This follows by induction on $l$ in (4), and conversely (5) makes every removal diamond commute. Because forward spin flips on different sublattices act on separate occupation tables, a phase assigned by (5) is the ratio of products of $u_{\rm run\ length}$ for the adjacent configurations. Assign the product over both sublattices, and on a full sublattice assign $u_{M-1} f_*/\sqrt2$. The old product divided by the new one is exactly the desired forward phase for odd removal or even creation. Hence these phases are a diagonal gauge. They need not be constant. For a real nonnegative rule the gauge is trivial.

## 3. Sharp weighted norm for the positive reference

For interactions representing $H$ on the blockade space define
$$
 \mathcal J(\lambda)=\inf_{\Phi}\sup_N\ \sup_p\sum_{X\ni p}
      e^{\lambda\,{\rm diam}(X)}\|\Phi_X\| .
$$
Here the infimum may choose different decompositions on each ring, the diameter is the periodic physical-site distance maximized over pairs, and the terms are supported spin operators with their ordinary norm (compression to legal states is allowed). The lower bound also holds with compressed norms. We prove for the reference Hamiltonian
$$
 \mathcal J(\lambda)\asymp(\log3-\lambda)^{-5/2}
 \quad(\lambda\uparrow\log3),\qquad
 \mathcal J(\lambda)=\infty\quad(\lambda\ge\log3).
 \tag{6}
$$

Let $q=1/9$. From (2), $\sum T_n z^{2n-1}=\tan z$, and the pole expansion gives $T_n=2(2/\pi)^{2n} S_n$, $S_n=1+q^n+O(16^{-n})$. Indeed subtract the two terms $2z/(b^2-z^2)$ for $b=\pi/2,3\pi/2$ and bound the analytic remainder on $|z|=2\pi$. Set $F=0$ on negative indices and write
$$
 D_{lr}=F(l,r)-F(l-1,r)-F(l,r-1)+F(l-1,r-1).
$$
Then $|D_{lr}|\le C q^{l+r}$ by factoring the numerator of $\sqrt{2S_{l+1}S_{r+1}/S_{l+r+2}}$ as a product and bounding the denominator correction separately. More precisely, uniformly for $l+r=k$ and $\min(l,r)\ge k/4$,
$$
 D_{lr}=-\tfrac{\sqrt2}{4}(1-q)^2 q^k(1+o(1)).
 \tag{7}
$$
In the square-root product the mixed term is $q^{l+r+2}/4$, whereas the denominator contributes $-q^{l+r+2}/2$. Terms depending on only one variable cancel, and all remaining mixed errors are $o(q^{l+r})$ in this region, also with indices shifted down once.

### Upper bound by grouping the flips

As in #3780 multiply the projected physical flip at $i$ by the condition that the $l$ preceding and $r$ following sites at spacing two are occupied, evaluated on the occupied endpoint, with coefficient $D_{lr}$. The sum telescopes to (2), also on the full sublattice by absolute convergence and $F(l,r)\to\sqrt2$ jointly. Repeated tests of the center count as true. Now group by **left endpoint** $a=i-2l$ and degree $k=l+r$. In one group every flip tests occupancy of the other sites of the same list $a,a+2,\dots,a+2k$. At fixed spectators this is a star from the fully occupied list to states missing one site. Illegal edges are deleted. With $m=\min(k+1,M)$ distinct sites, each center occurs at most $\lceil(k+1)/m\rceil$ times. The norm is at most
$$
 C\sqrt m\,\lceil(k+1)/m\rceil\,q^k
$$
by the Euclidean norm of the star weights. At most $\min(N,2k+3)$ groups of degree $k$ meet a site and their diameter is at most $2k+2$. Thus the contribution is bounded by $C'(k+1)^{3/2}q^k e^{(2k+2)\lambda}$, uniformly even for wrapped lists. Summing gives the upper half of (6).

### Lower bound for arbitrary interaction terms

Fix an odd site $p$. For each large $k\le N/16$ take the $k-1$ intervals $[a,a+2k]$ with odd endpoints and $p$ strictly inside on the same sublattice. For one interval take all its odd sites occupied, everything else empty. Independently toggle the two endpoints and $p$, giving eight legal inputs. In each case form the vector of matrix elements removing the site $a+2l$ for $k/4\le l\le3k/4$, excluding $p$. The threefold difference in the toggled occupations has components $D_{l,k-l}$ up to a common sign. Indeed if $p$ is vacant then one endpoint is invisible because the run is cut, and with $p$ occupied toggling an endpoint changes the corresponding run length by one. The vector thus has norm at least $c\sqrt k\,q^k$ by (7).

For one term $\Phi_X$ a difference vanishes unless $X$ contains the three toggled sites. Projection to allowed states does not affect the selected matrix elements. For each fixed input the output vectors are orthogonal, hence the norm of the difference is at most $8\|\Phi_X\|$. Summing the interval inequalities gives
$$
 c' k^{3/2}q^k\le8\sum_{X\ni p}(d_X-2k+1)_+\|\Phi_X\|,\qquad d_X={\rm diam}(X).
 \tag{8}
$$
For $d_X<N/3$ the support lies in an arc of length $d_X$ measured in bonds. Lift its points around $p$ to $[-d_X,d_X]$ and note that opposite extreme points cannot be separated there by more than $d_X$ since $N-2d_X>d_X$. There are at most $d_X-2k+1$ possible starts in that arc. For larger diameter our cutoff $k\le N/16$ makes the same bound immediate.

Multiply (8) by $e^{2k\lambda}$ and sum. For $\lambda\ge(\log3)/2$ the inner sum at fixed $d_X$ is bounded by $C e^{\lambda d_X}$ from the geometric series with linear prefactor. Taking $N$ arbitrarily large leaves a lower bound proportional to $\sum_{k\ge k_0}k^{3/2}(e^{2\lambda}/9)^k$. Integral comparison gives (6).

For arbitrary phases the modulus rigidity alone still forbids finite range, since (2) changes when a distant vacancy moves. Indeed for fixed $r=0$ the first correction to the $l\to\infty$ limit is proportional to $(1-q)q^{l+1}$. In fact the lower divergence in (6) holds for every fixed gauge. Some gauges may have worse locality.

### Why phases cannot improve the exponent

Suppose the norm is finite at $\lambda_0=0.9\log3$ (otherwise the assertion is immediate). Put $z_n=u_{n+1}/u_n$. For the boundary amplitudes $a(0,n)=z_n/u_1$, comparing two runs that agree through distance $2n$ but have different lengths farther out bounds the difference of the two physical amplitudes by $C e^{-2n\lambda_0}$. Indeed each contributing term must contain the center and a differing site. The comparison can be made on a ring so large that the only differing sites are on the long side. Since $F(0,n)$ is bounded away from zero, $z_n$ converges to a phase $z$ and we can write $z_n=z\exp(i\theta_n)$ with $|\theta_n|\le C q^{0.9 n}$ for all large $n$.

For $k=l+r$, $l,r\ge k/4$, consider the mixed difference of $f$ in place of $F$, multiply it by $\overline{a(l,r)}$ and take the real part. The same formulas give
$$
 D_{lr}-\sqrt2\,\sin\theta_{l-1}\sin\theta_{r-1}+o(q^k).
 \tag{9}
$$
Here is an error check. Relative to the phase $a(l,r)$, the three other phases in the difference have angles
$\theta_{l-1}-\theta_k$, $\theta_{r-1}-\theta_k$ and $\theta_{l-1}+\theta_{r-1}-\theta_k-\theta_{k-1}$.
Dropping the subscripts $k,k-1$ terms inside cosines costs $O(q^{0.9(k+\min(l,r))})=o(q^k)$. Write $u=\theta_{l-1}, v=\theta_{r-1}$. The remaining correction is
$$
 [F(l-1,r)-F(l-1,r-1)]\,(1-\cos u)
 +[F(l,r-1)-F(l-1,r-1)]\,(1-\cos v)
 +F(l-1,r-1)[(1-\cos u)(1-\cos v)-\sin u\sin v].
$$
The first two coefficients are $O(q^r)$ and $O(q^l)$ respectively. The product of cosine deficits is $O(q^{1.8k})$, and replacing the last prefactor by $\sqrt2$ costs $O(q^{0.9k+\min(l,r)})$. This proves (9) uniformly. For equal signs of the sines the extra term reinforces (7).

For a large integer $n$, retain a same-sign subset of at least $n/2$ indices $l\in[n,2n]$, assigning zeros either sign. Let $m_k$ count ordered pairs of retained indices summing to $k$. In (8), for $2n\le k\le4n$, the left side may now be replaced by $c k\sqrt{(m_k-1)_+}q^k$, excluding the one possible site $p$. Since $m_k\le 2n$ and $\sum m_k\ge n^2/4$, summing the weighted inequalities gives a lower bound
$c' n^{5/2} e^{-8n(\log3-\lambda)}$ for $\lambda\le\log3$ close to the threshold, using $N\ge64n$. Take $n$ of order $1/(\log3-\lambda)$, or arbitrarily large at equality. This proves the universal lower divergence within the fixed run class. The positive gauge attains its order by the star decomposition.

## Reproduction

Run `python -I -B -X utf8 check.py` for [the exact Gram checks and mixed-tail diagnostics](output.txt). The first tests use rational arithmetic after similarity by the reference two-hole vector. The last uses high precision only as a check on (7).
