# From uniform pairs to the distant-pair observable

Use the notation in [the main note](README.md). In particular $P_L(j)=\langle B_{2\pi j/L}^\dagger B_{2\pi j/L}\rangle$, $P=P_L(0)$, and $R=\sum_{j\in\mathbb Z^2\setminus\{0\}}2^{-|j|_1}P_L(j)/8$. Indices in $P_L$ are periodically identified. We work with arbitrary states, without assuming translation invariance.

## 1. The annulus and its normal subtraction

Use shortest Euclidean distance on the torus. Let $D_L$ be the set of displacements $r$ of length at least $L/(2\sqrt2)$. Put
$$
 Q^{\rm raw}=\frac{1}{V|D_L|}\sum_x\sum_{r\in D_L}
 \langle\Delta_x^\dagger\Delta_{x+r}\rangle,\qquad
 w_L(j)=\frac1{|D_L|}\sum_{r\in D_L}\exp(-2\pi i j\cdot r/L).
$$
The connected $Q$ used here subtracts the normal disconnected contractions. For the ordered monomial $c_a^\dagger c_b^\dagger c_d c_c$ these are $\gamma_{ac}\gamma_{bd}-\gamma_{ad}\gamma_{bc}$, where $\gamma_{ij}=\langle c_i^\dagger c_j\rangle$. In the exact-number sector anomalous one-point averages vanish.

For fixed spin indices and offsets the sum over all $x,y$ of the absolute product of two such matrix elements is at most $\operatorname{Tr}\gamma^2\le 2V$. This follows from Cauchy–Schwarz, injectivity for each ordered pair of sites and the CAR contraction $0\le\gamma\le I$. The 64 products of local pair terms carry magnitude $1/32$ each and have two normal contractions. Therefore $|Q-Q^{\rm raw}|\le8/|D_L|=O(1/V)$. The same estimate holds for products of translation-averaged one-body matrices by convexity of the squared norm.

Fourier inversion of the averaged two-point function and orthogonality give
$$
 Q^{\rm raw}=\sum_{j\bmod L} w_L(j)P_L(j),\qquad
 \sum_{j\bmod L}P_L(j)=\frac1V\sum_x\langle\Delta_x^\dagger\Delta_x\rangle\le1 .
$$
The weights are real by symmetry and $w_L(0)=1$. For nonzero representatives $j$ with each $|j_i|\le L/2$,
$$
 |w_L(j)|\le \min\left\{\frac{V-|D_L|}{|D_L|},\ \frac{C}{|j|_\infty}\right\}. \tag{4}
$$
For the first estimate subtract the full torus sum, which vanishes. For the second, shift by one step in a direction of largest $|j_i|$. Each cross section of the omitted disk is an interval on a cyclic line, so the number of changed displacements is at most $2L$. The multiplier of the sum has absolute value $2|\sin(\pi j_i/L)|\ge4|j_i|/L$. Finally $|D_L|/V\to1-\pi/8$ by Riemann sums.

If $R\to0$, each $P_L(j)$ with fixed nonzero integer $j$ tends to zero. Equation (4) and the total weight bound show that $Q-P\to0$ by first keeping finitely many modes and then letting their cutoff grow. More explicitly, for $1\le J<L/2$ the low-mode error is at most $8\cdot 2^{2J}R$ and the remaining error at most $C/J$, plus the normal subtraction. No claim of $Q=P$ for an arbitrary canonical sequence is needed.

## 2. A criterion using only long-wavelength charge modes

Here is an alternative when there is no penalty $R$ in the Hamiltonian. Consider **any** sequence of states with exact spin counts and $\langle E\rangle\to e$. Write
$$
 Z_L(j)=V^{-1}\sum_x e^{2\pi i j\cdot x/L} n_x .
$$
Assume that
$$
 \langle Z_L(j)^\dagger Z_L(j)\rangle\longrightarrow 0
 \quad\text{for every fixed }j\in\mathbb Z^2\setminus\{0\} . \tag{5}
$$
Finite-period charge stripes are not excluded by (5). We claim that for every fixed finite set $J\subset\mathbb Z^2$,
$$
 \limsup_{L\to\infty}\sum_{j\in J}P_L(j)\le m^2 . \tag{6}
$$
Consequently, along any subsequence with $P\to p$, $Q\to q$,
$$
 c_-(m^2-p)\le q-p\le c_+(m^2-p),\qquad
 c_- = w(1,0),\quad c_+=w(2,1).
 \tag{7}
$$
Here $w(j)=\lim_L w_L(j)$ at fixed integer grid index. These constants satisfy $-0.322<c_-<-0.321$ and $0.084<c_+<0.085$, by [the disk calculation](TWIST.md). In particular under (5), $q=m^2$ if and only if $p=m^2$. For a sequence already saturating the uniform bound, failure of the annular equality would therefore require a nonvanishing charge weight along a subsequence at some fixed nonzero grid index.

### Proof of (6)

Take a sliding square of side $\ell$ with $6\mid\ell$. There is a choice $\ell\to\infty$, $\ell/L\to0$ for which the translation average of the expectation of the squared charge-density deviation in this square tends to zero. Indeed, for fixed integer $M\ge 2$ first take $\ell=6\lfloor L/(6M)\rfloor$. Fourier inversion expresses the average as
$$
 \sum_{j\bmod L,\ j\ne0} |s_\ell(j)|^2\langle Z_L(j)^\dagger Z_L(j)\rangle,\qquad
 s_\ell(j)=\ell^{-2}\sum_{x\in[0,\ell)^2}e^{2\pi i j\cdot x/L}.
$$
The zero mode is absent by exact total number. The geometric sum gives $|s_\ell(j)|\le\min(1,L/(2\ell |j|_\infty))$ for nonzero representatives. The sum of all charge weights is at most four by Parseval. Apply (5) on each finite set and bound the tail uniformly for fixed $M$. Then let $M$ increase sufficiently slowly by diagonal selection.

Restrict to each such square, supply its own periodic boundary, and measure its two spin counts. The local periodic $H$ and $\mathsf P$ commute with this measurement. In each outcome average over spin rotations, which preserve singlet pairs and energy. Each branch now has precisely fixed **total** number, with both spin means half its actual density. The mean absolute error in total density tends to zero after averaging over outcomes and squares by the previous variance bound.

For clarity, [the two Gaussian measurements](LOCALIZATION.md) can be used on these branches without assuming that either individual spin count is sharp after spin averaging. The initial root mean square of $N/\ell^2-5/6$ in a branch equals its absolute density error. Its increase through the two measurements is at most $2/\ell$ by the total-count commutator. Spin symmetry persists because both measured quadratures are singlets. Thus the average repair fraction for the two means tends to zero. The energy perturbation, the averaged variance of the pair field and the cost of comparison to $\mathcal K$ all vanish. Averaged box energy differs from the original energy density by $O(1/\ell)$ by counting cut and replacement bonds. The proof of (2) in [LOCALIZATION.md](LOCALIZATION.md), averaged over all boxes and branches at fixed $h>0$, now shows that the mean box pair weight has limit superior at most $m_h^2$. Send $h\downarrow0$.

Replacing the periodic box pair average by the average of the original $\Delta_x$ over sites of the square changes it in norm by $O(1/\ell)$, from boundary bonds alone. The mean squared norm of the latter field is exactly $\sum_j |s_\ell(j)|^2P_L(j)$. For each fixed $j$, $s_\ell(j)\to1$ because $\ell/L\to0$. Positivity gives (6).

To prove (7), first keep a finite set of nonzero grid indices including all $0<|j|_\infty\le J$. Their weights $w_L(j)$ converge to the continuum annular coefficients $w(j)$. The [disk calculation](TWIST.md) shows that their global minimum and maximum over nonzero integer indices are $c_-<0<c_+$. Applying (6) with zero included bounds the limiting total mass of the retained nonzero modes by $m^2-p$. Use (4) on the tail and let $J\to\infty$. Since $c_+<1$, attaining $q=m^2$ requires $p=m^2$.

## 3. Attainment in the low-energy window

The full closed triangle (7) with $0\le p\le m^2$ is attainable under (5) for pure vectors in the spectral window of [Section 3 of the main note](README.md). This statement includes all three vertices. At $m=0$ it reduces to a single point. It concerns this window only, with no claim of attainment by exact zero-field ground vectors.

**Starting state.** In [RECOVERY.md](RECOVERY.md) take $(a,b)=(e,m)$ and $k\to\infty$ with $kL=o(w_L^{\rm en})$, where $w_L^{\rm en}$ is the total-energy window width, satisfying $L\ll w_L^{\rm en}\ll V$. Then $P\to m^2$, $R\to0$. In addition the recovered states satisfy (5). To see this, before the final number correction each rectangle $S$ has exactly the required mean density $5/6$ and the rectangles are independent. For each fixed $j\ne0$ the complete torus phase sum vanishes for large $L$. Replacing the phase by a constant on each rectangle gives $|\langle Z_L(j)\rangle|=O_j(1/k)$ by the rectangle diameter bound. The variance is bounded by $4\sum_S |S|^2/V^2=O(k^{-2})$. Measuring the counts preserves $Z_L(j)^\dagger Z_L(j)$ in expectation. A single correction changes it by at most $48/V$ using the two-site bound in [Section 4 of RECOVERY.md](RECOVERY.md) on each $n_x n_y$, of norm at most four. There are at most $320kL$ corrections. Thus (5) holds.

**Three vertices.** Use the original trial and the two spin-up twists of [Section 4 of TWIST.md](TWIST.md), now at indices $(1,0)$ and $(2,1)$. The twists commute with all $n_x$ and change the energy by $O(L)$ at most. They move the only nonvanishing fixed-index pair weight from zero to the negative of the twist index. The remaining contribution to $Q$ vanishes by (4). The three limiting pairs are
$$
 (m^2,m^2),\qquad (0,c_-m^2),\qquad (0,c_+m^2).
$$
Their expected energy excesses are all $o(w_L^{\rm en})$. Constant convex weights give every point of the triangle, using linearity of $P,Q^{\rm raw}$ and the uniform vanishing of the normal subtraction. The resulting mixed state still satisfies (5).

**Spectral support and purity.** Project this mixture onto the stated energy window and renormalize. The discarded probability is $o(1)$, so all bounded expectations change by $o(1)$. To preserve (5) when passing to pure vectors, introduce
$$
 \mathsf C_L=\sum_{j\ne0}\frac{2^{-|j|_1}}8 Z_L(j)^\dagger Z_L(j)
$$
with the sum over nonzero integer pairs. This positive operator has norm at most four. Let $\epsilon_L$ be its expectation in the normalized state after the first projection. This tends to zero by (5) and summability. In the energy window compress $\mathsf C_L$ to that subspace and project a second time onto eigenvalues at most $\sqrt{\epsilon_L}+1/L$. The discarded probability is at most $\sqrt{\epsilon_L}$. Every unit vector in the resulting subspace satisfies the bound on the compressed operator, hence (5) along every sequence there. No commutation between the two projections is assumed. The second projection acts within the first range.

Finally the two expectations of $\mathsf P$ and the Hermitian raw annular observable in this subspace can be matched exactly by a pure vector. For two candidate unit vectors restrict to their span. In complex dimension two, density matrices have Bloch vectors in the closed unit ball and both expectations are affine functions of that vector. Any point of the ball can be moved to the sphere along a nonzero common null direction of the two linear parts, preserving both values. Dimension one is immediate. Combining two vectors at a time proves the claim for any finite mixture. The normal subtraction is still $o(1)$. This gives the asserted pure vectors without introducing extra sites or changing counts.

Condition (5) has not been proved here for the original exact ground states at the H14 parameters. The triangle characterizes joint limits in the specified class for whatever value the physical response $m$ takes.

## 4. A quantitative test allowing charge fluctuations

There is also a sufficient test that does not require (5) or a vanishing field extrapolation to estimate the deficit. Take a subsequence of exact-count states with $\langle E\rangle\to e$ and limits $p,q$ for $P,Q$. Pass to a further subsequence on which the pair and charge weights have limits $p_j,z_j$ for every fixed integer index $j$. Define
$$
 \sigma=\left(\sum_{j\ne0}z_j\right)^{1/2},\qquad
 U_h=m_h^2+\frac65\left(4+\frac{16}{h}\right)\sigma,\quad h>0.
$$
Here $\sigma$ measures only the accumulated limiting grid-scale charge weights. It is finite by the charge sum rule. An upper bound for $\sigma$ must control the entire sum. Checking only finitely many low grid indices would be insufficient.

To verify $\sum_j p_j\le U_h$, repeat the sliding-square argument with $M$ fixed before taking $L\to\infty$. The averaged density variance has limit superior at most $\sigma^2$ by $|s_\ell|\le1$ and the uniform high-index tail estimate at fixed $M$. After total-count conditioning and spin averaging, the mean maximum deviation of the two spin densities in the Gaussian branches is at most $\sigma/2+o(1)$, since the sum density has root mean square deviation at most $\sigma+o(1)$ and both spin means coincide. Repairing both means therefore costs a mean mixing fraction at most $6\sigma/5+o(1)$ by Section 2 of [LOCALIZATION.md](LOCALIZATION.md). Per unit mixing fraction the loss in squared amplitude is at most four and the added energy density at most sixteen. The mean box energy before repair tends to $e$. Using $|b|^2\le m_h^2+(a-e)/h$ on the repaired limiting data gives, for every finite set $J$,
$$
 \limsup_L\sum_{j\in J}|s_\ell(j)|^2 P_L(j)\le U_h .
$$
Let $M\to\infty$ so the retained multipliers approach one, then exhaust $\mathbb Z^2$ by finite sets. The tail argument for the **annular** multiplier also yields $q-p=\sum_{j\ne0}w(j)p_j$. Hence
$$
 c_-(U_h-p)\le q-p\le c_+(U_h-p),\qquad
 |q-m^2|\le(1-c_-)(U_h-p).
$$
The last bound uses $p\le m^2\le m_h^2\le U_h$ and $0<c_+<1$. In particular, when $q\ge0$, it is sufficient to certify $U_h-p\le3\cdot10^{-6}$ at **one** positive $h$ to ensure $|\sqrt q-m|<0.002$. For a conclusion over all subsequences the test must hold uniformly for their limiting data. This is an implication for thermodynamic observables, not a numerical evaluation of them.
