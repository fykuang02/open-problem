# H17 · Exact energy threshold for a charge contrast at fixed density

This result applies for **every fixed finite $U\ge0$**. It uses neither an adjacent charge gap nor a theorem asserting phase separation. It relates the probability of measuring a charge contrast to the thermodynamic energy. The sign of the energy difference in the interacting problem still has to be determined separately.

Use the centered Hamiltonian and count conventions of [CRITERION.md](CRITERION.md) on even periodic square lattices, $V=L^2$, hopping one, unrestricted spin. Write $h$ for the net hole count, $K=H^c-E_L(h)$ for excess energy, and $e$ for the thermodynamic minimum per site. We use only the construction through (3) of that note, its rectangle tiling bound, and [the regional energy estimate (W6)](WAVES.md). These hold at every fixed finite $U\ge0$. The linear change to ordinary onsite repulsion cancels from each energy difference below.

## 1. Fixed densities and statement

Fix $-1\le y<\delta<r\le1$ and let
$$
 \theta=\frac{\delta-y}{r-y},\qquad
 J=\theta e(r)+(1-\theta)e(y)-e(\delta)\ge0.
 \tag{F1}
$$
Consider any sequence $\delta_L=h/V\to\delta$, and any prescribed axis-aligned lattice square $A$ such that $n=|A|$ satisfies $n/V\to\theta$. The measured variable is $Z=Q_A/n$. The complementary net density is fixed by the total count and the measurement. We prove the following threshold.

* For every $0\le a<J$ there are $s,c>0$ such that for all sufficiently large $L$,
$$
 \left\|\mathbf1_{\{Z\ge r-s\}}\,\mathbf1_{[0,aV]}(K)\right\|^2
 \le 4\exp(-c L^3).
 \tag{F2}
$$
The bound holds uniformly under translations of the square. Even allowing all translates after measurement costs only a factor $V$.
* There are normalized vectors supported on $0\le K\le (J+o(1))V$ with $Z\to r$ in probability. More precisely choose an integer $k$ nearest $rn$ within the feasible interval $[-n,n]\cap[h-(V-n),h+(V-n)]$. Write
$$
 x_L=k/n,\qquad y_L=(h-k)/(V-n),\qquad
 J_L=\frac nV e(x_L)+\left(1-\frac nV\right)e(y_L)-e(\delta_L).
$$
Then $x_L\to r$, $y_L\to y$, $J_L\to J$. Indeed the second interval contains $h-y(V-n)=rn+o(V)$ and both intervals have integer endpoints. The vectors can be chosen with
$$
 0\le K\le V J_L+C_U L,\qquad
 \|(Z-x_L)\psi_L\|=O_\theta(L^{-2}).
 \tag{F3}
$$
The first inequality in (F3) means spectral support.

For the H17 application take $y=0$ and **one** fixed $0<\delta<r$. Choose the side of $A$ to be a nearest integer to $\sqrt{h/r}$ for sufficiently large $L$. Then $n=h/r+O(L)$, $x_L=r+O(1/L)$ and $y_L=O(1/L)$. For this choice the following are equivalent.

1. $e$ is affine on $[0,r]$.
2. In some window $0\le K\le C L$ there are vectors for which $Z\to r$ in probability.
3. Along a subsequence, in windows $0\le K\le o(V)$, there are vectors with $\Pr[Z\ge r-o(1)]\ge\exp[-o(L^3)]$.

Indeed $J=0$ is equivalent to affinity on $[y,r]$ by the equality case of convexity at the interior point $\delta$. A supporting line at $\delta$ must touch both endpoints if the weighted sum of their nonnegative deviations vanishes. When $J=0$ and $y=0$, the bounded slopes give $J_L=O_U(1/L)$ by replacing $e$ by the same supporting line at both contacts. The changes in the endpoint **total counts** are $O(L)$ even when $\delta_L$ approaches $\delta$ slowly. Now apply (F3) for the first implication, and (F2) for the last one. No limit $U\to\infty$ or $\delta\downarrow0$ is involved.

## 2. Proof below the threshold

Cut along the boundary of $A$, choosing coordinates beginning at one corner. Open the two seams of the torus and split its complement into two rectangles. These operations cost $O(L)$ in norm. The cut form is diagonal in the regional counts. Each open rectangle costs at least its area times $e$ of its own density by the tiling argument. Convexity on the complement gives a lower bound per site in a block with $Z=x$,
$$
 \frac{n}{V} e(x) +
 \left(1-\frac{n}{V}\right)e\!\left(\frac{h-nx}{V-n}\right)
 -\frac{E_L(h)}{V}-O(1/L)
$$
for the excess. In the limiting feasible interval of $x$, this expression without errors tends to a convex function minimized at $\delta$ with value $J$ at $r$. It is nondecreasing for $x\ge\delta$. For any $a<J$ put $g=(J-a)/2$. There is $s>0$ small enough that on the support $Z\ge r-4s$ the original quadratic form obeys
$$
 \langle v,Kv\rangle\ge(a+g)V\|v\|^2
 \tag{F4}
$$
for large $L$. Otherwise a sequence $s\to0$, $L\to\infty$ with violating blocks would have a convergent subsequence of $x$ with feasible limit at least $r$. Its limiting lower bound is at least $J$, a contradiction. This argument includes feasible endpoints $y=-1$ and $r=1$.

For a constant $\eta>0$ replace $Z$ by
$$
 S=n^{-1}\sum_x\min(1,\operatorname{dist}_1(x,A^c)/(\eta L))(1-n_x).
$$
Since the discarded strip has at most $4\sqrt n(\eta L+1)$ sites, take $\eta$ small enough that $|Z-S|\le s/2$ for all large sizes. Put $f=(S-r+3s)_+$. Its support satisfies (F4), and $f\ge s$ on $Z\ge r-s$. A hop changes $f$ by at most $2/(\theta\eta L^3)$.

Let $b=\min(1,g/32)$, $t=\sqrt b\,\theta\eta L^3/2$, $G=e^{tf}$ and $F=G-1$. Put $P=\mathbf1_{[0,aV]}(K)$ and choose a unit $\phi$ in its range maximizing $M=\|F\phi\|=\|FP\|$. As in [the spectral amplification argument](CRITERION.md), $PF^2P\phi=M^2\phi$. The real part of $\langle F^2\phi,K\phi\rangle$ is at most $aVM^2$. On every hopping edge $|F_X-F_Y|^2\le2bG_XG_Y$ by the power series for $\cosh$. There are at most $4V$ allowed directed moves per configuration. Expanding the double commutator yields
$$
 (a+g)VM^2\le\langle F\phi,KF\phi\rangle
 \le aVM^2+4bV\|G\phi\|^2
 \le aVM^2+8bV(1+M^2).
$$
Thus $M^2\le1/3$. Since $\|GP\|<2$, restriction to $f\ge s$ proves (F2) with $c=s\theta\eta\sqrt b$. A mean energy bound alone would not give this spectral estimate.

## 3. Proof at the threshold

Write $B=\Lambda\setminus A$. Form the product $\psi$ of minimizing vectors of the two induced Hamiltonians at deficits $k,h-k$. The crossing hopping has zero expectation, hence this is an eigenvector of the cut excess operator with eigenvalue
$$
 \lambda=E_A(k)+E_B(h-k)-E_L(h)\ge0 .
$$
By [WAVES.md, (W6) and (W9)](WAVES.md), $\lambda\le VJ_L+O_U(L)$. The $4\sqrt n$ cut bonds have total hopping norm at most $8L$, so $\|(K-\lambda)\psi\|\le8L$ and $(Z-x_L)\psi=0$.

Take a fixed real smooth $\chi$ of compact support in $(-2,2)$ with $0\le\chi\le1$ and $\chi=1$ on $[-1,1]$. For $T=16L$ put $D=\chi((K-\lambda)/T)$. Then $\|D\psi\|^2\ge3/4$ by the spectral second moment. The commutator with $Z$ involves only cut bonds, each with at most four oriented spin terms of norm one and charge difference $1/n$. Thus $\|[K,Z]\|\le16L/n$. Fourier inversion and the unitary evolution identity in [WAVES.md, Section 5](WAVES.md) give
$$
 \|[D,Z]\|\le C_\chi\|[K,Z]\|/T=O_\theta(L^{-2}).
$$
Normalize $D\psi$. Its spectral support ends at $\lambda+2T$ and its root mean square error from $x_L$ is bounded by $\|[D,Z]\|/\|D\psi\|$. This proves (F3).

The construction does not identify a particular exact ground state. At a vanishing threshold it produces states of surface-order excess energy with the specified contrast. For a criterion at vanishing **density** with an energy window measured per hole, see [CRITERION.md](CRITERION.md).
