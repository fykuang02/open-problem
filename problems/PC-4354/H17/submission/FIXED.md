# H17 · Suppression of charge concentration below the chord energy

Use [the model and notation](CRITERION.md) at fixed finite $U\ge 0$. This argument uses only the existence, convexity and rectangle bound in Section 2 of that note.

## 1. Fixed densities and statement

Fix $-1\le y<\delta<r\le1$ and let
$$
 \theta=\frac{\delta-y}{r-y},\qquad
 J=\theta e(r)+(1-\theta)e(y)-e(\delta)\ge0.
 \tag{F1}
$$
Consider any sequence $\delta_L=h/V\to\delta$, and any prescribed axis-aligned lattice square $A$ such that $n=|A|$ satisfies $n/V\to\theta$. The measured variable is $Z=Q_A/n$. The complementary net density is fixed by the total count and the measurement. We prove the following threshold.

For every $0\le a<J$ there are $s,c>0$ such that for all sufficiently large $L$,
$$
 \left\|\mathbf1_{\{Z\ge r-s\}}\,\mathbf1_{[0,aV]}(K)\right\|^2
 \le 4\exp(-c L^3).
 \tag{F2}
$$
The bound holds uniformly under translations of the square. Even allowing all translates after measurement costs only a factor $V$.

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
 \tag{F3}
$$
for large $L$. Otherwise a sequence $s\to0$, $L\to\infty$ with violating blocks would have a convergent subsequence of $x$ with feasible limit at least $r$. Its limiting lower bound is at least $J$, a contradiction. This argument includes feasible endpoints $y=-1$ and $r=1$.

For a constant $\eta>0$ replace $Z$ by
$$
 S=n^{-1}\sum_x\min(1,\operatorname{dist}_1(x,A^c)/(\eta L))(1-n_x).
$$
Since the discarded strip has at most $4\sqrt n(\eta L+1)$ sites, take $\eta$ small enough that $|Z-S|\le s/2$ for all large sizes. Put $f=(S-r+3s)_+$. Its support satisfies (F3), and $f\ge s$ on $Z\ge r-s$. A hop changes $f$ by at most $2/(\theta\eta L^3)$.

Let $b=\min(1,g/32)$, $t=\sqrt b\,\theta\eta L^3/2$, $G=e^{tf}$ and $F=G-1$. Put $P=\mathbf1_{[0,aV]}(K)$ and choose a unit $\phi$ in its range maximizing $M=\|F\phi\|=\|FP\|$. By the variational principle, $PF^2P\phi=M^2\phi$. The real part of $\langle F^2\phi,K\phi\rangle$ is at most $aVM^2$. On every hopping edge $|F_X-F_Y|^2\le2bG_XG_Y$ by the power series for $\cosh$. There are at most $4V$ allowed directed moves per configuration. Indeed each of the $2V$ unoriented bonds has at most one allowed direction per spin. Twice the difference between $\langle F\phi,KF\phi\rangle$ and $\operatorname{Re}\langle F^2\phi,K\phi\rangle$ is the form of $[F,[K,F]]$ with entries $-K_{XY}(F_X-F_Y)^2$. On hopping edges $|K_{XY}|=1$. Use $2G_XG_Y|\phi_X\phi_Y|\le G_X^2|\phi_X|^2+G_Y^2|\phi_Y|^2$. Thus
$$
 (a+g)VM^2\le\langle F\phi,KF\phi\rangle
 \le aVM^2+4bV\|G\phi\|^2
 \le aVM^2+8bV(1+M^2).
$$
Thus $M^2\le1/3$. Since $\|GP\|<2$, restriction to $f\ge s$ proves (F2) with $c=s\theta\eta\sqrt b$. A mean energy bound alone would not give this spectral estimate.

## 3. Attaining the threshold up to subextensive errors

There also exist normalized states with $Z\to r$ in probability and spectral support in $0\le K\le (J+o(1))V$. Here the choice of square is fixed before the state is constructed.

Take $k$ nearest $rn$ among the integers in $[-n,n]\cap[h-(V-n),h+(V-n)]$. This interval has integer endpoints and contains the physical range of counts for the square subject to the total count. The second interval contains $h-y(V-n)=rn+o(V)$ and the first contains $rn$. Hence $k/n\to r$ and $(h-k)/(V-n)\to y$. Open the seams and split the complement into two rectangles as above. Allocate $h-k$ among those rectangles in proportion to their areas, rounding to feasible integer counts with error at most one. All three regions have both dimensions of order $L$ since $0<\theta<1$. The tiling argument for (2) in [the thermodynamic proof](CRITERION.md) applies to each such rectangle. At fixed tile side $l$ the number of leftover sites is $O(lL)$ and the same count adjustment on one tile works. The energy per site therefore tends to $e$ at the limiting density of each rectangle.

Let $\psi$ be the product of the three minimizing vectors at those counts. It is an eigenvector of the cut excess Hamiltonian with eigenvalue $\lambda_L=(J+o(1))V$, satisfies $Z\psi=(k/n)\psi$ and obeys $\|(K-\lambda_L)\psi\|=O(L)$ by the norm of the removed bonds. Project onto $K\le\lambda_L+L^{3/2}$ and normalize. The discarded norm squared is $O(1/L)$ by the second moment. Thus the new vectors have the claimed spectral support and charge concentration.

For $y=0$ and a fixed $0<\delta<r$, these vectors can have spectral excess $o(V)$ exactly when $e$ is affine on $[0,r]$. Indeed, equality $J=0$ forces a supporting line at $\delta$ to touch both endpoints by convexity. If $J>0$, (F2) excludes concentration for any sequence with spectral excess $o(V)$. This equivalence concerns sequences of states and gives no ground-state selection rule.
