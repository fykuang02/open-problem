# Localizing the two quadratures at fixed density

We use the notation in [the main note](README.md). The square has side $L\ge6$, $6\mid L$, and $V=L^2$. Write $E=H/V$, $B=B_0$, $X=(B+B^\dagger)/2$, $Y=(B-B^\dagger)/(2i)$, $D_\sigma=N_\sigma/V$, $d=5/12$ and $\mathsf P=B^\dagger B$. For a state $\omega$ put $P=\omega(\mathsf P)$.

## 1. The compact set at fixed means

Let $\mathcal K_L$ be the set of pairs $(a,b)=(\omega(E),\omega(B))$ for all states with $\omega(D_\uparrow)=\omega(D_\downarrow)=d$. Let $\mathcal K$ consist of their subsequential limits as $L\to\infty$. These sets lie in $[-8,8]\times\{|b|\le1\}$. All three observables and both counts are even in fermion parity, so averaging a state over parity never changes these data. Gauge rotations preserve $a$ and multiply $b$ by an arbitrary phase.

Each point of either $\mathcal K_L$ or $\mathcal K$ is within coordinate errors $8/L,2/L$ of some point of the other set. To pass from a torus to larger ones, cut it open, put even copies on disjoint $L$ by $L$ squares, and fill the leftover sites with the correct means using diagonal states. The leftover fraction tends to zero at fixed $L$. To pass in reverse, first average a much larger torus state over translations and restrict it to a single $L$ by $L$ square, which therefore has the right means. Restore its periodic seams. In either comparison the deletion and insertion each affect $2L$ bonds per full box. Each hopping bond has norm at most 2. In $VB$ each bond enters with coefficient $\pm1/2$ multiplying a norm-one singlet annihilator. These counts give the stated errors. For the restriction argument take the limit along the sequence defining the chosen point, using compactness in the fixed finite box. For the copying argument use a subsequence of the large arrays. This proves convergence of the compact sets in Hausdorff distance and hence compactness and convexity of $\mathcal K$. No assumption about density fluctuations or phases is used.

In particular, for $F_L(h)=\min_{\mathcal K_L}(a-2h\operatorname{Re}b)$ and $F(h)$ defined by the same formula on $\mathcal K$,
$$
 |F_L(h)-F(h)|\le(8+4|h|)/L.
$$

## 2. A finite localization inequality

For **any** state supported on the exact counts $N_\uparrow=N_\downarrow=dV$, there is a probability ensemble of points $(a,b)$ in $\mathcal K$ satisfying
$$
 \mathbb E a\le\omega(E)+149/L,\qquad
 \mathbb E |b|^2\ge P-46/L. \tag{1}
$$
One may equivalently use the two inequalities for a point of the convex hull of $(a,|b|^2)$ over $\mathcal K$. Using a square inside the expectation is essential. The modulus of a mixed first moment need not control a second moment.

### Local norm bounds

On an undirected bond define $D_{ij}=(c_{i\uparrow}c_{j\downarrow}-c_{i\downarrow}c_{j\uparrow})/\sqrt2$. It has norm one, as can be checked on two sites. In the two-particle sector it maps the normalized singlet to the vacuum up to sign and vanishes on its orthogonal complement. On the three-particle sector it has singular values $1/\sqrt2$, and on the full state the output has norm one. We have $B=(2V)^{-1}\sum_{\langle i,j\rangle}\eta_{ij}D_{ij}$. Each of $B,X,Y$ has norm at most one. The sum of norms in $E$ is bounded by $2\cdot2+4=8$.

For either $A=X,Y$ the following bounds hold.
$$
 V\|[A,E]\|\le64,\quad V\|[A,X]\|,V\|[A,Y]\|\le8,\quad
 V\|[A,\mathsf P]\|\le16,\quad V\|[A,D_\sigma]\|\le1.
$$
For the first three, each even term on up to two sites sees at most eight bonds in $A$, of norm at most $1/(2V)$ each. The same argument with $B,B^\dagger$ and the product rule gives the fourth. The charge bound follows from $[N_\sigma,B]=-B$.

### Sequential Gaussian measurements

For a self-adjoint $A$ use the operators
$$
 M_t(A)=(2\pi s^2)^{-1/4}\exp[-(A-t)^2/(4s^2)],\qquad s=1/L .
$$
The integral of $M_t^2$ is the identity. If $T_A\psi$ denotes the vector of outputs $t\mapsto M_t(A)\psi$, this is an isometry. Two useful estimates are
$$
 \|(A-t)T_A\psi\|_2=s\|\psi\|,\qquad
 \|O T_A\psi-T_A O\psi\|_2\le \frac{\|[O,A]\|}{2s}\|\psi\|.
$$
Here the norms include integration in the outcome. The first is the scalar Gaussian variance. For the second, Fourier transformation of the outcome gives a scalar multiplier times $e^{ipA}$, up to the sign convention on $p$. Its squared modulus has mass one and second moment $1/(4s^2)$. Integrate the commutator estimate $\|[O,e^{ipA}]\|\le |p|\,\|[O,A]\|$ from Duhamel's formula. In particular the change of the unconditional mean of $O$ is bounded by the same coefficient, by sandwiching the commutator with $T_A^\dagger$.

Apply $T_X$ followed by $T_Y$, with outcomes $x,y$. For mixed input use a purification and let all operations act on the original system. Denote normalized branches by $\omega_z$, weighted by their squared norms, ignoring zero-weight outcomes. Applying the preceding inequalities twice changes the unconditional means of $E$ and $\mathsf P$ by at most $64/L$ and $16/L$. The root mean square of either $D_\sigma-d$ in the branches is at most $1/L$, since the initial state is an eigenstate of both counts. The root mean square of $Y-y$ is $1/L$. That of $X-x$ is at most $1/L+4/L$ by commuting $X$ through the second measurement. Thus the average sum of the two conditional variances is at most $26/L^2$. Since $\mathsf P=X^2+Y^2+i[X,Y]$,
$$
 \mathbb E|\omega_z(B)|^2\ \ge\ P-16/L-34/L^2 .
$$

### Repairing the density of each branch

Set $r_z=\max_\sigma|\omega_z(D_\sigma)-d|$. By Cauchy–Schwarz, $\mathbb E r_z\le2/L$. Mix each branch with a diagonal state in proportion $\lambda_z=r_z/(d+r_z)$, leaving it unchanged at $r_z=0$. The required added spin densities are
$$
 d-\frac{1-\lambda_z}{\lambda_z}\big(\omega_z(D_\sigma)-d\big).
$$
These lie in $[0,2d]\subset[0,1]$ and can be realized independently. The mean added fraction is at most $24/(5L)$. The energy changes by at most $16\lambda_z$ and $|b|^2$ by at most $4\lambda_z$. This gives $141/L$ and $42/L$ as upper bounds for the two losses relative to the input, for $L\ge6$. Finally replace the corrected points by points of $\mathcal K$ using Section 1. The additional losses are at most $8/L$ and $4/L$. To avoid any measurable-selection issue first represent the two corrected averages as a finite convex combination in the compact convex hull of $(a,|b|^2)$ over $\mathcal K_L$. This proves (1).

## 3. Consequences

Write $e=F(0)$, $m=\max\{|b|:(e,b)\in\mathcal K\}$ and $m_h=(e-F(h))/(2h)$ for $h>0$. Gauge symmetry and compactness give $m_h\downarrow m$ as $h\downarrow0$. For any $(a,b)\in\mathcal K$,
$$
 |b|\le m_h+(a-e)/(2h),\qquad
 |b|^2\le m_h^2+(a-e)/h ,
$$
where the second bound uses $0\le |b|,m_h\le1$. Therefore
$$
 P\le m_h^2+\frac{\omega(E)-e+149/L}{h}+\frac{46}{L}. \tag{2}
$$
In particular every exact-count state sequence with $\omega(E)\to e$ satisfies $\limsup P\le m^2$. At fixed $g\ge0$, (1) also implies
$$
 \omega(E)-gP\ge\min_{(a,b)\in\mathcal K}(a-g|b|^2)-(149+46g)/L. \tag{3}
$$
All estimates here concern the actual Hubbard operators. The [integer checks](verify_local.py) cover local norms and the arithmetic of the constants. The Gaussian and limiting arguments are analytic.
