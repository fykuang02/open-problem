# A finite comparison test for two fixed coupling ratios

We give a sufficient estimate involving **only neighbouring rational ratios** for transfer to every pair, including irrational ratios. The graphs, the weights and the test are finite at every scale. No value of $\beta_c$ or of a critical exponent occurs in the test. The discrete energy estimate in §3 remains open. Sections 1–2 and the implication in §3 are unconditional.

## 1. Five positive numbers at each shape

Write the shape as $J=(x,y,1)$ by absorbing $J_3$ in $\beta$. Work on a compact square $D=[2^{-d},2^d]^2$, with a fixed integer $d\ge1$. These squares exhaust all strictly positive ratios. Each $J$ has its **own** transition. Write $t=2^{-n}$, $Q=4^n$, and take the rectangular grid of mesh $1/Q$ in $D$ for $n\ge d$. Set
$$
 R=n^3 2^n,\qquad N=2^{11n},\qquad L=2^{35n}.
$$
Use $\Lambda_r=[-r,r]^3\cap\mathbb Z^3$ with free boundary and nearest-neighbour edges. For a grid shape $v$ use the estimator $\alpha_R(v)$ in [Thermal §3](thermal.md), the root of $\Phi_R=1$. For now put $\beta_\pm(v)=\alpha_R(v)\pm t$. For sufficiently large $n$ both are positive. At the lower of these inverse temperatures form
$$
 X_n(v)=\chi_R,\qquad B_{i,n}(v)=\sum_{z\in\Lambda_R,\ z_i=0}G_{\Lambda_R}(0,z)\quad (i=1,2,3).
$$
At the higher one form
$$
 Y_n(v)=\phi_{\Lambda_L}^{\rm free}
 (0\leftrightarrow\partial\Lambda_N\text{ by a path in }\Lambda_N).
$$
The random-cluster measure $\phi$ has $q=2$ and $p_i=1-e^{-2\beta J_i}$. In these variables $X_n$ is the expected size of the origin cluster, and $B_{i,n}$ counts its expected intersection with the indicated plane. Only the test of magnetization uses the larger cube.

**Rational version used below.** At the grid shape write $a_i=QJ_i\in\mathbb N$ and $H=2^{120n}$. For each integer $k\ge0$ set
$$
 e^{2K_i(k)}=\left(1+\frac2{HQ}\right)^{k a_i}.
$$
The common step in inverse temperature is $h=(Q/2)\log(1+2/(HQ))=H^{-1}+O(H^{-2}/Q)$. Take the first $k$ for which $\Phi_R\ge1$. This search terminates since the limit is the number of outgoing bonds, greater than one. For the two tests use $k-Ht$ and $k+Ht$, where $Ht=2^{119n}$ is an integer. All grid coordinates, the edge weights $e^{2K_i}-1$, the factors $\tanh K_i$ and the resulting five numbers are rational. Only finite sums and comparisons are required. For any initial scale with $k\le Ht$, set all five outputs at that vertex equal to one. Such scales eventually disappear uniformly on $D$.

The inverse temperatures differ from $\alpha_R\pm t$ by $O(H^{-1})$. The fine mesh also prevents an artificial large cost in §3 from rounding the root. Indeed the derivative of the log of each positive FK numerator or partition sum in a compact positive range is bounded in absolute value by $C$ times the edge count, by differentiating the product weights. For $X_n,B_{i,n}$ expand over bonds with a nonnegative insertion. The largest log error is at most $CL^3/H=O(2^{-15n})$. Its squared sum over $O(Q^2)$ edges tends to zero. This is a mathematical reduction. The sizes do not provide a practical enumeration algorithm at large $n$.

## 2. Recovery of the infinite-volume powers

For each fixed $J$ choose any nearest grid vertex $v_n(J)$, taking either in a tie. For any fixed nonzero $b\in\mathbb Z^3$ define
$$
 D_{b,n}(v)=\min_{i:b_i\ne0}\frac{X_n(v)}{|b_i| B_{i,n}(v)} .
$$
The lower and upper logarithmic powers of the three sequences
$$
 \frac{\log X_n(v_n)}{n\log 2},\qquad
 \frac{\log D_{b,n}(v_n)}{n\log 2},\qquad
 -\frac{\log Y_n(v_n)}{n\log 2}                       \tag{1}
$$
meaning their respective liminf and limsup, are exactly the thermal powers of susceptibility, directional exponential length (both below $\beta_c$ in inverse temperature) and spontaneous magnetization (above $\beta_c$). This conclusion applies without existence of a power limit.

**Proof.** Coordinatewise monotonicity of ordering and homogeneity of $\beta_c$ give $\beta_c(v_n)=\beta_c(J)+O(1/Q)$. By [Thermal (4)](thermal.md) the temperature center misses $\beta_c(v_n)$ by $O(t/n)$, uniformly on the square. Thus the evaluated vectors of edge couplings equal
$$
 (\beta_c(J)\pm t)J+O(t/n)
$$
componentwise. Each lies between the corresponding vectors on the **original fixed ray** at distances $t/2$ and $2t$ for large $n$. The constants are uniform since all $J_i$ are bounded away from zero.

At $\beta_-$, [Thermal §3](thermal.md) controls the relative errors of both $\chi_R$ and $B_{i,R}$ by $O(e^{-cn^2})$ at the exact evaluated vector. By [Planes (2)](planes.md), $X_n/B_{i,n}$ is then within constant factors of the infinite-volume axial length there. Subadditivity and sign reflections give
$$
 \max_i |b_i|/\xi_i\le 1/\xi_b\le\sum_i |b_i|/\xi_i .
$$
It follows that $D_{b,n}$ is within constant factors of the corresponding infinite-volume length. Now apply monotonicity of the **infinite-volume lengths** and susceptibility to the bracketing vectors above. No monotonicity of a ratio of finite sums is needed.

At $\beta_+$, the finite event increases in all couplings. Bracket it first between the two finite probabilities on the original ray. Apply [Magnetization (1), (5)](magnetization.md) at those temperatures, using $\delta=t/4$ for the lower bound. The lower error is $O(N^3/(Lt))=O(t)$ and the squared upper error is $O(t^{11/10}\log^{13/10}(1/t))=o(t)$. The multiplicative loss on the square tends to one. Since $m(\beta_c+t/4)\ge c\sqrt t$, this gives
$$
 (1-o(1))m_J(\beta_c+t/4)
 \le Y_n(v_n)\le (1+o(1))m_J(\beta_c+2t).
$$
The bracketing functions on either side are monotone functions at constant multiples of the dyadic variable $t$. For such functions shifting the index by a bounded amount preserves both normalized envelopes, and bracketing between consecutive dyadic scales gives the same two envelopes as continuous $t$. This proves (1). In particular no exchange of a minimum and a limsup over the axes was made.

## 3. A sufficient comparison by a sum over adjacent shapes

Let $\mathcal F_n=\{X_n,B_{1,n},B_{2,n},B_{3,n},Y_n\}$, and form the nonnegative **rational** quantity
$$
 {\cal E}_n(D)=\sum_{v\sim w}\ \sum_{F\in\mathcal F_n}
       \frac{(F(v)-F(w))^2}{F(v)F(w)},                          \tag{2}
$$
where each horizontal or vertical grid edge is used once. There is no division by the number of edges. For all grid vertices $v,w$ and every one of the five functions,
$$
 |\log F(v)-\log F(w)|\le C_d\sqrt{n\,{\cal E}_n(D)} .          \tag{3}
$$

**Transfer.** If ${\cal E}_n(D)=o(n)$, then all fixed shapes in $D$ have identical lower powers and identical upper powers for each of the three observables in (1). This holds simultaneously for every fixed lattice direction. If the limits exist at one reference shape, their existence and values transfer to every other shape in $D$. For a single pair it suffices that the five differences of logs between the corresponding vertices be $o(n)$. Equality of powers between two fixed shapes by itself need not bound (2).

**Proof of (3).** The square of each log difference on an edge is at most the corresponding summand by $4\sinh^2(x/2)\ge x^2$. Reflect the function $f=\log F$ evenly across the four sides of the grid square to a periodic array of side $P=2Q(2^d-2^{-d})$. Reflection increases the sum of squared edge differences by at most a factor four. For the Fourier convention $f(v)=\sum_k\widehat f(k)e^{2\pi i k\cdot v/P}$ this periodic sum equals $P^2\sum_k\lambda_k|\widehat f(k)|^2$, where $\lambda_k=4\sum_{j=1}^2\sin^2(\pi k_j/P)$. Subtract the mean and apply Cauchy–Schwarz. Using representatives in $[-P/2,P/2)$,
$$
 \max_v |f(v)-\overline f|^2
 \le 4{\cal E}_n(D) P^{-2}\sum_{k\ne0}\lambda_k^{-1}
 \le C{\cal E}_n(D)(1+\log P).
$$
The last sum uses $\lambda_k\ge c|k|^2/P^2$ and at most $Cj$ lattice points in a shell of radius $j$. Since $\log P=O_d(n)$ this gives (3). The log of a ratio uses two differences, and taking a minimum is Lipschitz in the sup norm of the logs. Equation (1) proves the transfer.

**Obstructions of different sizes.** A gap $\eta>0$ in either envelope for even one pair implies ${\cal E}_n(D)\ge c_d\eta^2 n$ infinitely often, with constants adjusted for the log base. If different limiting exponents occur on two positive-area sets separated by a fixed gap, necessarily ${\cal E}_n(D)\ge c n^2$ for all sufficiently large $n$. Indeed the uniform-grid variance of the relevant log in (1) before division by $n\log2$ is at least $c n^2$ by convergence on subsets of positive area. Nearest-vertex cells have area at most $Q^{-2}$, so a positive fraction of vertices is needed in each range. On the other hand this variance is at most $C{\cal E}_n(D)$ by the same reflection and the first nonzero eigenvalue bound, using the periodic mean as a trial centering constant. For $D_{b,n}$ use the Lipschitz estimate on each edge. Thus even ${\cal E}_n=o(n^2)$ would impose a restriction on any failure of universality, though it does not suffice here for every prescribed pair.

## 4. Where a new inequality is needed

The finite test isolates a cancellation. To see it before rounding, for any one of the five expectations $F=\phi(A)$ define
$$
 L_i(F)=\frac{2}{p_i}\left(\frac{\phi(A n_i)}{\phi(A)}-\phi(n_i)\right)
       =\partial_{K_i}\log F ,
$$
where $n_i$ counts open edges on axis $i$ inside that test box. Use $A$ equal to cluster size, plane count, or the arm indicator as appropriate. At the root define $U_i=\partial_{K_i}\Phi_R$ including the derivative of $\tanh K_i$ itself. Since $J\cdot U>0$, differentiating the root along a shape change $h=(h_1,h_2,0)$ gives
$$
 \partial_h\log F\big((\alpha_R\pm t)J\big)
   =(\alpha_R\pm t)\,h\cdot L(F)
   -\alpha_R\,\frac{h\cdot U}{J\cdot U}\ J\cdot L(F).           \tag{4}
$$
This subtracts the shift of the transition estimator. Bounds on each positive component of $L$ compared with the other components, as in [#5389](https://github.com/OpenRSI-Foundation/physics-commons/issues/5389), do not control the signed difference. A bound $o(\sqrt n)$ on the supremum of (4) over unit $h$, all five tests and the square would suffice for (2) to be $o(n)$ by integration along grid edges and the rounding estimate. The weaker condition $\sum_{v\sim w,F}(\log F(v)-\log F(w))^2=o(n)$ suffices directly for transfer by the same Fourier argument. It need not bound (2) by $o(n)$. For instance, a single interior grid vertex with value $2^{\lfloor n^{1/4}\rfloor}$ and all other values one would separate these two tests for abstract positive arrays.

This weaker test also has a rational form. On each edge set $r=\max(F(v)/F(w),F(w)/F(v))$. Use $(r-1)^2/r$ when $1\le r\le2$ and $k^2$ otherwise, where $2^k\le r<2^{k+1}$ is decided by integer comparisons. In the first range $(r-1)/2\le\log r\le r-1$. In the second $k\log2\le\log r<2k\log2$. Thus the modified sum is within constant factors of the log energy. [Currents §6](current.md) gives a diagnostic for the limitations of relative directional bounds.

The estimate (2) being $o(n)$ has **not** been established for the three-dimensional Ising model. No finite number of successful scale tests would imply it. The argument gives a finite comparison target and quantifies failure. It neither establishes full universality nor supplies exponent existence at a reference shape.
