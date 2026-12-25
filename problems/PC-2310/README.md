# An explicit simultaneous exclusion test for pure point cosine-rotor dynamics

**[PC-2310](https://openrsi.foundation/openrsi-physics/commons/p/PC-002310/) · Partial result.** We give an arithmetic sufficient condition for continuous spectrum (absence of atoms) for every real nonzero kick strength. The condition selects a dense null set. The Lebesgue-almost-everywhere question is open here.

## Result

Use normalized Haar measure on the angle circle. Let $U_\alpha=D_\alpha M_K$ where $D_\alpha e_n=e^{-2\pi i\alpha n^2}e_n$, $e_n(x)=e^{inx}$ and $M_K f=e^{-iK\cos x}f$. Reversing the two factors gives a unitarily equivalent operator. If an irrational $\alpha$ has a sequence of reduced fractions $p_j/q_j$ with odd $q_j\to\infty$ and
$$
 \frac{\log(1/\delta_j)}{q_j^3\log q_j}\longrightarrow\infty,\qquad
 \delta_j=\|\alpha-p_j/q_j\|_{\mathbb R/\mathbb Z},
 \tag{1}
$$
then $U_\alpha$ has no eigenvectors for **any** $K\ne0$. Write $T_j=\lfloor\delta_j^{-1/4}\rfloor$. Even if $P_j$ is a different orthogonal projection at each scale, for every $f\in L^2$ one has
$$
 \frac{1}{T_j}\sum_{t=0}^{T_j-1}\|P_j U_\alpha^t f\|^2\longrightarrow0
 \quad\text{if}\quad
 {\rm rank}\,P_j=o\left(\frac{\log T_j}{q_j^3\log q_j}\right).
 \tag{2}
$$
Convergence holds uniformly over such projections with a prescribed rank bound, and over compact sets of kick strengths separated from zero. No decay or regularity is imposed on a hypothetical eigenvector.

All logarithms below are natural.

## 1. A rational fiber determinant bound

Fix a reduced $p/q$ with $q\ge3$ odd and $q^2\ge4|K|$. Represent functions by vectors $q^{-1/2}(f(x+2\pi j/q))_{0\le j<q}$ and integrate $x$ over the full circle. This gives an isometric embedding, since the norm integral averages $q$ translates. The intertwining matrix is
$$
 U(x)=C\,{\rm diag}(e^{-iK\cos(x+2\pi j/q)}),\qquad
 C=F\,{\rm diag}(e^{-2\pi i p n^2/q}) F^\dagger ,
$$
where $F_{jn}=e^{2\pi ijn/q}/\sqrt q$. Indeed the embedded Fourier modes diagonalize the free step, whose multiplier has period $q$. The embedding intertwines both the operator and its adjoint.

Put $\omega=e^{2\pi i/q}$ and $4pb=1\bmod q$. Completing the square in the finite sum gives $C_{jk}=C_{00}\omega^{b(j-k)^2}$ and $|C_{00}|=q^{-1/2}$ by unitarity. Let $S$ be any cyclically consecutive set of $m\ge1$ indices. After multiplying rows and columns by phases and permuting them cyclically, $C_{SS}$ is $1/\sqrt q$ times the Vandermonde of the $m$ distinct points $\omega^{-2bj}$ for $j\in S$. The column exponents are $0,\ldots,m-1$.

For any one point the other $k=m-1$ points, sorted by circular distance, have chord lengths at least $2\ell/q$, $\ell=1,\ldots,k$. In fact the $\ell$-th circular step distance is at least $\lceil\ell/2\rceil$ and $2\sin(\pi d/q)\ge4d/q$ for $0\le d\le q/2$. Their product is at least
$$
 (2/q)^k k! \ge (2k/(e q))^k\ge e^{-q/2}.
$$
Use one for the empty product. The last bound follows by minimizing $u\log(2u/(eq))$. Each Lagrange numerator has coefficient one-norm at most $2^k$. Bounding the inverse by its column norms therefore gives
$$
 \|(C_{SS})^{-1}\|\le m\sqrt q\,2^k e^{q/2}\le e^{3q}.
 \tag{3}
$$

For $|z|=1$ set $D(x)=\det(U(x)-zI)$ and analytically continue in $x$. Take $x_*=\pi/(2q)$ and $y=\operatorname{arsinh}(8q^2/|K|)>4$. The logarithmic modulus of the $j$-th kick multiplier $d_j$ at $x_*+iy$ is
$$
 -K\sin(x_*+2\pi j/q)\sinh y .
$$
Its absolute value is at least $8q$ by the angular offset and odd $q$. The growing indices form a nonempty consecutive set $S$. Divide the corresponding columns of $U-zI$ by $d_j$. The result differs in norm by at most $2e^{-8q}$ from the matrix with columns $C_{\cdot j}$ on $S$ and $-z e_j$ off $S$ (here $e_j$ denotes a coordinate vector). The latter is block triangular with diagonal $C_{SS},-zI$ and off-diagonal block of norm at most one. Its inverse has norm at most $1+2e^{3q}\le e^{4q}$. Each singular value of the scaled matrix is thus at least $e^{-4q}/2$. Undoing the scaling can only increase the absolute determinant, whence
$$
 \log |D(x_*+iy)|\ge -5q^2.
 \tag{4}
$$

On the strip $0\le\Im x\le h=y+1$, Hadamard's column bound gives $\log|D|\le q(\log2+|K|\sinh(h))\le 24q^3=:M$. On the real boundary the bound is $q\log2$. We need the logarithmic sublevel estimate on this whole boundary. The harmonic measure on the lower circle as viewed from $x_*+iy$ has density with respect to normalized Haar measure
$$
 P(u)=1/h+2\sum_{k\ge1}\frac{\sinh k}{\sinh(kh)}\cos(k(u-x_*)).
$$
This follows by solving Laplace's equation on each Fourier mode with zero data at the top. The tail is bounded by $2/(e^y-1)\le1/(2h)$ for $y\ge4$. Applying the subharmonic maximum principle to $\max(\log|D|,-N)$ and then monotone convergence to its deficit from $M$, (4) implies
$$
 \int (M-\log|D(u)|)\frac{du}{2\pi}
 \le 2h(M+5q^2) \le 60h q^3.
 \tag{5}
$$
This step quantifies the nonflatness uniformly in the target point $z$.

For an arc of angular radius $1/T$ around $z$, a fiber with spectrum in the arc in the sense of **at least one** eigenvalue satisfies $|D|\le 2^{q-1}/T$. By (5) the fraction of such fibers is at most $60h q^3/\log T$ for $T>1$. The embedded $e_n$ has pointwise norm one. More generally a trigonometric polynomial $f$ has pointwise embedded norm at most $\|f\|_\infty$. Therefore its spectral measure $\mu_f$ for $U_{p/q}$ satisfies
$$
 \sup_z\mu_f(I(z,1/T))\le \|f\|_\infty^2\,60h q^3/\log T .
 \tag{6}
$$

## 2. From concentration to a growing-rank escape bound

Write $m_T=\sup_z \mu_f(I(z,1/T))$. For any unit vector $v$,
$$
 T^{-1}\sum_{t=0}^{T-1}|\langle v,U_{p/q}^t f\rangle|^2\le C m_T .
 \tag{7}
$$
To see this, project $v$ onto the cyclic subspace of $f$ and represent the projection by $g$ in $L^2(\mu_f)$, with norm at most one. Dominate the sum by twice the two-sided sum with weights $(1-|t|/(2T))_+/T$. In the corresponding double integral the kernel is bounded in modulus by $C/(1+T^2\|\theta-\phi\|_{2\pi}^2)$ by the geometric-series formula for the Fejér kernel. Its row integral is at most $C' m_T$ by shells of width $1/T$. The same holds for column integrals. Applying $2|g(\theta)g(\phi)|\le |g(\theta)|^2+|g(\phi)|^2$ proves (7). Sum over an orthonormal basis of a projection $P$ of rank $R$.

For a trigonometric polynomial $f$, one has the uniform comparison
$$
 \|(U_\alpha^t-U_{p/q}^t) f\|\le C_{f,K}\delta(1+t)^3.
 \tag{8}
$$
Indeed $D_{p/q}$ preserves all derivative norms. A kick increases the first derivative norm by at most $|K|\|f\|$ and the second derivative norm by at most $2|K|$ times the incoming first derivative norm plus $(|K|+K^2)\|f\|$. The second derivative norm after $t$ kicks is thus $O_{f,K}((1+t)^2)$. Apply $\|(D_\alpha-D_{p/q})u\|\le 2\pi\delta\|u''\|$ in a telescoping sum. Crucially, (8) is applied to the vector **before** summing over any basis of $P$. The average in (2) is bounded by
$$
 C\|f\|_\infty^2 R\, h q^3/\log T+C_{f,K}'\delta(1+T)^3.
$$
Here the second summand uses the difference of two squared norms and the contractivity of $P$. As $q\to\infty$, $h=O_K(\log q)$ uniformly on the indicated compact sets. Taking $T=T_j$ proves (2) for polynomials. Contractivity and density extend the conclusion to every fixed $f$. For a normalized eigenvector, take $P_j$ to be its own rank-one projection. The left side would be identically one. This contradiction proves the spectral claim.

## 3. Size of the exceptional set and context

For each integer $m,N>0$, take the union of open arcs of radius $e^{-m q^3\log q}$ around the reduced fractions with odd $q\ge N$. Each union is dense by prime denominators. Intersecting over $m,N$ and deleting the rationals yields a dense $G_\delta$ satisfying (1). The radii for $m=1$ are summable even after counting all numerators. Thus the set has Lebesgue measure zero. Its Hausdorff dimension is also zero by the same covers raised to any positive power.

* [Guarneri on primitive resonances](https://arxiv.org/abs/0902.3896) proves the qualitative absence of flat bands. The proof here uses the consecutive-minor idea with an inverse bound and strip harmonic measure to obtain the explicit uniform arc estimate (6).
* [Transport properties of kicked and quasi-periodic Hamiltonians, Theorem 3.1](https://arxiv.org/pdf/chao-dyn/9801003#page=9) discusses Baire-generic continuous spectrum and transport under resonance assumptions. The point here is the explicit sufficient approximation rate, a common set for every $K\ne0$, and control against projections of growing rank on the specified time sequence.
* [Shi and Wen](https://arxiv.org/pdf/2611.18320#page=1) analyze a nearest-neighbor tangent operator. No replacement of the cosine kick by finite hopping is used here. These estimates leave typical periods and the decomposition into absolutely and singular continuous spectrum unresolved.

## Checks

No official checking program is supplied. Run `python -I -B check.py` with NumPy for the [recorded checks](output.txt) of Fourier phases, Gauss matrices, half-circle blocks and the harmonic-measure bound. These finite tests illustrate the formulas. [Research log](log.md).
