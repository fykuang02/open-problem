# A rational enclosure of the cubic lattice potential

The function needed for the spectral integrals of [Liu, §11.4](https://github.com/theodoretliu/ising-3d-upper-bound/blob/75124e66e3569183441daa9021b497d4439df027/proof-upper.md) is
$$
 \Gamma(y)=\int_{[-\pi,\pi]^3}\frac{\cos(k\cdot y)}{6-2\sum_i\cos k_i}\frac{d^3k}{(2\pi)^3}.
$$
This note gives the independent procedure used by [green.py](green.py). It replaces the Bessel integral by an exact recurrence with a rational telescoping error. The propagation to nonzero sites uses the harmonic identities in Liu. No measured constants are inputs.

## 1. The origin

Write $p_n$ for the $2n$-step return probability of the nearest-neighbour walk. Pairing $k$ and $k+(\pi,\pi,\pi)$ gives $\Gamma(0)=\sum_{n\ge0}p_n/6$ by monotone convergence. The integrand is integrable in dimension three. On the half-zone where $\sum\cos k_i\ge0$,
$$
 (\tfrac13\sum\cos k_i)^{2n}\le \exp[-4n|k|^2/(3\pi^2)].
$$
Thus $p_n=O(n^{-3/2})$. Grouping the positive and negative steps by axis and using Vandermonde gives
$$
 p_n=36^{-n}\binom{2n}n F_n,\qquad
 F_n=\sum_{j=0}^n\binom nj^2\binom{2j}j.
$$
For $n\ge2$, $n^2F_n=(10n^2-10n+3)F_{n-1}-9(n-1)^2F_{n-2}$, with $F_0=1,F_1=3$. Indeed for $f(n,j)=\binom nj^2\binom{2j}j$, multiply the summand recurrence moved to the left by $n^2$. It becomes the forward $j$-difference of $j^3(3j-4n)f(n,j)$. Both endpoint terms vanish. Consequently
$$
 p_n=A(n)p_{n-1}-B(n)p_{n-2},\quad
 A(n)=\frac{(2n-1)(10n^2-10n+3)}{18n^3},\quad B(n)=\frac{(2n-1)(2n-3)(n-1)}{36n^3}.
$$

Choose $u(n)=\sum_{k=0}^{M}u_kn^{1-k}$ and put
$$
 R_n=u(n)p_n-B(n+1)u(n+1)p_{n-1}.
$$
Then $R_n\to0$ and $R_n-R_{n+1}=(1+e_n)p_n$, where
$$
 e_n=u(n)-A(n+1)u(n+1)+B(n+2)u(n+2)-1.
$$
Set $x=1/n$ and $D=(1+x)^{M+2}(1+2x)^{M+2}$. In $36xDe_n$ the coefficient multiplying $u_k$ is $x^k$ times
$$
 36D-2(2+x)(10+10x+3x^2)(1+x)^{M-k}(1+2x)^{M+2}
 +(2+3x)(2+x)(1+x)(1+x)^{M+2}(1+2x)^{M-k}.
$$
The bracket starts with $16(2k+1)x$. Determine the $u_k$ successively so the coefficients of $x,\ldots,x^{M+1}$ vanish. For the remaining polynomial $\sum c_jx^j$ take
$$
 E=\sum_{j>M+1}\frac{|c_j|}{36N^{j-1}} .
$$
Since $D\ge1$, $|e_n|\le E$ for $n\ge N$. Our choices $N=1000,M=44$ give $E<2^{-310}$. The infinite tail from $N$ lies between $R_N/(1+E)$ and $R_N/(1-E)$. Direct binomial sums at $N-1,N$ check the recurrence endpoints.

The resulting floor of $10^{54}\Gamma(0)$ is 252731009858663003026002026613570129992564507408710446, and the ceiling is its successor.

## 2. Remaining values

Use cubic symmetry throughout. Let $D(y)=\Gamma(y)-\Gamma(0)$. The discrete Laplacian at zero gives $D(1,0,0)=-1/6$. At any nonnegative $y\ne0$, $\sum_i[D(y+e_i)+D(y-e_i)]=6D(y)$. The differences $D(y+e_i)-D(y-e_i)$ are proportional to $y_i$. Indeed integrate the vector field $\sin k_j\partial_i-\sin k_i\partial_j$ against the integrand with a smooth cutoff depending on $6-2\sum\cos k_i$ near zero. The vector field is divergence free and annihilates the denominator and cutoff. Then let the cutoff shrink by integrability.

Use the basis $1,D(1,1,0),D(1,1,1)$. For shell $n=|y|_1$ visit points by increasing number $z$ of zero coordinates. For a zero coordinate $i$ the required outside value $D(y+e_i)$ is either an initial unknown, or has already been computed from $y+e_i-e_j$ with $y_j\ge2$. Thus the common proportionality factor is
$$
 \frac{6D(y)-2\sum_{j:y_j>0}D(y-e_j)-2zD(y+e_i)}{n},
$$
omitting the last term when $z=0$. This determines the other neighbours on shell $n+1$. The integer scale on shell $n\ge1$ is $6((n-1)!)^3$, allowing up to three divisions by $n$ on the next shell. Exact divisibility and all duplicate extensions are checked.

Nonnegativity of the walk representation gives $0\le\Gamma(y)\le\Gamma(0)<1$. To fix the two unknowns, use two far-shell rows with independent coefficient pairs. One is axial. The other maximizes the absolute determinant against that row. Invert the two-by-two system treating each distant $D$ as belonging to $[-1,0]$. Substitute the interval solution as a linear combination of these same two distant values to retain cancellation. All required values through one-norm 38 are rounded outward to multiples of $2^{-190}$.
