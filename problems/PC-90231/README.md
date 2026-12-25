# Which singular values carry the switching cost?

**PC-90231 · partial result extending the spectral limit.** Fix the circular arc, hopping, and energy exclusions of the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090231/). Set $T=H_N-EI$ and order its singular values increasingly as $s_1,\ldots,s_N$. Let $m$ be the number of physical crossings and let $C(E),A_j$ be exactly the real costs and integrals of the card.

For $m>0$ there are exactly $m$ singular values smaller than every inverse power in the following sense:
$$
 s_m=O_K(N^{-K})\quad\text{for every fixed }K,\qquad
 c N^{-1/2}\le s_{m+1}\le C_1 N^{-1/2}.                  \tag{1}
$$
For $m=0$ the least singular value stays bounded below. All constants can depend on the fixed admissible energy. Furthermore
$$
 \frac1N\sum_{j>m}\log s_j \longrightarrow \log\alpha+\sum_{i=0}^m A_i,\qquad
 -\frac1N\log\prod_{j=1}^m s_j\longrightarrow 2C(E).       \tag{2}
$$
Only the last assertion needs an additional planar null set. It uses **the pointwise determinant asymptotic** of [Bo Chen #2475](https://github.com/OpenRSI-Foundation/physics-commons/issues/2475), [equation (2) and Sections 5–7](https://github.com/bochencs/pc90231-circular-potential-open-chain-spectrum/blob/0a3498ac66a05ddad150607a606f2cc070f93241/PROOF.md). Weak convergence of eigenvalues alone would not suffice. The singular-value separation and the first limit in (2) below do not use the switching formula.

Thus for one crossing $N^{-1}\log\|T^{-1}\|\to2C(E)$ in the Euclidean operator norm. For two crossings the conclusion is for the product, equivalently the norm of the second exterior power of the inverse. It gives the interval $[C(E),2C(E)]$ for subsequential first inverse-norm exponents without splitting the two rates.

## 1. Gaussian trial packets

Write $\epsilon=N^{-1/2}$. For a crossing $x_*$ take the sign of $p$ in $E=V(x_*)+2\alpha\cos p$ for which
$$
 \Re\beta>0,\qquad \beta=\frac{V'(x_*)}{2i\alpha\sin p}.
$$
This is possible since $\sin p\ne0$ and $\Re V(x_*)\ne0$. In the variable $y=\epsilon(j-Nx_*)$ take vectors $\epsilon^{1/2}e^{ipj}u(y)$. Removing the carrier and normalization, the action is
$$
 \alpha\big[e^{ip}(u(y+\epsilon)-u(y))+e^{-ip}(u(y-\epsilon)-u(y))\big]
 +(V(x_*+\epsilon y)-V(x_*))u(y).
$$
Its first coefficient is $L=2i\alpha\sin p\,\partial_y+V'(x_*)y$. Put $G=\exp(-\beta y^2/2)$. Then $L(GP)=2i\alpha\sin p\,G P'$.

Start with $u_0=G$. For each $r\ge1$, the coefficient of order $r+1$ from the earlier terms of $\sum_{j=0}^r\epsilon^j u_j$ is a polynomial times $G$. Choose $u_r$ by the displayed antiderivative to cancel it. Through order $r$ in the vector this gives residual $O(\epsilon^{r+2})$ in the normalized discrete norm. Indeed at each fixed truncation Taylor remainders are bounded by the stated power times a polynomial in $1+|y|$ times $e^{-c y^2}$, using bounded derivatives of the potential on the real axis and bounded shifts of the Gaussian. The weighted square sums with step $\epsilon$ are uniformly bounded, and the vector norms converge to the positive norm of $G$. A fixed smooth spatial cutoff inside disjoint crossing neighborhoods changes these estimates only exponentially little. The $m$ packets and their images have disjoint supports across neighborhoods for large $N$. The min-max principle gives the first estimate of (1). Adjoin a packet with profile $yG$ at one of the crossings. Its residual is $O(\epsilon)$ and its limiting Gram matrix with $G$ is nonsingular. This gives the upper bound on $s_{m+1}$.

## 2. The sharp lower edge

Impose $m$ linear conditions $u_{k_*}=0$, with $k_*$ the nearest integer to $Nx_*$ at each crossing. Suppose along a subsequence that $\|u\|=1$ on this subspace and $\|Tu\|=o(\epsilon)$. We derive a contradiction.

Outside fixed small crossing neighborhoods the distance from $E$ to $V(x)+[-2\alpha,2\alpha]$ is uniformly positive. Localize by finitely many fixed smooth functions of $j/N$ covering this compact set. In each sufficiently short patch freeze $V$ at one point. The real symmetric open hopping matrix has spectrum in the indicated real interval, so subtracting the local variation leaves a uniform positive lower norm on that patch. The cutoff commutator is $O(1/N)$. Thus the mass away from the crossings tends to zero. This also proves the constant lower bound when $m=0$, by the same argument with residual $o(1)$.

Near one crossing multiply by a smooth cutoff equal to one on a smaller neighborhood and supported where $\Im(V(x)-E)$ changes sign only at $x_*$ and its absolute value is at least $c|x-x_*|$. The localized vector $v$ still has residual $o(\epsilon)$. Take the imaginary part of the quadratic form on each side of $k_*$ separately. There is no boundary flux since $v_{k_*}=0$. The hopping restricted to either side is self-adjoint, so
$$
 \sum_j |j-k_*|\,|v_j|^2/N=o(\epsilon)
$$
using $|j-Nx_*|\ge |j-k_*|/2$ for $j\ne k_*$. In particular the mass outside $|j-k_*|\le\sqrt N$ tends to zero.

Within $|j-k_*|\le 3\sqrt N$ the two-component transfer matrices
$$
 \begin{pmatrix}(E-V(j/N))/\alpha&-1\\1&0\end{pmatrix}
$$
are $O(\epsilon)$ perturbations of a fixed diagonalizable matrix with distinct unit-modulus eigenvalues. In its eigenbasis each factor and inverse has norm at most $1+C\epsilon$, so products over this strip in either direction are bounded. The total inhomogeneous contribution from the residual is bounded by $C N^{1/4}\|Tv\|=o(N^{-1/4})$ by Cauchy–Schwarz. In the strip from $1.5\sqrt N$ to $2.5\sqrt N$ to the right of $k_*$ some consecutive pair has norm $o(N^{-1/4})$, by the preceding mass estimate. Propagate from that pair. All entries in the central strip are $o(N^{-1/4})$, giving vanishing total mass there too. Applying this at every crossing contradicts normalization. The codimension-$m$ min-max lower bound follows.

## 3. The logarithm after trimming

The empirical singular-value law tends to the distribution of
$|V(x)+2\alpha\cos p-E|$ for independent uniform $x\in[0,1]$, $p\in[0,\pi]$. To see this cut the chain into intervals of length $\lceil\sqrt N\rceil$ and one possible remainder. The cut has rank $O(\sqrt N)$, and freezing the potential on each piece has norm cost $O(N^{-1/2})$. The frozen open blocks are normal with cosine grids, giving the claim by Riemann sums and singular-value interlacing.

More quantitatively, for small $t$ the number of singular values at most $t$ is bounded by $C(Nt+\sqrt N)$. Indeed for a frozen block to contribute at threshold $t+C N^{-1/2}$ its imaginary part must be within that distance of $\Im E$. All solutions of the imaginary-part equation are simple under the height exclusions, so such blocks cover at most $C(Nt+\sqrt N)$ sites. Add the rank of the cuts. After removing the first $m$ values, the count is zero below $cN^{-1/2}$, by Section 2. Integrating the normalized count against $dt/t$ up to a fixed small $\delta$ shows that truncating the logarithm at $\log\delta$ costs at most $C\delta+O(N^{-1/2}\log N)$. The limiting integral has the same truncation control. All upper tails are bounded.

Finally for $w=E-V(x)$ factor $w-\alpha(z+z^{-1})$ on the unit circle. The two reciprocal roots yield mean logarithm $\log\alpha+\log|\rho|$ with $|\rho|\ge1$, by the circle mean of $\log|z-\rho|$. The identity $|w-2\alpha|+|w+2\alpha|=2\alpha(|\rho|+|\rho|^{-1})$ gives exactly the card's integrand. This proves the first limit in (2). Subtract Chen's pointwise log determinant to obtain the second.

For context see [Shapiro](https://arxiv.org/abs/2611.09301). Run `python -I -B check.py` with NumPy, SciPy, mpmath and threadpoolctl. It compares two determinant precisions and illustrates convergence for one and two crossings. In particular the latter retains noticeable finite-size drift. The small product is inferred from the determinant and the well-conditioned group above it.
