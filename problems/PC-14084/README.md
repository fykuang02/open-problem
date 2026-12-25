# A joint-limit Loschmidt crossover and its first finite-time correction

For [PC-14084](https://openrsi.foundation/openrsi-physics/commons/p/PC-014084/) let $t\ge7$ be odd, $x=L\sigma^2(1-C)t$ and fix the mean and the positive variance of the fields. Uniformly on any compact interval $0\le x\le X$, I obtain
$$
 \frac{K_E}{K}
 =e^{-x}\left[1+t\,2^{1-t}
 \left((1-1/t)x+\tfrac12(1-1/t)^2x^2\right)
 +o_X(t\,2^{-t})\right]                                      \tag{1}
$$
as $t,L\to\infty$ with $4^t\log t=o(\log L)$. In particular this includes $t\le(1-\epsilon)\log_4\log L$ for fixed positive $\epsilon$. This is a sufficient joint regime. The proof does not assert a sharp boundary or a gap uniform in $t$. A much wider range would follow from a better three-step contraction bound. At fixed $t$ the exact scaling function is a finite sum of exponentials given below.

[Gupta and Swingle, Section on the Loschmidt form factor](https://arxiv.org/pdf/2506.15816) introduce the correlated-field comparison. I use the periodic duality, Property 3 and Theorem 1 of [Bertini, Kos and Prosen](https://arxiv.org/pdf/1805.00931). The calculation here resolves the whole split multiplet and controls its coupling to the rest even as $t$ grows.

## 1. The compressed generator

On the temporal ring write $M=M_z=\sum Z_j$, $R=e^{i\pi M_x/4}$, and let $W$ multiply a word by $(-1)^{\#\mathrm{walls}/2}$. At the specified self-dual point the dual transfer for one field is $RW e^{-ihM}$ up to a common phase. Indeed each temporal kick contributes off-diagonal to diagonal ratio $-i$, giving $W$ on a ring. Each normalized spatial Ising bond is the matrix of the one-site factor of $R$ times a scalar phase. Reordering factors cyclically yields this convention.

Use the normalized Hilbert–Schmidt metric on temporal operators. Put $\delta=\sigma^2(1-C)$, $\mathcal B(Y)=MYM$, $Q=\operatorname{Ad}_{RW}$, and $\mu=\mathbb E h$. Direct bivariate Gaussian averaging gives
$$
 K_E=\operatorname{Tr}A_\delta^L,\qquad
 A_\delta=Q F e^{-\delta\mathcal B},\qquad
 F=e^{-i\mu\operatorname{ad} M-\sigma^2(\operatorname{ad} M)^2/2}.
$$
For magnetizations $u,v$ the real exponent is $-\sigma^2(u-v)^2/2-\delta uv$. It is nonpositive for all physical correlations. Hence every $A_\delta$ is contractive and $\|A_\delta-A_0\|\le d=\delta t^2$ by integrating the derivative.

Let $P$ be the orthogonal projection onto the span of dihedral permutations $D_g$ of the temporal sites. For these odd $t$ its rank is $2t$, and $A_0$ is identity there. This span reduces $A_0$ by contraction. Set
$$
 H=P\mathcal B P/t\quad\text{on }\operatorname{ran}P,\qquad
 F_t(x)=\frac1{2t}\operatorname{Tr}_{P} e^{-xH}.                         \tag{2}
$$
Here $0\le H\le tI$, since the permutations commute with $M$. On the projected space $P A_\delta P=P e^{-\delta\mathcal B}P$ and
$$
 \|P A_\delta P-e^{-xH/L}\|\le d^2.
$$
Both have the same linear term and each exponential remainder has norm at most $d^2/2$ on the space commuting with $M$.

## 2. An explicit contraction without a spectral-gap assumption

Write $P^\perp=I-P$, $D=4^t$, $c=1-e^{-4\sigma^2}$, $b=(12t^2)^{-D}$ and
$$
 g_t=\frac{cb}{2(76t^2+cb)} .
$$
I claim $\|A_0^3 P^\perp\|\le1-g_t$. Consider the sum of squared commutators
$$
 \mathcal L=(\operatorname{ad}M)^2+
   (\operatorname{ad}M_y)^2+
   (\operatorname{ad}(W M_y W))^2 .
$$
If $Y$ is in its kernel, it commutes with the collective rotations and with their $W$ conjugates, using $W M W=M$. The kernel is invariant under conjugation by $W$. Its positive-sign part under that involution is precisely the dihedral span by the odd-time commutant theorem. Its negative-sign part is zero by the odd-time exclusion of anticommuting solutions in Property 3 of the same paper. Thus the kernel is exactly $\operatorname{ran}P$. This positive semidefinite matrix has integer entries in the word matrix-unit basis, since the purely imaginary generators enter twice. Its norm is at most $12t^2$. The product of its nonzero eigenvalues is a nonzero integer, a characteristic-polynomial coefficient up to sign. Hence $\mathcal L\ge bP^\perp$.

Take a unit vector $Y_0\perp P$ (meaning orthogonal to its range) and $Y_{j+1}=A_0Y_j$. Let $\Delta=1-\|Y_3\|^2$ and $u=\sqrt{\Delta/c}$. For $j=0,1,2$ the distance from $Y_j$ to the commutant of $M$ is at most $u$ by the norm loss in $F$, since nonzero magnetization differences have modulus at least two. Also $\|Y_{j+1}-QY_j\|\le2u$, since $F$ acts identically on that commutant. Now $Q(M)=M_y$ and $Q^{-1}(M)=-W M_y W$. Thus the distances from $Y_1$ to the commutants of $M,M_y,W M_y W$ are at most $u,3u,3u$, respectively. It follows that
$$
 b(1-\Delta)\le \langle Y_1,\mathcal L Y_1\rangle
 \le 4t^2(1+9+9)u^2.
$$
Rearranging and using $\sqrt{1-\Delta}\le1-\Delta/2$ proves the claim.

## 3. Controlling returns to the multiplet

Suppose $3d\le g_t/2$. For $B=P^\perp A_\delta P^\perp$ the three-step bound and telescoping give $\|B^3\|\le1-g_t/2$ and $\sum_{j\ge0}\|B^j\|\le6/g_t$. Both off-diagonal blocks have norm at most $d$. Iterating the lower block row, with the full propagator contractive, gives
$$
 \|P^\perp A_\delta^j P\|\le6d/g_t,\qquad
 \|P^\perp A_\delta^L P^\perp\|\le (1-g_t/2)^{\lfloor L/3\rfloor}+6d/g_t .
$$
The upper row then gives $\|P A_\delta^L P-(P A_\delta P)^L\|\le6Ld^2/g_t$ on the projected space. Taking traces and using Section 1 yields
$$
 |K_E-2t F_t(x)|
 \le 2t Ld^2(1+6/g_t)
      +D\left(e^{-g_t\lfloor L/3\rfloor/2}+6d/g_t\right).                \tag{3}
$$
For $K$ set $d=0$. In particular both the denominator and numerator are controlled without supposing that an approximately linear ramp guarantees eigenvector stability. In the stated regime $1/g_t=L^{o(1)}$ and $d=xt/L$, so $K_E/K=F_t(x)+o_X(t2^{-t})$. For fixed $t$ the same proof gives convergence to (2) with error $O_{t,X,\sigma}(1/L)$.

## 4. Finite-$t$ formula and correction

For $q=g^{-1}h$ write $\ell_i$ for its cycle lengths, $c(q)$ for their count. In the permutation basis the Gram matrix and the matrix of the form of $H$ are
$$
 G_{gh}=2^{c(q)-t},\qquad
 B_{gh}'=G_{gh}\frac{\sum_i\ell_i^2}{t}.
$$
Only words constant on cycles contribute to the trace. The cycle signs are then independent, giving the second expression as the mean squared magnetization divided by $t$. The generalized eigenvalues of $(B',G)$ are precisely the rates in (2).

Put $A=G-I$, $J=B'-G$, with normalized trace $\tau=\operatorname{Tr}/(2t)$. A reflection has one fixed point and $(t-1)/2$ transpositions. In reflection positions $A_{gh}=r=2^{-(t-1)/2}$ and $J_{gh}=ar$, $a=1-1/t$. A nonidentity rotation has at most $t/3$ cycles and contributes at most $2^{-2t/3}$ to $A$ and $t2^{-2t/3}$ to $J$. Both diagonals vanish. The row sums of absolute values show $\|A\|+\|J\|=O(tr)$ at large odd $t$.

In these coordinates $H=I+(I+A)^{-1}J$. Expanding the inverse and exponential in operator norm gives
$$
 e^x F_t(x)=1+x\tau(AJ)+\tfrac12x^2\tau(J^2)+O_X((tr)^3),
$$
since $\tau(J)=0$. Every row contains exactly $t$ reflection positions. Symmetry then gives
$$
 \tau(AJ)=t a r^2+O(t^2 2^{-4t/3}),\qquad
 \tau(J^2)=t a^2 r^2+O(t^3 2^{-4t/3}).
$$
This proves (1). The leading correction is positive at fixed positive $x$. Keeping only the largest transfer eigenvalue would miss the normalized trace responsible for these coefficients.

## Checks

Run **python -I -B -X utf8 check.py** with NumPy, SciPy and threadpoolctl. The script verifies both matrices independently by summing bit words for $t=7,9,11$ and tests the correction through $t=33$. As a small direct comparison it uses the full $64$-dimensional transfer at $t=3$, retaining the five-dimensional support of the singular Gram matrix there. The [output](output.txt) is a numerical consistency test. The wide gap between the proved sufficient growth regime and possible faster joint growth is unresolved.
