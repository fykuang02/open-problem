# Simple leading mode on the entire Fermi curve

Set $t=1$, $\epsilon(k)=-2(\cos k_x+\cos k_y)$,
$\mu_*=\mu_f(0)$ at spin-summed free filling $7/8$, and $s=-\mu_*/2$.
Use the [certified bracket](DENSITY.md) for $s$ and the [one-spin
Lindhard function](ARCS.md) $\chi=\chi_{\mu_*,0}$.
On the level curve $F=\{\epsilon=\mu_*\}$ use
$d\sigma=d\ell/((2\pi)^2|\nabla\epsilon|)$. Define

$$
 Kf(k)=\int_F\chi(k+k') f(k')\,d\sigma(k').
$$

**Theorem.** On the entire complex Hilbert space $L^2(F,d\sigma)$ the
bottom eigenvalue $-\kappa$ of $K$ is simple, of $B_{1g}$ symmetry
(even in both coordinates and odd under exchange). Its coefficient
and the rest of the spectrum obey

$$
 0.007577<\kappa<0.009059,\qquad
 \operatorname{spec}(K)\setminus\{-\kappa\}\subset(-0.003894,\infty).
 \tag{1}
$$

The squared overlap of a normalized lowest mode with the normalized
harmonic $\cos k_y-\cos k_x$ exceeds $0.91$. In particular
$110<1/\kappa<132$. The same leading mode and bounds hold upon adding
any nonnegative constant kernel or compressing to the orthogonal
complement of the constant function. The first-order on-site repulsion
acts only on the constant.

In the convention of [Raghu, Kivelson and Scalapino, Eqs. (5)–(9)](https://arxiv.org/pdf/1002.0591),
the triplet kernel $-\chi(k-k')$ on odd functions equals $K$ by
changing $k'$ to $-k'$. In the singlet kernel the velocity factors
are exactly the change to normalized arc length, as explained in
[ARCS.md](ARCS.md). Thus (1) compares both parities. This specific
spectral certificate is for the second-order kernel. It is not an
error bound for an interacting ground state.

## 1. Eight images, five operators

An octant $O$ is parametrized by $0\le y\le Y=\arccos(s/2)$ and
$x=\arccos(s-\cos y)$, with
$d\sigma=dy/(8\pi^2\sin x)$. The images under the eight signed
permutations cover $F$ once up to shared endpoints. For $k,k'\in O$
let $t_h=\chi(k+g_h k')$ for $0\le h<8$. First exchange coordinates
of $k'$ if bit 2 of $h$ is set, then negate its first coordinate for
bit 0 and its second for bit 1. The operator commutes with this
group. Split by the two reflection eigenvalues. For equal reflection
signs split further by exchange. The resulting scalar kernels on
$O$ are signed sums of the eight $t_h$, as follows. Multiply the
restricted function by $\sqrt8$ to make restriction unitary. This
factor cancels in the action of the operator.

| space | indices with plus sign (others minus) | template subtracted |
|---|---|---|
| $A_{1g}$ | all | $r\otimes r$ |
| $B_{1g}$ | 0,1,2,3 | $-0.1465 f\otimes f$ |
| $B_{2g}$ | 0,3,4,7 | $0.78 b\otimes b$ |
| $A_{2g}$ | 0,3,5,6 | zero |

Here $f=\cos y-\cos x$, $r=1.37+0.05 f^2$, $b=\sin x\sin y$.
The templates are simple comparison functions. No assumption on
the exact eigenfunction is made.

For the odd-in-$x$, even-in-$y$ space use two components
$2(g(x,y),g(y,x))$ on $O$. The other odd space is unitarily
equivalent by exchange. The first column of the following array of
kernels acts on the first component and the second column on the second,

$$
 \begin{pmatrix}
 t_0+t_2-t_1-t_3 & t_4+t_6-t_5-t_7\\
 t_4+t_5-t_6-t_7 & t_0+t_1-t_2-t_3
 \end{pmatrix}.
$$

The lower row follows by exchanging both arguments of $\chi$ and
thus interchanging which reflected coordinate carries a minus sign.
Subtract $0.24\,v\otimes v$ on this direct sum, where
$v=(\sin x,\sin y)$.

## 2. Uniform enclosure of each transfer

See [check_spectrum.py](check_spectrum.py). Divide the octant into
$N=768$ panels of equal $y$ length. Throughout a panel pair and each
image we bound the full kernel, **not** a point sample.
Use the density representation and elliptic integral $\mathcal F$
of [ARCS.md, §2](ARCS.md) with $E=\mu_*$,
$q=k+g_h k'$ and sorted half-angle moduli
$p\ge b_0$ of $\cos(q_i/2)$. For $z=u^2$ put

$$
 a=\sqrt{p^2+(1-p^2)z},\qquad b'=\sqrt{b_0^2+(1-b_0^2)z},\qquad
 \Delta=a-b',\quad M=\max(4ab',(a+b')^2-s^2),\quad H=|\Delta^2-s^2|.
$$

Both points are on the same level curve. Averaging their cosine
sums and using the cosine addition identity gives
$s\le p+b_0$. For $u>0$ we have $a+b'>s$, since either a modulus
strictly increases or both were one. There is no band-exterior term.
In particular $0\le H\le M\le4$ and $M\ge 2su$.
The integrand is $\mathcal F(\sqrt M,\sqrt H)/\pi^2$.

Use endpoints $u_j=j^2/B^2$ with $B=256$.
The bounds for $a,b'$ are increasing in $u$ and their corresponding
initial moduli. Sorting the two lower endpoints and sorting the two
upper endpoints gives valid bounds for the sorted pair.
$M$ increases with both arguments. The difference $\Delta$ decreases
in $u$, since

$$
 \Delta(z)=\frac{(p^2-b_0^2)(1-z)}{a+b'} .
$$

Thus its upper bound is obtained by subtracting the two opposite
bounds at the left endpoint, its lower bound by the reverse
subtraction at the right endpoint and truncation below at zero.
These bounds give the interval for $H$ by subtraction, squaring the
nonnegative endpoints before taking the absolute difference.
Use monotonicity of $\mathcal F$ in each argument. For the lower
bound take the two larger arguments. For the regular upper bound
take the two smaller ones. Five arithmetic-geometric mean steps
with outward rounding suffice. At the end, for either pair of
iterated arguments $a_1,b_1$ the value of $\mathcal F/\pi^2$ lies
between the reciprocals of $2\pi\max(a_1,b_1)$ and
$2\pi\min(a_1,b_1)$ before rounding.

### When the lower bound on H vanishes

For each actual transfer choose $v$ with $\Delta(v^2)=s$ if possible
and $v=0$ otherwise. The displayed formula for $\Delta$ gives

$$
 H\ge s^2|u^2-v^2|.
 \tag{2}
$$

Indeed for $z\ge v^2$, $\Delta(z)/s\le(1-z)/(1-v^2)$, and for
$z<v^2$ the reverse bound holds. Squaring gives (2), using
$1-w^2\ge 1-w$ for $0\le w\le1$ and $w^2-1\ge w-1$ for $w\ge1$.
By the elementary elliptic estimate (5) in ARCS, the integrand is
bounded above by

$$
 \frac{\log(8/s)+1/2-\frac12\log|u^2-v^2|}{\pi^2\sqrt M}.
 \tag{3}
$$

On a bin $[l,h]$ with $l>0$, the mean of the last logarithmic term
including its factor $-1/2$ is bounded above by
$(1+\log(2/(l(h-l))))/2$, since $u+v\ge l$ and the integral of
$-\log|u-v|$ is largest at the midpoint. On $[0,h]$ the mean is
at most $1-\log h$, by scaling the elementary integral in ARCS §3.
The estimate for $v>h$ follows by monotonicity in $v$ there.
Divide these numerator bounds by the lower bound for $\pi^2\sqrt M$.

If on the first bin this lower bound for $\sqrt M$ is below $1/256$,
use $M\ge 2su$ in (3) instead. The mean is at most

$$
 \frac{2B}{\pi^2\sqrt{2s}}
 \left(\log(8/s)+1/2+2+\log(B^2)\right).
$$

Indeed every initial interval has the largest integral of
$-\frac12\log|u^2-v^2|$ at $v=0$. This comparison persists under a
nonnegative decreasing weight by the layer-cake identity. Integrate
$u^{-1/2}(-\log u)$ explicitly. This treats endpoints where a
half-angle modulus can vanish and arbitrary motion of the singularity
within a panel pair.

## 3. Arithmetic and norm test

The scale is $S=2^{27}$ for kernel and trigonometric bounds and
$W=10^{12}$ for panel masses. The free-density bracket is checked by
[check_density.py](check_density.py). The checker uses Machin's
identity with alternating series for $\pi$, alternating cosine
series for $Y$ and panel endpoints, and
$\log x=2\operatorname{atanh}((x-1)/(x+1))$ after reduction to
$1\le x\le2$. The omitted terms of the latter positive series are
bounded by a geometric series. In the geometry step use the extrema
of $\cos x=s-\cos y$ and $\cos y$ to bound the half-angle sines and
cosines by square roots. The addition formulas with independent
upper and lower endpoints bound the absolute half-angle cosines even
across a sign change. For the weight use the minimum and maximum
absolute cosine, allowing zero inside a panel, to bound $\sin x$.

All interval endpoints are integer bounds. The compiled loops use
signed 64-bit integers. A machine square root proposes an integer
whose defining inequalities are checked by integer squares. If they
fail, binary search supplies the integer root. The true arguments
are nonnegative and at most $(2S+6)^2$, including the five
arithmetic-geometric steps. Even the fallback trial squares are
below $16S^2$. The sine/cosine products and sums, interpolation at
$z$, and differences of squares have size below $16S^2$.
The logarithmic table has entries below $3S$ after division by
$\pi^2$, as checked. The first-bin cap and the per-bin checks bound
the accumulated positive sums by $5000SB^2<2^{63}$. For a nonzero
$H$ lower endpoint its scaled square root is at least one, and
outside the first-bin exception the denominator from $M$ is positive.
Integer reciprocals use numerators at most $3S^2$.
All final sums and comparisons use arbitrary-precision Python integers.

For each panel rectangle combine signed image bounds and subtract
the template interval. Multiply the largest squared residual endpoint
by the two upper panel masses, and sum over all rectangles and all
matrix entries of the block. This bounds the squared Hilbert-Schmidt
norm and therefore the squared operator norm on the **continuous**
function space. The strict upper bounds, in units $10^{-6}$, are

| residual | $A_{1g}$ | $B_{1g}$ | $B_{2g}$ | $A_{2g}$ | one odd block | full $B_{1g}$ before subtraction |
|---|---:|---:|---:|---:|---:|---:|
| bound | 3024 | 2212 | 2529 | 3040 | 3894 | 9059 |

The harmonic Rayleigh quotient in $B_{1g}$ is strictly below
$-7577\cdot10^{-6}$. For the upper bound on its numerator use
the upper kernel endpoint times lower weights and lower $f$ endpoints
where that endpoint is negative, and upper ones otherwise. Here $f$
is nonnegative on $O$. Since the bound on the numerator is negative,
an upper bound on the squared norm gives an upper quotient.

All subtracted kernels other than the $B_{1g}$ template are positive
semidefinite or zero. In $B_{1g}$ the negative rank-one template
vanishes on $f^\perp$. Thus at most one eigenvalue can be below
$-0.003894$ by min-max, and the harmonic test forces one.
The full $B_{1g}$ norm gives the other side of (1). Projecting
the eigenvalue equation to $f^\perp$ bounds that component of the
unit eigenfunction in norm by $2212/7577$. Its square is less than
$0.09$. Finally the leading eigenvector is already orthogonal to
constants, so the two modifications in the theorem preserve the
claim. This proves (1) with a separation exceeding $0.003683$.
