# PC-14065 · Rigorous finite-frequency tests on the physical bond

[Infrared equivalence (13)](../../push/infrared.md) · [Variational program](cutcert.py) · [Exact fractions](output.txt) · [Conversion and spectral bounds](measure.py) · [Outward bounds](enclosures.txt) · [Independent local checks](verify.py)

**Finite-frequency result.** At $s=1/4$ the rescaled transfer $C(s)$ below is strictly larger than at $s=1/2$, including all truncation uncertainty. The intervals widen towards the origin. At $5/32$ the interval contains the stationary KPZ reference number $0.222642$ and lies below the time-only model's reference number $0.236378$. At $1/8$ it contains both. These are comparisons against horizontal reference levels. Neither limiting model supplies an error estimate for the physical finite-frequency approach to its benchmark, so these comparisons do not select a limiting law.

| $s$ | Infinite-chain $I(s)$ | $C(s)=2I(s)/\Gamma(5/3)$ |
|---:|---:|---:|
| 1/2 | [0.0718462, 0.0729674] | [0.1591727, 0.1616567] |
| 1/4 | [0.0769725, 0.0878740] | [0.1705300, 0.1946816] |
| 3/16 | [0.0750545, 0.0954466] | [0.1662806, 0.2114586] |
| 5/32 | [0.0725790, 0.1009626] | [0.1607962, 0.2236791] |
| 1/8 | [0.0683646, 0.1085488] | [0.1514594, 0.2404860] |
| 1/16 | [0.0505558, 0.1382404] | [0.1120047, 0.3062666] |
| 1/32 | [0.0335669, 0.1822684] | [0.0743664, 0.4038090] |
| 1/64 | [0.0214503, 0.2872332] | [0.0475224, 0.6363548] |

## What is being measured

Use unit exchange in the infinite spin-half XXX chain, $\boldsymbol S=\boldsymbol\sigma/2$, and the normalized tracial Hilbert space of local operators. Take the single physical current $j=S_0^x S_1^y-S_0^y S_1^x$, $\|j\|^2=1/8$, and the full self-adjoint Liouvillian $\mathcal L=[H,\cdot]$. Let $\mu$ be its spectral measure at $j$, $V(t)=\|\int_0^t e^{iv\mathcal L}j\,dv\|^2$, and $N(a)=\mu([-a,a])$. We enclose

$$
 m(s)=\int\frac{s^2}{s^2+\lambda^2}\,d\mu(\lambda),\quad
 I(s)=s^{-4/3}m(s),\quad
 C(s)=\frac{2I(s)}{\Gamma(5/3)}
     =\frac{s^{2/3}}{\Gamma(5/3)}\int_0^\infty e^{-v}V(v/s)\,dv.
$$

The last equality follows by averaging the spectral multiplier $2(1-\cos(t\lambda))/\lambda^2$. This calculation involves neither a momentum grid nor a momentum-zero replacement. The limit of $C(s)$ as $s\downarrow0$, if it exists, is the proposed center transfer coefficient. A positive Laplace frequency measures a broad time average. Values at positive frequency cannot be identified with that limit or with instantaneous wall data.

## Two trial operators give an infinite-system enclosure

Write $K=i\mathcal L$, skew-adjoint on the tracial operator Hilbert space. For arbitrary finite Hermitian Pauli combinations $v,w$, the following bounds hold:

$$
 \frac18-\|j-sv\|^2-\|Kv\|^2\ \le\ m(s)\
 \le\ \|j-Kw\|^2+s^2\|w\|^2. \tag{A}
$$

Indeed the unbounded-space maximizer on the left and minimizer on the right are respectively $s(s^2+\mathcal L^2)^{-1}j$ and $-K(s^2+\mathcal L^2)^{-1}j$. Completing the squares proves both bounds, including any component at zero frequency. Every nonzero bond commutator toggles the parity of the number of active Pauli letters. Thus the optimal $v$ has even parity and $w$ has odd parity. The two trial vectors can be obtained together from a single normal equation on the trial subspace $P$ with right side $P(sj-Kj)$ and quadratic form $s^2\|x\|^2+\|Kx\|^2$. Separate $x$ into its even and odd parts before evaluating (A). Using only the norm of a truncated commutator would invalidate this argument.

### Real-space trial geometry

The trial space includes every allowed word in the $M$ central sites and every allowed word of span at most $u$ within $R$ sites about the same cut. Here span includes all intervening identities. The short words can therefore translate farther than long words. There is no wrap-around. The compressed basis uses three exact symmetries.

* The exclusive-or of the letters (identity $0$ and Pauli $1,2,3$) is $3$ for $j$. A commutator multiplies two adjacent letters by the same Pauli matrix, preserving this label.
* Reflection about the bond takes $j$ to $-j$. The global proper spin rotation exchanging $x,y$ and reversing $z$ also takes $j$ to $-j$. Both commute with $K$. On each orbit only one coefficient is needed. Its signs are $-1$ under reflection and $-(-1)^{n_z}$ under exchange of the $x,y$ indices. In this sector $n_x=n_y$ modulo two, so $n_z$ has the parity of the full word degree. Inconsistent stabilizers give zero coefficient.
* The squared norm in these coordinates weights each coefficient by its orbit size $d_i$. An output from a representative of orbit $i$ is multiplied by $d_i$, mapped to its output representative with its symmetry sign, then divided by the target multiplicity. This is orbit summation for a covariant linear map. In particular the integer matrix before the last division represents $2K$ with target multiplicities included. The solve rescales by square roots of the multiplicities.

**Exterior rows.** All words of span $u+1$ in the outer interval are included as possible outputs, even where forbidden as trial columns. All remaining outputs outside the chosen geometry must come from adding a letter at an occupied endpoint of the applicable interval, central for span greater than $u$, outer otherwise. A new site beyond the interval identifies the side. Its letter identifies the multiplying Pauli matrix and hence the input. A missing output cannot be obtained by growing the opposite end, since that would require an input outside the relevant interval. Each exposed end therefore contributes exactly $2(1/2)^2=1/2$ times the input's squared coefficient to $\|Kx\|^2$, with no cross terms. The central and outer missing rows differ in span. This yields the extra diagonal term in the solve and in both residuals.

### Exact evaluation

Numerical conjugate gradients only select trials. Coordinates are rounded to multiples of $2^{-28}$ and the rational frequencies are multiples of $1/64$. The exact residuals have denominator $64\cdot 2^{28}$. The program checks the largest integer coordinate, the number and magnitude of row entries, and exact divisibility by orbit size. With $M\le12$, at most $42$ entries per row, absolute matrix entry at most $16$ and input integer at most $40\cdot2^{28}$, all row calculations including the multiplier 32 fit signed 64-bit arithmetic. Weighted square sums split each residual integer into three chunks of at most 18 bits in magnitude. Each partial reduction has fewer than $2^{24}$ terms of magnitude at most $8\cdot 2^{36}$, and final assembly uses unbounded Python integers.

For the conversion to $C(s)$, integer bisection encloses $s^{1/3}$. Taylor polynomials of degrees 299 and 300 bound $\exp(-x)$ from below and above on $[0,64]$. Integrate them against $x^{2/3}$ exactly, using $64^{5/3}=1024$. Beyond 64, the integral is at most $65e^{-64}<65/2^{64}$.

## Direct bounds on a sharp spectral interval

The script also gives upper and lower bounds on $N(a)$ using the same data, without assuming a density. For $b=\pm1$ majorize $b\,\mathbf1_{|\lambda|\le a}$ by a linear combination of the constant one and the measured rational kernels. Set $y=\lambda^2/(\lambda^2+a^2)$, so the window is $y\le1/2$. The common denominator is

$$
 Q(y)=\prod_i [s_i^2(1-y)+a^2 y].
$$

On each mesh interval set $y=(1-z)y_L+z y_R$ with $0\le z\le1$. Expand products of the linear factors in $z^h(1-z)^{n-h}$, with no binomial factors. Every denominator coefficient is positive. Replacing the factor for frequency $s_i$ by $s_i^2(1-y)$ gives its numerator. The vector of kernel values is a convex combination of the vectors of ratios of corresponding coefficients, with weights proportional to the denominator terms. Enforce the inequality on each such vector, imposing both neighboring conditions at $1/2$. This proves the bound everywhere, even if there is an atom at an endpoint.

A small linear program proposes coefficients. After rounding to rational numbers, the constant term is recomputed as the exact maximum required over the finite set of constraints. Integrate using mass $1/8$ and the appropriate upper or lower endpoint of each $m(s)$ according to coefficient sign. No numerical optimization error enters the enclosure.

**Extra moment information.** The [strengthened program](sharp.py) adds the six exact moments $\int\lambda^{2r}\,d\mu=\|K^rj\|^2$, $0\le r\le5$. Each action pads by one identity on both ends before multiplying Pauli words. The moments in increasing order are

$$
 1/8,\quad 1/4,\quad 27/32,\quad 235/64,\quad 9965/512,\quad 63645/512.
$$

To handle the polynomial terms, multiply the trial inequality by $Q(y)(1-y)^5$. The monomial $\lambda^{2r}$ now contributes $Q(y)(a^2 y)^r(1-y)^{5-r}$. At each coefficient index normalize by the sum of these six monomial coefficients, always positive including at $y=1$. Correcting every monomial multiplier by the same exact rational slack then enforces all inequalities. This proves the [stronger intervals](sharp.txt), among them

$$
 0.0003433\le N(5/16)\le0.0218066,\qquad
 N(1/4)\le0.0173289,\qquad N(1/8)\le0.0098294 .
$$

At $a=1/4$ the lower bound remains zero. The asymptotic Tauberian coefficient in (13) is not an equality between $N(a)$ and $m(a)$ at individual frequencies.

## Reproduction

Use Python with NumPy and SciPy. Keep assertions enabled and run the following commands sequentially in this directory. The first two generate the two blocks in [output.txt](output.txt). The conversion programs read those retained rational bounds. Their optimizers can return different trial coefficients across software versions, which can slightly change the enclosure widths.

~~~text
python -I -B cutcert.py 12 7 64 1/8 1/4 1/16 1/2 1/32
python -I -B cutcert.py 12 7 64 3/16 5/32 1/64 1
python -I -B measure.py
python -I -B sharp.py
python -I -B verify.py
~~~

There are 1,210,176 compressed rows including the additional output rows. The single-thread runs used less than 1 GB of observed peak resident memory. The independent check expands seeded integral trials in both parity sectors into ordinary Pauli words, acts on 12 and 14 sites including the exterior buffers, and compares every retained coordinate, the full norm including exterior sites, and the current overlap. Both checks passed. Enlarging the central interval remains exponentially costly. The small-frequency intervals here are too broad to estimate the limiting coefficient with controlled relative accuracy.
