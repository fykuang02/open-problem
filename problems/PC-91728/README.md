# Four-mode Gaussian crosstalk at all ranks down to zero noise

**Claim for review.** In the variance convention of PC-91728, every sector multiplier at four modes is positive for $0\le x=\sigma^2\le1/4$. Combining this with [Qian, #19225](https://github.com/OpenRSI-Foundation/physics-commons/issues/19225) and the [trureturing four-mode note](https://the-omega-institute.github.io/trureturing-mdbook/Library/ProcessReconstruction/trureturing2026guefourmodes.html) would settle all noise strengths at four modes. General mode counts remain open. This is a computer-assisted partial result.

## Inputs and strategy

I use the latter note's exact identities, including its two-coordinate estimate, and the underlying [character/HCIZ reduction](https://the-omega-institute.github.io/trureturing-mdbook/Library/ProcessReconstruction/baumannkiskoltaivattay2026guecrosstalk.html). Its weak-noise theorem reaches $1/512$. Qian reaches down to $1/4$ using a polynomial certificate and a signed first moment. I use that strategy on $[1/20,1/4]$, with an analytic moment bound, and sharpen the weak-noise argument on $(0,1/20]$. In particular I keep a quantitative gain from the signed cutoff instead of always comparing the Poisson remainder to the completed sum. The code here certifies the new middle range only. Zero noise and sector zero are immediate.

Write $t=1/x$, $m\in\mathbb Z^4$ of sum zero, $s=\|m\|_1/2$, $q=\|m\|^2/2$, $f$ the squared Vandermonde and $F=e^{-\Delta/2}f$ with $\Delta$ the Laplacian. From the character difference at degrees $k,k-1$ and Gaussian translation,
$$
 \Phi=e^{-qx} F(\sqrt{x}m)/288,\quad N_k=\dim(V_k)\epsilon_k=\sum_{s\le k}W_k(s)\Phi,\quad
 W_k(s)=(k+2-s)(k+1-s)/2.
$$
Complete this sum over all $m$ to
$$
 C_k=((k+1)(k+2)M_0+(2k+3)M_1+M_2)/2,\qquad M_j=\sum(-s)^j\Phi .
$$
The tail starts at $s=k+3$.

## Two winding estimates

I obtain $M_1>0$ for $t\ge4$ and $M_2\ge 2^{-11}t^{11/2}e^{-\pi^2t}$ for $t\ge20$. Let $g_j$ be the Haar-periodization of the difference density with the first $j$ angles free and other angles zero. Each lift $y\in\theta+2\pi\mathbb Z^3$ contributes
$$
 c\,t^{15/2} f(y_1,y_2,y_3,0)e^{-tQ(y)},\quad c=(2\pi)^{3/2}/576,\quad
 Q=(\|y\|^2-(\sum y_i)^2/4)/2\ge\|y\|^2/8 .
$$
Write $D h=\int(h(0)-(h(v)+h(-v))/2)/(1-\cos v)\,dv/(2\pi)$ over one period. Its Fourier weight is absolute frequency, by the squared geometric sum. Permutation symmetry gives
$$
 M_0=g_1(0)>0,\qquad M_1=-2Dg_1,\qquad M_2=-g_1''(0)+3D_1D_2g_2 .
$$
For the first inequality use a lift with distinct entries.

Set $\delta=1/16$. For $g_1$, separate the terms with three consecutive pinned lifts (including zero) and free lift equal to their mean plus $v\in[-\pi,\pi]$. These terms vanish at zero. Just the pins $-2\pi,0,2\pi$ and $\sqrt x\le v\le2\sqrt x$ contribute at least $t^7e^{-4\pi^2t}$ to $-Dg_1$. Indeed $f=256\pi^6v^2(4\pi^2-v^2)^2$, $Q=4\pi^2+3v^2/8$, and $1-\cos v\le v^2/2$.

Here are local bounds on the errors, including the constants. Take complex disks of radius $\delta$ around the real free angles, keeping pinned angles fixed. Repeated pins give zero. With $Q$ now evaluated on real parts, the imaginary penalty in the exponent is at most $t/256$. The squared gap sum and arithmetic-geometric mean bound the modulus of $f$ by $[4(Q+1/256)/3]^6$.

* For the remaining $g_1$ terms at $|v|\le\delta$, $Q\ge53$. Indeed consecutive pins now cost at least $4\pi^2+3(2\pi-1/8)^2/8$, and nonconsecutive ones cost at least $28\pi^2/3$. Use $Q_0=52$.
* For $g_2$ with either angle of modulus at most $\delta$, $Q\ge12.9$. Two distinct pins and a lift within $1/8$ of a multiple of $2\pi$ cost at least $((2\pi)^2-2\pi/8+1/64)/3$ by minimizing over the last free lift. The bound also holds for all of $g_1$. Use $Q_0=12.85$ here and $t\ge20$.

In the two cases the polynomial bound is at most $2^{37}$ and $2^{25}$ respectively times $\exp((Q-Q_0)/2)$, by its logarithmic derivative. For $Q\le2Q_0$ there are at most $11^3$ or $6^3$ lifts by the norm bound. Beyond this, summing $e^{-Q/2}$ costs less than 12 by the product Gaussian sum (each shifted sum is at most $1+\sqrt{16\pi}/(2\pi)$). These estimates apply to the residual exponential after extracting $e^{-tQ_0}$ since $(t-1/2)(Q-Q_0)-t/256$ is nonnegative throughout and at least $Q/2$ beyond $2Q_0$. Thus bounds for the complex sums are, respectively,
$$
 H_1=2^{49}t^{15/2}e^{-52t},\qquad H_2=2^{28}t^{15/2}e^{-12.85t}.
$$
On the small arc the divided second difference costs at most three times a second derivative, bounded in turn by $512H_j$ by Cauchy. Outside it the reciprocal denominator is below $2^{11}$. For $-D$ only the value at zero can hurt on the outside arc, since the remaining terms are nonnegative. Thus the error is below $2^{62}t^{15/2}e^{-52t}$, smaller than the displayed gain even at $t=4$, with decreasing ratio.

For $D_1D_2$ the small-small square costs at most $9\cdot512^2H_2$ and each mixed rectangle costs at most $6\cdot512\cdot2^{11}H_2$. On the large-large part only the two axis subtractions can hurt, costing at most $2^{23}H_2$. Including $g_1''$ and the factor three, the total adverse contribution is below $2^{56}t^{15/2}e^{-12.85t}$. Retain the positive off-axis integral with pins $0,2\pi$ and free lifts at $\pi$ plus offsets in $\sqrt{x}[-2,-1]$ and $\sqrt{x}[1,2]$. Evenization preserves this integral over the symmetric large-large domain. Here $f\ge(2\pi)^2(2\sqrt{x})^2(\pi^2-4x)^4\ge\pi^{10}x$, $Q\le\pi^2+4x$ and the denominator is at most 4. This gives at least $2^{-10}t^{11/2}e^{-\pi^2t}$ even before the factor three. The error divided by half that gain is at most $2^{67}t^2e^{-(12.85-\pi^2)t}<1$ for $t\ge20$, proving the bounds.

## Large displaced rank at weak noise

Take $t\ge20$, $p=(k+3)\sqrt{x}\ge6$. Write $C_k-N_k=T_2+T_*$. I follow the four-mode note's inclusion-exclusion. At fixed positive $s$ split the coordinates into nonnegative and strictly negative with sums $s,-s$, then expand each sign restriction as one minus its wrong-sign indicator. Each side retains at least one unrestricted coordinate. A single unrestricted coordinate on each side gives the positive inclusion-exclusion sign and the factor 12, since the remaining pair's wrong signs determine their assignment, including zeros. These terms are $T_2$. The note's two-coordinate polynomial estimate gives a weighted mean at most $-0.30(s\sqrt x)^{10}$ for $F$, with the $u=0$ weight equal to one after extracting $e^{-xs^2}$. Keeping just the first shell in the resulting lower bound gives
$$
 -T_2\ge(12\cdot0.30/288)p^{10}e^{-p^2}>0.01p^{10}e^{-p^2}.
$$

For the others let $V$ be the direct sum of the free within-group zero-sum spaces, $\ell=\dim V=1,2$, $m_0$ the perpendicular group means including any fixed entry $u$, $z$ a $2\pi$-scaled dual vector. Set $a^2=x\|m_0\|^2\ge x(s^2+\|u\|^2)$ and $b^2=t\|z\|^2$. In the partial Poisson formula the expectation of $F$ over a standard Gaussian on $V$ cancels that part of the inverse heat operator. The remaining polynomial is
$$
 \mathbb E f(\sqrt{x}m_0-i\sqrt t z+iX_{V^\perp}).
$$
This follows termwise from commuting Laplacians. Ties in a free group of $z$ kill the term, hence $b^2\ge2\pi^2t$. By the gap arithmetic-geometric mean and Minkowski in $L^6$, its modulus is bounded by
$(2/3)^6(a^2+b^2+16)^6$. Indeed the real and imaginary squared norms add, the two imaginary parts are orthogonal, and a chi-square with four degrees of freedom has sixth moment below $16^6$. For $y=a^2+b^2$, $(y+16)^6e^{-y/16}\le96^6e^{-5}$. Including $(2\pi t)^{\ell/2}/288$, Gaussian decay and inverse covolume at most one gives
$$
 2^{25}t e^{-7(a^2+b^2)/16}
$$
per dual term in absolute value. Summing its $b$ factor costs at most $16e^{-7\pi^2t/8}$. To see this, squared lengths are $2\pi^2\sum n_i^2$ for one or two binary groups, or $(8\pi^2/3)(n^2-nm+m^2)$ for a ternary group. With $j=\sum n_i^2$ the first shell $j=1$ has at most four points. For $j\ge2$ the excess over $2\pi^2$ is at least $\pi^2 j/3$, so even counting $(2\sqrt j+1)^2$ points per shell suffices.

There are fewer than 128 choices, the optional fixed-coordinate sum costs at most $5\sqrt t$, and
$\sum_{s\ge1}s^2 e^{-xs^2/16}\le 2^8 t^{3/2}$ by integrating $(v+1)^2 e^{-xv^2/16}$ from zero. Since $W_k(s)\le s^2$ on the tail,
$$
 |T_*|\le2^{47}t^3\exp(-7\pi^2t/8-3p^2/8).
$$
For $p^2\le\pi^2t$ divide by $-T_2$. The ratio is at most $2^{47}t^3(100/6^{10})e^{-\pi^2t/4}<1$. For $p^2\ge\pi^2t$ divide by $C_k\ge M_2/2$. Now the bound is $2^{59}t^{-5/2}e^{-\pi^2t/4}<1$. Both comparisons prove strict positivity.

## Small displaced rank at weak noise

Let $p<6$, $t\ge20$, $K=k+3/2$, $\Lambda=\operatorname{diag}(K,1/2,-1/2,-K)$, $B=x\Lambda$. Then $x\|\Lambda\|^2/2<36$ and $\|B\|^2<3.6$. Use the traceless Hermitian Gaussian $A$ with 15 independent coordinates of variance $x$ in a Hilbert-Schmidt orthonormal basis. Truncate at $\|A\|\le3$. The normalized character average there equals the integral of $e^{i\langle A,\Lambda\rangle}h(A)$ against the same Gaussian by the Weyl and HCIZ formulas and invariant truncation. Here $h$ is the reciprocal product of sinc of the six half-gaps. The discarded character has modulus at most one.

Shift in the $\Lambda$ direction by $iB$ on each ball chord. For Hermitian part norm at most 3 the sum of squared real half-gaps is at most 9 by Schur triangularization, with each at most $9/2$. Also $|\operatorname{sinc}(u+iv)|\ge|\operatorname{sinc}u|$ by squaring. Convexity of $-\log\operatorname{sinc}(\sqrt w)$ from the sine product gives $|h|\le\operatorname{sinc}(3/\sqrt2)^{-2}<7$. The symmetric function is holomorphic there. At the center $h(iB)\ge e^{-\|B\|^2/6}>0.54$ by the hyperbolic sine product.

An improved small-ball estimate follows by writing
$$
 h(H)=\prod_{j\ge1}\det(I-\operatorname{ad}(H)/(2\pi j))^{-1}
$$
on complex matrices, since both signs of each gap occur. Put $r=\|A\|$, $L_j=(I-i\operatorname{ad}(B)/(2\pi j))^{-1}\operatorname{ad}(A)/(2\pi j)$. The resolvent contracts. The commutator has operator norm at most $\sqrt2r$ and Hilbert-Schmidt norm $\sqrt8r$. Expand the log determinant of the ratio at $iB+A$ versus $iB$ for $r\le1.6$. The linear term $iY=\sum\operatorname{Tr} L_j$ is purely imaginary by conjugation and evenness. Subtracting the zero trace without the resolvent and using $\sum(2\pi j)^{-2}=1/24$ gives $|Y|\le\|B\|r/3$. Hence $\mathbb E Y^2\le x\|B\|^2/9$ by linearity in the Gaussian. Higher traces satisfy $|\operatorname{Tr} L_j^m|\le\|L_j\|_{HS}^2\|L_j\|_{op}^{m-2}$. The log remainder $R$ therefore satisfies
$$
 |R|\le r^2/[6(1-r/(\sqrt2\pi))],\qquad |e^R-1|\le0.38r^2 .
$$
The second bound follows by monotonicity of the majorant divided by $r^2$.

Completing the square extracts $e^{-x\|\Lambda\|^2/2}$. The real part of the remaining shifted expectation on the ball, divided by $h(iB)$, is at least
$$
 1-(1+7/0.54)3^{15/2}e^{-2.56t/3}-x\|B\|^2/18-0.38(15x)>0.69,
$$
using the chi-square generating function at $1/3$. Relative to the extracted Gaussian, the discarded original tail and vertical edges together cost at most
$$
 e^{36}\left[2^{15}e^{-27t/8}
 +126(6\sqrt t)^{14}(2\pi)^{-15/2}e^{-9t/2}\right]<10^{-5}.
$$
Here use the generating function at $3/8$, and on each vertical side the real endpoint has norm 3. The imaginary shift runs only to the stationary point so cannot increase the modulus of the oscillatory Gaussian from the endpoint. The two lengths in standard deviations total less than 18 and the transverse ball fits in the indicated cube. This proves positivity throughout the inner range.

## Integer certificate on the remaining closed interval

The accompanying program is part of the proof. It uses no floating comparison. Write $x=(p+u)/b$ with $0\le u\le1$ (here $p$ is a cell index). The rows give $b$, inclusive indices, cutoff $Q$, polynomial degree $d$, and required lower bound $\tau$ for the integer approximation to $288N_k$.

| $b$ | $p$ | $Q$ | $d$ | $\tau$ |
|---|---|---|---|---|
|320|16–31|7000|118|$10^{-94}$|
|160|16–31|3500|86|$10^{-55}$|
|80|16–19|1750|68|$10^{-33}$|

Use orthonormal coordinates $a,b',c'$ on the sum-zero plane by taking $2m$ equal to their signed sums with an even number of minus signs. These coordinates are integers of even total. Thus $2q=a^2+b'^2+c'^2$ and for decreasing nonnegative coordinates $s=\max(a,(a+b'+c')/2)$. The latter follows by taking the largest absolute singleton or pair sum. The discriminant is the squared Vandermonde of the three squares. The script differentiates it in those coordinates, checks that the total absolute coefficient sum after inverse heat is below $2^{15}$ and groups signed permutations by $(q,s)$. For $k\le L=\lfloor\sqrt{2Q}\rfloor$ it computes three cumulative sums over $s$ to implement $W_k$.

* The omitted $q>Q$ terms, with weight bounded by $2q$ for $k\le L$ on the included part or for any $k\ge L$ on the excluded tail, cost below $10^{-105}$. Indeed there are at most $100q^{3/2}$ triples per shell, $|F|\le 2^{15}(2q)^6$ and $Qx\ge350$. Sum the majorant $100\cdot 2^{22}q^{17/2}e^{-qx}$ from $Q$ using ratio at most $\exp(-0.05+8.5/1750)$.
* For retained shells the total coefficient one-norm of the polynomial factors including weights is at most $240^3\cdot120^2\cdot2^{15}\cdot14000^6<10^{41}$ since $(p+1)/b\le1$. At each power $u^i$ from a polynomial factor truncate the exponential at degree $d-i$. With $v=q/b$, the uniform error per coefficient multiplier is at most $e^{-pv}v^j/j!\le16^{-j}$ with $j=d-i+1\ge d-5$. The inequality follows by bounding one term in the positive exponential series.
* Internally scale by $R=2^{580}$ and clear $b^6$. The reciprocal Taylor approximation at $p/b$ differs from $e^{-p/b}$ by at most $2/R$ after flooring, by the degree-170 remainder and the factorial assertion. Powers by repeated downward multiplication cost at most $3q/R$. The exponential coefficients at $u=0$ are propagated by multiplying by $v/j$ in magnitude and flooring. The sum of absolute errors through degree $d$ is at most $(3Q+d+1)e^{22}/R$, since every downstream multiplier sum is at most $e^v$. This includes early zeros. Even after multiplying by $10^{41}$ the rounding budget is below $10^{-118}$.

The sum of these errors is less than $\tau/4$ in each row. The script tests a crude power-basis lower bound first, then if necessary uses downward-rounded Bernstein coefficients. For polynomial coefficients $a_i$ the coefficient at index $j$ is $\sum_{i\le j}\binom ji a_i/\binom di$, hence the adjacent sums. The asserted strict integer inequality suffices also when the scaled target is floored. The output records conservative binary lower exponents before subtracting the analytic error.

Finally $C_k$ is increasing since $M_0,M_1>0$. For $k\ge L$ every tail term has $q>Q$ since $s^2\le2q$. Thus $288N_k\ge288N_L-2\cdot10^{-105}>0$. The 36 cells and the two weak-noise regimes cover the claimed interval. This argument does not assert a uniform positive infimum over noise and rank.

## Research record

[PC-91728](https://openrsi.foundation/openrsi-physics/commons/p/PC-091728/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Keep assertions enabled. This integer interval certificate can take several minutes. Its 36 rows check the polynomial lower bounds, with the analytic truncation, rounding and tail budgets given separately.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
