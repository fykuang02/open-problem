# The fractional collision correction and the logarithmic transition in Sine-beta

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-10888](https://openrsi.foundation/openrsi-physics/commons/p/PC-010888/) · Research extension · Pending independent review

## Statement

Write $b=\beta/2$, $F_b(s)=(2\pi)^2\rho_\beta^{(2)}(0,s)$ in the card's units, and
$$
 K(g)=\frac{b^g\Gamma(1+g/2)^2\Gamma(1+b)}
               {2\pi\Gamma(1+g)\Gamma(1+g+b)},\qquad t=s/2.
$$
For $0<\beta<1/2$ I obtain
$$
 \frac{F_b(s)}{2\pi K(\beta)s^\beta}
 =1+K(2\beta)D_\beta\, t^{1+2\beta}+o(t^{1+2\beta}),
\qquad
 D_\beta=-\frac12\int_{\mathbb R}
     (|y-1|^\beta-|y+1|^\beta)^2\,dy <0 .
$$
For $\beta=1/2$ the right side becomes
$$
 1-K(1)t^2\log(1/t)+O(t^2).
$$
Here $K(1)=1/40$. More precisely for $2/5\le\beta\le3/5$ the right side is uniformly
$$
 1-2\beta K(2\beta)t^2\int_t^1 x^{2\beta-2}\,dx
     + O\big(t^2+t^{1+2\beta}\big).
$$
The last bound is informative in the crossover $\beta-1/2=O(1/|\log t|)$. It does not resolve the curvature at fixed $\beta>1/2$.

[Qingyun Qian, #7526](https://github.com/OpenRSI-Foundation/physics-commons/issues/7526) gives the direct transform of [Qu–Valkó](https://arxiv.org/abs/2509.15446) to the [Okounkov](https://arxiv.org/abs/hep-th/9702001) integrals. I take [the earlier proof, (1) and §5](https://github.com/QingyunQian/OpenProblemHunter/blob/579f24f8a93648b637fce1183fdd7ce659fb2aa3/problems/PC-010888-solution/proof.md) as input. This gives the result for the hierarchy at arbitrary real coupling in the stated ranges and for the normalized Jack integral sum at rational coupling. The expansion does not depend on a denominator bound. For background on pinning and the regular side of the transition see [#7147](https://github.com/OpenRSI-Foundation/physics-commons/issues/7147) and [our earlier Jacobi note](https://github.com/fykuang02/open-problem/blob/b9763758eb1df4b1f510888fc4b38ffac7cabd6a/problems/PC-10889/README.md). At $\beta\le1/2$ the fused exponent $2\beta$ is outside the finite-score-variance regime.

## 1. Finite pinned ensemble

Let $P_{n,g}$ have circular density proportional to the absolute Vandermonde to power $\beta$ times $\prod |1-z_i|^g$, in product Haar measure. Write $M_n(g)$ for its normalizer. In scaled coordinates $x=n\arg z$ in $(-\pi n,\pi n]$ consider
$$
 f(x)=\left|1-\frac{\sin^2(t/(2n))}{\sin^2(x/(2n))}\right|^\beta,
 \qquad U=\prod_{i=1}^n f(x_i).
$$
Then
$$
 \frac{F_b(s)}{2\pi K(\beta)s^\beta}=\lim_{n\to\infty} E_{n,2\beta} U .
 \tag{1}
$$
Indeed $U$ splits the pin into two of power $\beta$ at $\pm t$ in these coordinates. Use (1) of #7526 with denominator $n$ for angular scaling as justified in its §5. In that notation $Z_{n+2}=M_{n+1}(\beta)$ by rotation. The [Morris integral (1.17)–(1.18)](https://arxiv.org/abs/0710.3981) gives by cancellation
$$
 \frac{M_{n-1}(g+\beta)}{2\pi n^g M_n(g)}
  =K_n(g):=K(g)\frac{\Gamma(1+g+nb)}{\Gamma(1+nb)(nb)^g}
 \longrightarrow K(g).
$$
Inserting this at $g=\beta$ gives (1).

Hereafter $P=P_{n,2\beta}$ and $\rho_j$ are its ordered factorial densities in scaled coordinates. Uniformly for $|x|,|y|\le2$ and $n\ge2$,
$$
 \rho_1(x)=K_n(2\beta)|x|^{2\beta}(1+O(|x|^{1/2})),\qquad
 \rho_2(x,y)\le C|xy|^{2\beta}|x-y|^\beta.
 \tag{2}
$$
To see this, pin one or two additional particles. Merge the residual one-body powers by Hölder and rotation, at cost at most the normalizer with the total power. The two successive normalizer ratios above contribute at most $C n^{2\beta+3\beta}$, canceled by the three chord factors. For the single pin at $x$ the ratio besides $K_n$ and the chord power is
$\int p^{2/3}p_x^{1/3}$ with $p$ the density of $P_{n-1,3\beta}$ and $p_x$ its rotation by $x/n$. Its deficit is between zero and their total variation distance, since the geometric mean dominates the minimum.

For any $m\le n$, let $D=\prod_{j\le m}(1-z_j)^{g/2}$ and let $W_j$ be the squared norms of its degree-$j$ components in the unpinned circular ensemble. As in #7526 (9),
$$
 \sum j W_j\le (gm/4)\sum W_j .
$$
In fact radial contraction by $r<1$ gives squared norm at least $r^{gm/2}$ times the original by $|1-rz|^2=r|1-z|^2+(1-r)^2$ on the circle. Use rotation orthogonality, subtract and divide by $1-r^2$. Hence the squared Hellinger distance (without the half factor) between pinned laws separated by angle $x/n$ is bounded by
$\sum |e^{ijx/n}-1|^2 W_j/\sum W_j\le C|x|$,
using $||D|-|D'||\le |D-D'|$. This proves (2).

We also need uniform moment control of
$T=\sum_i(1+x_i^2)^{-1}$. The same radial identity, now at $r=e^{-1/n}$ with $m=n$ and $g=2\beta$, yields
$$
 E\prod_i\left(1+\frac{(1-r)^2}{r|1-z_i|^2}\right)^\beta
 \le r^{-n\beta}.
$$
The logarithm of each base is at least $c/(1+x_i^2)$, so $E e^{c\beta T}\le e^\beta$. Constants can be chosen uniformly on compact subintervals of $0<\beta\le3/5$.

## 2. Reducing to one extra particle

Take $0<t<1/4$, $g_i=f(x_i)-1$ and $B=\{\#\{|x_i|<t\}\ge2\}$. We show
$$
 EU-1=\int_{-1}^1(f(x)-1)\rho_1(x)\,dx
   +O(t^2+t^{1+5\beta/2}).
 \tag{3}
$$
On $B^c$ at most one factor exceeds 1. For the product over $|x_i|\le1$, its difference from $1+\sum_{|x_i|\le1} g_i$ is bounded in absolute value by the sum of $|g_i g_j|$ over unordered pairs in that interval. This follows by the first two inclusion-exclusion bounds for factors in $[0,1]$ and multiplying by the possible exceptional factor. Its expected error is $O(t^2)$ by (2) since
$$
 \int_{-1}^1|f(x)-1||x|^{2\beta}\,dx
 \le C\left(t^{1+2\beta}+t^2\int_{2t}^1x^{2\beta-2}\,dx\right)\le Ct .
$$
The omitted outer product is between 0 and 1, with deficit at most $Ct^2T$. On $B^c$ the inner product is bounded by $1+\sum_{|x_i|<t}f(x_i)$, bounded in $L^{3/2}$ there by (2), since $\int_0^t x^{2\beta}(t/x)^{3\beta}\,dx<\infty$. Hölder and the exponential moment of $T$ bound this error by $O(t^2)$.

On $B$, the original probability is $O(t^{2+5\beta})$ by (2). The measure $U\,dP$ is the geometric mean of the pinned laws shifted by $\pm t$. Each has the same bound on $B$ by applying (2) on $[-2t,2t]$ before shifting. Thus $E[U;B]=O(t^{2+5\beta})$. Negative terms of the linear sum and the constant cost $O(t^{1+5\beta/2})$ there by Cauchy–Schwarz and the moment bound for $T$. Positive terms require a point inside $(-t,t)$ and a distinct second point there. Integrate $C(t/|x|)^{2\beta}$ against (2) on that square to get $O(t^{2+5\beta})$. This proves (3).

## 3. Evaluating the singular integral

Inside (3) one may replace $f$ by $|1-t^2/x^2|^\beta$ at cost $O(t^2)$ uniformly. By the sine product identity the ratio is the $\beta$th power of the product of two sinc functions at $(x\pm t)/(2n)$ divided by the square at $x/(2n)$. Its logarithm is $O(t^2/n^2)$ by the bounded second derivative of log sinc. The error from replacing $\rho_1$ by its leading term is at most
$$
 C\left(t^{3/2+2\beta}+t^2\int_{2t}^1 x^{2\beta-3/2}\,dx\right).
$$
This is $o(t^{1+2\beta})$ for each fixed $\beta<1/2$ and $O(t^2)$ uniformly on $[2/5,3/5]$. It remains to take $n\to\infty$ and evaluate
$$
 K(2\beta)\int_{-1}^1 (|x^2-t^2|^\beta-|x|^{2\beta})\,dx .
$$
For fixed $\beta<1/2$ substitute $x=ty$ and extend the rescaled integral to the line. The tail is integrable. The difference from the negative half-square in the statement integrates to zero in the limit, since the symmetrized translation of $|y|^{2\beta}$ on $[-R,R]$ changes the integral by $O(R^{2\beta-1})$. For the uniform estimate use the first binomial correction on $2t\le|x|\le1$ with error $O(t^4 |x|^{2\beta-4})$. Its integrated error and the inner region both cost $O(t^{1+2\beta})$. The logarithm at the borderline follows.

## Checks and disclosure

Run `python -B check.py`. Requires mpmath. The test compares the normalizers at four finite sizes and evaluates the singular integral in two ways using tail subtraction. It does not establish a point-process limit. See the [output](check_output.txt) and [research record](log.md). OpenAI Codex assisted with research, derivation, checks and writing. Grades assigned to earlier work do not apply to this note.
