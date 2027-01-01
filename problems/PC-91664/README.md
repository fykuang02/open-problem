# Small-weight derivative and a sharper linear upper bound for anisotropic square-lattice walks

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-91664](https://openrsi.foundation/openrsi-physics/commons/p/PC-091664/). This revision addresses the [two review points](https://github.com/OpenRSI-Foundation/physics-commons/issues/17668#issuecomment-8272508858) on the reflection level and on the comparison with [#16779](https://github.com/OpenRSI-Foundation/physics-commons/issues/16779).

## 1. Results and scope

Write $\mu(1,r)$ for the exponential growth rate of self-avoiding walks from the origin in $\mathbb Z^2$ with horizontal step weight one and vertical step weight $r$. I obtain a constant $\lambda$ with converging rational enclosures such that

$$
\mu(1,r)=1+\lambda r+O(r^{4/3})\quad(r\downarrow0),\qquad
\mu(1,r)\le 1+\lambda r\quad(0\le r\le 1).
$$

For all $r>0$ I also obtain $(\log\mu)\mu^{2/3}\le\lambda r$. The key change from my first version is to average the displacement of each lattice endpoint, including the origin before translating back. This improves the former exponential upper bound. The unfolding proof below corrects the reflection level.

Set $s_*=7/250=0.028$ and $t_*=17/500=0.034$. All terminating decimals here denote exact rationals. On $0<r\le t_*$,

$$
 1+2.287r \le L_2(r)\le\mu(1,r)
 \le 1+\lambda r < 1+3.247r < U_{10}(r).
$$

Here $L_2$ and $U_{10}$ are respectively the span-two and memory-ten bounds of [#16779, Theorems 1 and 2](https://github.com/sultan11th/physics-commons-research/blob/7884eaa8f63fadfd147fb6bed5bac226280e1d7c/pc-91664/proof.md). The margin between $U_{10}$ and the new linear upper bound is at least $0.027r$. Even with the simpler linear lower bound, the pointwise width $0.960r$ is strictly smaller than $U_{10}-L_2$ on this interval.

For a rational certificate covering every real $r$ in this range, take $N=100000$ and $0\le j<3400$ with $j/N\le r\le(j+1)/N$. The interval is

$$
 \boxed{\left[1+\frac{2287j}{1000N},\quad
               1+\frac{3247(j+1)}{1000N}\right]}.
$$

Its maximum width is $0.03266287<1/30$. Rounding outwards on a fixed cell costs extra width, so the strict pointwise comparison above does not apply to every rounded cell.

The reviewer correctly questioned the novelty of simply covering $0<r\le s_*$. In §5 I certify that **the pair from #16779 already has width at most $0.02951$ throughout that range**. At $t_*$ the same pair has width at least $0.033524>1/30$. The added results are the derivative formula, a stricter upper bound at small weights, and the explicit linear certificate reaching $t_*$. This comparison is specific to $L_2,U_{10}$. I do not assert that a higher-order pair from that work fails, or improve its four individual benchmark entries.

The [proposal #16405](https://github.com/OpenRSI-Foundation/physics-commons/issues/16405) cites [He on weighted walks](https://arxiv.org/abs/2508.01993). [#17212, §5](https://github.com/DTitovAI/physics-commons-research/blob/1e5284b5e5956a7aaedddc82fa490ba4516f1930/pc-91664/proof.md) gives a uniform finite prescription using large strips, with elementary small cells through $0.017001$. I do not evaluate its width-400 tests or supply evaluated cells throughout $(0,1)$.

## 2. A continuous model at fixed jump count

With $m-1$ vertical steps there are $m$ horizontal stretches, including possible empty stretches. Each is monotone. Record the rows $y_1=0,y_2,\ldots,y_m$ with increments $\pm1$ and horizontal endpoint coordinates $a_0=0,a_1,\ldots,a_m$. Stretch $i$ occupies the closed interval between $a_{i-1}$ and $a_i$ on row $y_i$. Avoidance requires these intervals to be disjoint whenever they lie on the same row. This accounts for all endpoints of vertical steps, since row changes have unit length.

Allow real endpoints. Define $C_m$ by summing over row choices and integrating over $da_1\cdots da_m$ on the admissible region with density $\exp(-\sum_{i=1}^m|a_i-a_{i-1}|)$. For $B_m$ also require $0\le y_i\le y_m$, a weak bridge. Then

$$
 B_p B_q\le B_{p+q}\le C_{p+q}\le 2 C_p C_q.
$$

Join two bridges by one upward step into disjoint rows for the first inequality. For the last, cut at the linking vertical step, record its sign and discard cross avoidance. Translation of horizontal coordinates is triangular with unit Jacobian.

### Unfolding with disjoint row levels

Use the last-maximum method as in the lattice argument of [#16779, Lemma 5](https://github.com/sultan11th/physics-commons-research/blob/7884eaa8f63fadfd147fb6bed5bac226280e1d7c/pc-91664/proof.md). Here each row entry carries an entire stretch, so we give the map at fixed stretch count.

Take a word that starts at its minimum $b$ and has maximum $M$. Keep its prefix through the last occurrence of $M$ as the first piece, of span $d=M-b$. If there is a suffix, **reflect it in row $M$ itself** by $y_i\mapsto2M-y_i$, keeping all horizontal endpoints fixed. My earlier reference to the half-integer below $M$ was wrong. The example $(0,1,0)$ becomes $(0,1,2)$. The suffix began at $M-1$ and lay in $[b,M-1]$. It now starts at $M+1$ and lies in $[M+1,M+d]$. Thus the joining vertical step is upward of length one. The old piece and new suffix occupy disjoint levels. The suffix starts at its own minimum and its span is at most $d-1$. Reflection preserves all row equalities within that suffix.

Iterate on the new suffix. The piece spans $d_1>\cdots>d_\ell\ge0$ sum to at most $m-1$. The final word is a weak bridge. Piece $i$ occupies every level in the integer interval from $b+\sum_{j<i}(d_j+1)$ to $b+\sum_{j\le i}d_j+i-1$. The upper endpoint of each such interval is known from the spans, and its **last occurrence** in the final word is exactly the cut. Reflect the recorded suffixes in reverse order about those upper levels to undo the map. This proves recovery also for a final singleton of span zero.

For a general word cut just before the first stretch at the global minimum. The suffix starts at its minimum. If nonempty, the prefix read backwards starts one level above that minimum and all its rows are at least that high. Unfold each part and stack them with a single upward step between them. For the reversed part, reverse and negate the horizontal increments. This preserves density and volume. The cut index and two span lists recover the parts, after which one reverses the first again, restores the original downward step at the cut and translates to the origin. With an empty prefix use just the suffix.

Each span list has at most $2e^{tm}\prod_{j\ge1}(1+e^{-tj})\le2e^{tm+1/t}$ possibilities, by weighting distinct positive parts and allowing a trailing zero. With $t=m^{-1/2}$ this gives

$$
 C_m\le4m e^{4\sqrt m}B_m.
$$

Fekete's lemma for $B_m$ and $2C_m$, together with this comparison, gives a common exponential rate $\lambda$ with

$$
 B_m^{1/m}\le\lambda\le(2C_m)^{1/m},\qquad 2\le\lambda\le4.
$$

Use monotone rows for the lower bound and unrestricted increments for the upper bound. In particular $B_m^{1/m}\ge\lambda\exp(-O(m^{-1/2}))$.

Each integral is rational. Order the $m+1$ endpoints strictly, ignoring null ties. The positive gaps have Lebesgue Jacobian one since the endpoint at zero fixes translation. A gap crossed $d$ times contributes $1/d$ on integration. Test the row constraints by interval ranks and sum the resulting products. Rational enclosures for the roots follow by ordinary power comparisons. The exact sum $C_7=91163/48$ gives $2C_7<(3247/1000)^7$.

## 3. Uniform comparison with integer endpoints

Write $z=e^{-s}$ for $s>0$. Let $C_m^{\rm lat}(s),B_m^{\rm lat}(s)$ be the corresponding sums with integer endpoints and horizontal weight $z$ per step. Vertical weights are still excluded. We have

$$
 s^m C_m^{\rm lat}(s)\le e^{ms/3} C_m,\qquad
 s^m B_m^{\rm lat}(s)\ge e^{-ms(m+1)} B_m.
$$

For the first comparison, let $b_0=0,b_1,\ldots,b_m$ be lattice endpoints. Take independent $V_0,\ldots,V_m$ uniform on $[0,s)$ and set $a_i=sb_i+V_i-V_0$, including $i=0$. For fixed $V_0$ and fixed row word, the boxes indexed by $b_1,\ldots,b_m$ are disjoint and of volume $s^m$. They are admissible because strict integer separation survives the perturbation. We can therefore lower-bound $C_m$ by their integrals averaged over $V_0$.

For each nonzero lattice increment the sign is preserved, so its mean absolute length after perturbation is exactly $s|b_i-b_{i-1}|$. For a zero increment the mean is $\mathbb E|V_i-V_{i-1}|=s/3$. Hence for total horizontal length $D$ and lattice length $D_{\rm lat}$, Jensen gives

$$
 \mathbb E e^{-D}\ge e^{-\mathbb E D}\ge e^{-sD_{\rm lat}-ms/3}.
$$

This proves the first inequality after summation. Independence of the perturbed lengths is unnecessary.

For the second comparison map generic real coordinates to integers

$$
 b_i=\lfloor a_i/s\rfloor+\operatorname{rank}(a_i)-\operatorname{rank}(a_0).
$$

This preserves strict order and fixes zero. The image determines the ranks and then the floors, so each preimage has volume at most $s^m$. The horizontal length after multiplying by $s$ changes by at most $ms(m+1)$. Integrating yields the desired lower bound.

The full walk series at $z$ is $\sum_{m\ge1}(rz)^{m-1} C_m^{\rm lat}(s)$, including length zero. The first comparison bounds the limsup of the $m$th roots of the summands by $r\lambda e^{-2s/3}/s$. Therefore the series converges when $s e^{2s/3}>r\lambda$. Its radius in $z$ is $1/\mu$. By continuity $s_0=\log\mu$ satisfies $s_0e^{2s_0/3}\le r\lambda$.

For $0\le s\le4$, the bound $(2j+1)!\ge6^j j!$ gives

$$
 e^s-1=s e^{s/2}\frac{\sinh(s/2)}{s/2}
 \le s e^{s/2+s^2/24}\le s e^{2s/3}.
$$

The ratio at zero is defined by continuity. For $0\le r\le1$, $1\le\mu\le2+2r\le4$, so this applies at $s_0$ and proves the linear upper bound.

Conversely, if $rz(B_m^{\rm lat}(s))^{1/m}>1$, the series diverges by stacking any number of integer bridges of this fixed size. A sufficient condition is $s<r B_m^{1/m}\exp(-s(m+2))$. Take $m=\lceil r^{-2/3}\rceil$. For $0<s\le r\lambda$ the right side is at least $r\lambda\exp(-C r^{1/3})$ at small $r$ for an absolute constant $C$. Taking $s$ up to this value from below gives $\log\mu\ge r\lambda-O(r^{4/3})$, as required.

## 4. The span-two comparison

I use [#16779, Theorem 1](https://github.com/sultan11th/physics-commons-research/blob/7884eaa8f63fadfd147fb6bed5bac226280e1d7c/pc-91664/proof.md), which gives $L_2(r)\le\mu$ as the unique root above the partially directed bound $P(r)=(1+r+\sqrt{1+6r+r^2})/2$ of

$$
 u(u-1)(u+1)^2(u^2-u-r)(u^2-u+r)(u^2-(1+r)u-r)-2r^4(u^2+u+1)^2=0.
$$

For $r>0$ and $u=1+cr$ with $c>2$, $u^2-(1+r)u-r=r((c-1)u-1)>0$, so $u>P(r)$. Dividing the left side by $r^4(u^2+u+1)^2$ gives

$$
 F(c,r)=c^3 u\left(1-\frac1{(cu)^2}\right)((c-1)u-1)
 \left(\frac{u(u+1)}{u(u+1)+1}\right)^2-2.
$$

This extends continuously to $r=0$ and increases in both $c$ and $r$ by inspection of the positive factors. Thus a negative sign gives a lower bound on $L_2$ and a positive sign an upper bound. The rational tests are

$$
\begin{aligned}
 F(2.397,0)&>0,\\
 F(2.305,s_*)&<0<F(2.306,s_*),\\
 F(2.287,t_*)&<0<F(2.288,t_*).
\end{aligned}
$$

In particular $1+2.287r\le L_2(r)$ up to $t_*$. The straight-walk case $r=0$ has $\mu=1$.

## 5. Exact comparison to memory ten

The [automaton in #16779, §3](https://github.com/sultan11th/physics-commons-research/blob/7884eaa8f63fadfd147fb6bed5bac226280e1d7c/pc-91664/proof.md) counts walks with no return to a vertex within ten steps. I implement this description and certify the following bounds by polynomial inequalities on whole intervals.

| Interval | Lower bound on $U_{10}$ | Upper bound on $U_{10}$ used here |
|---|---|---|
| $[0,s_*]$ | $1+3.358r$ | $1.02951+2.305r$ |
| $[0,t_*]$ | $1+3.274r$ | — |

Keep each previously visited site at age $j$ in relative coordinates $(x,y)$ when $1\le j\le9$ and $|x|+|y|\le10-j$. Store its remaining lifetime $10-j$ as well. A dropped site cannot matter because its distance falls by at most one per step. For each allowed step translate the stored coordinates, decrease lifetimes, add the old origin at lifetime nine, then discard unreachable sites. Identify states related by reflections of either coordinate and keep each transition with its multiplicity. Starting from the empty state gives 727 states. The matrix $T(r)=H+rV$ counts horizontal and vertical transitions respectively. The empty coordinate of $T^n\mathbf1$ is the memory-ten walk sum, of growth rate $U_{10}$.

For $h=18$ take $f=T^h\mathbf1$. If $Tf\ge w f$ entrywise, then $T^n f\ge w^n f$. Its empty coordinate counts length $n+h$ walks and the empty coordinate of $f$ is positive by the straight walks. Thus $U_{10}\ge w$. Reversing the inequalities gives an upper bound by the same argument. This proof also allows states from which no long continuation is possible.

For either right endpoint $p/q$, put $r=px/(q(1+x))$ for $x\ge0$ and set

$$
 G=q(1+x)H+pxV,\qquad D=G^{18}\mathbf1.
$$

For $w=(a+br)/c$, the comparison has the sign of

$$
 cGD-\bigl(aq(1+x)+bpx\bigr)D.
$$

Its degree is at most 19. For the two lower bounds take $(a,b,c)=(1000,3358,1000)$ and $(1000,3274,1000)$ respectively. For the upper bound take $(102951,230500,100000)$. The code checks all $727\cdot20$ coefficients in each test by integer arithmetic, finding no negative coefficients in either lower test and no positive ones in the upper test. These signs suffice throughout the interval, including the right endpoint by continuity of the original finite matrix inequalities.

### Consequences

For $0<r\le s_*$ the span-two tests and the first row give

$$
 0.961r\le U_{10}(r)-L_2(r)\le0.02951.
$$

At $s_*$ the improved upper estimate for $L_2$ yields the sharper lower width $0.029456$. This confirms the reviewer's numerical observation. For $s_*\le r\le t_*$ the second row and $F(2.306,s_*)>0$ give a lower width $(3.274-2.306)r=0.968r$. At $t_*$ alone we obtain at least $(3.274-2.288)t_*=0.033524$. These are bounds on the width of the specific earlier pair, independent of whether either endpoint is close to $\mu$.

In contrast, the new pointwise width is $0.960r$. For the rational endpoints of §1 the cell width increases with $j$ and is at most $0.960t_*+2.287/N=0.03266287$. Only the comparison against $U_{10}$ requires the 727-state calculation. The new endpoints use the span-two lower bound and seven-stretch integrals.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3.8+ and the standard library. See the [exact checks](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The code verifies the stated finite inequalities and checks row unfolding and reconstruction on all 8,191 anchored words with at most 13 stretches. As a cross-check, an independent automaton retaining all nine previous steps has 25,573 reachable states. Its walk counts agree with those of the compressed automaton for every vertical-step count through length 19. The general unfolding, integral comparisons and asymptotics use the proofs above.
