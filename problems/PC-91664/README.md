# The one-sided derivative of the weighted walk growth rate and rational low-weight cells

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-91664](https://openrsi.foundation/openrsi-physics/commons/p/PC-091664/). Related threads include [#16405](https://github.com/OpenRSI-Foundation/physics-commons/issues/16405) · [#16779](https://github.com/OpenRSI-Foundation/physics-commons/issues/16779) · [#17212](https://github.com/OpenRSI-Foundation/physics-commons/issues/17212).

## Statement and comparison

For horizontal weight one and vertical weight $r$, I obtain
$$
 \mu(1,r)=1+\lambda r+O(r^{4/3})\quad(r\downarrow0),\qquad
 \mu(1,r)\le\exp(\lambda r)\quad(r>0).
$$
The constant $\lambda$ has converging rational enclosures defined below. As an application, take $N=100000$, $0\le j<2800$ and $j/N\le r\le(j+1)/N$. A pair of rational endpoints, using the span-two lower formula of [#16779, Theorem 1](https://github.com/sultan11th/physics-commons-research/blob/7884eaa8f63fadfd147fb6bed5bac226280e1d7c/pc-91664/proof.md), is
$$
 \left[1+\frac{229j}{100N},\quad 1+\frac{3475(j+1)}{1000N}\right].
$$
Every width is less than $1/30$. Thus this evaluated linear rule reaches $7/250$. The small cells in [#17212, §5.1](https://github.com/DTitovAI/physics-commons-research/blob/1e5284b5e5956a7aaedddc82fa490ba4516f1930/pc-91664/proof.md) using the partially directed and nonreversing bounds reach $0.017001$. That work also gives a much broader finite prescription via large strips. I do not evaluate its width-400 test or improve the four individual benchmark entries of #16779. The new point is the asymptotic coefficient and an inexpensive bound at small $r$. For the original motivation see [He on weighted walks](https://arxiv.org/abs/2508.01993).

## A continuous model at fixed jump count

With $m-1$ vertical steps there are $m$ horizontal stretches, including possible empty stretches. Each is monotone. Record the rows $y_1=0,y_2,\ldots,y_m$ with increments $\pm1$, and horizontal endpoint coordinates $a_0=0,a_1,\ldots,a_m$. Stretch $i$ is the closed interval between $a_{i-1}$ and $a_i$ on row $y_i$. Exact avoidance requires disjoint closed intervals on each repeated row. This also accounts for all endpoints of vertical steps since the row changes have unit length.

Allow real endpoints, and define $C_m$ by summing over row choices and integrating over $da_1\cdots da_m$ on the admissible region with density
$\exp(-\sum_{i=1}^m|a_i-a_{i-1}|)$. Define $B_m$ by requiring $0\le y_i\le y_m$ as well. Then
$$
 B_p B_q\le B_{p+q}\le C_{p+q}\le 2 C_p C_q.
$$
Join two bridges by one upward step into disjoint rows for the first inequality. For the last cut the linking step and discard cross avoidance. Translation of horizontal coordinates is triangular with unit Jacobian.

Here is a comparison with a subexponential loss. A weak half-space row word (starts at its minimum) splits at its last maximum. Reflect the remaining rows at the half-integer just below that maximum, keeping all horizontal coordinates, so the next part starts one level above. The new suffix starts at its minimum. Iterate. The successive spans of the extracted pieces strictly decrease, since the next unreflected rows lay between the old minimum and one below the maximum. Zero is allowed last. Each part now occupies disjoint consecutive levels, in increasing order, and the result is a weak bridge. The span list recovers all cuts via the levels and inverts the reflections. The spans sum to at most $m$.

For a general walk split **before** the first stretch at the lowest row. The suffix is a weak half-space word. If nonempty, the preceding part read backwards is also one since its final original row is exactly one above the minimum. Unfold each, then stack them separated by a single upward step. Reversing the first part reverses and negates its horizontal increments, preserving density and volume. Given the cut index and the two lists one recovers both parts, including the original downward step at the cut. With an empty prefix just use the suffix. Each list has at most
$2e^{tm}\prod_{j\ge1}(1+e^{-tj})\le 2e^{tm+1/t}$
possibilities by weighting the distinct positive parts. Taking $t=m^{-1/2}$ gives
$$
 C_m\le4m e^{4\sqrt m} B_m.
$$
By the product inequalities and Fekete's lemma the two exponential rates coincide. Their common value satisfies
$$
 B_m^{1/m}\le\lambda\le(2C_m)^{1/m},\qquad 2\le\lambda\le4,
$$
using monotone row choices and unrestricted increments. In particular $B_m^{1/m}\ge\lambda\exp(-O(m^{-1/2}))$.

Every integral is rational. Order the $m+1$ endpoints strictly, ignoring null ties. Independent positive gaps have Lebesgue Jacobian one since the endpoint at zero fixes translation. A gap crossed $d$ times contributes $1/d$ on integration. Test the row constraint by interval ranks and sum the resulting products. This also provides rational enclosures by ordinary power comparisons.

## Uniform comparison with the integer lattice

Write $z=e^{-s}$ for $s>0$, and $C_m^{\rm lat}(s),B_m^{\rm lat}(s)$ for the corresponding sums with integer endpoints and horizontal weight $z$ per step. Vertical weights are still excluded. I claim
$$
 s^m C_m^{\rm lat}(s)\le e^{ms}C_m,\qquad
 s^m B_m^{\rm lat}(s)\ge e^{-ms(m+1)} B_m.
$$
For the first, dilate each integer endpoint by $s$ and jitter independently in $[0,s)$, keeping zero fixed. The boxes are disjoint and valid since strict integer separation survives. The horizontal length changes by at most $ms$. For the second map generic real coordinates to integers
$$
 b_i=\lfloor a_i/s\rfloor+\operatorname{rank}(a_i)-\operatorname{rank}(a_0).
$$
This preserves strict order and fixes zero. Each image determines the ranks and then the floors, hence has preimage volume at most $s^m$. The change of horizontal length after multiplying by $s$ is at most $ms(m+1)$. Integrate to obtain the comparison.

The walk series at $z$ is $\sum_{m\ge1}(rz)^{m-1} C_m^{\rm lat}(s)$, including length zero. It converges if $s>r\lambda$ by the first comparison, giving the global upper bound by the radius formula. Conversely if $rz(B_m^{\rm lat}(s))^{1/m}>1$, the series diverges by stacking any number of integer bridges of this fixed size. A sufficient condition is
$$
 s< r B_m^{1/m}\exp(-s(m+2)).
$$
Choose $m=\lceil r^{-2/3}\rceil$. For $s\le r\lambda$ the right side is at least $r\lambda\exp(-C r^{1/3})$ for small $r$. Taking $s$ up to this value from below gives the required lower bound on $\log\mu$ and proves the expansion.

## Endpoint certificate

The code gives $C_6=3973/6$, so $\lambda<3314/1000=:a$ by a sixth-power comparison. For $r\le7/250$,
$$
 \exp(ar)\le1+ar+\frac{(ar)^2}{2(1-ar/3)}\le 1+3.475r
$$
by the factorial series and a rational endpoint check. For the lower bound write $c=2.29$, $u=1+cr$. The span-two polynomial in #16779 is
$$
 u(u-1)(u+1)^2(u^2-u-r)(u^2-u+r)(u^2-(1+r)u-r)-2r^4(u^2+u+1)^2.
$$
Dividing by $r^4(u^2+u+1)^2$ gives
$uc((uc)^2-1)((c-1)u-1)(u+1)^2/(u^2+u+1)^2-2$.
The squared ratio is at most $4/9$ for $u\ge1$. All remaining factors in the product are positive and increasing in $u$. Their product at the right endpoint times $4/9$ is strictly below two. Thus the polynomial is negative, placing $u$ below the span-two root (the polynomial tends to positive infinity, and the root above one is unique by the cited theorem). The zero endpoint follows by straight walks. Applying the two linear bounds at the cell ends proves the stated certificate.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
