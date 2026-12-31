# Twist moments of domino boxes with two even sides and one odd side via two path polynomials

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-8147](https://openrsi.foundation/openrsi-physics/commons/p/PC-008147/). Related threads include [#13073](https://github.com/OpenRSI-Foundation/physics-commons/issues/13073) · [#14744](https://github.com/OpenRSI-Foundation/physics-commons/issues/14744).

The target is the full twist polynomial $P(x)=\sum_t Z_t x^t$ of [PC-8147](https://openrsi.foundation/openrsi-physics/commons/p/PC-008147/). This is partial progress on its exact arithmetic. I determine the entire 2-primary Smith profile of the signed bipartite box matrix for **exactly two even sides**. It bounds Taylor coefficients at $-1$, and gives the exact valuation of the even-minus-odd count. It does not compute all the $Z_t$ in polynomial time.

I build on [#13073, §§1–2](https://github.com/TianyuCodings/physics-commons-solutions/blob/7f91fbbb591581d0fef1c106599ddb36fce555a7/PC-008147/SOLUTION.md) for the signed spectrum and prescribed edges and [Jianghao Zhang, #14744, §§2–5](https://gist.github.com/jianghao-zhang/0f1c60be251e202b7278f54437333c1d/b44cfd36880ce915febe2b8dec65f6f2b022e0bb#file-proof-md) for the integral moment method and the **all-even** Smith theorem. The odd direction here has repeated roots mod 2. I avoid diagonalizing it. The main step is to eliminate one even direction in the bipartite matrix itself and retain two cyclic tridiagonal blocks.

## Formula

Number coordinates from zero. Write $K$ for the matrix from odd to even cells with entry $(-1)^{\sum_{j<i}x_j}$ on an axis-$i$ adjacency and zero elsewhere. Use the parity correspondence as detailed in #14744, §2 (see also [Klivans and Saldanha](https://arxiv.org/abs/2007.08474) and [Milet and Saldanha](https://arxiv.org/abs/1410.7693)). Thus $\det K=\pm P(-1)$ with an overall calibration sign. Permuting axes only matters up to permutation, transpose or row and column signs, since signings with the same square products on a box are gauge equivalent by path integration.

Let $L,M$ be even, $N=2h-1$. Put $v=v_2$, normalized by $v(2)=1$, and let $V=LMN$. For $D=L,M$ take representatives of nonidentity $(D+1)$st roots of unity modulo inversion, in an unramified extension of the 2-adics. Replace each representative $z$ by $z+z^{-1}$ to form $\mathcal A_D$. Use lifted values unless a bar denotes reduction. Define
$$
 F_0(Y)=1,\quad F_1(Y)=Y-2,\quad F_j(Y)=(Y-2)F_{j-1}(Y)-F_{j-2}(Y).
$$
For each ordered $a\in\mathcal A_L,b\in\mathcal A_M$ put $u=a^2+b^2$. Include these two exponents:
$$
 e=v(F_{h-1}(-u)),\qquad e+v(u). \tag{1}
$$
Discard zeros, then fill the list to $V/2$ with zeros. This gives the exponents of all Smith factors of $K$ at 2, including the convention $h=1$ where the first factor is vacuous. All values in (1) are finite.

Here is an explicit residue rule. Write $\ell=v(h)$.

* If $\bar a=\bar b$, then $v(u)=1$. For $h$ odd, $e=0$. For $h$ even, $e=\ell+{\bf1}_{\bar a=1}$.
* Otherwise $v(u)=0$. Take $z+z^{-1}=(\bar a+\bar b)^2$ in the residue field or a quadratic extension, and let $r$ be the odd order of $z$. If $r\nmid h$ then $e=0$. If $r\mid h$, then
$$
 e=\ell+2+{\bf1}_{\bar a^2+\bar a\bar b+\bar b^2=0}. \tag{2}
$$

As an example take $L=M=2$ and $N=2^{j+1}-1$ with $j\ge1$. Then the only nonunit exponents are $j+1,j+2$. The binary nullity stays two but $v(P(-1))=2j+3$. In general, if the list is sorted $e_1\ge e_2\ge\dots\ge0$, then
$$
 v(P(-1))=\sum_i e_i,\qquad v([y^m]P(-1-y))\ge\sum_{i>2m} e_i. \tag{3}
$$
Indeed §3 of #14744 expresses twist by an integral quadratic polynomial on domino indicators. Expanding $(1+y)^t$ on these indicators uses products of at most $2m$ indicators for degree $m$, also for negative coefficients by integral binomial series. Each prescribed-edge signed sum is zero or a complementary minor up to sign. Its valuation is bounded below by the sum of the smallest exponents of the order of that minor, by Smith form and Cauchy–Binet. This also gives congruences among the $Z_t$ through their signed binomial moments. The gain over just binary nullity can grow with every side. For $L=M$ even and $h=2^j$, the $L/2$ diagonal pairs already contribute at least $L$ exponents of size $\ge j$.

## Integral reduction

Use the same unramified lifting setup as #14744. One may extend the residue field to contain all relevant odd-order roots. Simple roots lift uniquely by Hensel lifting. An unramified extension preserves the exponents because an integer Smith form still consists of invertible changes of basis and powers of the uniformizer times units.

Write $A_D$ for path adjacency and $J_D$ for the alternating diagonal starting with $+1$. The signed full operator is
$$
 H=A_L\otimes I\otimes I+J_L\otimes A_M\otimes I+J_L\otimes J_M\otimes A_N .
$$
Its even-to-odd block is $K^\top$. Each even direction splits integrally into two-dimensional blocks on which $A_D$ exchanges the two parities with weight $a$ and $J_D$ acts by their signs. Indeed the characteristic polynomial is $\prod_{a\in\mathcal A_D}(X^2-a^2)$ by the path recurrence. Residues of the squares are distinct units, so interpolation in $A_D^2$ splits off rank-two summands, preserving parity. On each one $A_D$ is an isomorphism between the two parity lines. Take the second basis vector to be the first acted on by $A_D/a$.

On a pair of such blocks let $B$ be the remaining two-direction operator with first weight $b$, so $B^2=I_2\otimes(b^2 I+A_N^2)$. Label its maps between the two total parities by $B_+,B_-$, according to source. Each parity space has dimension $N$. Ordering columns by first-coordinate parity and permuting rows, the map from full odd to full even has block form
$$
 \begin{pmatrix}aI&-B_+\\ B_-&aI\end{pmatrix}.
$$
Eliminating the upper-left unit block leaves, up to a unit, $a^2 I+B_- B_+$. On the selected parity each last coordinate has exactly one allowed second-coordinate parity, so this is exactly $uI+A_N^2$.

The two parity restrictions of $A_N^2$ are tridiagonal with off-diagonals one. Their characteristic polynomials are $F_{h-1}(Y)$ and $YF_{h-1}(Y)$, since the smaller has constant diagonal two and the larger has the same nonzero spectrum and one extra zero by the rectangular bipartite factorization. For $h=1$ the smaller is empty. Every nonempty tridiagonal block of size $k$ shifted by $u$ has a unit minor of size $k-1$ by deleting the last row and first column. Only the determinant can contribute a nonunit, giving (1). The sums are nonsingular because the lifted roots are algebraic roots of unity and in a complex embedding $u>0$ and $A_N^2$ is positive semidefinite.

## Evaluating the two exponents

Set $s=-u-2$ and let $V_i(s)$ be the trace polynomial $x^i+x^{-i}$ at $s=x+x^{-1}$. The recurrence gives
$$
 F_{h-1}(-u)=\frac{x^h-x^{-h}}{x-x^{-1}},\qquad F_{2j-1}(-u)=F_{j-1}(-u)V_j(s).
$$
These are polynomial identities after cancellation.

Equal residues imply equal lifts since the defining roots agree up to inversion and lift uniquely at odd order. Thus $u=2a^2$. Now $s$ is even, of valuation one unless $\bar a=1$, in which case the root has order three, $a=-1$ and $v(s)=2$. For odd $h$ the recurrence gives odd $F_{h-1}(-u)$. At the first doubling the factor $V_j(s)$ for odd $j$ has valuation $v(s)$ since it is an odd polynomial with linear coefficient $(-1)^{(j-1)/2}j$ by the trace recurrence. All subsequent factors have valuation one by $V_{2j}=V_j^2-2$. This proves the first case.

For distinct residues the trace $s$ is a unit. Take $x$ solving $x+x^{-1}=s$ with reduction $z$, possible since the reduced roots are distinct. The denominator is a unit. If $r\nmid h$, then $z^{2h}\ne1$. Otherwise
$$
 e=v(x^{2h}-1)=v(x^{2r}-1)+\ell.
$$
Indeed $x^r$ reduces to one, its square is one modulo four, odd powering keeps the valuation of the difference from one and each further squaring adds one. Let $\zeta$ be the odd-order lift of $z$ and put $c=w+w^{-1}$ for the unique square root $w$ of $\zeta$ of odd order. Then $\bar c=\bar a+\bar b$ and $\zeta+\zeta^{-1}=c^2-2$. Factoring $X^r-1$ and $X^r+1$, only the factors at $\zeta$ and $-\zeta$ respectively can be nonunits at $x$. Moreover the trace differences have the same valuations as the corresponding root differences because $z^2\ne1$. Hence
$$
 v(x^{2r}-1)=v(s-(c^2-2))+v(s+(c^2-2))
 =v(u+c^2)+v(u+4-c^2).
$$
For the first term use the spectral-sum calculation from #14744 §5 on the three even sides $L,M,r-1$. The value is one, plus one precisely when $\bar a\bar b+\bar b\bar c+\bar c\bar a=0$. For the second, dividing $u+4-c^2$ by two and reducing gives $\bar a\bar b$ since $(a+b+c)^2$ vanishes modulo four and $\bar c=\bar a+\bar b$. This is a unit. Equation (2) follows.

The script uses polynomial recurrences over a small finite field and, independently, elimination on the signed matrices themselves modulo a fixed power of two. Its range is only a check on the general proof.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
