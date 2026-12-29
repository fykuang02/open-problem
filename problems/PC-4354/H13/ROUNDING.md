# Error bounds for physical window contractions

This note bounds the errors in `Strip.four` and `Strip.bare` in
`transfer.py` relative to the exact polar isometries and normalized
boundary of [CANONICAL.md](CANONICAL.md). These give the reference
windows of [REPAIR.md](REPAIR.md). Making the state stationary and
contracting the seam gates are separate steps.

For the calls in `groups` and `legs` the trace-norm error of **each**
$256\times256$ matrix is less than $8.47\,10^{-8}$, including the
external-creator cases. The absolute error of the bare energy of a
**whole 16-site cell** is less than $6.27\,10^{-8}$. All estimates are
deterministic.

## 1. Inputs and arithmetic

Write $\|\cdot\|$, $\|\cdot\|_F$ and $\|\cdot\|_1$ for the operator,
Frobenius and trace norms. The transfer uses real matrices. Denote a
stored site map emitting the physical site from right to left by
$V=\sum_p V_p\otimes|p\rangle$. The input checks give

$$
 \|V^\top V-I\|\le\epsilon=2^{-44},\qquad a=\sqrt{1+\epsilon},\qquad
 \|R_0-R_*\|_1\le\tau=10^{-10}.
$$

Here $R_0$ means the stored right matrix at the end of the window
and $R_*$ is the exact normalized reference environment there. In
particular $\|R_0\|_1\le 1+\tau$ without assuming positivity of the
rounded matrix. For a window crossing a cell boundary the later cell
supplies this environment. The left exterior acts as the identity for
exact isometries. No rounded contraction is performed in that exterior.

Each virtual charge block has dimension at most $m=222$ and each bond
has total dimension $B=2000$. For fixed $p$, $V_p$ has a single
charge shift. Each block row and each block column has at most one
nonzero block. Each closed physical operator is a signed partial
permutation of one charge shift, with at most four entries. This
includes $I$, parity $P$, $c$, $c^\dagger P^r$ and the double-occupancy
projector. An open site fixes a single signed matrix unit for each
child of the current word. Thus each environment for a given word has a
single charge shift by induction from the two boundaries. Its operator
norm is the maximum block norm and its trace norm is the sum of the
block trace norms. The offsets across cell boundaries preserve these
properties.

Use binary64 round-to-nearest with $u=2^{-53}$ and classical real
matrix products and dots. Each term is formed once and reduced by
ordinary additions in any binary tree, with fused multiply-add allowed.
This excludes lower precision kernels and fast algorithms combining
entries before multiplying. Negations, permutations, copies and
multiplication by small powers of two introduce no relative error. Put

$$
 \gamma=1.01(m+3)u,\qquad \sigma=1.01\cdot4u,\qquad
 \gamma_D=1.01(m^2+B+3)u .
$$

On a path with $k\le m^2+B+3$ roundings the product of relative factors
differs from one by at most $ku/(1-ku)\le1.01ku$. Applying this
to each summand and using
$\||A||B|\|_F\le\|A\|_F\|B\|_F$ (entrywise absolute values inside
the norm) gives

$$
 \|\operatorname{fl}(AB)-AB\|_F\le\gamma\|A\|_F\|B\|_F
$$

for inner dimension at most $m$. Adding at most four matrices costs
at most $\sigma$ times the sum of their Frobenius norms. The larger
constant $\gamma_D$ covers a dot of at most $m^2$ entries **per block**
followed by the sum of at most $B$ block results. A single sequential
dot over all blocks would require a different bound. Section 5 justifies
an absolute allowance for tiny numbers omitted in intermediate formulas.

## 2. Exact transfer norms for the stored maps

On the left take the maximum operator norm over words. For a fixed
operator $O$, the map is $L\mapsto V^\top(L\otimes O)V$ in a suitable
ordering of factors, of norm at most $a^2$ for $\|O\|\le1$. At an
open site each child has a unique parent, so the maximum has the same
bound.

On the right use

$$
 Z(R)=\left(\sum_w\|R_w\|_1^2\right)^{1/2}.
$$

A closed step is dual to the preceding left step, hence has trace-norm
multiplier at most $a^2$ on each word. For an open step, let $D_{pq}$
be the physical blocks of $D=V R_w V^\top$. Then

$$
 \left(\sum_{p,q}\|D_{pq}\|_1^2\right)^{1/2}\le \|D\|_1 .
$$

For $D=xy^\top$ the left side is
$(\sum_{p,q}\|x_p\|_2^2\|y_q\|_2^2)^{1/2}=\|x\|_2\|y\|_2$.
Apply the triangle inequality to a singular value decomposition.
Taking the square sum over parents gives the multiplier $a^2$ for
$Z$ also at an open step.

These estimates hold for errors as well as exact inputs. A closed
operator can depend on the existing word and its signs can depend
on both physical indices. A sign per open child has no cost.
Dropping structurally impossible children only reduces the bounds.
No small numerical entries are screened out.

## 3. Rounding a left or right step

### Left

Fix an output charge pair and a word. The computation sums up to four
signed terms $(X_p^\top M_{pq})Y_q$, where $X_p,Y_q$ are site blocks
at the two fixed right charges. Each $p$ and each $q$ occurs at most
once in this sum. Thus

$$
 \sum_p X_p^\top X_p\preceq a^2 I,\qquad
 \sum_p\|X_p\|_F^2\le ma^2
$$

and likewise for $Y_q$. Let $b$ be the maximum incoming operator norm.
The first product error $E_{pq}$ has Frobenius norm at most
$\gamma\sqrt m\,b\|X_p\|_F$. Concatenate the signed errors
horizontally and stack the corresponding $Y_q$ vertically. The latter
stack has norm at most $a$, so the **sum** of the propagated first
errors has Frobenius norm at most $\gamma m a^2 b$.

Set $h=1+\gamma\sqrt m$. The first rounded product has Frobenius norm
at most $h b\|X_p\|_F$. The second product errors sum in norm to at
most $\gamma h b\sum\|X_p\|_F\|Y_q\|_F\le\gamma h m a^2 b$.
The sum of norms of the resulting rounded products is at most
$h^2 m a^2 b$, since $1+\gamma\le h$. Hence the operator-norm error
per step is at most $\delta_L b$, where

$$
 a^2 m[(1+h)\gamma+\sigma h^2]<\delta_L=1.2\,10^{-11}.
$$

There is no factor for the number of virtual charge pairs because the
output still has one charge shift per word.

### Right

Fix an **input** charge pair of one word and write $r=\|M\|_1$
for the input block mass. The terms are $(X_p M)Y_q^\top$.
The same stack inequalities hold over distinct $p$ and distinct
$q$ at these fixed input charges. The first product error is at most
$\gamma r\|X_p\|_F$ in Frobenius norm. The first rounded product has
Frobenius norm at most $har$ by $\|X_p\|\le a$. Propagating the
first error and adding the second, the trace-norm error of one term
is at most

$$
 \sqrt m\,\gamma a r\big(\|X_p\|_F+h\|Y_q\|_F\big).
$$

For a closed step sum these bounds over the nonrepeating labels,
using $\sum_p\|X_p\|_F\le2\sqrt m\,a$. For an open step take the
square sum norm over all sixteen children instead, using
$(\sum_{p,q}\|X_p\|_F^2)^{1/2}\le2\sqrt m\,a$. Both procedures
give at most $2(1+h)m\gamma a^2 r$. Summing over input blocks by
the triangle inequality replaces $r$ by the incoming word mass.

For any closed output block there are at most four contributions,
since a given $(p,q)$ determines the input charge pair from the
output pair. Each rounded term has Frobenius norm at most $h^2a^2r$
by the two product bounds. Gathering the terms adds at most
$4\sigma\sqrt m\,h^2a^2 r$ per input block after summing the bounds
over output blocks. An open child has no such addition. Taking the
square sum norm over parents proves a step error at most
$\delta_R Z(R)$, where

$$
 a^2[2(1+h)m\gamma+4\sigma\sqrt m\, h^2]
 <\delta_R=2.4\,10^{-11}.
$$

## 4. Meeting the two sides

For a fixed left word $v$ and right word $w$ the exact meeting is a
Frobenius pairing over coincident blocks. Its absolute value is at most
$\|L_v\|\|R_w\|_1$. The rounding error in `close` is bounded by

$$
 \gamma_D\sum_k\|L_{v,k}\|_F\|R_{w,k}\|_F
 \le\sqrt m\,\gamma_D\|L_v\|\|R_w\|_1,\qquad
 \sqrt m\,\gamma_D<\delta_D=9\,10^{-11}.
$$

The omitted word pairs of unequal shift have exact zero pairing,
including for the rounded arrays. There are at most $16^2=256$ left
words from two open sites. On taking the Frobenius norm of the output,
the bound for the exact pairing acquires a factor at most
$\sqrt{256}=16$ times the maximum left norm times $Z(R)$.
The right words are already in $Z$. Reordering entries to a
$256\times256$ array leaves the Frobenius norm unchanged. Conversion
to trace norm costs at most another factor $16$. Thus use $K=256$
for a four-site output, or $K=1$ for one scalar without open sites.

With $n_L+n_R=n\le16$, the rounding error relative to exact arithmetic
on the **stored** maps and right input is bounded, up to the tiny
absolute allowance, by

$$
 K(1+\tau)\big[
 (a^2+\delta_L)^{n_L}(a^2+\delta_R)^{n_R}(1+\delta_D)
 -(a^2)^n\big]
 \le K\cdot1.0001\,(n_L\delta_L+n_R\delta_R+\delta_D).
$$

Indeed each step with exact multiplier $a^2$ and local error $\delta$
times the rounded input has rounded multiplier at most $a^2+\delta$.
Induction bounds its cumulative error by the difference of the two
products of multipliers. At the meeting expand the bilinear pairing
using one rounded side and then the other, and add the dot error on
the two rounded sides. This gives the displayed difference. The last
inequality follows by telescoping the factors, since
$(1+\tau)(1+10^{-9})^{17}<1.0001$.

## 5. Tiny numbers and range

One may use gradual underflow throughout. Even if tiny binary64
operands or results of magnitude below $2^{-1022}$ are flushed to
zero, an additional $2^{-950}$ absolute error per scalar operation
suffices when operands have magnitude at most $2^{30}$. This follows
by bounding each discarded operand times its partner and the
discarded result, including in a fused operation. Copies and sign
operations can use the same allowance. The input site norms and the
two incoming family norms are below $2$ by the bounds above,
inductively with the slack below. Each first matrix product has entries
of magnitude below $5$ by the norm bounds. Individual second products
are bounded by $10$ per entry. Even summing absolute terms in the
inner products, the four-way additions and the final dots over all
$Bm^2$ positions gives magnitudes below $2^{30}$, so overflow cannot
occur.

Here are loose counts to make the absolute slack explicit. A single
entry of a product or a meeting dot within one block uses fewer than
$2^{18}$ operations, and the amplification of absolute errors along
its sum tree is less than $2$. In a two-product term the first errors
can be multiplied by site entries of magnitude below $2$ and summed
over at most $222$ entries before the four-way addition. Consequently
$2^{-910}$ per output entry suffices for a local step or a meeting
including the sum over $2000$ blocks. There are at most $256$ words
on each side. Even summing over all $256B m^2$ step entries to bound
the family norm, or all $256^2$ meeting entries to bound the output
trace norm, costs less than $2^{35}$. Subsequent steps have multipliers
below $1+10^{-9}$, and one final pairing costs at most $2K$ per
side. Thus $10^{-200}$ per returned contraction more than covers these
effects through all sixteen steps and leaves the incoming norms
below $2$ as used above.

## 6. Changing stored inputs to reference inputs

There is a stronger norm estimate for this change because the signs
in `four` have a common representation on the full window. The
estimate does not require positivity of the external-creator matrix.

Write $p,q$ for the two open occupation strings and $r,s$ for the
complement strings. Denote the occupation parity bit by $e$ and the
sum modulo two of the open bits strictly before a closed position $j$
by $A_j(p)$ or $A_j(q)$. If there is a special position $d$, let
$t_j=[d<j]$, and otherwise set $t_j=0$. On a contributing word the
sum of the two total open parities is $1$ with a special position
and $0$ without one, by charge conservation. Thus the prefix rule
on the left and the suffix rule on the right give the same parity
exponent at each ordinary closed position,

$$
 A_j(p)+A_j(q)+t_j \pmod 2 .
$$

At $d$ the local matrix is $c^\dagger P^{1+A_d(p)+A_d(q)}$.
For a nonzero entry $e(r_d)=1+e(s_d)$ modulo two. The open signs
before $d$ give $(-1)^{A_d(p)}$, so the combined exponent there is

$$
 A_d(p)+e(s_d)(1+A_d(p)+A_d(q))
 =e(r_d)A_d(p)+e(s_d)A_d(q)+e(s_d)\pmod 2 .
$$

Accordingly the two sides of the window density can be conjugated
by the same diagonal sign matrix with entry
$(-1)^{\sum_j e(r_j)A_j(p)}$ on $(p,r)$. The remaining complement
operator is a tensor product of $P^{t_j}$ on ordinary closed sites
and $c^\dagger P$ at $d$ if present. Its norm is at most one. The
unmatched charge entries vanish in the full contraction as well.
This argument applies to the exact contraction for both choices
of inputs, which preserve all charge shifts.

Up to a transpose and permutations, the resulting operation on a
window density is unitary conjugation, multiplication by a contraction,
and a partial trace including the leftover virtual space. Each step
is trace-norm nonincreasing, also on non-Hermitian matrices, by
operator-norm duality. The spin flip is an exact signed permutation.
For a bare scalar the entire observable is already a product of
contractions.

Let $V_*$ be the polar isometry for a stored site. Singular values give
$\|V-V_*\|\le\epsilon/(1+\sqrt{1-\epsilon})$. Replacing a single
emission $X\mapsto VXV^\top$ changes its output in trace norm by at
most $(1+a)\|V-V_*\|\|X\|_1\le1.01\epsilon\|X\|_1$, also with other
sites carried along as spectators. Replacing the input first and
then telescoping the emissions on the normalized input costs at most

$$
 (a^2)^n(\tau+1.01n\epsilon)<1.01\,10^{-10}
 \qquad (n\le16).
$$

This is added once to a contraction. The factor $K$ from arithmetic
errors is unnecessary here.

## 7. Numerical budgets

The full sixteen-step allowance for four retained sites is less than
$1.23\,10^{-7}$ even if one uses $\delta_R$ at every step.
The actual supports have $n_L\le6$ and $n_R\le7$, so the bound is

$$
 256\cdot1.0001(6\delta_L+7\delta_R+\delta_D)
 +1.01\,10^{-10}+10^{-200}<8.47\,10^{-8}.
$$

In `bare` the on-site string and the hopping strings have
$n_L\le5$, $n_R=0$. Each scalar costs less than $1.51\,10^{-10}$
in arithmetic and $1.01\,10^{-10}$ for the input change. There are
$16$ on-site terms of weight $8$, and $(16+12)\cdot2$ hopping terms
of weight $2$ including spin. Their absolute weights sum to $240$.
Sharing a computed prefix does not affect the triangle inequality.
The outer accumulation of $72$ terms of magnitude at most $1.00001$
before weighting adds at most $1.01\cdot 73u\cdot240\cdot1.00001$
plus $10^{-200}$. Thus the total absolute error per cell is below

$$
 240(1.51+1.01)10^{-10}
 +1.01\cdot73u\cdot240\cdot1.00001+10^{-200}<6.27\,10^{-8}.
$$

Every numerical comparison can be checked with rational arithmetic.
The following standalone check uses $\sqrt{222}<15$ throughout and
rounds the scalar magnitudes in the final summation up to $1.0001$.

```python
from fractions import Fraction as F

u, eps, tau = F(1, 2**53), F(1, 2**44), F(1, 10**10)
c, m, s, B, a2 = F(101, 100), 222, 15, 2000, 1 + eps
g, gd, sigma = c*(m+3)*u, c*(m*m+B+3)*u, c*4*u
h = 1 + g*s
dl, dr, dd = F(12, 10**12), F(24, 10**12), F(9, 10**11)
assert a2*m*((1+h)*g + sigma*h*h) < dl
assert a2*(2*(1+h)*m*g + 4*sigma*s*h*h) < dr
assert s*gd < dd
assert a2**16*(tau + c*16*eps) < c*tau
v, tiny = F(10001, 10000), F(1, 10**200)
assert (1+tau)*(1 + F(1, 10**9))**17 < v
assert 256*v*(16*dr+dd) + c*tau + tiny < F(123, 10**9)
assert 256*v*(6*dl+7*dr+dd) + c*tau + tiny < F(847, 10**10)
assert v*(5*dl+dd) + tiny < F(151, 10**12)
assert 240*F(252, 10**12) + c*73*u*240*v + tiny < F(627, 10**10)
```
