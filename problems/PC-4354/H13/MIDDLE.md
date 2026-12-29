# Staggered second layer and the cost of shared bonds

Work first in the actual stationary state after the first layer.
All gates below are the exact charge-block polar factors in the
[main proof](README.md). In the order of columns along a seam write
$O,X,Y,Z$ for four consecutive columns, each containing two edge
sites in top, bottom order. The first layer has one gate on $O,X$
and one on $Y,Z$. The second layer acts on $X,Y$. Repeat with
origins $r=0,2$ modulo four. This covers every edge site once in
each layer. The second window, with $r=2$, uses the two first-layer
gates in reverse sequence. The order of sites within each gate is
unchanged.

## 1. Local energy and the overlap inequality

For a single second-layer gate $V$, let $J(V)$ be the energy of
the following terms with **only this gate** added to the first layer.

* Four site terms and four internal bonds in $X,Y$ form $H_C$.
* Eight bonds go out from $X,Y$. Each of the four sites has a
  horizontal neighbor in $O$ or $Z$ and one neighbor inward in its
  strip. Both spins are included.

Use the matrix units of the center $C=(T_1,B_1,T_2,B_2)$.
In the state before this gate, define
$$
 R_{pq}=\langle E_{pq}\rangle,\qquad
 M_{i,pq}=\sum_{d\sim i,\ d\notin C}
                \langle c_d^\dagger E_{pq}\rangle.
$$
Here $i$ runs over the eight central modes. The neighbors $d$
have its spin. With $A:B=\sum A_{pq}B_{pq}$, reality gives
$$
 J(V)=(V^\top H_C V):R -2\sum_i(V^\top c_i V):M_i .
$$

The sum of $J(V)-J(I)$ over all second-layer gates counts each
one-end change exactly once. The only missing terms are the mixed
changes on horizontal bonds joining **different** second-layer
gates. Put $D_i=V^\top c_i V-c_i$ on the gate of $i$. It is odd.
For neighbors in disjoint gates the missing term at fixed spin is
$$
 -D_i^\dagger D_j-D_j^\dagger D_i
 =D_jD_i^\dagger+D_iD_j^\dagger
 \ \le\ w_iD_iD_i^\dagger+w_jD_jD_j^\dagger .
$$
The equality uses the CAR on disjoint supports. For positive
$w_iw_j=1$ the difference is
$(\sqrt{w_i}D_i-\sqrt{w_j}D_j)
(\sqrt{w_i}D_i-\sqrt{w_j}D_j)^\dagger$. Every mode belongs to
exactly one such horizontal bond. Take the weights in site order
with up first,
$$
 (3/2,2/3,\ 2/3,3/2,\ 2/3,3/2,\ 3/2,2/3).
$$
The four modes at either end pair with the other four in the
neighboring gate. On spin-exchanged seams exchange the weights
with the spins. Hence an upper bound on the total second-layer
change per cell is the sum for the two origins of
$$
 G_r=J(V_r)-J(I)+P(V_r),\qquad
 P(V)=\sum_i w_i(D_iD_i^\top):R .
$$
The bound holds already at operator level before any window
approximations. It uses no independence assumption about adjacent
gates. This reduces the required first-layer support from six
columns to four. The interior rows of each width-four strip are
untouched by seam gates, so there are no mixed changes between
different seams.

## 2. Computing the center and exterior matrices

The exact expectation of every central term above needs only
the edge density of each strip on four consecutive columns. For
an inward neighbor replace the density on its strip by the matrix
with a creator inserted, as in [TRANSFER.md](TRANSFER.md). The
following gives the signs and contractions of [middle.py](middle.py).

After the first layer, work in order $O,X,Y,Z$. Split each central
matrix unit as $E_{xx'}\otimes E_{yy'}$ on $X,Y$ in this order.
For each outer factor $A$ on $O$ and $B$ on $Z$, pull back
$$
 A\otimes E_{xx'},\qquad E_{yy'}\otimes B
$$
by the respective first-layer gates. To do so, first permute
their **output** sites from row to column order by the middle
transposition with fermionic sign. Their inputs stay in row order.

| Output | $A$ | $B$ | Extra operation |
|---|---|---|---|
| $R$ | $I$ | $I$ | none |
| Neighbor in $O$ | $c^\dagger P_O$ | $I$ | none |
| Neighbor in $Z$ | $I$ | $c^\dagger$ | multiply rows of the result by $P_X P_Y$ |
| Inward neighbor | $P_O$ | $I$ | use one strip matrix with a creator |

For example, on a contributing exterior entry the central matrix
unit is odd, so its embedding has the string $P_O$. For a creator
in $Z$ its own string cancels $P_O$ and leaves $P_XP_Y$ on the
left of the matrix unit. For the inward case one has the product of
the external creator with this embedded unit. The creator commutes
with both even gates. If it belongs to the bottom strip, its
embedding in top-then-bottom order has an extra top parity. This
acts on the bra of the top four-site matrix. One can restrict
each strip to its four edge sites and the one inward site if
present before ordering the strips. Evenness makes this restriction
compatible with the product. In particular spectators do not give
additional strings.

Write $t,b$ for input pairs in the left gate and $u,v$ for those
in the right gate, top then bottom. A word is an ordered pair of
basis indices, one bra and one ket. Denote the words by
$i=(t,t'),j=(b,b'),k=(u,u'),l=(v,v')$. Let $L_{xx',ij}$ and
$Q_{yy',kl}$ be the two pulled-back arrays. If $T_{ik},W_{jl}$
are the top and bottom strip matrices with their entries regrouped,
the joint output is
$$
 \sum_{ijkl} L_{xx',ij}Q_{yy',kl}T_{ik}W_{jl}
             (-1)^{|b||u|+|b'||u'|}.
$$
Apply the extra signs from the table and the bottom insertion rule
when appropriate. The displayed exponent comes from changing
$t,u,b,v$ into $t,b,u,v$ on each side. It equals
$|b|(|u|+|u'|)+(|b|+|b'|)|u'|$ modulo two. Each parenthesis is
constant on a fixed charge-difference block. This explains the
two sign tests in the join.

Charge differences of two-site words are stored as eight times
the up difference plus the down difference. There are 25 groups
of at most $\binom42^2=36$ words each. The output charge difference
on $X$ equals the sum of the two input differences minus that of
$A$, and likewise on $Y$. The top and bottom differences sum
separately to zero except on the strip with the creator, where
the sum is minus its spin charge. These tests cannot alias because
the down component in the tested equalities differs by at most
seven. All dropped terms vanish by charge. Regrouping the entries
to restore row and column coordinates costs no sign.

## 3. Rounding on fixed inputs

Assume the arithmetic model of [CANONICAL.md](CANONICAL.md).
Write $a=1+10^{-10}$ for the gate norm bound,
$t=1+8.5\cdot10^{-8}$ for the input trace norm bound,
$b=1.00001$ and $\gamma_n=nu/(1-nu)$ with $u=2^{-53}$.
The matrices with an inserted creator also have trace norm at most
$t$ by [ROUNDING.md](ROUNDING.md), §6.

For a pull, regroup the output rows of the gate as a matrix
$D$ of size $16\times4096$ indexed by the exterior output against
all other indices. Then $\|D\|_F\le16a$, and
$DD^\top\preceq16a^2 I$ by taking a partial trace of the gate
times its transpose. The pull is a rearrangement and restriction
of $D^\top A D$. The matrix $A$ (or $B$ for the other side)
is a signed partial permutation. Thus the exact kernel has
Frobenius norm at most $64a^2$, and the product error is below
$\gamma_{16}256a^2+10^{-200}<5\cdot10^{-13}$. Multiplication by
the signed partial permutation is exact. The entire stored pull
has Frobenius norm at most $k=64.01$.

In a join the absolute-value contraction, even before removing
charge-forbidden terms, is a product of rearranged $|L|$,
$|T|\otimes|W|$ and $|Q|^\top$. Its Frobenius norm is bounded by
the product of the four Frobenius norms. This also bounds the
termwise absolute expansion of the actual sum. On a monomial path,
the three products have inner dimensions at most $36,36,1296$.
At most $25^2$ contributions are added at a fixed result entry.
Therefore an allowance for the Frobenius error of one join is
$$
 (\gamma_{2200} k^2 + 2k\cdot5\cdot10^{-13})t^2+10^{-12}
 < e_J=1.5\cdot10^{-9}.
$$

An exact join on these inputs has trace norm at most $a^4t^2$.
Indeed, take a tensor product of the two strip matrices, permute
both sets of indices with signs, apply the two gates on both sides,
multiply by outer operators of norm at most one and take a partial
trace. Each extra parity is an isometry on its index. Transposes
preserve trace norm, and partial trace is contractive also for the
odd matrices by operator norm duality. The charge restriction
is exact. Thus a computed single join has Frobenius norm below $b$.
Adding the two joins for each exterior matrix introduces at most
$4ub$ additional Frobenius error apart from underflow.
Since $a^4t^2+e_J+4ub+10^{-12}<b$, the computed sum has
Frobenius norm at most $2b$.

The Frobenius norms of $H_C$ and a single annihilator are at most
640 and 16, respectively. For the arithmetic in the final scalar
use absolute values, with $\||H_C|\|\le40$ by row and column
sums and $\||c_i|\|=1$. As in [BASE.md](BASE.md), the two
length-256 products and two-axis sum including scalar additions
cost at most 1100 factors. The total error of **one** $J$ is below
$$
 (640+32\cdot16)a^2e_J +32\cdot16a^2\,4ub
 +\gamma_{1100}(16a)^2\,72\cdot2b+10^{-12}
 <2.4\cdot10^{-6}.
$$

For the penalty, the integer displacement check implies
$\|D_i\|\le(1+a)0.14<0.30$ even on the raw gate.
Thus $\|D_iD_i^\top\|_F\le16(0.30)^2<2$.
A path in the absolute expansion has at most
$2(512+1)+256+511<2200$ rounding factors. The absolute matrix
for a difference has Frobenius norm at most $(16a)^2+16$.
The penalty weights are applied to the binary64 scalar results
as exact fractions, with sum $26/3<9$. The total arithmetic
error in $P$ is less than
$$
 9[2e_J+\gamma_{2200}((16a)^2+16)^2 b+10^{-12}]
 <5\cdot10^{-7}.
$$

For the additive underflow reserves, each stage above has fewer
than 16 successive layers of products, sums or permutations,
counting one dot as one layer. The largest sum length is 1296.
All entries and partial sums within a stage are below $2^{24}$
by the displayed absolute bounds (for the pull use $256a^2$).
For inputs bounded by $2^{25}$, each layer amplifies a maximal
absolute entry perturbation by less than $2^{40}$ and adds at
most $2^{13}2^{-1074}$ per output from tiny results. The product
of relative factors along a path within one such layer is below
two. Even multiplying the resulting maximum error by $2^{24}$
to cover every Frobenius conversion keeps it below $10^{-200}$
per stage for the pull, join and scalar evaluations separately
using their actual depths of at most eight product or summation
layers. For the final scalar accumulation of $J$ one may count
the eight successive subtractions separately, still giving less
than $10^{-12}$ by the 16-layer bound. The scalar expressions
in [budget.py](budget.py) include the indicated reserves.
