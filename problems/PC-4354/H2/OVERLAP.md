# Nine independently number-projected pair factors

We combine the two positive terms in [the one-body bound](WICK.md)
with the site determinants of [the AGP proof](AGP.md). Put
$h_0=1.911$, $\beta=0.2068$. For any product of $m$ AGPs on orthogonal
one-particle subspaces with a filled core and empty spectators,
$$
 \boxed{\quad 8\delta\le h_0(R+T)+8m\beta .\quad}              \tag{1}
$$
The estimate uses one number projection per factor. No restriction
is placed on the number of pair labels within a factor.

## The overlap on one factor

Use the pair labels, occupations $p_i$, $q_i=1-p_i$,
$t_i=\sqrt{p_iq_i}$, increments $\delta_i$, and principal matrices
$W,L$ in AGP.md for one nondeterministic factor. In particular
$\sum_i\delta_i=2$ and each $\delta_i$ lies in $[0,1]$.
Let $P_i$ be the rank-two projection onto its canonical orbital pair.
Define
$$
 \rho_i=\min\{13/20,\sqrt{p_i/q_i}\},\quad w_i=t_i\rho_i,\quad
 v_i=t_i\sqrt{1-\rho_i^2},\quad F=\sum_i w_i P_i.
$$
Here $w_i\le p_i$. In particular $0\le F\le G_b=\sum_i p_i P_i$.
For any Hermitian $F$, the on-site block of $F+\widetilde F$ is
$(\operatorname{Tr} F_x) I_2$ by the spin flip. Retaining only the
on-site blocks of its squared Hilbert-Schmidt norm gives
$$
 \operatorname{Tr} F^2+\operatorname{Tr} F\widetilde F
    \ge \sum_x(\operatorname{Tr}F_x)^2
    \ge 4\sum_x\det F_x=4 w^T W w .
$$
The last identity is the polarization of the two-by-two determinant
used in (4) of AGP.md, including $W_{ii}$. Since
$\operatorname{Tr} F^2=2\|w\|^2$, positivity of the traces of products
of positive matrices gives
$$
 T_b:=\operatorname{Tr}G_b\widetilde G_b\ge
 \operatorname{Tr} F\widetilde F\ge4 w^T Ww-2\|w\|^2.          \tag{2}
$$
Summing $T_b$ over factors costs at most $T$, since the omitted cross
terms and the core contributions are nonnegative.

## A scalar inequality for two labels

For distinct labels $i,j$ let $c$ be minus their occupation covariance,
$g$ their nonnegative pair transfer and $h_{ij}=g-t_i t_j$ as in AGP.md.
We claim
$$
 c+h_{ij}\le h_0(w_i w_j+v_i v_j/2)+\beta\sqrt{\delta_i\delta_j}. \tag{3}
$$
Here and below $h_{ij}$ is distinct from the momentum parameter $h$.
Set
$$
 a=p_i p_j,\quad d=q_i q_j,\quad M=\max(a,d),\quad l=\min(a,d),
 \quad t=t_i t_j=\sqrt{Ml},\quad r=1-M-l,\quad
 K=h_0(\rho_i\rho_j+\tfrac12\sqrt{(1-\rho_i^2)(1-\rho_j^2)}).
$$
Thus $g^2=t^2+rc+c^2$ and the first term on the right of (3) is $Kt$.
If $c=0$ the left side vanishes. Otherwise $c\le l$ by the two joint
probabilities and $c\le t\sqrt{\delta_i\delta_j}$ by (2) in AGP.md.
Hence $x=t^2/c\ge M$ and $t/x\le\sqrt{\delta_i\delta_j}$.
Multiplying $c+g-t\le Kt+\beta t/x$ by $x/t$ reduces it to
$$
 \sqrt{x^2+r x+t^2}\le (1+K)x+\beta-t.
$$
The right side is positive since $x\ge M\ge t$. Square and subtract,
writing $z=x-M\ge0$. The polynomial to certify is
$$
 A z^2+B z+C,\qquad
 J=(1+K)M+\beta-t,\quad A=K(2+K),\quad
 B=2(1+K)J-1-M+l,\quad C=J^2-M.
$$
Here $M^2+rM+t^2=M$. Sufficient conditions are $C\ge0$ and either
$B\ge0$ or $B^2\le4AC$, since $A>0$. These conditions are checked
over the entire closed probability square in [check_overlap.py](check_overlap.py).
At probability one use $\rho=13/20$ by continuity. The two $\rho$
values are nondecreasing functions of their probabilities. The
expression defining $K$ is concave in each $\rho$ separately, so its
minimum over a rectangle is bounded below by the minimum at the
four corners of an enclosing rectangle. We use
$$
 J\ge\beta+KM+(M-l)/2
$$
by the arithmetic-geometric mean. Lower bounds on $J,K,A,B,C$ thus
suffice. In particular, a negative lower bound for $B$ needs its
square tested only when it is used to cover negative values of $B$.
The grid unit is $2^{-36}$. Products, square roots and caps are
rounded outward by integer division and integer square roots. The
script subdivides failed boxes into four closed children. All 14,875
leaves passed, to maximum depth 14. No regularity at $c=0$ is needed.
An [independent check](audit_overlap.py) bounds both sides directly
at fixed $x$, using a lower bound for $M$ as the start of the
half-line. It checks 5,371 leaves without the endpoint cancellation
in $C$ or the separate concavity argument.

## Summation and energy

Use $Y=W-L$. It is entrywise nonnegative with zero diagonal. Since
$L$ is positive semidefinite and $W$ is symmetric, nonnegative and
has row sums at most one, $u^T Y u\le u^T W u\le\|u\|^2$.
By (5) in AGP.md and $c\le h_{ij}$, the contribution $\delta_b$
of this factor satisfies
$$
 \begin{aligned}
 8\delta_b
 &\le4\sum_{i\ne j}Y_{ij}(c_{ij}+h_{ij})\\
 &\le4h_0 w^T Ww+2h_0\|v\|^2+4\beta\sum_i\delta_i\\
 &\le h_0(T_b+2\|w\|^2+2\|v\|^2)+8\beta
 =h_0(T_b+R_b)+8\beta .
 \end{aligned}
$$
Here $c_{ij}$ denotes $c_{ij}^r$ of the factor. The ordered sum counts
both orientations. Summing proves (1), with deterministic factors
omitted. Limits follow by continuity. With the witness $h=1.91196889$
and $y=10.27142544$ of [WICK.md](WICK.md), $h>h_0$ and
$$
 E/V\ge B(h,b;7/8)-8m\beta/256 .
$$
For $m=1$ the lower bound is strictly above $-0.708281$.
For $m\le9$ it is strictly above $-0.759981$, compared with the H2
energy target $-0.7601$. The number nine is sufficient for this
exclusion. The [refined overlap bound](TEN.md) goes one factor further.
