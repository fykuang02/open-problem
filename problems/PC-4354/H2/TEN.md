# Ten independently number-projected pair factors

For $m$ orthogonal AGP factors, with the conventions and optional
filled and vacant spectators of [AGP.md](AGP.md), we prove
$$
 \boxed{8\delta\le h_0(R+T)+8m\beta,\qquad
        h_0=1.911,\quad \beta=0.183.}                         \tag{1}
$$
Here $\delta=\sum_x\det G_x-\langle D\rangle$ and $R,T$ are the
nonnegative one-body terms in [WICK.md](WICK.md). At $n=7/8$ on
the $16\times16$ torus with $U=8$, (1) implies
$E/V>-0.759006$ for $m\le 10$. For one factor it gives
$E/V>-0.707538$. The key change to [OVERLAP.md](OVERLAP.md) is to
allow an auxiliary weight $w_i$ to exceed the natural occupation $p_i$.
We bound the resulting error using overlaps of the canonical
orbital pairs with their time reversals.

## 1. Cost of enlarging the weights

Use one nondeterministic factor $b$, its canonical rank-two projections
$P_i$, $G_b=\sum_i p_iP_i$ and $T_b=\operatorname{Tr}G_b\widetilde G_b$.
The tilde includes the sublattice sign as in WICK.md. For arbitrary
$0\le w_i\le 2p_i$ put
$$
 F=\sum_i w_iP_i,\qquad e_i=\tfrac13(2w_i-p_i)_+^2,\qquad
 H_{ij}=\tfrac12\operatorname{Tr}(P_i\widetilde P_j),
 \qquad a_+=\max(a,0).
$$
The matrix $H$ is entrywise nonnegative, with row and column sums at
most one by orthogonality and $\operatorname{Tr}P_i=2$. For every
pair of labels, including equal labels,
$$
 w_iw_j-p_i p_j\le\tfrac12(e_i+e_j).                         \tag{2}
$$
If the left side is positive then both $2w_i>p_i$ and $2w_j>p_j$
because $w_k\le 2p_k$. In this case apply
$$
 3(w_iw_j-p_i p_j)
 =(2w_i-p_i)(2w_j-p_j)-(2p_i-w_i)(2p_j-w_j)
$$
and bound the first product by half the sum of the squares. Otherwise
(2) is immediate. Consequently
$$
 \operatorname{Tr}F\widetilde F-T_b
 =2\sum_{ij}H_{ij}(w_iw_j-p_i p_j)\le 2\sum_i e_i .
$$
The Hilbert-Schmidt estimate for $F+\widetilde F$ in OVERLAP.md
applies to every Hermitian $F$. Thus with the same $W$ as in AGP.md,
$$
                 4 w^T Ww\le T_b+2\sum_i(w_i^2+e_i).          \tag{3}
$$

## 2. Choice of weights and the scalar inequality

For $p\in[0,1]$ define
$$
 u=\sqrt{p/(1-p)},\qquad
 \gamma(p)=
 \begin{cases}
  7/8,&11/16\le p\le59/64,\\
  7/10,&\text{otherwise},
 \end{cases}\qquad
 \rho(p)=\min(2u,\gamma(p)),\qquad
 \sigma(p)=\sqrt{1-\rho(p)^2-(2\rho(p)-u)_+^2/3}.
$$
At $p=1$ take $u=+\infty$, so the positive part vanishes.
Nonnegativity of the radicand on both branches is part of the
integer check below. With $t_i=\sqrt{p_i(1-p_i)}$ use
$$
 w_i=t_i\rho(p_i),\qquad v_i=t_i\sigma(p_i).
$$
Then $w_i\le 2p_i$ and $w_i^2+v_i^2+e_i=t_i^2$, including
the endpoints. For the negative covariance $c$, corrected transfer
$h_{ij}$ and increments $\delta_i$ of AGP.md, the required estimate is
$$
 c+h_{ij}\le h_0(w_iw_j+v_iv_j/2)+\beta\sqrt{\delta_i\delta_j}. \tag{4}
$$
Use the scalar reduction of OVERLAP.md with the new coefficient
$$
 K=h_0\left(\rho(p_i)\rho(p_j)+\tfrac12\sigma(p_i)\sigma(p_j)\right).
$$
In detail, let $M,l$ be the larger and smaller of $p_i p_j$ and
$(1-p_i)(1-p_j)$, and $t=t_i t_j=\sqrt{Ml}$. For $c>0$, the bounds
$c\le l$ and $c\le t\sqrt{\delta_i\delta_j}$ imply that
$x=t^2/c\ge M$ and $t/x\le\sqrt{\delta_i\delta_j}$. As
$(h_{ij}+t)^2=t^2+(1-M-l)c+c^2$, it suffices to show
$$
 \sqrt{x^2+(1-M-l)x+t^2}\le (1+K)x+\beta-t
 \quad\text{for all }x\ge M .
$$
For $c=0$ the left side of (4) is zero. The right side of the
square-root inequality is positive since $x\ge M\ge t$.
With $J=\beta+KM+M-t$, the squared difference of right and left sides
is $Q(x-M)^2+L(x-M)+C$, where
$$
 Q=K(2+K),\qquad L=2(1+K)J-1-M+l,\qquad C=J^2-M.
$$
It is enough that $C\ge0$ and either $L\ge0$ or $L^2\le4QC$.

## 3. Integer check

Run [check_ten.py](check_ten.py) with Python 3. The two probabilities
range over the full closed unit square. Subdivision continues until
each interval lies in a single closed cap branch and the inequalities
pass. At a shared endpoint both cap choices are checked. The proof
uses no continuity across a cap change.

The unit is $1/S=2^{-36}$. On a fixed branch, $u$ and $\rho$ are
nondecreasing, so endpoint floor divisions and integer square roots
give a lower bound on $u$ and both bounds on $\rho$. In the formula
for $\sigma^2$ put the lower bound on $u$ and the upper bound on
$\rho$ into both subtractions, rounding the division by three up.
This gives a lower bound on $\sigma^2$ in units of $1/S^2$.
After checking its sign, a floor square root gives a lower bound
on $\sigma$. Lower bounds on the two nonnegative functions give
a lower bound on $K$.

For enclosures $M\in[M_-,M_+]$, $l\in[l_-,l_+]$ obtained by
endpoint products, the program uses
$$
 M-t\ \ge\ \max\left(0,\frac{M_--l_+}{2},M_--\sqrt{M_+l_+}\right).
$$
The middle entry follows by the arithmetic-geometric mean inequality.
The last entry uses an upward square root and helps when $l$ is
small. These give lower bounds on $J,Q,L,C$ with all polynomial
coefficients in units of $1/S^2$. When the lower bound on $L$ is
negative, its square bounds $L^2$ for any negative $L$ in the box.
All 15,229 leaves pass at maximum depth 17.

The [second verifier](audit_ten.py) uses a direct comparison at
fixed $x$ on the enlarged half-line with lower endpoint
$\max(\inf p_i p_j,\inf q_i q_j)$. It starts from nine rectangles
and bisects the longer side. For either fixed cap $\gamma$,
$\sigma^2=1-7u^2$ up to $u=\gamma/2$ and is nondecreasing thereafter.
Thus each interval can use a lower bound at the point closest to
this transition. All 5,443 leaves pass at maximum binary depth 32.

## 4. From one factor to the energy

Use $Y=W-L_{\rm pair}$ with $L_{\rm pair}$ the real Gram matrix of
site minors called $L$ in AGP.md. As in OVERLAP.md, $Y$ is entrywise
nonnegative, has zero diagonal, and satisfies
$a^TY a\le a^TW a\le\|a\|^2$. From (4), (3) and
$\sum_i\delta_i=2$ in the factor,
$$
 \begin{aligned}
 8\delta_b
 &\le 4\sum_{i\ne j}Y_{ij}(c_{ij}+h_{ij})\\
 &\le 4h_0 w^TWw+2h_0\|v\|^2+8\beta\\
 &\le h_0\left(T_b+2\sum_i(w_i^2+v_i^2+e_i)\right)+8\beta\\
 &=h_0(T_b+R_b)+8\beta .
 \end{aligned}
$$
Summing gives (1) since deficits and $R_b$ add, while $\sum_b T_b\le T$.
Deterministic factors contribute no deficit. The bound extends to
norm limits at fixed factor count. With $h=1.91196889>h_0$ and
$y=10.27142544$ in [check_energy.py](check_energy.py), we obtain
$$
 E/V\ge B(h,b;7/8)-8m\beta/256 .
$$
The program checks the comparison against $-0.7601$ by rational
arithmetic. The energy bound also holds for convex mixtures of these
states at the stated filling. This excludes the indicated class
independently of the annulus test. It leaves unrestricted states open.
