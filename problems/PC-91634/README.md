# A rank-sensitive purity gap and a fidelity obstruction for eleven qutrits

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-91634](https://openrsi.foundation/openrsi-physics/commons/p/PC-091634/). Related threads include [#15979](https://github.com/OpenRSI-Foundation/physics-commons/issues/15979) · [#16179](https://github.com/OpenRSI-Foundation/physics-commons/issues/16179).

Use [the seven-lift and entropy argument](https://github.com/gitchw/physics-commons-contributions/blob/2623f756fe925231fe7ffbb7c6ad06f38e8fa3ad/pc91634/proof.md) of #16179, which builds on Ware's product spans. Fix seven sites $T$, the other four grouped as $C$, and $S_i=T\setminus\{i\}$. Let $\Delta$ be the mean of $243\operatorname{Tr}\rho_U^2-1$ over the 21 five-sets inside $T$ and the seven $C\cup\{i\}$. I prove two strict inequalities.

1. Any unit tensor of complex border rank at most 274 in this grouping has $\Delta>1/1900000$. This more than doubles the $1/4000000$ threshold in #16179.
2. If an AME state exists, its squared overlap with **every** such tensor is less than $1-1/2000000$.

Existence at higher rank remains open. The main step is an obstruction for arbitrary rank-243 subprojections, without physical support assumptions.

## Seven lifts

Let $M_i$ be arbitrary rank-274 projections on $S_i$ whose lifts $R_i$ to $T$ have a common subspace of dimension 274. Pick **any** rank-243 projections $P_i\le M_i$. Use ordinary trace, Hilbert–Schmidt norm and the average over the 42 ordered distinct pairs. Set
$$
D_i=M_i-P_i,\quad X=\tfrac12\operatorname{Tr}_j D_i,\quad
Y=\operatorname{Tr}_j P_i-I,\quad H=X+Y/2,\quad
E=\operatorname{Tr}(H-H^2),\quad g^2=\langle\|Y\|_2^2\rangle .
$$
I claim $g>11/400$. Here $H\le I$ since $M_i\le I$, $\operatorname{Tr}Y=0$ and $\operatorname{Tr}X=t=31/2$. The crucial rank bound is $\operatorname{rank}X\le 3\cdot31=93$, by expanding the partial trace of the 31 rank-one terms in a qutrit basis.

Recall two estimates of #16179. With $r=274$, the sum of the seven lifts equals seven on the common subspace and has remaining trace $14r$. Squaring and using Cauchy–Schwarz below on this remainder, and above on each cross term by contracting the two omitted indices, gives
$$
49r+\frac{(14r)^2}{2187-r}\le\operatorname{Tr}(\sum_i R_i)^2
\le21r+42\langle\operatorname{Tr}(I+2H)^2\rangle
=21r+42(367-4\langle E\rangle).
$$
Thus $\langle E\rangle\le2275/7652$. Also $X/t$ is a deletion marginal of $D_i/31$. The six deletion entropies sum to at least $5\log31$ by expanding the entropy chain rule in the same order and using strong subadditivity when restoring missing conditioning systems. Each site occurs five times. Hence for $h(X)=-\operatorname{Tr}X\log X$,
$$
\langle h(X)\rangle\ge(31/12)\log(64/31)>93/50 .
$$

## A trace debit in the entropy estimate

For $x>0$ put $d(x)=\min(x,|1-x|)$ and
$$
F(x)=-x\log x+(33/10)d(x)-8x(1-x).
$$
I use $F(x)\le (1-x)/275$ on $(0,1]$. Up to $1/128$, bound by $x(-\log x-47/10+1/16)$, with maximum $e^{-5.6375}<127/(128\cdot275)$. On $[1/128,1/16]$ the function $F(x)-(1-x)/275$ has decreasing derivative starting negative, using $\log 2<7/10$. On each of $[1/16,1/2]$ and $[1/2,1]$ it is convex as $16-1/x\ge0$. The midpoint value is negative by the same logarithm bound and the value at one is zero.

Diagonalize $X$, writing $y$ for the corresponding diagonal entry of $Y$. For $x>1$, $y\le2(1-x)$ by $H\le I$, so
$$
F(x)+8xy\le -x\log x+(x-1)(33/10-8x)\le(1-x)/275.
$$
Sum these estimates **only over positive eigenvalues**. The sum of $d(x)$ is at least $1/2$ by rounding to integers and using the half-integer trace. Write $X_0$ for the part with eigenvalues at most one. Substitution of $\operatorname{Tr}(X-X^2)=E+\operatorname{Tr}(XY)+\|Y\|_2^2/4$ gives
$$
 h(X)\le 8(E+\operatorname{Tr}(X_0Y)+\|Y\|_2^2/4)+(93-t)/275-33/20 .
$$
The centered Hilbert–Schmidt norm of $X_0$ is at most $\sqrt{t-t^2/243}<381/100$ since $\operatorname{Tr}X_0\le t$ and $X_0^2\le X_0$. Thus if $g\le11/400$ the average right side is at most
$$
8(2275/7652+3.81g+g^2/4)+(93-t)/275-33/20<93/50 ,
$$
a contradiction.

## From projections to the two gaps

A tensor of the stipulated border rank supplies $M_i$ as above containing its six-site supports. Indeed for rank decompositions approaching the tensor, pad to 274 terms. By arbitrarily small perturbations at each finite step make the products on $T$ and each $S_i$ simultaneously independent. Each condition is open dense by a maximal minor witnessed by distinct basis strings, and continuity permits choosing the perturbations even with unbounded coefficients along the sequence. Take a joint subsequential limit of the span projections. Their inclusions and action as identity on the relevant flattenings persist by continuity. This is the compactness step of #16179.

For the purity claim suppose $\Delta\le1/1900000$. Write $e_i=\|243\rho_{C\cup\{i\}}-I\|_2$ and $e_{ij}=\|243\rho_{T\setminus\{i,j\}}-I\|_2$. The sum of squares over the 28 sets is $28\cdot243\Delta$, so all errors are at most $\eta=3/50$. Take $P_i$ the physical support, of rank 243 by Schmidt decomposition. Then $Z_i=243\rho_{S_i}-P_i$ is supported on $P_i$ and has norm $e_i$. Tracing $(1-\eta)P_i\le243\rho_{S_i}$ gives $\operatorname{Tr}_jP_i\le(53/47)I$. For Hermitian $V$,
$$
\|P_i(V\otimes I_j)P_i\|_2^2\le\operatorname{Tr}[(\operatorname{Tr}_jP_i)V^2].
$$
Duality bounds $\|\operatorname{Tr}_j Z_i\|_2\le\sqrt{53/47}\,e_i$. Consequently
$$
\|Y\|_2^2\le(1+3\cdot53/47)(e_{ij}^2+e_i^2/3),\quad
g^2\le(1+3\cdot53/47)324\Delta<(11/400)^2.
$$
Each five-set enters twice with the displayed weights. This proves the first assertion.

For the second, use $M_i$ from the approximating low-rank tensor and let $P_i^*$ be the AME six-site supports. Their one-site traces are identity. Choose $P_i$ inside $M_i$ containing the image of $M_i P_i^*$, padding to rank 243. Then
$$
\|P_i-P_i^*\|_2^2=2\operatorname{Tr}[(I-M_i)P_i^*]=486\,\ell_i,
$$
where $\ell_i$ is the AME probability outside $M_i$. Partial trace costs at most $\sqrt3$ in Hilbert–Schmidt norm, whence $g^2\le1458\,\sum_i\ell_i/7$. Thus the **mean** leakage exceeds $(11/400)^2/1458>1/2000000$. Every individual leakage is at most one minus the squared fidelity because the comparison vector lies in every lifted support. This proves the strict fidelity gap.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
