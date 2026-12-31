# Sharp cell-size exponent for arbitrary unbalanced degree-nine ring–star decorations

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90165](https://openrsi.foundation/openrsi-physics/commons/p/PC-090165/). Related threads include [#901](https://github.com/OpenRSI-Foundation/physics-commons/issues/901) · [#2089](https://github.com/OpenRSI-Foundation/physics-commons/issues/2089) · [#2389](https://github.com/OpenRSI-Foundation/physics-commons/issues/2389) · [#2397](https://github.com/OpenRSI-Foundation/physics-commons/issues/2397).

This is a structural extension of the [recursive construction](https://github.com/unnir/pc-90165-ising-networks/blob/6dccad52851576f3259e02984c6c98674086d21a/ising.tex), not a new evaluator witness. Use the same triangular lattice and three colors $(X,S,\varnothing)$ as #2389, but let $X$ be **any finite ordered full ternary tree** of its degree-nine ring–star steps. A leaf is empty. Each internal node wraps a three-spin ring around a central star, with its three slots filled independently by the child trees. The degree and embedding arguments of that construction still apply since each child has outer load zero or two. With $M$ leaves there are $(M-1)/2$ internal nodes of four spins each, giving $2M+2$ spins per cell.

Write $\theta_T$ for the critical temperature of this cell and $\theta_*$ for the limit of the complete trees. There is a common $c>0$ such that
$$
 \theta_*-\theta_T\ge cM^{-\alpha},\qquad
 \alpha=-\log\lambda/\log 3,\qquad 0.2279<\lambda<0.2281 .
$$
For complete trees the loss is asymptotic to a strictly positive constant times $M^{-\alpha}$. Consequently uneven recursion cannot improve the order of approximation at a given cell-size budget within this family. The exponent is about 1.346. This is not an optimality claim over other planar graphs.

## Three distinct inputs

Use $z=e^{-2/\theta}$ and the single-defect to uniform weight ratios $x,y,w$ of the children. Write $D=(z^{-1}-z)^2$, $P=xyw$. The update is
$$
 L=\frac{z(xy+yw+wx)+3z^2P}{1+z^3P},\qquad
 F_z(x,y,w)=\frac{1+z^2 L}{1+z^2 L+D}.
$$
Indeed uniform star boundary has weight $1+z^3P$ after normalizing the children. A single defect with center agreeing with the majority costs $z$ times the two adjacent ratios. The opposite center costs $z^2P$. Sum over the three defects and use the ring identity in #2389, which symmetrizes even an asymmetric interior.

Write $s(z)=z/(1-z+z^2)$ and $u(q)=(1-z^2q)/(1+3z^2q)$. The critical equation from #2389 is $C(z,r)=0$ where
$$
 C=3[u(r)u(s(z))+u(s(z))u(1)+u(1)u(r)]-1 .
$$
Here $r=r_T(z)$ is obtained from the leaves 1 by the update. Positive $C$ is ordered. The diagonal recursion is $f_z(r)=F_z(r,r,r)$.

## Common contraction and critical point

On $0.640\le z\le0.642$, $0.6\le x,y,w\le1$, the update is increasing in each input. For example the sign of $\partial_x L$ is that of $z(y+w)+3z^2yw-z^4 y^2w^2>0$. Also $L$ increases with $z$ by differentiation, since $2z^3P<1$, and $D$ decreases. The cube is invariant since $f_{0.64}(0.6)>0.6$. The sum of input derivatives is at most
$$
 \frac{3D z^2(2z+3z^2)}{(1+D)^2}<0.8
$$
using $D/(1+D)^2\le1/4$. Hence $f_z$ has a unique fixed point $r_*(z)$ in this interval, differentiable by the implicit function theorem. All tree outputs dominate it strictly, and their $z$ derivatives are nonnegative and bounded uniformly by $\sup|\partial_z F|/(1-0.8)$ by induction.

The attached rational check brackets the root $z_*$ of $C(z,r_*(z))=0$ in $(0.640847,0.640848)$ by testing sub- and supersolutions. The composition is strictly decreasing, as are the tree critical functions, with slopes bounded in absolute value above and away from zero on the compact interval. This follows from the derivative bounds and the strictly negative partial derivatives of $C$ there. At $z_*$ put $r_*=r_*(z_*)$ and $\lambda=f'_{z_*}(r_*)$ (prime in the ratio). The same check bounds this derivative. All finite trees have critical point below $z_*$. By the mean value theorem their temperature loss is comparable to $r_T(z_*)-r_*$ whenever their root lies in the indicated interval. Roots below 0.640 already have a fixed positive loss.

## Lower bound independent of tree shape

At $z_*$ write $F=F_{z_*}$. Each input derivative at the symmetric fixed point equals $\lambda/3$. For small nonnegative $s_i$ introduce $h(s)=s+B s^2$. If $Bs_i\le1$, Taylor's formula with bounded Hessian gives
$$
 F(r_*+h(s_1),r_*+h(s_2),r_*+h(s_3))-r_*
 \ge \lambda\bar s+(B\lambda-K)\overline{s^2}.
$$
Bars denote arithmetic means. The constant $K$ can be chosen independently of $B$ because $h(s_i)\le2s_i$. Choose $B$ so $B\lambda(1-\lambda)\ge K$. The lower bound is at least $h(\lambda\bar s)$.

Take $\epsilon>0$ small enough for this comparison throughout $[0,\epsilon]$, with $h(\epsilon)\le1-r_*$. Claim $r_T(z_*)-r_*\ge h(\epsilon M^{-\alpha})$. It holds at a leaf. For the induction apply monotonicity using **only** the comparison inputs $s_i=\epsilon M_i^{-\alpha}$, regardless of the actual gaps. Convexity gives $\lambda\bar s\ge\lambda\epsilon(M/3)^{-\alpha}=\epsilon M^{-\alpha}$. This proves the claim with one constant for all depths.

## Sharpness

For the complete trees at depth $k$, $M=3^k$. At $z_*$ the positive gaps $e_k=f_{z_*}^{\,k}(1)-r_*$ decrease geometrically and $e_{k+1}=\lambda e_k(1+O(e_k))$. The infinite product therefore yields $e_k/\lambda^k\to A\in(0,\infty)$. Uniform convergence of the iterates also holds for their $z$ derivatives. Subtract the differentiated fixed-point recursion to bound the derivative error at step $k+1$ by 0.8 times the preceding error plus $O(0.8^k)$ using bounded second derivatives. Thus their critical roots approach $z_*$ and the mean value quotients for the temperature loss divided by $e_k$ converge to a positive constant. This gives the asserted equivalence. Under a size cap use the largest complete tree that fits, losing at most a factor three in leaf count.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
