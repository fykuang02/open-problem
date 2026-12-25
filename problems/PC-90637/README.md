# Complete localization of the cubic box model at every disorder amplitude at least 45

**Partial result for PC-90637.** For the hopping and box normalization of [#5051](https://github.com/OpenRSI-Foundation/physics-commons/issues/5051), I get a fractional moment bound with exponent $s=4/5$ at **all** energies and all $\lambda\ge45$ (full width $W\ge90$). This improves 47.8 in [Qian and Yu, #5476](https://github.com/OpenRSI-Foundation/physics-commons/issues/5476) but leaves the requested 25 open.

I use their [two-site Schur framework](https://github.com/QingyunQian/OpenProblemHunter/blob/1a40dab4960ac0e16e62a4f5b2f3d91f01f64bae/problems/PC-090637-result/proof.md). Two changes are important. Allocate the outgoing value **in proportion to the absolute values** of the neighboring column, so cancellation contributes to the gain. Average the displaced-pole loss over multiple levels of the conditional integral. Displacement and cancellation must be combined since the effective hopping can be arbitrarily close to zero.

## 1. Outgoing estimate

Work on any finite induced subgraph with real energy $E$ and $G=(H-E)^{-1}$. All minors obtained by site deletion are invertible almost surely by the leading diagonal monomial and absolute continuity. Write $V_x=\lambda\omega_x$ and denote deletion by superscripts. Put $p=1-s=1/5$, $A=\lambda^{-s}/p$,
$$
 f(h)=\frac p2\int_{-1}^1|v-h|^{-s}\,dv
 =\frac{(1+|h|)^p+\operatorname{sgn}(1-|h|)|1-|h||^p}{2}.
$$
It decreases with $|h|$ from one to zero. For a target $w$ at graph distance at least two from $x$, put $g_y=G^x(y,w)$ for neighbors $y$ of $x$, $S=\sum_y g_y$ and $D=\sum_y|g_y|$. Then $G(x,w)=-G(x,x)S$. For $D>0$ allocate $|S|^s$ to neighbors using fractions $|g_y|/D$. Since $D\ge |g_y|+|S-g_y|$, each allocation is at most
$$
 |g_y|^s\phi(S/g_y),\qquad
 \phi(v)=\frac{|v|^s}{1+|v-1|}.
$$
Zero entries cost nothing, including the case $D=0$. We have $\phi\le1$. For $v\ge1$ it is $v^{-p}$, on $[0,1]$ it increases, and on the negative half-line its maximum is $\phi(-8)<0.54$.

Condition for this individual allocation on all sites except $x,y$. The Schur complement of these two sites is
$$
 \begin{pmatrix}V_x-a&t\\ t&V_y-d\end{pmatrix}.
$$
All parameters here are real. With $u=V_y-d$,
$$
 G(x,x)=(V_x-a-t^2/u)^{-1},\qquad
 g_y=B/u,\quad S=C+tB/u,\qquad
 B=-\sum_{j\sim y,\,j\ne x}G^{xy}(j,w).
$$
Indeed, in the depleted column outside $x,y$, eliminating $y$ leaves the twice-depleted column minus the twice-depleted inverse times the hopping vector to $y$ times $g_y$. On summing at neighbors of $x$ the contribution from this last product is $(t-1)g_y$ due to the direct bond one. This proves the identities with a constant $C$ independent of $V_x,V_y$.

For $B\ne0$, divide the averaged contribution by $A^2|B|^s$. Integrating $V_x$ first, it is bounded by
$$
 J=\int_I f(b+k/r)\phi(t+cr)\,d\nu(r),\quad
 d\nu=\tfrac p2 |r|^{-s}\,dr,
 \quad b=a/\lambda,\ k=t^2/\lambda^2,\ c=C\lambda/B .
$$
Here $r=u/\lambda$ and $I$ has length two. Its mass is at most one and the mass on either side of zero is at most $M=2^{p-1}<0.575$. I prove
$$
 J\le 1-\ell_\lambda,\qquad \ell_\lambda=0.941\,\lambda^{-2p}. \tag{1}
$$

## 2. Level integration

Write $F=\int_I f(b+k/r)d\nu$, $q=\min(1,|t|)$. For every $L>0$,
$$
 \nu\{r\in I:|b+k/r|<L\}
 \le 1-\min\{1-M,(k/L)^p\}.                                    \tag{2}
$$
For $k=0$ this is immediate. If the interval lies on one side of zero or $|b|\ge L$, at most one half-line contributes. Otherwise the excluded segments from zero have lengths $k/(L-b)$ and $k/(L+b)$ on the two sides. If one reaches the endpoint of $I$, again at most one side contributes. If both fit, their total mass is at least $(k/L)^p$ by convexity of the inverse power.

Use levels $L_0=0$ and
$$
 (L_1,\ldots,L_{10})=(0.8,1,1.1,1.5,2,3,5,10,40,200).
$$
In the layer representation of $F$ integrate the masses of $\{f>v\}$ for $0<v<1$. On $f(L_i)\le v<f(L_{i-1})$ the mass is bounded using (2) at $L_i$. Since $(1/(45^2 L_1))^p<1-M$, the loss at each such level is at least $(q^2/(\lambda^2 L_i))^p$. Hence
$$
 1-F\ge q^{2p}\lambda^{-2p}
 \sum_{i=1}^{10}(f(L_{i-1})-f(L_i))L_i^{-p}
 \ge q^{2p}\ell_\lambda .                                      \tag{3}
$$
The sum exceeds $0.941$ by the exact rational enclosure below.

## 3. Combining the two gains

When $|t|\ge1$, (3) suffices. For $1/2\le |t|\le1$ choose the half-line with $cr\le0$, breaking ties arbitrarily. On it $\phi(t+cr)\le h=\max(0.54,q)$. Indeed $\phi(q)\le q$ on $[1/2,1]$ by concavity of $2-q-q^{-p}$ and the endpoint inequalities. Bound the opposite half's integral of $f$ by $M$. Thus
$$
 J\le hF+(1-h)M\le h(1-\ell_\lambda q^{2p})+(1-h)M .
$$
For $h=q$ the right side increases to $1-\ell_\lambda$ since $1-M-(1+2p)\ell_\lambda>0$. For $h=0.54$ it is bounded by $0.54(1-\ell_\lambda 2^{-2p})+0.46M\le1-\ell_\lambda$, using $\ell_\lambda<0.206$, $2^{-2p}>0.75$.

For $|t|\le1/2$ drop $f$ and pair opposite radii. For $y\ge0$,
$$
 \phi(t-y)+\phi(t+y)\le1.49 .
$$
Indeed if $t-y\ge-3$ the first term is at most $\max(\phi(-3),\phi(1/2))<0.49$. Otherwise $t+y>2$ so the sum is at most $0.54+2^{-p}<1.49$. If $I$ straddles zero with shorter radius $\alpha$, pairing out to $\alpha$ and bounding the remainder by one gives
$$
 J\le \frac{0.49\,\alpha^p+(2-\alpha)^p}2
 \le \left(\frac{0.49^{5/4}+1}{2}\right)^{4/5}<0.76
$$
by Hölder. Intervals on one side are already covered by $M$. This proves (1).

## 4. Localization

Now apply subadditivity to $|B|^s$ and sum the budgets:
$$
 \mathbb E|G(x,w)|^s\le (1-\ell_\lambda)A^2
 \sum_{y\sim x}\sum_{j\sim y,\,j\ne x}\mathbb E|G^{xy}(j,w)|^s.
$$
Stop upon reaching distance zero or one. A diagonal costs at most $A$. For a pair of distinct sites condition on the exterior and integrate in half-sum and half-difference of their site potentials. At each fixed half-difference the Schur complement is a real symmetric two-by-two matrix translated by the half-sum. An inverse entry is a sum of two poles with coefficients of modulus at most one. The half-sum interval has length at most $2\lambda$, the half-difference varies over $[-\lambda,\lambda]$, and the joint density is $1/(2\lambda^2)$. Subadditivity gives at most $4A$. Disconnected contributions vanish.

Successive deletions leave self-avoiding walks of length at least $|x-w|_1-1$. The connective constant is bounded by $4.712$ using the rigorous bound on p. 2 of [Schenker](https://arxiv.org/pdf/1305.6987). With weight $A\sqrt{1-\ell_\lambda}$ per step, the squared product of this upper bound and the weight is
$$
 (5\cdot4.712)^2\lambda^{-8/5}(1-0.941\lambda^{-2/5}) .
$$
It decreases for $\lambda\ge45$ by differentiation. At 45 it is less than $0.9991$ since $\ell_{45}>0.205$. Thus the walk tail decays exponentially with distance, uniformly on the real axis and over finite subgraphs.

For each finite matrix, apply Poisson majorization to the subharmonic fractional power of a resolvent entry above height $\epsilon>0$, using decay at infinity. Pass to height zero by domination by a finite sum of absolute real pole powers, locally integrable since $s<1$ and integrable against the Poisson kernel at infinity. Tonelli gives the same averaged bound in the upper half-plane and reflection gives the lower half. Strong resolvent convergence and Fatou pass the bound to the full lattice. This is the fractional-moment criterion specified in the question.

## Reproduction

Run `python -I -B check.py`. It encloses every needed radical by integer power comparisons on a mesh of $10^{-14}$, uses rational arithmetic for the finite lower sum and checks the strict walk inequality. The estimates do not assert that the chosen grid or fractional exponent is optimal.
