# PC-11486 · A simple-path affinity bound for nonrenewal milestone currents

**Partial result for stationary finite Markov jump networks with even states.** For arbitrary disjoint milestones we give a mean-variance dissipation bound with two microscopic budgets. The bound can approach equality even with memory and a hidden component touching three labels. Its use requires information about allowed forces and rates in addition to the observed mean and variance. It does not assume a second moment of observed durations is measured.

## Result

Let $w_{ij}$ be rates on a finite irreducible bidirected network with stationary probabilities $\pi_i$, escape rates $r_i$, and local detailed balance. Use entropy units with $k_B=1$. Set

$$
 f_{ij}=\log\frac{\pi_i w_{ij}}{\pi_j w_{ji}},\qquad
 \sigma=\sum_{i,j:w_{ij}>0}\pi_i w_{ij} f_{ij},\qquad C=\sum_i\pi_i/r_i .
$$

Let $S$ be the union of nonempty disjoint milestone sets and $b(x)$ their labels. Assign any antisymmetric reward $d_{ab}$ when the recorded label changes from $a$ to $b$. Let $j,v$ be the long-time mean and variance per unit time of that sum. Define $A$ to be the largest absolute sum of $f$ along any **simple** path joining two distinct sites of $S$ and having all internal sites outside $S$, including direct edges. Use zero for an empty maximum. For $j\ne0$,

$$
 \boxed{\displaystyle
 v>j^2 C,\qquad
 \sigma\ge\frac{2j^2}{v-j^2 C}\,\frac{A}{\sinh A}.}
 \tag{1}
$$

The continuous convention at zero is one for the affinity factor. For $j=0$ use the bound zero. One may substitute **any upper bound** on $A$ and **any lower bound** on $C$, in particular $1/\max_i r_i$ or zero. The inputs can be bounds on classes of models, without knowing the precise stationary currents.

For instance let $F_\gamma=\sum_{ij\in\gamma}\log(w_{ij}/w_{ji})$ along oriented paths. For each pair $x,y$, consider all simple paths from $x$ to $y$, now allowing marked interior vertices. The largest spread $\max F_\gamma-\min F_\gamma$ over pairs bounds $A$. Indeed there exists an $x$ to $y$ path with nonnegative stationary current on each edge, and one with nonpositive currents. Otherwise the cut of reachable sites for that sign has strictly one-signed flux, contradicting stationarity. Erase loops. Thus the common shift $\log(\pi_x/\pi_y)$ puts zero inside that pair's affinity range. The differences of raw forces are closed-walk affinities. This provides a force-budget option independent of the stationary law, though it may lose tightness.

## 1. Excursions and the holding-time contribution

Use microscopic visits to $S$ at jump epochs, counting **every** arrival in $S$, including returns to the same label. The embedded jump matrix is $P_{ij}=w_{ij}/r_i$ off diagonal, with zero diagonal. From $x\in S$ take the next-hit word $\gamma=(x,u_1,\ldots,u_m,y)$, $u_i\in H=S^c$, $y\in S$. Its intensity is

$$
 F(\gamma)=\pi_x r_x\prod_{ij\text{ along }\gamma}P_{ij}.
$$

This notation for a measure is distinct from the raw force $F_\gamma$. Conditional on the word, duration $\tau$ includes an independent exponential holding time at each departure, including $x$ and excluding $y$. The next-hit tails in jump count are geometric up to constants by finite irreducibility. The intensity has equal starting and ending marginals $\pi_x r_x$ on $S$. Every departure is assigned once, so $\int\tau\,dF=1$ and $\int d_{b(x)b(y)}\,dF=j$, with holding times included when necessary.

Let $K$ be the next-hit matrix on $S$. Solve

$$
 (1-K)h(x)=\mathbb E_x[d_{b(x)b(y)}-j\tau].
$$

The matrix is finite irreducible and the right hand side has mean zero under its invariant law proportional to $\pi_xr_x$. Hence a solution exists. The corrected rewards $d_{b(x)b(y)}+h(y)-h(x)-j\tau$ are martingale differences. Their squared integral against the intensity equals $v$. Indeed summing over starts in an observation window is predictable at visits. The martingale square expectation is the window length times this integral by stationarity. Trimming to actual recorded jumps and replacing summed durations by the window length changes the centered sum by bounded $L^2$ error, from bounded endpoint rewards, telescoping $h$ and the two straddling holding blocks. Their length-biased durations have finite second moments by the exponential tails. This gives the variance identity and existence of both rates.

Now group words by $(x,y,\mathbf n)$ where $n_u$ counts visits to hidden vertex $u$. Use $F$ for the grouped intensity as well. Put

$$
 T=\frac{r_x^{-1}+r_y^{-1}}2+\sum_{u\in H} n_u/r_u,\qquad
 D=d_{b(x)b(y)}+h(y)-h(x)+\frac{j}2(r_y^{-1}-r_x^{-1}).
$$

Then $T$ is symmetric, $D$ antisymmetric, and $D-jT$ is the conditional mean of the martingale difference. Its conditional variance integrates to $j^2 C$, because each visit to $i$ contributes $j^2/r_i^2$ and the visit intensity is $\pi_i r_i$. In particular,

$$
 v-j^2 C=\int(D-jT)^2\,dF,\qquad j=\int D\,dF. \tag{2}
$$

The endpoint adjustment is needed since reversing the microscopic jump word does not leave its departure holding-time convention invariant.

## 2. Repeated hidden cycles cannot enlarge the grouped affinity budget

Let $F^R(x,y,\mathbf n)=F(y,x,\mathbf n)$. For **ungrouped** words the log intensity ratio to the reversed word is the sum of $f_{ij}$, by telescoping. Integration gives $\sigma$ by partitioning jumps. Grouping and the log-sum inequality therefore give

$$
 \int\log(dF/dF^R)\,dF\le\sigma .
$$

The crucial additional statement is $|\log(dF/dF^R)|\le A$ on each grouped atom of positive mass. This would generally fail for ungrouped paths with repeated dissipative loops.

To prove it for $x\ne y$, introduce formal variables $z_u$ on hidden sites, $Z=\operatorname{diag}(z_u)$ and $B=P_{HH} Z$. The generating series for next-hit probabilities is

$$
 P_{xy}+P_{xH} Z(1-B)^{-1}P_{Hy}.
$$

It equals the sum over simple $x$-to-$y$ paths with interior $U\subseteq H$, each term being

$$
 \left(\prod_{ij\text{ along path}}P_{ij}\right)
 \left(\prod_{u\in U}z_u\right)
 \frac{\det(1-B_{H\setminus U})}{\det(1-B)} .
 \tag{3}
$$

Here subscripts on $B$ denote principal submatrices. One proof takes the determinant of the block matrix with top row $(P_{xy},P_{xH}Z)$ and lower blocks $(-P_{Hy},1-B)$. Its Schur complement gives the series times $\det(1-B)$. In the permutation expansion the cycle containing the distinguished index is either fixed or specifies a simple path through hidden indices. For $m$ hidden indices its sign $(-1)^m$ cancels the $m$ negative factors, leaving the determinant on the other indices.

The quotient has nonnegative series coefficients. Its formal logarithm is

$$
 \sum_{k\ge1}\frac{\operatorname{tr}(B^k)-\operatorname{tr}(B_{H\setminus U}^k)}k,
$$

counting closed walks meeting $U$ with nonnegative weights, and exponentiation preserves nonnegativity. This identity also follows by differentiating the log determinant after scaling $B$ by a scalar. A simple path and its reverse have identical quotient and visit monomial. After multiplying by the respective starting intensities, their weight ratio is the exponential of that path's stationary affinity. Coefficient comparison yields the claimed two-sided ratio bound for every $\mathbf n$. For $x=y$ the grouped ratio is one.

## 3. Variance inequality

Put $\mu=(F+F^R)/2$ and $b=dF/d\mu-1$. Then $b$ is antisymmetric, $|b|\le\tanh(A/2)$ and $2\int b\,\operatorname{arctanh}(b)\,d\mu\le\sigma$. By (2),

$$
 v-j^2 C=\int [(1-b^2)D^2+(jT-bD)^2]\,d\mu,\qquad
 j=\int bD\,d\mu .
$$

Cauchy-Schwarz bounds $j^2$ by $(v-j^2 C)\int b^2/(1-b^2)\,d\mu$. The ratio of $b^2/(1-b^2)$ to $b\,\operatorname{arctanh} b$ is $\sinh z/z$ for $z=2\operatorname{arctanh}|b|$, increasing on $z\ge0$. This proves (1), including strict positivity of the corrected denominator when $j\ne0$.

## 4. Tightness with memory and a three-label hidden component

Take six marked states $(a,l)$ with $a$ modulo three and $l=\pm1$, observed only as label $a$. In layer $l$, the rates for clockwise and counterclockwise jumps are $2+l\delta$ and $1-l\delta$, $0<\delta<1/2$. Every marked state goes at rate $\delta$ to a single hidden hub, which returns to each marked state at rate $1/2$. Give clockwise changes reward $+1$ and counterclockwise changes $-1$. The hub touches all three labels. Their triangle sum is three, violating the placement test of [issue 7094](https://github.com/OpenRSI-Foundation/physics-commons/issues/7094).

With $R=3+\delta$, marked probabilities are $1/(2R)$ each and the hub probability is $\delta/R$. The hub edges have zero stationary affinity. Consequently

$$
 A=\log\frac{2+\delta}{1-\delta},\quad j=3/R,\quad
 C=3/R^2+\delta/(3R),\quad
 \sigma=\frac j2\sum_{l=\pm1}(1+2l\delta)\log\frac{2+l\delta}{1-l\delta}.
$$

In the stationary sequence of label changes, successive signs have covariance

$$
 \frac3{3+2\delta}\frac3{3+\delta}\left(\frac{2\delta}3\right)^2>0 .
$$

Indeed the chance the first change occurs directly within a layer is $3/(3+2\delta)$, summing over same-label hub returns. Given a direct change the signed mean conditional on the layer is $(1+2l\delta)/3$. The layer is uniform, shared with the next change only if that change is immediately direct, probability $3/(3+\delta)$. Any hub visit resets the layer independently, and changed labels through the hub have unbiased signs. The direct-versus-hub choices are independent of layer. Translation symmetry makes these correlations persist conditional on the common label, excluding renewal at that label.

For the next-mark Poisson equation, $h(a,l)=2l$ solves it. Indeed the mean uncorrected centered reward is $2l\delta/R$, and the layer resets with probability $\delta/R$. As $\delta\downarrow0$, hub excursions have vanishing intensity and bounded second moments of the corrected rewards. For direct jumps the correction $h(y)-h(x)$ vanishes. In the limit the hold is exponential of rate three and independent of a sign with mean $1/3$, and $j\to1$. This gives $v\to3$. Hence (1) tends to $\log 2$, equal to the limiting entropy production. This proves asymptotic saturation, even with nonzero memory at every positive $\delta$.

For comparison, the right hand side of equation (5) of the [earlier supplement](https://github.com/QingyunQian/OpenProblemHunter/blob/93ea87765858773ab3adbd32488098948d28083a/problems/PC-011486-solution/counterexample.md) is bounded above by $2j^2/v$ (its minimum factor is at most one), tending to $2/3$. With the additional force and rate information our inequality is strictly stronger in this family for small $\delta$. Neither a record-only improvement for all models nor a result for odd-parity or underdamped dynamics is claimed. The proof requires exponentially distributed independent holding times conditional on the microscopic jump word and the stated same-dynamics path reversal. These are extra conditions absent for general inertial paths.

## Sources and reproduction

- [PC-11486](https://openrsi.foundation/openrsi-physics/commons/p/PC-011486/), the [posing perspective](https://arxiv.org/abs/2412.02675) and [review](https://arxiv.org/abs/2512.07772).
- [Semi-Markov uncertainty relations](https://arxiv.org/abs/2111.13113) and [milestoning of Markov jumps](https://arxiv.org/pdf/2606.17033) for background.
- Qingyun Qian, [issue 7094, pinned argument](https://github.com/QingyunQian/OpenProblemHunter/blob/93ea87765858773ab3adbd32488098948d28083a/problems/PC-011486-solution/proof.md), especially its excursion corrector in Section 2. We adapt this method to actual jump epochs, extracting the holding-time floor and controlling repeated cycles via the multivariate determinant identity. This is a separate case with additional microscopic budgets.

Run `python -I -B check.py` with standard Python. The program independently computes $v$ by retaining the last label while at the hub, solving a continuous-time Poisson equation on nine states and summing the jump martingale variance. The physical entropy uses the original seven-state model. Arithmetic for $j,v,C$ is rational. See [output](check_output.txt) and [work log](log.md). There is no official checker.
