# PC-91522 · A one-sided erosion bound improves the GKL tail exponent and density interval

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091522/) · [Earlier note on the density 1/8 range](https://github.com/fykuang02/open-problem/tree/a0edf41933db932045eb4127b1df8e5b1e55e27a/problems/PC-91522) · [Qingyun Qian, #15573](https://github.com/OpenRSI-Foundation/physics-commons/issues/15573)

**Partial result.** Put $\alpha$ equal to the unique positive root of $5^\alpha=1+2^\alpha$. For the one-dimensional GKL rule with iid Bernoulli initial bits,
$$
 \sup_{0\le p\le 21/80}\Pr_p(X_0(t)=1)\le C\exp(-c t^\alpha).
$$
Here $p$ is the initial one-density and time is discrete. Relative to [Qingyun Qian's ordered encounter trees, #15573](https://github.com/OpenRSI-Foundation/physics-commons/issues/15573), the endpoint increases from $1/4$ to $21/80=0.2625$ and the exponent from $1/2$ to approximately $0.563896$. Reflection and bit exchange give the other phase for $p\ge59/80$. Summability and countability give almost-sure eventual agreement at every fixed site, with the settling time allowed to depend on the site. The analogous result at minority densities strictly between $21/80$ and $1/2$ is open here.

The encounter rule, probability weights, tree decomposition and exponential tilting follow [Qian's pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/adcdf9ccfa1980597b420e1654dc86812044cd16/problems/statistical/PC-091522-gkl-encounter-trees/submission/solution.md). The new inputs are a directional erosion estimate, an asymmetric width recursion and a smaller quadratic coefficient obtained by summing both child orders. We implemented the finite enumeration independently and checked the added density intervals with exact rational arithmetic. [Reproduction instructions](replay/README.md) · [research summary](log.md).

## 1. A retreating mark

A site occupied at the next step either survives at $i$ using a one at $i+1$ or $i+3$, or is born at a vacant $i$ from ones at both $i-1$ and $i-3$. For a set of occupied sites $F$ put a mark at $k$ when either

* $k,k+1$ are occupied, or
* the four bits at $k-1,\ldots,k+2$ read $1001$.

**Lemma.** Each mark at $k$ after one step entails an old mark at some $j$ with $k+1\le j\le k+4$.

A surviving site $i$ entails an old mark at $i,i+1$, or $i+2$. Indeed it has an occupied neighbor at offset one or three. In the latter case the interior bits either create an adjacent pair or give $1001$.

For a new adjacent pair starting at $k$, this observation suffices if $k+1$ survived. Otherwise $k+1$ was born, so $k$ was already occupied. To survive, $k$ uses $k+3$. The old $k+2$ is either occupied, giving a mark at $k+2$, or vacant, giving a mark at $k+1$. For a new $1001$ at $k-1,\ldots,k+2$, if $k+2$ was born it required old ones at $k-1$ and $k+1$. Then $k-1$ must have survived using $k$, forcing $k$ to survive using $k+1$. This contradicts the new zero at $k$. Thus $k+2$ survived and the observation applies.

Start an island in $[0,w-1]$ and denote its live supports by $S_t$. Their sites stay in $[0,w-1+t]$. Initial marks are at most $w-2$. At time $t$ each remaining mark is at most $w-2-t$. No marks exist from $w-1$ onward. Then no site survives in place, and births need a predecessor three places to their left. Consequently
$$
 \min S_t\ge 3(t-w+1)_+,\qquad
 L=\max_{S_t\ne\varnothing}(t-\min S_t)\le w-1.
$$
Also $t\le2w-2$ whenever $S_t\ne\varnothing$ by the upper support bound. Thus $R=\max(\max S_t-(w-1))\le 2w-2$. In particular the usual $2w$ extinction bound follows within this proof. The gain is in $L$, which controls approach from the left.

The [Lean file](GklFront.lean) treats the local predecessor implications, mark retreat, the support cone, the deterministic lower bound on the left edge and extinction on the integer lattice. The ordered-tree estimates and the probabilistic certificate below are outside that formalization. See the [six axiom reports](GklFront.txt) from Lean 4.36.0 and a separate [exhaustive local test](local.py).

## 2. Width versus the number of ones

Use the ordered encounter trees in [#15573](https://github.com/OpenRSI-Foundation/physics-commons/issues/15573). Seeds are maximal strings of initial ones with successive distances at most three. Groups evolve separately until their distance is at most three, then merge, with no later splitting. For two ordered children whose original supports are separated by $g$ unretained positions, Qian's contact condition is
$$
 3\le g\le 2+\min(R_{\rm left},L_{\rm right}).
$$
In fact at contact the left group has advanced at most $R_{\rm left}$ and at most $t$, and the right group has advanced by at least both zero and $t-L_{\rm right}$. The use of isolated evolutions at a contact is exactly the replay argument in that work. With width parameter $r=w+1$ and child parameters $a,b$ from left to right, we now have
$$
 r=a+b+g-1,\qquad g-1\le\min(2a-2,b-1).
$$
Write $D=a+b+\min(2a,b)$. Then
$$
 D^\alpha\le a^\alpha+b^\alpha.
$$
Indeed $(a/D,b/D)$ lies on one of the two segments connecting $(1,0)$ to $(1/5,2/5)$ to $(0,1)$. The concave sum of the two $\alpha$ powers is one at all three endpoints. The equation for $\alpha$ is equivalent to $(1/5)^\alpha+(2/5)^\alpha=1$, with a strictly decreasing left side. The rational test uses $5^{563/1000}<2.475$ and $2^{563/1000}>1.477$, checked by integer powers. On a seed with $n$ ones, $w\le3n-2$, hence $r^\alpha\le 3^\alpha n$. Induction gives this same inequality on the entire tree. A live root at time $t$ therefore needs at least $(t/6)^\alpha$ original ones.

## 3. Improved quadratic term of the long-tree recursion

Retain Qian's weight for each seed of $n$ ones and width $w$, namely $p^n(1-p)^{w-n+3}$, with an extra factor $(1-p)^{\min(g-3,3)}$ at a join. These weights charge disjoint forced bits. The total weight times $r$ of trees wider than 32 is bounded by iterating the majorant $T+CX+KX^2$ from zero, as in the cited proof. Here $T$ counts long seeds and short-short joins reaching long width, $C$ counts one short child, and $K$ counts long-long joins after dividing by the two child parameters. Section 4 details the finite sums used here.

Let $Q$ bound $1-p$ from above. For long children $a,b\ge34$ set $A=\min(2a,b)$. The newly established bound on $k=g-1$ implies $2\le k\le A-1$. Before including the extra gap zeros, the cost summed over this orientation and divided by $ab$ is at most
$$
 F(a,b)=\frac{A(a+b)+A^2/2}{ab},
$$
by summing $a+b+k$. In the square $X^2$ both orders occur with the same product of child weights. Thus we may replace $F(a,b)$ by $(F(a,b)+F(b,a))/2$. For $z=b/a\ge1$ this is
$$
 \begin{cases}
 1+\tfrac34(z+1/z), &1\le z\le2,\\
 \tfrac32+\tfrac{11}{4z}, &z\ge2.
 \end{cases}
$$
Its maximum is $23/8$. To account for gap charges, retain also the slack in $F$. The sum of $a+b+k$ for $2\le k\le A-1$ is
$$
 (A-2)(a+b)+A(A-1)/2-1 \le abF(a,b)-2(a+b)-1.
$$
Multiply this upper estimate by $Q^3$, then add the exact excess over that charge at $k=2,3,4$. These three summands correspond to $g=3,4,5$ and have factors $1,Q,Q^2$. All terms we added are nonnegative even when some gaps are infeasible. After division by $ab$, the correction to $Q^3F(a,b)$ is bounded by
$$
 \frac{a+b}{ab}(1+Q+Q^2-5Q^3)+\frac{2+3Q+4Q^2-10Q^3}{ab}.
$$
This expression is symmetric. Using $[x]_+=\max(x,0)$ and $a,b\ge34$ gives the coefficient
$$
 K=\frac{23}{8}Q^3+\frac{2}{34}[1+Q+Q^2-5Q^3]_+
   +\frac{1}{34^2}[2+3Q+4Q^2-10Q^3]_+ .
$$
Symmetrization is applied to the sum over all ordered child pairs. No reflection symmetry at fixed spin labels is required.

## 4. Independent width-32 certificate

At each update, the local survival and birth conditions involve occupied sites at mutual distance at most three. Ordered groups at distance at least four therefore advance independently. To replay a merger, discard the groups outside its ancestry. At every earlier step they were either extinct or still too far away to affect any retained group. Removing a separating live group cannot make the retained groups meet earlier, since their sites at that step are unchanged. Thus a child's excursions can be computed from its original mask in isolation. Each seed forces its internal zeros and three following zeros. Between consecutive retained seeds there are also three zeros immediately preceding the next seed, of which $\min(3,g-3)$ are additional disjoint zeros in a gap of length $g$. The middle of a larger gap is unconstrained. This justifies the weights even if extinct groups originally lay in those gaps.

For an interval $[p_0,p_1]$ use $Q=1-p_0$. The [enumerator](replay/counts.c) generates the seeds by compositions with parts 1, 2 or 3 and joins all short trees satisfying the contact bound in §2, keeping multiplicities. Its histogram is indexed by width $w$, excursions $L,R$, number of ones $n$ and forced zeros $z$. At these widths the support stays below position 96 before extinction, so 128 bits suffice even including the three-bit shifts. Every nontrivial tree has at most 16 leaves since a singleton has both excursions zero. The seed boundaries are determined by gaps of at least three zeros. Even the loose bound of $2^{32}$ masks times $4^{15}$ parenthesizations fits in an unsigned 64-bit counter. Only children of width at most 27 can enter a short parent and the storage limit is checked while generating them.

The [rational computation](replay/verify.py) bounds each tree's probability by maximizing $p^n(1-p)^z$ at $n/(n+z)$ clipped to the interval. For two short children of widths $i,j$ include each admissible gap with $i+j+g>32$ in $T$, multiplying the two masses by $Q^{\min(g-3,3)}(i+j+g+1)$. For $C$ sum over each short width $j$ and both orientations, using $3\le g\le2+R$ for a left child and $3\le g\le2+L$ for a right child. Multiply its mass by $Q^{\min(g-3,3)}(1+(j+g)/34)$ since the long child's parameter is at least 34.

The remaining term of $T$ comes from long seeds. They have $n\ge12$ ones and at most $2n+1$ forced zeros, so their weights are increasing up to $p_1\le21/80<n/(3n+1)$. Put $q=1-p_1$, $b_i=p_1 q^{i-1}$ for $i=1,2,3$, $h_1=1$, $h_j=\sum_{1\le i\le3,\ i<j} b_i h_{j-i}$ and $B=\sum_i i b_i$. The first step crossing width 32 and all subsequent continuations give the long-seed term
$$
 p_1 q^3\sum_{i=1}^3\sum_{j=33-i}^{32}h_j b_i
 \left(\frac{j+i+1}{q^3}+\frac{B}{q^6}\right).
$$
This uses the geometric series with $1-\sum b_i=q^3$ and its first moment.

The independently generated histogram has 132,698 nonempty entries counting 886,328,498 trees. Its first 16 widths agree entry by entry with a [separate check by sets and last splits](replay/sanity.py). Using Qian's coefficient on the first five intervals reproduced all twenty upward-rounded numbers in [the original output](https://github.com/QingyunQian/OpenProblemHunter/blob/adcdf9ccfa1980597b420e1654dc86812044cd16/problems/statistical/PC-091522-gkl-encounter-trees/check_output.txt). The extension uses the improved coefficient in §3. The interval endpoints are
$$
 0,\ .20,\ .225,\ .24,\ .245,\ .25,\ .255,\ .26,\ .261,\ .262,\ .2624,\ .2625 .
$$
On every interval $C<1$ and $C+4KT/(1-C)\le0.9994660<1$. The last interval has respective upper bounds $0.0440211,0.5454598,1.1719631$ for $T,C,K$. All tests use the exact fractions before rounding. Thus $(1-C)/(2K)$ is a strict supersolution. Iterating from zero bounds the weighted sums truncated by height of the long part of the tree, and monotone convergence gives the bound for all finite trees.

## 5. Infinite-volume implication

For each certified interval the strict inequalities persist after multiplying weights by $e^{\theta n}$ for sufficiently small positive $\theta$. Indeed the short tables are finite and the long-seed geometric continuation has ratio strictly below one before the tilt. Take the minimum of the finitely many allowed tilts. The weighted tree sum, including short trees, is then bounded by a finite uniform constant $B_*$. The initial cone of the origin at time $t$ is $[-3t,3t]$. Pad it by three zeros on each side as in the cited encounter-tree argument, at probability cost at most $(1-p_1)^{-6}$. Sum over at most $6t+1$ possible leftmost sites of the live root. Section 2 gives
$$
 \Pr_p(X_0(t)=1)\le (6t+1)(1-p_1)^{-6} B_*
    \exp(-\theta (t/6)^\alpha).
$$
Absorbing the linear prefactor gives the claimed uniform bound. No monotonicity of GKL in the initial configuration is assumed.
