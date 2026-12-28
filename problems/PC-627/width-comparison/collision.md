# Two fixed experiments on the same state space

Fix a shape and susceptibility $s\ge2$, and use $P,A,p,d,V$ as in
[Four steps](steps.md). Let $X_j,X'_j$ be independent copies of the
displacement chain started at the **same** nonzero $x$. Set
$$
 c_j(x)=\Pr_x(X_j=X'_j)=\sum_w P^j(x,w)^2,\qquad
 b_{2j}(x)=\Pr_x(X_{2j}=x).
$$
The equality in the collision test is signed, with the fair orders
sampled independently. For any **fixed** $j\ge6$ we prove
$$
 \boxed{\qquad
 A(x)\le \frac{b_{2j}(x)}{c_j(x)}\le C_{J,j}A(x)
 \quad(x\ne0,\ s\ge2).
 \qquad}                                                        \tag{1}
$$
Neither test uses a spatial cutoff or a correlation length as an input.
For $j=6$ each of the two probabilities involves twelve conditional
transitions. They may both be small. This is a probability comparison,
with no claim of an efficient sampling algorithm.

The proof uses the fourth-step estimate, the Gram identity and the
bounded inverse expectation. The long-time limit in [Returns](returns.md)
is a separate result.

## 1. Comparing a small ball with a fixed annulus

Let $\nu$ be **any mixture of rows of $P$**. Then
$$
 \nu\{d\le1\}\le C\nu\{1<d\le22\}.                               \tag{2}
$$
It suffices to prove this for one row. In the notation of
[Diffusive decay §1](heat-kernel.md), its probability of a set of
differences $v-u$ is the sum of
$D_{uv}=p(u)p(v)\|v_u-v_v\|^2/2$ on those pairs. The subscripts
on the Hilbert vectors are sites.

Write $B(u)=\{v:d(u-v)\le1\}$. For each $u$ we give a set $Z(u)$
of $p$-mass at least $c p(B(u))$ such that for every $v\in B(u)$
and $z\in Z(u)$ both $d(u-z),d(v-z)$ are in $(1,22]$.

* If $d(u)\le7$, take $10\le z_1/L_1\le12$ and $|z_i|\le L_i$
  for $i=2,3$. This has mass bounded below by [Profile (5)](profile.md)
  and its bounded-level extension in [Diffusive decay §1](heat-kernel.md).
* If $d(u)>7$, select a maximizing axis $i$ and take
  $Z(u)=B(u)-\operatorname{sign}(u_i)\lceil4L_i\rceil e_i$.
  Every point moves toward zero in coordinate $i$, so its $p$-mass
  cannot decrease. The shift has norm between four and five.

Average the squared triangle inequality via $z$ with $p$ restricted
to $Z(u)$ and normalized. Sum with weights $p(u)p(v)$ for $v\in B(u)$.
The term with $\|v_u-v_z\|^2$ costs at most a constant times the
annulus probability by summing $v$ first. For the other term fix $v,z$.
Its coefficient apart from a constant times $p(v)p(z)$ is bounded by
$$
 \sum_{u\in B(v)}\frac{p(u)}{p(B(u))}\le C .
$$
Indeed partition $B(v)$ into a bounded number of sets of $d$-diameter
at most one. Each summand's denominator dominates the mass of its
own set. This proves (2), including far pairs whose individual
$p$-masses can be tiny.

## 2. A coarse collision probability

Tile the lattice with cells $C_b$ of sides $\lceil L_i\rceil$ indexed
by $b\in\mathbb Z^3$ as in [Information §3](information.md), omitting
zero. Each has at most $8V$ sites. Write
$K(\lambda)=\sum_b\lambda(C_b)^2$ for a probability $\lambda$ on $X$.
We claim
$$
 K(\nu P)\ge c K(\nu)
 \quad\text{for any mixture of rows }\nu .                     \tag{3}
$$
Indeed the part of $K(\nu)$ coming from $d\le1$ is at most the square
of its total mass. By (2) and Cauchy–Schwarz on the bounded number of
cells meeting $d\le22$, this is at most $C K(\nu|_{\{d>1\}})$, where
the restriction is unnormalized. Use $(a+b)^2\le2a^2+2b^2$ to get
$K(\nu)\le C K(\nu|_{\{d>1\}})$.

For $d(z)>1$ we have $A(z)\ge c$. By [Four steps (2)](steps.md) and
the exponential tails of $p$, $P_z$ puts at least half its mass within
a fixed distance of $\{z,-z\}$. Thus half the exterior mass in $C_b$
is sent to cells with indices within a bounded distance of $b$ or
$-b$. Sum the squared bounds over $b$ using Cauchy–Schwarz and bounded
multiplicity of the receiving cells. This gives (3).

## 3. Smoothing a mixture

For **every** probability $\lambda$ on $X$,
$$
 \sum_y (\lambda P^4)(y)^2\le C K(\lambda)/V .                  \tag{4}
$$
For each start $z$ split the four-step row into subprobabilities $g_z$
and $h_z$ according as the positions at times $0,1,2,3$ all have $d>1$
or this condition fails. Both have maximum at most $C/V$ by
[Four steps (1)](steps.md). Each transition from $d>1$ is bounded by a
fixed multiple of the free row $Q$ of [Diffusive decay](heat-kernel.md).
Consequently
$$
 \sum_{y:\min(d(y-z),d(y+z))>r}g_z(y)\le C e^{-cr},
 \qquad \sum_y h_z(y)\le C e^{-c d(z)}.
$$
For the first estimate dominate the path by the corresponding four
free steps. For the second, sum over the first visit to $d\le1$,
using at most three free steps before and including that visit.
Their displacement up to sign is a sum of a fixed number of independent
offsets of law $p$, with exponential tails. Starts in $d\le1$ obey
the second estimate by increasing the constant.

In particular $\|h_z\|_2\le C e^{-c' d(z)}/\sqrt V$ in counting measure.
Summing these norms against $\lambda$ costs at most
$C\sqrt{K(\lambda)/V}$ by Cauchy–Schwarz on the cells.
For the other part, at every $y$ at least one of its distances
to $\{\pm z\},\{\pm z'\}$ is at least
$\min(d(z-z'),d(z+z'))/2$. Using the tail for that row and maximum
for the other (adjust constants for equality), we get
$$
 \langle g_z,g_{z'}\rangle\le
 \frac C V\left(e^{-c' d(z-z')}+e^{-c' d(z+z')}\right).
$$
Replacing positions by their indices $b,b'$ gives the same bound up
to constants with $\|b\pm b'\|_\infty$ in the exponent. The resulting
matrix has uniformly bounded row and column sums after multiplying
by $V$. Apply $2ab\le a^2+b^2$ to the cell masses to get (4).

## 4. The return-to-collision ratio

Write $\lambda_l=P^l(x,\cdot)$. By [reversibility](../signed-drift/kernel.md),
$$
 b_{2j}(x)/A(x)=\sum_y\lambda_j(y)^2/A(y)\ge c_j(x).
$$
The symmetric nonnegative matrix $S(z,y)=P(z,y)/A(y)$ has row sums
bounded by [Domination (1)](../thermal-weight/domination.md), hence
the same column bound. Since $\lambda_j(y)/A(y)=(\lambda_{j-1} S)(y)$,
Cauchy–Schwarz with these row and column sums gives
$$
 b_{2j}(x)/A(x)\le \|\lambda_{j-1} S\|_2^2
 \le C\|\lambda_{j-1}\|_2^2\le C K(\lambda_{j-5})/V
$$
by (4). For $j\ge6$, $\lambda_{j-5}$ and all following laws are mixtures
of rows. Apply (3) five times and use
$K(\lambda_j)\le8V\|\lambda_j\|_2^2$ by the cell sizes. This proves
(1), even with a constant independent of $j\ge6$.

The bound controls the reciprocal weight $1/A$ under the law proportional
to $P^j(x,w)^2$. The original one-step expectation in
[#10352](../thermal-weight/domination.md) uses $P(x,w)$ itself.
Squaring and renormalizing changes that law, so the earlier expectation
alone would not justify (1).
