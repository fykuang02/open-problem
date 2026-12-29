# Local bounds for one conditional step and a change of smoothing law

Use the [conditional current kernel](../signed-drift/kernel.md) at a fixed
shape and susceptibility $s\ge2$. Write $X=\mathbb Z^3\setminus\{0\}$,
$p=G/s$, $L_i=\max(1,\xi_i)$, $V=\prod_i L_i$, $d(w)=\max_i|w_i|/L_i$,
$A$ for disconnection and $P$ for the transition conditional on it.
Extend rows by zero at zero. All sums with inverse weights omit zero.
Throughout, $\mu$ is **any probability mixture of single rows of $P$**.

Tile by cells $C_b$ with integer sides $\lceil L_i\rceil$, indexed by
$b\in\mathbb Z^3$, starting at $(b_i\lceil L_i\rceil)_i$. Put
$m_b=\mu(C_b)$, $K=\sum_b m_b^2$ and $h=\mu*p*p$.
There are constants $0<\eta<1$, $C<\infty$ depending only on the shape
such that for $0\le t\le\eta$,
$$
\begin{aligned}
 \sum_w\mu(w)^{1+t}&\asymp V^{-t}\sum_b m_b^{1+t},\\
 \sum_w\mu(w)^{1+t} h(w)^{1-t}&\asymp K/V .
\end{aligned}                                                     \tag{1}
$$
Under **either** summand in (1), normalized to a probability $\rho$,
$$
 \mathbb E_\rho A(w)^{-1-\eta}\le C,\qquad
 \mathbb E_\rho [A(w)^{-1}\mathbf1_{\{d(w)\le r\}}]\le C r^\eta
 \quad(0<r\le1).                                                \tag{2}
$$
In particular the unsmoothed estimate survives a fixed positive
increase of the exponent on $\mu$. This does not reach exponent two.

A second shape, at any susceptibility $\tilde s\ge2$, can supply the
smoothing law. Use tildes for its quantities, set
$\tilde h=\mu*\tilde p*\tilde p$, and put
$$
 R_+=\prod_i\max(1,\tilde L_i/L_i),\qquad
 R_-=\prod_i\max(1,L_i/\tilde L_i).
$$
Under the normalized weights $\mu(w)\tilde h(w)$, both upper bounds
in (2) hold with the extra factor
$$
                       R_+^{1/3}R_-^{2/3}.                     \tag{3}
$$
Here the constants can depend on both shapes. This only changes the
two independent offsets used for smoothing. It leaves the conditional
transition and its disconnection probability at the first shape.

## 1. A local bound for the auxiliary sink law

For a single row use the [centered Gram representation](../width-comparison/heat-kernel.md)
of the randomly ordered conditional sinks, with the first root at zero.
There are Hilbert vectors $Y_v$ with $\sum p(v)Y_v=0$,
$r(v)=p(v)\|Y_v\|^2$, $\sum r=1$, and joint probabilities
$$
 D_{vb}=\tfrac12 p(v)p(b)\|Y_v-Y_b\|^2 .
$$
Indeed summing the displayed expression gives
$1=\sum r-\|\sum p(v)Y_v\|^2$, which proves the centering since
$\sum r=1$. All vector sums converge by Cauchy–Schwarz.
Here the subscript $b$ denotes a site. In this paragraph take the
displacement $v-b$, whose law is even. The squared triangle inequality
gives $\mu\le p*(r+\check r)$, with $\check r(v)=r(-v)$.

Let $D_*(w)$ be any norm $\max_i |w_i|/M_i$ with $M_i\ge L_i$.
For sufficiently small $a>0$ and every center $z$,
$$
 \sum_v [r(v)+\check r(v)]e^{-aD_*(v-z)}
 \le C\sum_w\mu(w)e^{-aD_*(w-z)} .                            \tag{4}
$$
Indeed $\sum p(b)e^{aD_*(b)}\le C$ by the
[plane tails](../layer-comparison/growth.md), also when a length is
below one by the geometric plane bound. Centering and Cauchy–Schwarz give
$$
 \|Y_v\|^2
 =\left\|\sum_b p(b)(Y_v-Y_b)\right\|^2
 \le C\sum_b p(b)e^{-aD_*(b)}\|Y_v-Y_b\|^2 .
$$
Multiply by $p(v)e^{-aD_*(v-z)}$ and sum. The product of exponentials
is at most $e^{-aD_*(v-b-z)}$. Reflect $z$ for the other term and use
evenness. The inequality and the convolution domination are linear in
the two measures, so averaging the auxiliary laws $r$ proves both for
all the mixtures in the statement.

## 2. Single-cell estimates

For some $c>0$ the correlation row satisfies
$$
 \sum_w p(w)^{3/2} e^{c d(w)}\le C V^{-1/2},\qquad
 \sup_v\sum_{0<d(w)\le1}p(v-w)d(w)^{-1-\gamma}\le C           \tag{5}
$$
for some $\gamma>0$. The second estimate is
[Four transitions §1](../width-comparison/four.md). For the first,
the [strict set exponent in §2](../width-comparison/four.md)
gives $p^*(k)\le C V^{-\sigma}k^{\sigma-1}$ for $k\le V$ with
$\sigma>1/3$, and $p^*(k)\le 1/k$ thereafter. Thus
$\sum p^q\le C V^{1-q}$ for some $q>3/2$ with $q(1-\sigma)<1$.
Interpolate by Hölder with the exponential moment of $p$ to obtain (5).
The bounds extend over bounded levels using bounded lengths and the
plane tails.

Fix $\eta>0$ small enough that $(1-3\eta)(1+\gamma)\ge1+\eta$
and $3\eta<1$. For $0\le t\le\eta$,
$$
\begin{aligned}
 \sum_{w\in C_b}p(w-v)^{1+t}
   &\le C V^{-t} e^{-a d(v-z_b)},\\
 \sum_{0<d(w)\le1}p(w-v)^{1+t}d(w)^{-1-\eta}
   &\le C V^{-t} e^{-a d(v)} ,
\end{aligned}                                                  \tag{6}
$$
where $z_b$ is the initial corner of $C_b$ and $a>0$ may decrease.
For the second inequality apply Hölder with powers of the three
summands $p(w-v)d(w)^{-1-\gamma}$, $p(w-v)^{3/2}$ and
$p(w-v)e^{c d(w-v)}$, respectively $1-2t-\eta,2t,\eta$.
The first exponent times $1+\gamma$ is at least $1+\eta$.
Use $d(w-v)\ge d(v)-1$ to extract the exponential gain.
For the first inequality omit the inverse weight and use
$d(w-z_b)\le1$. A zero exponent in Hölder means the factor is omitted.

Write $N_b=\sum_j e^{-a'\|j-b\|_\infty}m_j$ for sufficiently small
fixed $a'>0$. By Minkowski, $\mu\le p*(r+\check r)$, (6), and (4)
with $D_*=d$, we have
$$
 \sum_{C_b}\mu^{1+t}\le C V^{-t}N_b^{1+t},\qquad
 \sum_{0<d(w)\le1}\frac{\mu(w)^{1+t}}{d(w)^{1+\eta}}
     \le C V^{-t} N_0^{1+t}.                                  \tag{7}
$$
Indeed take the $(1+t)$th root first, apply (4) to the resulting
exponential weight, then raise back to $1+t$. The comparison with
cell indices uses $d(w-z_b)\ge\|j-b\|_\infty-1$ on $C_j$.

By Young's convolution inequality on three $\ell^{3/2}$ factors
and (5), $p^{*3}(z)\le C e^{-a d(z)}/V$. Convolve with
$r+\check r$ and apply (4) again. This gives the pointwise estimate
$$
 h(z)\le \frac C V\sum_w\mu(w)e^{-a d(w-z)} .                  \tag{8}
$$
In particular $h(z)\le C N_b/V$ on $C_b$ and $h(z)\le C N_0/V$
on $d(z)\le1$. Conversely $h(z)\ge c m_b/V$ throughout $C_b$,
since $p*p\ge c/V$ on $d\le1$ by
[Profile (5)](../width-comparison/profile.md) and the bounded-level
extension in [Diffusive decay §1](../width-comparison/heat-kernel.md).

## 3. Normalization and inverse moments

For $1\le q\le2$, $\sum N_b^q\le C\sum m_b^q$ by Young's inequality
on the cell indices. The lower estimate
$\sum_{C_b}\mu^{1+t}\ge (8V)^{-t}m_b^{1+t}$ follows from cell size.
Together with (7) and the two bounds for $h$ on $C_b$ this proves (1).
On $0<d\le1$ the inverse-power sums with factor $d^{-1-\eta}$ cost
at most $C V^{-t} N_0^{1+t}$ and $C N_0^2/V$ respectively by (7)–(8).
Divide by (1) and use $1/A\le 1+2/d$ from
[Domination §3](../thermal-weight/domination.md). Replacing lengths
below one by one can only decrease $d$, so the bound still holds.
On $d>1$ the
reciprocal is bounded. On $d\le r\le1$ use $1/d\le r^\eta/d^{1+\eta}$.
This proves (2).

## 4. Changing shape in the smoothing law

Use $M_i=\max(L_i,\tilde L_i)$ for the norm $D_*$ of §1.
Let $K_*$ be the sum of squared $\mu$ masses in cells of sides
$\lceil M_i\rceil$. Young's inequality and (5) at the two shapes give
$$
 (p*\tilde p*\tilde p)(z)\le
 \frac{C e^{-a D_*(z)}}{V^{1/3}\tilde V^{2/3}} .
$$
Indeed $D_*$ is bounded by both original norms. As in (8), apply (4)
and sum over the larger cells by Cauchy–Schwarz. For $d(z)\le1$
this gives
$$
 \tilde h(z)\le \frac{C\sqrt{K_*}}{V^{1/3}\tilde V^{2/3}} .
$$
Also (7) at $t=0$ bounds $\sum_{0<d\le1}\mu/d^{1+\eta}$ by
$C\sqrt{K_*}$, since $N_0$ there is bounded by a constant times
$\sum_w\mu(w)e^{-a'' D_*(w)}$ with small $a''>0$.

For the denominator each large cell can be partitioned into at most
$C R_-$ boxes of sides at most $\lceil\tilde L_i\rceil$. Two points
in such a box have $\tilde d$ distance at most one. By the same profile
lower bound, $\tilde p*\tilde p\ge c/\tilde V$ on their differences.
Cauchy–Schwarz within each large cell yields
$$
 \sum\mu\tilde h\ge\frac{c K_*}{\tilde V R_-}
                 =\frac{c K_*}{V R_+}.
$$
The ratio of the two bounds costs
$V R_+/(V^{1/3}\tilde V^{2/3})=R_+^{1/3}R_-^{2/3}$.
The same split as in §3 proves (3).

## 5. Two conditional transitions

Start at any $x\ne0$ and put $\mu=P_x$. Draw $Y\sim\mu$ and independently
draw $U$ as the difference of two offsets of law $\tilde p$, so
$Y+U\sim\tilde h$. Compare the following events.

* For a collision take a second independent step from $x$ and test
  equality with $Y+U$.
* For a return take a step from $Y+U$ and test equality with $x$.
  Count $Y+U=0$ as failure.

Writing $C_x,B_x$ for these probabilities respectively,
[detailed balance](../signed-drift/kernel.md) and (3) yield
$$
 1\le\frac{B_x}{A(x) C_x}
 =\frac{\sum_{w\ne0}\mu(w)\tilde h(w)/A(w)}
        {\sum_{w\ne0}\mu(w)\tilde h(w)}
 \le C R_+^{1/3}R_-^{2/3}.                                   \tag{9}
$$
With the same shape and level used for the offsets,
$C_x\asymp K/V$ and $K\ge c(1+\log s)^{-3}$.
Indeed the free displacement is within $d$ distance $C(1+\log s)$
of one of $\pm x$ except with probability at most $c_0/(2s)$ by
the plane tails. Take $c_0>0$ so $A(x)\ge c_0/s$ by
$1/A\le 1+2/d$ and $\max L_i\le s$. Conditioning leaves at least
half the mass in $O((1+\log s)^3)$ cells. Apply Cauchy–Schwarz.

At matched levels one can also produce the offset with a third
conditional transition, up to a negligible error for large $s$.
Choose $z=\lceil s^2\rceil e_1$ at the smoothing shape and make
one transition from $z$. Orient its output so the first component
is nonnegative, breaking ties fairly, and subtract $z$.
Dropping the conditioning changes this law in total variation by
at most $1-\tilde A(z)\le e^{-s/2}$. Without conditioning, the
oriented offset agrees with the original difference of independent
offsets whenever that difference has first component greater than
$-z_1$. The exceptional probability is $O(e^{-c s})$ by the plane
tails. Both event probabilities therefore change by $O(e^{-c s})$.
At matched levels this is a vanishing relative error uniformly in
$x$, including for different shapes. The two balls used above meet
at most $O((1+\log s)^3)$ cells even with the larger sides
$\lceil M_i\rceil$. Thus $K_*\ge c(1+\log s)^{-3}$, and §4 gives
$C_x\ge c K_* /(V R_+)$ with $V R_+=\prod_i M_i\le s^3$.
Use $B_x\ge c_0 C_x/s$. This replacement is only used for large $s$.

For $x=e_1$, the same-shape quotient $C_x/B_x$ can replace $F_J$
in [the width comparison](../width-comparison/comparison.md) up to
constant factors, using (9) and the two independent offsets at all
levels.

## 6. A single random starting point for the return

At any $x\ne0$ take $Y\sim P_x$ and define
$Z=V P_Y(x)/A(x)$. For $u\ge1$,
$$
 \Pr(Z>u)\le C u^{-\eta},\qquad
 \Pr(Z<u^{-1})\le C(1+\log(su))^3/u .                         \tag{10}
$$
Indeed detailed balance gives $Z=V\mu(Y)/A(Y)$. By (1)–(2),
$\mathbb E Z^\eta\le C V^\eta\sum\mu^{1+\eta}\le C$.
For the lower tail, use the free displacement bound in §5 with
exceptional probability $c_0/(su)$ before conditioning. After
conditioning this costs at most $1/u$. The remaining region has at
most $C V(1+\log(su))^3$ sites, each contributing less than $1/(Vu)$
to the event since $A(Y)\le1$.

For the width take $x=e_1$ and define the observable
$$
 T_J^*(s,Y)=\min\left(\sqrt s,\frac1{V P_Y(x)}\right).
$$
The untruncated expectation is infinite by detailed balance, strict
positivity of all entries and $\sum_w A(w)=\infty$. In contrast,
$$
 \frac{c}{A(x)}\le\mathbb E[T_J^*\mid s]\le
 \frac{C(1+\log s)^3}{A(x)} .                                  \tag{11}
$$
For the lower bound choose fixed $u$ large in (10), using
$1/A(x)\le C\sqrt s$ from [Comparison (1)](../width-comparison/comparison.md).
For the upper bound keep the same region used for (10) with $u=s$.
Its complement costs at most $1/\sqrt s$. Each retained site costs
at most $\mu(w)/(V P_w(x))=A(w)/(V A(x))$.

Sample $s$ under the common law $\omega_M$ of
[Comparison §1](../width-comparison/comparison.md), then $Y\sim P_{x,s}$
at the chosen shape. For $M\ge2$,
$$
 c M W_J^{\rm rev}(M)
 \le \mathbb E T_J^*
 \le C (1+\log M)^3 M W_J^{\rm rev}(M).                         \tag{12}
$$
Use (11) up to $s=M^4$. Above that cutoff the cap alone costs
$O(M\int_{M^4}^\infty s^{-3/2}ds)=O(M^{-1})$, absorbed since
$M W_J^{\rm rev}\ge c$. Thus (12) preserves the signed log-width
test with $O(\log\log(3M))$ error before division by $\log M$.
The observable uses the volume and a conditional return probability
at a single sampled displacement. A single Bernoulli outcome cannot
evaluate this reciprocal. The estimates do not rule out the separation
of ordinary-level tails at two shapes. The unsmoothed squared-row
bound also remains open.
