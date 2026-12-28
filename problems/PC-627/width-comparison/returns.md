# A uniform local limit and two prescribed returns

At $s\ge2$ use $X,\mu=A,P,Q,p,V,d$ from [Diffusive decay](heat-kernel.md).
In particular $P$ is on $X$ while $Q$ acts on the entire lattice, with
$Q(x,z)=[u(z-x)+u(z+x)]/2$ and $u=p*p$. All rows on $X$ are extended by
zero at the omitted point. For integer $n\ge 6$ we prove
$$
 \boxed{\quad
 \sup_{x,y\in X}
 \left|\frac{P^{2n}(x,y)}{A(y)}-Q^{2n}(x,y)\right|
 \le \frac{C}{V n^{3/2}}\,\frac{1+\log s}{\sqrt n}.
 \quad}                                                        \tag{1}
$$
The diagonal estimate is relative. It is uniform in the anisotropy of
the three lengths at a given fixed shape. In particular set
$y_{s,n}=\lceil sn\rceil e_1$. Then
$$
 \boxed{\qquad
 \frac{P^{2n}(e_i,e_i)}{2P^{2n}(y_{s,n},y_{s,n})}
 = A(e_i)\left(1+O_J\left(\frac{1+\log s}{\sqrt n}\right)\right)
 \qquad (i=1,2,3).
 \qquad}                                                      \tag{2}
$$
We prove (2) for $n\ge C_J(1+\log s)^2$ so that one can divide estimates.
The large displacement and the integer step count can be identical for
two unrelated shapes. Neither choosing the two starting points nor
evaluating the ratio requires any length as input.

## 1. Free displacement estimates

Let $u_j=u^{*j}$. For $j\ge1$, $Q^j(x,z)=[u_j(z-x)+u_j(z+x)]/2$
by evenness. We will use
$$
 \|u_j(\cdot-h)-u_j\|_1\le C d(h)/\sqrt j,\quad
 \|u_j\|_\infty\le C/(V j^{3/2})\quad(j\ge2),\quad
 \sum_z d(z)^2 u_j(z)\le Cj .                                   \tag{3}
$$
Here and below a row norm uses counting measure. For the first bound
we can also use $C(1+d(h))/\sqrt j$ if no estimate at microscopic
translations is desired. We give details for the sharper version.

By [Profile (5)](profile.md), $p$ dominates a fixed positive multiple
of the uniform product law on $\prod_i[-\lceil L_i\rceil,\lceil L_i\rceil]$.
This holds for $s\ge2$ by the bounded-level argument of [Diffusive decay §1](heat-kernel.md).
Also $\|p*p*p*p\|_\infty\le\|p\|_{4/3}^4\le C/V$ by Young's inequality:
use $p^*(r)\le C V^{-1/3}r^{-2/3}$ up to $V$ and $1/r$ thereafter as in
[Four steps §1](steps.md).

For $b\ge1$ the sum of $k\ge1$ independent uniforms on $\{-b,\ldots,b\}$
has maximum mass at most $C/(b\sqrt k)$. Indeed the characteristic
function $\phi(\theta)=\sin((2b+1)\theta/2)/[(2b+1)\sin(\theta/2)]$
satisfies $|\phi|\le e^{-c b^2\theta^2}$ for $|\theta|\le2/b$ within
$[-\pi,\pi]$. Use $1-|\phi|^2=\mathbb E[1-\cos(\theta(Z-Z'))]$
with two independent draws and $1-\cos v\ge c v^2$ for $|v|\le4$.
For $2/b\le|\theta|\le\pi$ use $|\phi|\le\pi/4$ and
$\int|\phi|^2 d\theta/(2\pi)=1/(2b+1)$. Integrating the $k$th power in
absolute value proves the claim for $k\ge2$, and $k=1$ is immediate.
This convolution is symmetric and unimodal by decomposing each factor
into centered interval indicators and counting overlaps. Its $\ell^1$
change under translation by one is twice its maximum. For a sum of $k$
product draws we thus have a maximum $C/(V k^{3/2})$ and translation
bound $C d(h)/\sqrt k$ by telescoping.

For $j\ge4$ reserve four of the $2j$ draws from $p$ and independently
use the uniform component with its fixed probability in each remaining
draw. Except with probability $O(e^{-cj})$, at least $c'j$ such uniforms
occur, by the binomial tail bound. Convolving with further probabilities
cannot increase either norm. On the exceptional event the reserved four
draws give the maximum bound $C/V$. For translation, a single reserved
$p$ has change at most $2\sum_i |h_i|/L_i$ by coordinate monotonicity
and the central plane estimate [Profile (4)](profile.md). The finitely
many smaller $j$ follow directly from the same reserved-draw bounds
(one draw for translation, four for the maximum). The second moment
in (3) follows from the centered independent sums and the axial tails
[Growth (G2)](../layer-comparison/growth.md), or the trivial geometric
tail at $\xi_i<1$.

In particular $c/(V n^{3/2})\le u_{2n}(0)\le C/(V n^{3/2})$. For the
lower bound, $u_n$ puts mass at least $1/2$ in $d\le C\sqrt n$, a set
of at most $C' V n^{3/2}$ sites. Use Cauchy–Schwarz and
$u_{2n}(0)=\sum u_n^2$. Hence $Q^{2n}(x,x)$ lies between fixed
multiples of $1/(V n^{3/2})$ uniformly in $x$.

## 2. Total error of the perturbed walk

Let $\Delta_z=P(z,\cdot)-Q(z,\cdot)$ for $z\ne0$. This signed row has
mass zero and $\|\Delta_z\|_1\le2(1-A(z))\le 2e^{-d(z)/2}$ by
[Diffusive decay (4)](heat-kernel.md). Put
$B(z)=\sum_w d(w)|\Delta_z(w)|$. We need
$$
 B(z)\le C e^{-c d(z)}/A(z),\qquad
 \sup_{z\ne0} B(z)\le C(1+\log s).                              \tag{4}
$$
For $d(z)\ge1$, the measure $Q(z,\cdot)-A(z)P(z,\cdot)$ is dominated
by $Q(z,\cdot)$ and has mass at most $e^{-d(z)/2}$. Its first moment
is at most $C(1+d(z))e^{-d(z)/4}$ by Cauchy–Schwarz and (3). The
remaining term $(1-A(z))P(z,\cdot)$ obeys the same bound since $A(z)$
is bounded below there. For $d(z)<1$ the first inequality follows by
$A(z)P\le Q$. Also $d(z)\ge1/s$ off zero since $L_i\le s$ by
[Domination §3](../thermal-weight/domination.md). Hence $A(z)\ge c/s$.
The one-step $Q$ tail in this region is $O(e^{-ct})$ for $d(w)>t$
by the axial tails. Integrating $\min(1,Cs e^{-ct})$ gives the second bound.

For all $x\in X$, $j\ge5$, [Diffusive decay (1)](heat-kernel.md) gives
$$
 \sum_z P^j(x,z)(B(z)+\|\Delta_z\|_1)\le C j^{-3/2},             \tag{5}
$$
since $\sum_z e^{-c d(z)}\le CV$. For $1\le j\le4$ this expectation
is bounded by a constant using $\sum_zP^j(x,z)/A(z)\le C$ from
[Four steps (2)](steps.md). For $j=0$ the bound is $C(1+\log s)$.

Extend $P$ by any stochastic row at zero. Expand the difference by
$$
 P^n-Q^n=\sum_{j=0}^{n-1} P^j(P-Q)Q^{n-1-j}.
$$
Starting in $X$, $P^j$ never visits zero. For $j<n/2$ use the zero mass
of $\Delta_z$ to subtract $Q^{n-1-j}(0,\cdot)$ from every following
row of $Q^{n-1-j}$. By (3) this bounds the resulting norm by
$C B(z)/\sqrt n$. For $j\ge n/2$ use the contraction bound
$\|\Delta_z\|_1$. Summing (5) and the initial terms yields
$$
 \|P^n(x,\cdot)-Q^n(x,\cdot)\|_1\le C(1+\log s)/\sqrt n .       \tag{6}
$$
In particular all but the initial term in this proof cost $O(n^{-1/2})$,
uniformly in $s$.

## 3. Relative diagonal accuracy and the factor of two

By reversibility,
$$
 P^{2n}(x,y)/A(y)=\sum_{z\in X}P^n(x,z)P^n(y,z)/A(z).
$$
Replacing $1/A(z)$ by one costs at most
$$
 \sup_z[P^n(y,z)/A(z)]\sum_z P^n(x,z)(1-A(z))
 \le C/(V n^3)
$$
by [Diffusive decay (1),(4)](heat-kernel.md).
Now replace the two unweighted rows by $Q^n$ on the full lattice.
By (6) and the maximum bounds on both kernels the error is at most
$C(1+\log s)/(V n^2)$. The resulting inner product is $Q^{2n}(x,y)$
by symmetry. This proves (1).

For $x=e_i$, the displacement $2x$ has $d(2x)\le2$. Split $u_{2n}$
into $u_n*u_n$ and apply (3) to get
$|u_{2n}(2x)-u_{2n}(0)|\le C/(V n^2)$.
For $y=y_{s,n}$, $d(y)\ge n$ and $1-A(y)\le e^{-n/2}$. In the convolution
at $2y$ at least one increment has norm at least $n$. By (3) its
probability is $O(1/n)$, while the other factor is at most
$C/(V n^{3/2})$. Thus the local free diagonal is
$u_{2n}(0)(1+O(n^{-1/2}))$, and the remote one is
$\tfrac12 u_{2n}(0)(1+O(1/n))$. Combining with (1) proves (2).
The factor two arises from random ordering of the two sinks.
