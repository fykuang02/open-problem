# Two prescribed axes must carry a macroscopic response

Fix one strictly positive coupling vector $J$ of the nearest-neighbour
ferromagnet on the simple cubic lattice. Use zero field below criticality,
one term $\beta J_i\sigma_z\sigma_{z+e_i}$ per edge in the log weight,
and level $s=\chi$. As in [Shells](../width-ratios/shells.md) write
$$
 p=G/s,\quad e_0=\tfrac12\sum_i J_i\sigma_0(\sigma_{e_i}+\sigma_{-e_i}),
 \quad R(x,y)=\operatorname{Cov}(e_0,\sigma_x\sigma_y),\quad
 m=\chi'(\beta),\quad Q_s(x,y)=R(x,y)/m.
$$
Write $\xi_i=\xi_i(s)$ for the exponential lengths, $d(x)=\max_i|x_i|/\xi_i$.
Fix **any two different axes** $i,j$. Let $E_s$ consist of ordered pairs
$(x,y)$ satisfying
$$
 d(x),d(y)\le D,\quad
 \min(|x_k|,|y_k|)\ge a\xi_k\quad (k=i,j),\qquad
 \big||x_k|-|y_k|\big|\ge a\xi_k\quad (k=1,2,3).
$$
There are fixed $a,c>0$, $D,C<\infty$ such that for $v\ge u$ sufficiently large,
$$
 \boxed{\displaystyle
 \int_u^v Q_s(E_s)\,\frac{ds}{s}
 \ \ge\ \log\frac{\xi_i(v)\xi_j(v)}{\xi_i(u)\xi_j(u)}
          -(1-c)\log(v/u)-C .}                                  \tag{1}
$$
Consequently, for each prescribed pair of axes the levels with
$Q_s(E_s)\ge c/2$ have positive lower logarithmic density. Indeed
$\xi_k(s)\gtrsim\sqrt s$ by [Planes (4)](../fixed-ratios/planes.md),
so fix $u$ and send $v$ to infinity. There is no assumption of a power
law. If the two ratios $\log\xi_k(s)/\log s$ have limits, the fraction
has positive lower limit in **each** band
$[S^\alpha,S^\beta]$ for fixed $0<\alpha<\beta$ as $S\to\infty$.
The starting scale for this last conclusion can depend on the band.

The pair is prescribed **before** choosing the levels. We have not
proved simultaneous escape on all three axes. The average in (1) is
logarithmic in susceptibility. A large collection of such levels can
have small mass under the original thermal law.

## 1. Displacement and marginal tails

Use the centered Gram identity of [Shells (2)](../width-ratios/shells.md).
For real Hilbert vectors $Y_x$ one has
$$
 \sum pY=0,\quad r(x)=p(x)\|Y_x\|^2,\quad \sum r=1,\quad
 Q_s(x,y)=\tfrac12p(x)p(y)\|Y_x-Y_y\|^2,\quad 2Q_{s,1}=p+r .
$$
In particular $Q_s\le p\otimes r+r\otimes p$. Write $P_s$ for the
law of $y-x$ under $Q_s$. Translation of the differentiated edge
gives $P_s(w)=\partial_s G_s(w)$, as in
[Persistent §1](../mixed-comparison/persistent.md). For every $D\ge1$,
$$
 \int_u^v r_s\{d_s>D\}\,d\log s\le C_1 e^{-c_1 D}(1+\log(v/u)). \tag{2}
$$
Indeed $p_s\{d_s>D\}\le6e^{-D}$ by the plane tails.
On the event $d_s(x)>D$, either $d_s(y-x)>D/2$ or both sites
have $d_s>D/2$. The latter costs at most $2p_s\{d_s>D/2\}$
by the product bound just stated. On $S\le s\le2S$ the lengths
increase and $\xi_k(2S)\le6\xi_k(S)$ by monotonicity of the central
plane mass $B_k$ and $\xi_k\le s/B_k\le3\xi_k$.
Thus the first event costs in integrated probability at most
$$
 \frac1S\sum_{w:d_{2S}(w)>D/12}\int_S^{2S}P_s(w)\,ds
 \le 2p_{2S}\{d_{2S}>D/12\}\le12e^{-D/12}.
$$
Use $r\le2Q_{s,1}$ and cover by successive doublings. The constants
are independent of $D$. This avoids a loss from dividing an
unconditioned tail by a small disconnection probability.

## 2. A strict gain when only one coordinate escapes

For $k=i,j$ write $f_{k,h}(w)=\exp(-|w_k|/(h\xi_k))$,
$m_{k,h}=p_s(f_{k,h})$ and $g_{k,h}=P_s(f_{k,h})/m_{k,h}$.
For fixed $0<h_0<1$ and $h_0\le h\le1$ one has
$c_2 h\le m_{k,h}\le3h$ at large $s$, by [Filter (6)](../width-comparison/filter.md).
Take $0<b<h_0$ and let $U$ be the union of the two strips
$|x_i|<b\xi_i$ or $|x_j|<b\xi_j$. At sufficiently large levels
$p(U)\le6b$. Put $T=U^c$ and $E^*=\{x:d(x)>D\}$.
For each filter, retain in $Q_s(f(x-y))$ only the two orders of
$U\times T$. Expanding the squared distance gives
$$
 g_{k,h}\ \ge\
 \sum_{x\in U} r(x)\frac{(p*f_{k,h})(x)}{m_{k,h}}
 - C\sqrt b/h_0 .                                               \tag{3}
$$
In fact the omitted part of the convolution has mass at most $p(U)$,
and the mixed inner product costs at most
$2(\sum_U p\|Y\|)(\sum_T p\|Y\|)\le 2\sqrt{p(U)}$.

At each $x\in U$ one of the ratios in (3) is at least
$e^{-b/h_0}$. If also $x\notin E^*$, the **other** ratio is at
least $\theta_D>0$ independently of $h_0$: sum the axial marginal
over $|y_k-x_k|\le h\xi_k$ and use
$p\{y_k=n\}\ge e^{-|n|/\xi_k}/(6\xi_k)$ from
[Planes (1)–(2)](../fixed-ratios/planes.md). One can use
$\theta_D=e^{-D-2}/18$ for sufficiently large $s$. Thus
$$
 (1-g_{i,h})+(1-g_{j,h})
 \le 1-\theta_D+(1+\theta_D)r(T)
       +\theta_D r(E^*)+C\sqrt b/h_0.                            \tag{4}
$$
The coefficient $\theta_D$ on the tail is important.

## 3. Integration with the two lengths

Average (4) with normalized $d\log h$ on $[h_0,1]$. For each $k$
the integral of $1-\bar g_k$ in $d\log s$ is at least
$(1-\epsilon)\log(\xi_k(v)/\xi_k(u))-C_2$, for arbitrarily small
$\epsilon>0$ by choosing $h_0$ small. This is
[Filter (9)](../width-comparison/filter.md). Indeed at fixed filter
width $l$, the derivative of $\log p_s(\exp(-|x_k|/l))$ in $\log s$
is $g-1$. The extra term at $l=h\xi_k(s)$ is the $\log h$
derivative times $d\log\xi_k$. Its average coefficient is
$\log(m_{k,1}/m_{k,h_0})/\log(1/h_0)\ge1-C/\log(1/h_0)$.
Continuous monotone lengths suffice for this chain rule.
The endpoint change at fixed $h$ is bounded by $\log(3/c_2)$.

To retain coefficient **one** on the length term in (1), a further
gain on $T$ is useful. Here is the precise choice of constants.
By $s/B_k\asymp\xi_k$ each length logarithm grows by at most
$\log(v/u)+\log3$. Choose $D_0$ large enough that (2) costs at
most $(1+\log(v/u))/16$ for $D_0$. Use $D_0$ in (4) and
write $\theta=\theta_{D_0}$. Choose $h_0$ so that $2\epsilon\le
\theta/16$, and then $b$ so small that $C\sqrt b/h_0\le\theta/16$.
With $N=\log(v/u)$ and $L=\log(\xi_i(v)\xi_j(v)/(\xi_i(u)\xi_j(u)))$
we obtain
$$
 L\le(1-3\theta/4)N+(1+\theta)\int_u^v r_s(T)\,d\log s+C_3 .
                                                                  \tag{5}
$$
To remove the excess coefficient, retain **also** $T\times T$ in (3).
For clarity the extra estimate follows from the intermediate-point
argument of [Filter (8)](../width-comparison/filter.md).
Set $A=T\cap\{d\le D_0\}$. For $x,y\in A$ choose intermediate $z$
in that same box, with $|z_i-x_i|\le h\xi_i$ and
$|z_j-y_j|\le h\xi_j$, excluding **both** strips. Each clipped
interval has at least $h\xi_k/2$ available sites if $b<h_0/8$.
By [Profile (5)](../width-comparison/profile.md) the resulting
$p$-mass is at least $c_{D_0}h^2$. Average
$\|Y_x-Y_y\|^2\le2\|Y_x-Y_z\|^2+2\|Y_z-Y_y\|^2$ over this set
with weights proportional to $p$. Sum in $p(x)p(y)$ on $A^2$.
In the first term the sum in $y$ costs at most $3h$ by the plane
maximum, and the second has the same bound in $x$. Thus
$$
 \sum_{k=i,j}\frac{\sum_{x,y\in T} Q_s(x,y) f_{k,h}(x-y)}{m_{k,h}}
 \ge c_{D_0}' Q_s(A,A).
$$
Since $Q_s(A,A)\ge 2Q_{s,1}(A)-1\ge r(T)-p(U)-p(E^*)-r(E^*)$,
one can **decrease** the original $\theta$ before choosing $h_0,b$
to no more than $c_{D_0}'$. In (4) subtract $\theta Q_s(A,A)$.
Now the coefficient of $r(T)$ is one, and the two tails together
cost at most $\theta(1+N)/4$ by taking $D_0$ initially large
enough for $p(E^*)\le1/16$ and (2) with cost $(1+N)/16$.
Indeed their terms are $\theta[p(E^*)+2r(E^*)]$.
Take $b$ small enough that also $p(U)\le1/16$.
This gives $L\le(1-\theta/2)N+\int r_s(T)d\log s+C_4$.

Finally $Q_s(T,T)\ge r(T)-p(U)$. Reduce $b$ further so
$p(U)\le\theta/16$. For the upper cutoff use a **second**, possibly
much larger $D$ in (2), so the integrated loss from either site
outside $d\le D$ is at most $\theta(1+N)/16$.
For each axis $k$ the probability of
$\big||x_k|-|y_k|\big|<a\xi_k$ is at most $C a+O(1/\xi_k)$
by $Q_s\le p\otimes r+r\otimes p$ and the plane maximum.
Taking $a\le b$ sufficiently small, then the initial level large,
proves (1) with for example $c=\theta/4$.

No result about the sign of a difference of two models is used in
this proof. The macroscopic mass is an estimate within each model.
