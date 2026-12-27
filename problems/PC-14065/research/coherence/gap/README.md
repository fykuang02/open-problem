# A gap in the Pauli support of one averaged current

[Common lag witness](../../resonance/drift.md) · [Moment subdivision](../../further/cut.md) · [Arithmetic checks](check.py)

## 1. A necessary condition at the lower width exponent

We give a test on the ordinary squared Pauli coefficients of **one linear current packet**. It follows from the same angular signal that forces the separated-momentum four-point contribution. The estimate is necessary under saturation of the present lower exponent. It does not assert saturation or prove an unconditional improvement.

Work in the exchange-one spin-half XXX chain in the normalized product trace. Use $S_i=\sigma_i/2$, $J_i=S_i\times S_{i+1}$, $U_v$ for Heisenberg evolution, $B_i(v)=\int_0^v U_u J_i\,du$ and Jordan multiplication in cross products. Suppose the box width $W(v)$ from the common lag witness obeys $W(v)\le v^{h+o(1)}$ at dyadic times, where $h=0.657113111778886\ldots$ solves $10h^3-29h^2+33h-12=0$. Write

$$
 z=1/h,\qquad \ell=2z+2h-3,\qquad e=r^{h-1}.
$$

Take the sequence of spatial masks $\chi$, scales $r$, averaging lengths $L=r^{\ell+o(1)}$ and external times $t$ in [the common lag result, Section 4](../../resonance/drift.md). The masks are smooth, real and even at $|q|\asymp 1/r$ with uniform bounds in rescaled momentum. Use its normalized spin packet

$$
 M=r^{-1/2}\frac{\chi(q)}{e^{-iq}-1} S,\qquad
 D=(U_r-1)M=r^{-1/2}\chi(q) B(r).
$$

These are vector fields at the origin unless translated. Fix parameters

$$
 0<\kappa<2-h-\frac{1+\ell}{2}=0.163965\ldots,\qquad
 m=\lfloor r^\kappa\rfloor,\qquad 0<b<2(1-h).
$$

The following time filter and current will be used.

$$
 A_m=\frac1m\sum_{a=0}^{m-1}U_{ar},\qquad C=A_m^*A_m D .
$$

Choose any fixed sufficiently small $\eta>0$ with $\eta<\kappa b$. Let $P$ be the orthogonal projection in the ordinary tracial norm onto Pauli strings with the following properties, using $R=\lceil r^{1+\eta}\rceil$.

* Exactly one nonidentity letter lies in $[-R,R]$.
* All other nonidentity letters lie within one interval $[d-R,d+R]$ for some integer $d$ with $r m^b<|d|\le C_* rm$. There is at least one such other letter.

Here $C_*$ is any sufficiently large fixed constant. Each word is counted once even if several intervals qualify. For every spin axis $a$,

$$
 \boxed{\quad
 e^2m^{-1-o(1)}\ \le\ \|P C^a\|_2^2
 \ \le\ \|C^a\|_2^2\ \le\ e^2m^{2h-2+o(1)} .
 \quad} \tag{1}
$$

Thus the fraction carried by these words must be at least $m^{-(2h-1)-o(1)}$. For instance one can use $m=\lfloor r^{0.15}\rfloor$, $b=2/3$ and arbitrarily small fixed $\eta>0$. The centers are then separated by at least $r^{1.1+o(1)}$ and the necessary fraction is at least $r^{-0.04713393\ldots-o(1)}$. A stronger upper bound on this particular projection could rule out saturation. Finite propagation alone does not exclude the required distances.

## 2. Linear and fourth moment bounds

Under the width hypothesis, $\|(U_{nr}-1)M^a\|_2\le r^{o(1)}e\, n^h$ for $1\le n\le m$, by the mask estimate in [Section 2 of the lag proof](../../resonance/drift.md). In particular $A_mD=(U_{mr}-1)M/m$ gives the upper bound of (1).

We also need $\|D^a\|_4\le e\,r^{o(1)}$. To see this, fix $\nu>h$ and a large even $p$ such that $1/p<\nu-1/2$. For dyadic lengths $l$, any $0\le s\le l$, write $Y_l(s)$ for the mean of $B_i^a(s)$ over $l$ consecutive sites. Its second norm is at most $C_\nu l^{\nu-1/2}$ by the box bound extended from dyadic to real times using binary subdivision. The same estimate holds in $p$-norm with a new constant. Indeed for a large fixed power of two $n$ and $l\ge n$, [the subdivision inequality (4)](../../further/cut.md) gives, for $K_p(l)=\sup_{s\le l}\|Y_l(s)\|_p$,

$$
 K_p(l)\le C_p n^{1/p} K_p(l/n)
        + C_{p,\nu}\sqrt n (l/n)^{\nu-1/2} + Cn e^{-c l/n}.
$$

The coefficient after division by $l^{\nu-1/2}$ is less than $1/2$ on choosing $n$ large, so induction suffices. To apply this to $\chi$, factor it into the box multiplier of length $l=r/2^j$ and a smooth multiplier supported on the same annulus. A sufficiently large fixed $j$ keeps that box multiplier bounded away from zero on the support. The second factor has uniformly bounded kernel first norm by rescaled smoothness. Subdivide time $r$ into $2^j$ steps of length $l$ and multiply by $r^{-1/2}$. Taking $\nu\downarrow h$ proves the fourth moment bound. Each $M^a$ has bounded fourth norm by independence of the site spins along a single axis. Hence

$$
 F=((U_r M)\times M)^z=(D\times M)^z,\qquad
 \|F\|_2\le e\,r^{o(1)} .
$$

All the fields $M,D,F$ may be localized by normalized trace conditional expectation on the radius-$R$ interval, with error smaller than every inverse power of $r$ even in operator norm. Indeed the tails of the spatial kernels have arbitrarily high polynomial decay in $R/r$, and the evolution only reaches time $r$ before localization. Use [finite propagation](https://arxiv.org/abs/1004.2086) on the retained half interval. For $C$, whose time span is at most $mr$, use radius $C_*mr/2$ instead. All localized components are centered by rotation symmetry.

## 3. A positive temporal average and the frozen spin

Write $[\,]^L$ for averaging over $L$ consecutive translates. The lag test at $v=r$ gives a bounded-second-norm test $Z$ supported at time frequencies $|\xi|\le4/t$ such that

$$
 |(Z,[F]^L)|\ge r^{1-z-o(1)}
             = e\sqrt{r/L}\,r^{-o(1)} .
$$

The multiplier of $A_m$ tends to one uniformly on this support since $mr\ll t$ by powers. Thus $\|A_m[F]^L\|_2^2\ge e^2(r/L)r^{-o(1)}$. Also $\|[F]^L\|_2\le e\sqrt{r/L}\,r^{o(1)}$ by independence of disjoint localized copies. In this latter bound one may use any smaller fixed positive exponent in the localization radius and then take it to zero.

Expand $A_m^*A_m F$ as a convex sum over lags $nr$ with $|n|<m$. Replace $U_{nr}M$ in the second leg by $M$. For either sign of $n$, $\|(U_{nr}-1)M^a\|_4\le |n|\|D^a\|_4$ by telescoping. Hence

$$
 \|A_m^*A_m F-(C\times M)^z\|_2\le m e^2 r^{o(1)} .
$$

This is power-smaller than $e\sqrt{r/L}$ by the choice of $\kappa$. Consequently

$$
 \left|([F]^L,[(C\times M)^z]^L)\right|\ge e^2(r/L)r^{-o(1)}. \tag{2}
$$

Freezing occurs after applying the positive time average. Its purpose is to keep an unevolved single spin in the second leg.

## 4. Removing shorter distances and projecting the current

Expand (2) in relative displacement $d$ and multiply by $L$. Up to negligible errors, for at least one pair of axes $a,c$ the following holds with $w_d=(1-|d|/L)_+$,

$$
 \left|\sum_d w_d(C^a,(\tau_d F)\circ M^c)\right|
      \ \ge\ e^2 r^{1-o(1)} . \tag{3}
$$

Cyclicity of the trace justifies the reordering. Localize $F,M$ as above. Terms with $|d|>C_*mr$ are negligible by localization of $C$ and centering of $\tau_d F$.

For $|d|\le 3R$, each term costs at most $e^2m^{h-1}r^{o(1)}$ by tracial Hölder on $C,M,F$ with exponents $2,\infty,2$ after clipping $M$ at a sufficiently large multiple of $\sqrt{\log r}$. The spin is subgaussian, also after the chosen localization, and polynomial operator bounds suffice for the tail. Thus this range is negligible for $\eta<\kappa(1-h)$.

For $3R<|d|\le D_*$, the two factors in $(\tau_dF)M^c$ have disjoint supports. Each product has second norm at most $e r^{o(1)}$. Products for two displacements more than $2R$ apart are orthogonal by factorization and centering. Consequently the second norm of their weighted sum is at most $e\sqrt{D_* R}\, r^{o(1)}$. At $D_*=rm^b$ the contribution to (3) divided by $e^2 r$ is at most

$$
 m^{h-1+b/2} r^{\eta/2+o(1)} ,
$$

negligible for $\eta<\kappa(2-2h-b)$.

In the remaining range the sum of products is in the range of $P$ by the two support conditions. Applying the same norm estimate with $D_*=C_*rm$ and using (3) yields

$$
 \|PC^a\|_2\ge e m^{-1/2}r^{-\eta/2-o(1)} .
$$

For a given projection radius $R$, the proof works with every smaller fixed positive localization exponent in place of $\eta$, keeping the displacement threshold unchanged. Its smaller projected space lies inside the given one, so taking that exponent down to zero removes the $r^{-\eta/2}$ loss in the limiting power. Finally $P$ commutes with global spin rotations, hence all three axes have the same projected norm. This proves (1).
