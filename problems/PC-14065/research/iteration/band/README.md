# What the angular resonance forces in the spin spectrum and total current

[Instantaneous test and common lags](../../resonance/drift.md) · [Translation fibers](../../yangian/README.md) · [Total current](../../next/total/README.md) · [Single-bond comparison](../../deeper/bridge.md) · [Arithmetic check](check.py) · [Output](check_output.txt)

Use the exchange-one XXX chain at infinite temperature, $S_i=\sigma_i/2$, $J_i=S_i\times S_{i+1}$, $B_i(v)=\int_0^v U_wJ_i\,dw$, the normalized product trace $\omega$ and Jordan multiplication in cross products. Denote the length-$L$ spatial average by brackets with superscript $L$. Use
$$
 W(v)=\sup_{L\ge1}\sqrt L\,\|[B^z(v)]^L\|_2,\qquad
 X(v)^2=\sum_x\omega(B_0^z(v) B_x^z(v))
       =\sum_x x^2\omega(S_0^z U_v S_x^z).
$$
The second equality follows from spin continuity in the translation fibers. In particular $X(v)$ is the norm of the integrated current at zero momentum. Taking $L\to\infty$ in the box variance gives $X(v)\le W(v)$ by finite propagation. Set $H(R)=\sup_{0\le v\le R}X(v)$. Write $\mu_0$ for the temporal spectral measure of $J^z$ in the zero-momentum fiber and $N_0(y)=\mu_0([-y,y])$.

Let $h=0.6571131117788859\ldots$ solve $10h^3-29h^2+33h-12=0$. There are two consequences of the hypothesis $W(v)\le v^{h+o(1)}$ at dyadic times.

1. For **every large real** $R$,
   $$
   X(R)=R^{h+o(1)},\qquad N_0(1/R)=R^{2h-2+o(1)}.                \tag{1}
   $$
   This controls the signed second spatial moment, including times at which oscillations in the integrated-current multiplier could have reduced it.
2. The same spatial spin packet that enters the angular test must carry mass at the two frequency powers $r^{-1}$ and $r^{-1/h}$ and in arbitrarily many disjoint windows of intermediate powers. The precise lower bounds are in Section 3. This excludes an approximation supported at just the two powers with a sufficiently small remainder.

The slow-width hypothesis is open. These implications do not increase the unconditional width exponent.

## 1. The short average retains zero-momentum information

First assume $W(v)\le C v^\nu$ at dyadic times with $h\le\nu<2/3$. Binary subdivision extends this to every $v\ge1$. For each large dyadic horizon $T$ use the [instantaneous test, equations (1)–(3)](../../resonance/drift.md). Put $L=\lfloor c_*T^{2-2\nu}\rfloor$. There are $t,r$, $L=t^\lambda$, $r=t^\rho$, a spatial spin packet $M=r^{-1/2}\chi(q)S/(e^{-iq}-1)$, and $G=r(\dot M\times M)^z$, where $\chi$ is a smooth mask at $|q|\asymp1/r$. The test gives
$$
 \|\Pi[G]^L\|_2\ge t^{\lambda/2-\nu-o(1)},\quad
 \lambda\ge\lambda_0-o(1),\quad
 \frac{\lambda-\nu}{q_*}-o(1)\le\rho\le
     \frac{\nu-\lambda/2+(\lambda-\lambda_0)/4}{p_*}+o(1),        \tag{2}
$$
where $\lambda_0=6-8\nu$, $q_*=\nu-1/2$, $p_*=(1-\nu)/\nu$ and the output projection $\Pi$ has frequencies $|\xi|\le4/t$. Here $r\ll L\ll t$ by powers.

We sharpen the short average bound used there to
$$
 L\|\Pi[G]^L\|_2^2\ \le\ r^{-1+o(1)} H(r)^2.                   \tag{3}
$$
Indeed the [fiber perturbation inequality (2)](../../yangian/README.md) gives $\|B^a(v)\|_q\le X(v)+3|q|\int_0^v X(w)\,dw\le C H(r)$ on this annulus for $0\le v\le r$. Since $\Delta_v M=(U_v-1)M=r^{-1/2}\chi(q)B(v)$, integration in momentum gives
$$
 \sup_{0\le v\le r}\|\Delta_v M^a\|_2\le C H(r)/r.
$$
Write $F(v)=((U_vM)\times M)^z$, $\mathcal A_r=r^{-1}\int_0^r U_v\,dv$. Then
$$
 \mathcal A_rG=F(r)+\int_0^r ((U_v\dot M)\times\Delta_v M)^z\,dv .
$$
Here $F(r)=(\Delta_rM\times M)^z$. The components of $M,r\dot M$ have subgaussian moments by the product trace, splitting the current into even and odd bonds. Truncate the undifferenced factors $M,rU_v\dot M$ at $C\sqrt{\log r}$ in magnitude and bound the fourth norms of the tails by $O(r^{-10})$ as in the instantaneous test. Both product orders give $\|\mathcal A_rG\|_2\lesssim_{\log}H(r)/r$. The rapidly decaying spatial kernels and finite propagation through time $r$ permit localization to radius $r^{1+\eta}$ for any fixed $\eta>0$, with tracial error $O_{\eta,N}(r^{-N})$ for every $N$. The localized observables are centered by rotation symmetry. Disjoint translates are independent, so the squared norm of their average is at most $C r^{1+\eta}/L$ times the squared local norm. All scales are polynomial in $r$ by (2), so the tail is negligible. On $\Pi$ the multiplier of $\mathcal A_r$ tends uniformly to one. Sending $\eta$ down to zero proves (3).

Consequently every horizon gives
$$
 H(r)\ge t^{\lambda-\nu+\rho/2-o(1)} .                          \tag{4}
$$
This uses the short duration $r$ of the average. Extending the same zero-momentum norm bound to the much longer angular input time $r^{1/\nu}$ would incur a power loss in the fiber perturbation inequality.

## 2. Passing to prescribed times

Set
$$
 d=\frac{\lambda_0-\nu}{q_*},\qquad e=\frac{5\nu-3}{p_*}.
$$
Thus $0<d\le e$ and $d=e$ at $h$. The following quantitative bounds follow under the fixed $\nu$ hypothesis.
$$
 \begin{aligned}
 \limsup_{R\to\infty}\frac{\log X(R)}{\log R}
        &\ge \frac12+\frac{q_*d}{e},\\
 H(R)&\ge R^{2\nu d/(d+e)-o(1)},\\
 N_0(1/R)&\ge R^{2q_*-e/d-o(1)},\qquad
 X(R)\ge R^{\nu+1/2-e/(2d)-o(1)}.                              \tag{5}
 \end{aligned}
$$
For example at $\nu=0.6572$ the first, second and last exponents for the current are $0.6553877\ldots$, $0.6533898\ldots$ and $0.6513686\ldots$. Bounds away from $h$ may be weaker than the independent [total-current estimates](../../next/total/README.md).

To prove (5), write $U=L^{1/\lambda_0}$. By choosing the dyadic horizon, $U$ can be prescribed up to constant factors. Equations (2) and (4) give
$$
 U^{d-o(1)}\le r\le U^{e+o(1)},\qquad
 H(r)\ge U^{q_*d-o(1)}\sqrt r.                                 \tag{6}
$$
Indeed $(\lambda-\nu)/\lambda$ is increasing, and the upper numerator for $\rho$ decreases with $\lambda$. The limsup follows directly, since $H$ has the same positive upper growth exponent as $X$. For the all-time envelope choose $U\asymp R^{2/(d+e)}$. Subadditivity gives $H(R)\ge \tfrac12\min(1,R/r)H(r)$, and the two extreme choices $U^d,U^e$ in (6) give the same power.

For the pointwise bound, the cocycle spectral formula and averaging over $0\le v\le R$ imply
$$
 \int \min(R^2,\xi^{-2})\,d\mu_0(\xi)\lesssim H(R)^2\lesssim R^{2\nu}.
$$
In fact the averaged multiplier is $2(1-\sin(R\xi)/(R\xi))/\xi^2$, comparable to the integrand. In particular $N_0(1/R)\lesssim R^{2\nu-2}$. Taking instead $U\asymp R^{1/d+\eta}$ for fixed $\eta>0$ gives $H(r)\ge U^{\nu d-o(1)}\gg R^\nu$. Splitting at $1/R$,
$$
 H(r)^2\le r^2 N_0(1/R)+C R^{2\nu}.
$$
It follows that $N_0(1/R)\gtrsim H(r)^2/r^2\ge U^{2q_*d-e-o(1)}$. Send $\eta$ to zero. On $|\xi|\le1/R$ the multiplier for $X(R)^2$ is bounded below by $cR^2$, proving the last inequality of (5). Now apply these estimates at fixed $\nu>h$ tending to $h$ and use $X(R)\le W(R)$ to obtain (1) under the critical exponent hypothesis.

## 3. Necessary mass between the two frequency powers

Assume the critical hypothesis and use the sequence of [common-lag witnesses, Section 4](../../resonance/drift.md). In this section $d,e$ are evaluated at $\nu=h$. Set
$$
 z=1/h,\qquad \ell=\lambda_0/d=2z+2h-3,\qquad 1<\ell<z .
$$
Here $r=t^{d+o(1)}$, $L=r^{\ell+o(1)}$. Let $\mu_M$ be the temporal spectral measure of one component of the normalized packet $M$ in the ordinary tracial Hilbert space. Its total mass is $O(1)$. The multiplier $r^{-1/2}\chi(q)/(e^{-iq}-1)$ has squared modulus at most $Cr$ on $|q|\asymp1/r$. Thus every lower bound below divided by $Cr$ applies also to the unfiltered spin joint measure restricted to this same momentum annulus.

For each fixed $1\le\alpha\le\ell$ put
$$
 a=1+\frac{\alpha-1}{2h},\qquad
 b=1+\frac{\alpha-1}{2(1-h)}.
$$
For every sufficiently small fixed $\epsilon>0$ the same packet satisfies
$$
 \mu_M\{r^{-b-\epsilon}\le|\xi|\le r^{-a+\epsilon}\}
      \ \ge\ r^{\alpha+2h-3-o(1)} .                            \tag{7}
$$
At $\alpha=1$ this forces mass $r^{2h-2-o(1)}$ near the frequency power $r^{-1}$. For $1<\alpha<\ell$ the endpoints obey $1<a<b<z$. Since $(b-1)/(a-1)=h/(1-h)$, any fixed number of disjoint intermediate windows can be chosen by spacing the positive values of $\alpha-1$ geometrically, then taking $\epsilon$ sufficiently small. The statement does not give a density or continuity of the frequency spectrum.

For the proof, the same bounded-second-norm test $Z$ detects $F(v)$ at all positive lags $v\le r^{z-\epsilon'}$ for any fixed $\epsilon'>0$. Indeed [equation (9) of the instantaneous test](../../resonance/drift.md) and $(5h-3)/d=z-1$ give
$$
 |(Z,[F(v)]^L)|\ge v r^{-z-o(1)}.
$$
Take $v=r^\alpha$ and $D(v)=\|\Delta_v M^z\|_2$, the same norm for each spin axis by rotations. The same spin truncation as above bounds $\|F(v)\|_2\lesssim\sqrt{\log r}\,D(v)+O(r^{-10})$. Finite propagation and rapid kernel decay now give localization to $v r^\eta$, using $v\ge r$. Independence of disjoint centered translates and the triangle inequality yield
$$
 \|[F(v)]^L\|_2\le r^{o(1)}\min(1,\sqrt{v/L})D(v)+O(r^{-9}).
$$
Consequently $D(v)^2\ge r^{\alpha+\ell-2z-o(1)}=r^{\alpha+2h-3-o(1)}$.

For every fixed $w>0$, the box estimate gives $\sup_{0\le u\le r^w}D(u)^2\le r^{2hw-2+o(1)}$. Averaging the increment multiplier as in Section 2 gives
$$
 \int \min(1,r^{2w}\xi^2)\,d\mu_M(\xi)\lesssim r^{2hw-2+o(1)} .
$$
In the increment $D(v)^2$, the contribution of $|\xi|\ge r^{-a+\epsilon}$ is at most $Cr^{2h(a-\epsilon)-2+o(1)}$. The contribution of $|\xi|\le r^{-b-\epsilon}$ is at most $Cr^{2\alpha-2(1-h)(b+\epsilon)-2+o(1)}$. These two exponents fall below $\alpha+2h-3$ by $2h\epsilon$ and $2(1-h)\epsilon$ respectively. The remaining multiplier is at most four, giving (7).

Finally, the same packet has
$$
 \mu_M\{r^{-z-\epsilon}\le|\xi|\le r^{-z+\epsilon}\}\ge r^{-o(1)} .
$$
Choose $v=r^{z-\eta}$ with $0<\eta<h\epsilon$. The common lag lower bound gives $D(v)^2\ge r^{-2\eta-o(1)}$ without spatial averaging gain. The high-frequency tail costs $O(r^{-2h\epsilon+o(1)})$ and the low-frequency tail $O(r^{-2\eta-2\epsilon})$ by the bounded total mass. Let $\eta\downarrow0$ in the lower logarithmic exponent. This establishes the slow-frequency claim for the very same packet without identifying it with a separately selected pair of input filters.
