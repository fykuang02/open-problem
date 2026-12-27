# A width–height alternative for the isotropic sharp wall

[Time cancellation and notation](../../further/bound.md) · [Bond moments](../../further/cut.md) · [Two-endpoint identity](../../push/center/README.md)

Write $U_t$ for the Heisenberg dynamics with $H=\sum_i S_i\cdot S_{i+1}$, $S=\sigma/2$, and $\omega$ for the product trace. All norms below are tracial. Set
$$
 J_i=S_i\times S_{i+1},\qquad B_i(t)=\int_0^t U_w J_i\,dw,\qquad
 b_j(t)=\omega(B_0^z(t)B_j^z(t)),\qquad V(t)=b_0(t).
$$
For a packet $Y_m(t)=[B^z(t)]^m$ use the arithmetic average over any $m$ consecutive bonds, and write $W(t)=\sup_{m\ge 1}\sqrt m\|Y_m(t)\|_2$. Supremums over lengths here allow all positive integers. All asymptotic hypotheses and witnesses in this note need only **dyadic times**.

## 1. Two consequences

Let $b_*$ be the root in $(0.55,0.56)$ of $b^4-7b^3+b^2+23b-12=0$ and let $b_{\rm K}=(64-\sqrt{352})/78$. Numerically $b_*=0.556571297700\ldots$ and $b_{\rm K}=0.579978678983\ldots$.

1. If $V(t)\le Ct^b$ for $1/2\le b<b_*$, there are arbitrarily large dyadic $t$ and dyadic packet lengths $m$ satisfying
$$
 \frac{t^{2-2b}}{\log^4 t}\le m\le C_*t,\qquad
 \sqrt m\|Y_m(t)\|_2\ge \frac{t^{1-b/2}}{\log^2 t}.                \tag{1}
$$
Here $C_*$ is a fixed large constant. In particular the positive part of the off-center response obeys, for such times,
$$
 \sum_{c t^{2-2b}/\log^4 t\le |j|\le C_*t} (b_j(t))_+
 \ \ge\ c'\frac{t^{2-b}}{\log^4 t}.                              \tag{2}
$$
For example, a square-root upper envelope at the bond would force positive response of order at least $t^{3/2}/\log^4 t$ in total at distances at least $ct/\log^4 t$ along a sequence.

2. If $\limsup_{t\to\infty}\log(1+W(t))/\log t\le 2/3$, then
$$
 \limsup_{t\to\infty}\frac{\log(1+V(t))}{\log t}\ \ge\ b_{\rm K}.
                                                                    \tag{3}
$$
This includes width bounds $t^{2/3+o(1)}$. The argument does not assume a pointwise sign for the spin two-point function, nor does it prove an unconditional $2/3$ law for either observable.

For (2) use the exact formula $m\|Y_m(t)\|_2^2=\sum_{|j|<m}(1-|j|/m)b_j(t)$ and $|b_j(t)|\le V(t)$. The omitted inner interval contributes at most half the lower bound from (1) for small enough $c$ and large $t$.

## 2. Estimates used in both proofs

Assume $V(t)\lesssim t^b$ and the **equal-scale** packet bound
$$
 \|Y_r(r)\|_2\lesssim r^{\nu-1/2},\qquad 1/2<\nu<1
$$
for dyadic $r$. Throughout $\lesssim_{\log}$ allows a fixed power of $\log(2t)$. We use $\nu=1-b/2$ in the first proof and $\nu$ near $2/3$ in the second. For sufficiently large fixed even $p$ the independent-color moment recursion in [the bond proof, §1](../../further/cut.md) gives $\|Y_r(r)\|_p\lesssim_p r^{\nu-1/2}$. In detail, split space and time into $n$ pieces, set $d=r/n$, and use time-translation invariance and the current cocycle. The resulting sum of $n$ packets at time $d$ can be localized to their boxes enlarged by a constant times $d$, with total error $O(n e^{-cd})$ by finite-speed localization. Coloring the enlarged intervals into a fixed number of disjoint families gives
$$
 \|Y_r(r)\|_p\le C_p(n^{1/p}\|Y_d(d)\|_p+\sqrt n\|Y_d(d)\|_2)+O(ne^{-cd}).
$$
The projection to a local algebra contracts both norms. The inequality for each color follows by expanding the even moment of the centered independent summands as in the linked proof. Fix $1/p<\nu-1/2$, then fix dyadic $n$ large enough for the first coefficient after rescaling to be below $1/2$. The other terms and the bounded base lengths close the induction.

For $s\ge r$ dyadic, split time to obtain $\|Y_r(s)\|_p\lesssim_p s r^{\nu-3/2}$. The difference between an individual transfer and the packet starting at that bond costs $O_p(\sqrt r)$ by continuity and the independent spin distribution at each endpoint. Choose $r\asymp s^{1/(2-\nu)}$ to obtain
$$
 \|B_i^a(s)\|_p\lesssim_p s^{1/(4-2\nu)},\qquad
 \|B_i^a(s)\|_4^2\lesssim_\epsilon s^{\kappa+\epsilon},\qquad
 \kappa=\frac b2+\frac1{4-2\nu}.                                 \tag{4}
$$
The second assertion follows by interpolating with the second norm, taking $p$ large depending on $\epsilon>0$. Rotation gives this for every axis. In Jordan cross products let $K_i(s)=(U_s B_i(s))\times B_i(s)$. These centered terms have
$$
 \|[K^z(s)]^L\|_2\lesssim_\epsilon s^{\kappa+\epsilon}\min(1,\sqrt{s/L}),
 \qquad \|[K^z(s)]^L\|_1\lesssim s^b .                           \tag{5}
$$
Indeed Hölder gives the individual bounds. The covariance beyond a large constant times $s$ is absolutely summable with exponentially small total by disjoint local approximations, giving the spatial gain as in [the bond proof, (7)](../../further/cut.md).

Use large dyadic $T$ and dyadic $L\asymp c_0 T^{1-b/2}$ with $c_0>0$ small. Let $P(t)$ be the sum of $B_i^z(t)$ over a centered box of length $L/4$ inside $[1,L]$. Let $Q$ be the average of the ordered charge $Q^z_{(a,d]}$ over independent $a\in[-L+1,0]$ and $d\in[L,2L-1]$, where $Q_I=\sum_{i<j\in I}S_i\times S_j$. Write $\Delta_t=U_t-1$ and $P'=U_t P(t)$. By [the probe argument](../../further/cut.md),
$$
 c\le \sum_{c_* L/2\le t<T,\ t\ \mathrm{dyadic}}
 \frac{|(P',\Delta_t Q)|}{2Lt}.                                 \tag{6}
$$
In fact the short-time overlap $(P(t),Q)/(Lt)$ tends to $1/32$ for $t\le c_*L$ by Pauli orthogonality and locality. At $T$ its absolute value is at most $CL T^{b/2-1}$ by the bond hypothesis. The integrated-current cocycle gives the summands in (6) as absolute dyadic changes of that overlap.

Put $\lambda=\log L/\log t$ and take $m_0$ such that $\|P'\|_2\lesssim L t^{m_0}$, with $m_0\le b/2$. For a threshold $Z\ge 1$, clip $P'$ spectrally to its part of magnitude at most $Lt^{m_0} Z$, denoting this part by $P_{\rm lo}$ and the rest by $P_{\rm hi}$. We use two ways to control the latter.

* For $1\le v\le L$ average each spin in $Q$ over $v$ forward sites to obtain $Q^{(v)}$. The smoothing argument of [the width proof, (7)](../../further/bound.md), with just $\|[B^a(t)]^v\|_2\lesssim t^{b/2}$, gives
$$
 \|\Delta_t Q^{(v)}\|_2\lesssim_{\log} L t^{b/2}/\sqrt v,
 \qquad \|\Delta_t(Q-Q^{(v)})\|_p\lesssim_p \sqrt{Lv}.
$$
For the former, summation by parts leaves $O(L)$ products of averaged transfers with averaged endpoint spins truncated at $C\sqrt{\log(2t)/v}$. For the latter, the static difference for each interval has $O(Lv)$ bounded two-letter Pauli coefficients near the diagonal or the ends. Expansion of the even moment is dominated by the absolute-coefficient bilinear Rademacher moment because a trace requires even counts of each of the two axes at every site. Two Khintchine inequalities and time invariance give the result. The support of $P_{\rm hi}$ has trace $\lesssim Z^{-2}$. By Hölder,
$$
 \frac{|(P_{\rm hi},\Delta_tQ)|}{Lt}
 \lesssim_{\log,p} t^{m_0-1}
 \left(L t^{b/2}/\sqrt v+\sqrt{Lv}\,Z^{-(1-2/p)}\right).         \tag{7}
$$
The same estimate with $Z=1$ holds for the full probe. For the full probe, $v\asymp\sqrt L\,t^{b/2}$ costs $O_{\log}(t^{a_1/2})$, where
$$
 a_1=\tfrac32\lambda+2m_0+b/2-2 .
$$
This $v$ fits since $b<1-b/2$ in both proofs. For $a_1\ge-\epsilon$, take $v=\lceil L^2t^{2m_0+b-2+2\epsilon}\rceil$ and $Z=t^{\max(0,a_1)+4\epsilon}$. Whenever this $v$ fits and its unrounded value is at least one, (7) is power-small by taking $p$ sufficiently large.
* Time subdivision and the equal-scale packet estimate give $\|P'\|_p\lesssim_p t L^{\nu-1/2}$. If $t<L/4$, divide the probe into spatial packets of length $t$ instead, since $t\gtrsim L$. Consequently for
$$
 a_2=1+(\nu-3/2)\lambda-m_0,\qquad Z=t^{\max(0,a_2)+4\epsilon},
$$
the ratio of the $p$-norm to the clipping threshold is $O_p(t^{-4\epsilon})$. The second norm of the high part is then arbitrarily power-small by increasing the fixed even $p$, via $\|P_{\rm hi}\|_2^2\le\|P'\|_p^p/(Lt^{m_0}Z)^{p-2}$. Use $\|\Delta_tQ\|_2\lesssim L$.

Finally the [exact endpoint identity](../../push/center/README.md) splits $\Delta_t Q$ into the averaged products
$$
 (B_a(t)+B_d(t))\times (S_{(a,d]}+U_t S_{(a,d]})/2
$$
and the difference of two length-$L$ averages of the angular integrals
$$
 A_i(t)=\int_0^t \big[(U_w J_i)\times B_i(w)+U_w(S_i+S_{i+1})/2\big]\,dw .
$$
Each endpoint product has second norm $\lesssim \sqrt{L\log(2t)}\,t^{b/2}$ by clipping the spin factor, with negligible tails by $\|B_i^a(t)\|_\infty\lesssim t$. We use this with $\|P_{\rm lo}\|_2\le\|P'\|_2$, keeping the best available probe estimate.

## 3. Slow height forces a distant packet

Suppose (1) fails for all sufficiently large dyadic times. Take $C_*$ large enough to include the equal-scale packet and the probe packet of length $L/4$ throughout (6). Since $b\ge 1/2$, the equal-scale bound in §2 holds with $\nu=1-b/2$. Also,
$$
 \|P'\|_2\lesssim \sqrt L\,t^{1-b/2}/\log^2 t .
$$
When $L/4$ is smaller than the lower cutoff in (1), this follows directly from $\|P'\|_2\lesssim Lt^{b/2}$. In all other cases it follows from the assumed failure. Thus the endpoint products cost $O((\log t)^{-3/2})$ per normalized term of (6), a vanishing total since $\log t\asymp\log T$.

For the rest take $m_0=b/2$. If $a_1<-\epsilon$, (7) on the whole probe suffices. Otherwise use $a=\max(0,\min(a_1,a_2))$ and $Z=t^{a+4\epsilon}$. The first clipping estimate is used up to
$$
 \lambda_*=(6-4b)/(4+b)
$$
where $a_1=a_2$, and the second thereafter. In the first branch $\lambda_*\!<2-2b$ since $b^2+b<1$. This ensures $v\le L$ for sufficiently small $\epsilon$, and $\lambda\ge 4/3-b-2\epsilon/3$ ensures the lower bound on $v$. All high parts are therefore negligible.

For each angular average, iterate $A(2s)=(1+U_s)A(s)+K(s)$ from $1$ to $t$. The average at $1$ has second norm $O(L^{-1/2})$ by localization and centering. There are at most $t/s$ translates for each dyadic $s$. Estimate the pairing against the clipped probe in either $L^2$ or $L^1$ using (5). The normalized cost is at most
$$
 C_\epsilon t^{b/2}\left[
  L^{-1/2}+\sum_{1\le s<t,\ s\ \mathrm{dyadic}}
       \min\left(s^{\kappa-1/2+\epsilon}/\sqrt L,\ Zs^{b-1}\right)\right].
$$
Here $\kappa=b/2+1/(2+b)$. The first term is power-small. Bounding $s^\epsilon$ by $t^\epsilon$, the dyadic sum is bounded by a constant times the common value at $s^{\kappa+1/2-b}=Z\sqrt L$, times $t^\epsilon$. Thus it suffices that
$$
 e(\lambda)=b/2-\lambda/2+c_1(\lambda/2+a)<0,\qquad
 c_1=\frac{\kappa-1/2}{\kappa+1/2-b}.
$$
It suffices to check this strictly at $\epsilon=0$ on $\lambda\in[4/3-b,1]$ by continuity. On $[4/3-b,\lambda_*]$ the slope is $-1/2+2c_1$. Beyond $\lambda_*$ it is negative on both pieces. If $c_1\le1/4$ then $5b^2+5b\le4$, hence $b<0.525$. At $4/3-b$ we have $2e=b-(1-c_1)(4/3-b)<0$. Otherwise the maximum is
$$
 e(\lambda_*)=\frac{b^4-7b^3+b^2+23b-12}{(b+4)(4-b^2-b)}<0
$$
by the definition of $b_*$ and strict increase of the numerator on $[1/2,0.56]$. Taking $\epsilon$ sufficiently small, the angular contributions vanish in (6), proving (1).

## 4. A stronger bond exponent under a two-thirds width envelope

Suppose (3) fails. Choose $b<b_{\rm K}$ sufficiently close to $b_{\rm K}$ so $V(t)\lesssim t^b$. Use $W(t)\lesssim_\eta t^\nu$ with $\nu=2/3+\eta$ for arbitrarily small fixed $\eta>0$. The equal-scale hypothesis holds, and we can use
$$
 m_0=\min(b/2,\nu-\lambda/2).
$$
The endpoint products cost $O(\sqrt{\log(2t)}\,t^{\nu+b/2-1})$, power-small. As before use (7) on the whole probe for $a_1<-\epsilon$. Otherwise take $a=\max(0,a_1)$ and $Z=t^{a+4\epsilon}$, using only the first clipping estimate. The required $v$ fits because $\lambda+2m_0+b-2\le 2\nu+b-2<0$. Its unrounded value exceeds one for small $\epsilon,\eta$ since $a_1\ge-\epsilon$ implies $2\lambda+2m_0+b-2\ge(\lambda+b)/2-\epsilon$.

We now cancel some angular products, as in [the width proof, §§2–4](../../further/bound.md). For each $t$ fix $u\asymp t^\delta$ dyadic with $0<\delta<\lambda$, and set
$$
 C_i(s)=u^{-2}\sum_{a,d=0}^{u-1}B_{i+1+a+d}(s),\qquad
 M_i=u^{-2}\sum_{a,d=0}^{u-1}\sum_{j=1}^{1+a+d}S_{i+j},\qquad
 F_i(s)=(U_s M_i)\times M_i .
$$
Then $B_i-C_i=\Delta_s M_i$, so the dyadic recursion for $A+F$ uses
$$
 E_i(s)=(U_s C_i(s))\times B_i(s)+(U_s B_i(s))\times C_i(s)
               -(U_s C_i(s))\times C_i(s)
$$
in place of $K_i(s)$. For $s\ge u$ we have two first-norm estimates,
$$
 \|[E^z(s)]^L\|_1\lesssim \min(s^b,s^{2\nu}/u).
$$
For the first use the bond hypothesis and Hölder on each product. For the second move one box in the convolution to the other factor in each mixed term. The second norms of both factors then cost at most $Cs^\nu/\sqrt u$ by the width bound, including partial end boxes as in [the width proof, (3)](../../further/bound.md). For $F(t)=(B(t)-C(t))\times M$, spin truncation yields $\|[F^z(t)]^L\|_2\lesssim_{\log} t^{b/2}\sqrt u$, no larger than the endpoint cost at the level of powers.

At the start of the recursion use
$$
 \|[(A+F)^z(u)]^L\|_2\lesssim_{\log} u^\nu\sqrt{u/L}.             \tag{8}
$$
The proof of [the width bound, (4)](../../further/bound.md) works unchanged for $\nu$ near $2/3$ on either side. Explicitly, for $A(u)$ sum (5) over doubling scales through $u$, using $\kappa+\epsilon<\nu$ and $\kappa>1/2$. For $F(u)$ split into blocks of $u$ sites. For each spin segment in $M_i$ tile the strip of allowed $(i,j)$, with $j$ the spin site, into maximal dyadic squares within an $O(u)$ box. At side $r\le u$ at most $O(u/r)$ squares meet the boundary at parent scale. The sum of $B_i-C_i$ over each side has second norm $O(\sqrt r\,u^\nu)$ by $W(u)$, and the spin sum can be clipped at $O(\sqrt{r\log(2u)})$. This gives block second norm $O_{\log}(u^{1+\nu})$ before averaging. The blocks are centered, with exponentially small covariance beyond a fixed number of neighbors by localization, proving (8).

The angular normalized cost from the base and the translated $E$ terms is bounded, up to log factors, by
$$
 C_\epsilon t^{m_0}\left[
 u^{\nu-1/2}/\sqrt L+
 \sum_{u\le s<t,\ s\ \mathrm{dyadic}}Z\min(s^{b-1},s^{2\nu-1}/u)
 \right].
$$
The geometric sum now peaks at $s^{2\nu-b}=u$. This reduces the bound to the two powers, allowing an additional $O(\epsilon)$ in the exponents,
$$
 e_1=m_0-\lambda/2+(\nu-1/2)\delta,\qquad
 e_2=m_0+a-\frac{1-b}{2\nu-b}\delta.
$$
At $\eta=\epsilon=0$ the range $a_1\ge0$ begins at $\lambda_0=4/3-b$, where $m_0=b/2$. Beyond this, $m_0=2/3-\lambda/2$ and $a=(\lambda-\lambda_0)/2$. The first power decreases strictly and the second stays constant. At $\lambda_0$ the conditions are
$$
 \frac{b(4/3-b)}{2(1-b)}<\delta<4-6b .
$$
This open interval lies in $(0,\lambda_0)$ for $b$ near $b_{\rm K}$ and is nonempty precisely when $39b^2-64b+24>0$ there. Fix an interior point. All inequalities used above are strict at the limiting parameters, including $\kappa=b/2+3/8<2/3$. Compactness and continuity allow small positive $\eta,\epsilon$ with the same $\delta$ and uniform negative powers throughout the remaining range. This contradicts (6) and proves (3).
