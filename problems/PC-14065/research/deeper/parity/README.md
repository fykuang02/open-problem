# A uniform constraint on the Lanczos mass from the width of the XXX packet

[Product definitions](../../advance/lanczos/README.md) · [Amplitude criterion](../../advance/inverse.md) · [Earlier width–height relation](../../advance/spatial/README.md) · [Time cancellation](../../further/bound.md) · [Exact checks](check.py) · [Output](check_output.txt)

## 1. A large mass at any one length forces a broad packet

Consider the spin-half chain $H=\sum_i S_i\cdot S_{i+1}$ with product trace $\omega$, $U_t$ its Heisenberg evolution, $J_i=S_i\times S_{i+1}$ and $B_i(t)=\int_0^t U_v J_i\,dv$. Write $[X]^r$ for an average over any $r$ consecutive bonds. Norms are in tracial $L^p$. Write
$$
 V(t)=\|B_0^z(t)\|_2^2,\qquad H_*(T)=\sup_{0\le v\le T} V(v),
 \qquad W(t)=\sup_{r\ge1}\sqrt r\,\|[B^z(t)]^r\|_2 .
$$
For the single-bond current $J_0^z$, let $b_k$ be the positive off-diagonal Lanczos coefficients of $[H,\cdot]$, and put
$$
 w_n=\prod_{i=1}^n\frac{b_{2i-1}^2}{b_{2i}^2},\qquad
 x_n=\sum_{j<n}\frac1{w_j b_{2j+1}^2},\qquad
 \mathcal M(x)=\sum_{x_n\le x}w_n.
$$

**Finite-scale alternative.** Fix any $h<6/11$ close enough to $6/11$. There is $\rho>0$ such that, for *each* sufficiently large dyadic $T$, at least one of these bounds holds.
$$
 H_*(T)>T^h,\qquad
 \exists\ \text{dyadic }s\in[T^{3\rho},T]\ \text{with } W(s)> T^\rho s^{2/3}.       \tag{1}
$$
In particular, fix $\epsilon>0$. If $\mathcal M(x)\ge x^{8/3+\epsilon}$ at any sufficiently large $x$, the second alternative must occur for $T$ the largest dyadic number at most $x^{11/6+\epsilon/2}$, with $\rho$ depending only on $\epsilon$.

**Conditional consequence.** If $W(t)\le t^{2/3+o(1)}$ on dyadic times, then
$$
 \limsup_{x\to\infty}\frac{\log\mathcal M(x)}{\log x}\le\frac83,\qquad
 \liminf_{T\to\infty}\frac{\log R_J(1/T)}{\log T}\ge\frac6{11},           \tag{2}
$$
where $R_J(s)$ is the physical-current resolvent defined below. For every $h<6/11$, a fixed positive fraction of every sufficiently large time interval $[T,2T]$ satisfies $V(v)\ge T^h$. This controls the whole mass curve under the width hypothesis. The [previous result](../../advance/inverse.md) gave an unconditional upper bound of $4$ on its upper exponent and a sharper conditional restriction $2.4484026\ldots$ only on its **lower** exponent. The bounds do not imply convergence of $\mathcal M(x)/x^2$.

To see the deductions from (1), let $\mu$ be the spectral measure of $J_0^z$ with total mass $m_0=1/8$. Then
$$
 R_J(1/T)=\frac1{m_0}\int\frac{T^2}{1+T^2\xi^2}\,d\mu(\xi),\qquad
 R_J(1/T)\le x+\frac{T^2}{\mathcal M(x)}
$$
by the [string variational estimate](../../advance/lanczos/README.md). As in the [bond proof, §4](../../further/cut.md), $\sup_{v\le2T,\ v\ge0}V(v)\le C R_J(1/T)$ and $T^{-1}\int_T^{2T} V(v)\,dv\ge c R_J(1/T)$ by comparing the integrated-current spectral multipliers. Thus a large mass as stated gives $H_*(T)\le Cx$. Choose $h$ strictly between $(11/6+\epsilon/2)^{-1}$ and $6/11$, close to the latter. This forces the packet in (1). The width hypothesis excludes this packet eventually, since $s\ge T^{3\rho}$ and $T^\rho\ge s^\rho$. This proves the first inequality of (2). The lower bounds on $R_J(1/T)$ follow directly from (1), including general $T$ by monotonicity. The two multiplier estimates imply the positive-fraction conclusion by using an exponent strictly between $h$ and $6/11$.

## 2. Keep the final horizon when choosing the probe

Suppose both alternatives fail at arbitrarily large dyadic $T$. At all dyadic $1\le s\le T$ we have
$$
 V(s)\le T^h,\qquad W(s)\le T^\rho s^{2/3}.                       \tag{3}
$$
For the small times use $W(s)\le s/\sqrt8$ by instantaneous current orthogonality. Put $\nu=2/3$. In what follows $\lesssim_*$ allows fixed powers of $\log(2T)$ and losses $T^{C\rho}$ with a fixed finite $C$ independent of $\rho$. All strict exponent margins will first be obtained at $\rho=0$. The small $\rho$ is chosen last.

Take $L$ dyadic comparable to $c_0 T^{1-h/2}$, with $c_0>0$ small, and use
$$
 P(t)=\sum_{i\in I} B_i^z(t),\qquad
 Q=\operatorname{avg}_{a,d}\sum_{a<i<j\le d}(S_i\times S_j)^z,
$$
where $I$ is a central length-$L/4$ box inside $[1,L]$, and $a,d$ are independently uniform on $[-L+1,0]$ and $[L,2L-1]$ respectively. We have $\|Q\|_2\lesssim L$, $\|P(T)\|_2\le LT^{h/2}$. The overlap $(P(t),Q)/(Lt)$ tends to $1/32$ uniformly through time $c_* L$ for sufficiently small fixed $c_*$, by the [boundary localization argument](../../push/center/README.md). It is small at $T$ by the choice of $c_0$. Using $P(2t)=P(t)+U_tP(t)$ as in the [earlier probe estimate](../../advance/spatial/README.md), this implies
$$
 c\le\sum_{c_* L/2\le t<T,\ t\ {\rm dyadic}}
 \frac{|(P',\Delta_t Q)|}{2Lt},\qquad
 P'=U_tP(t),\qquad\Delta_t=U_t-1 .                               \tag{4}
$$
Throughout this sum put
$$
 \lambda=\log L/\log t,\qquad
 \mu_*=\frac{h}{2-h}<\frac38,\qquad
 m=\min(\mu_*\lambda,\nu-\lambda/2).
$$
Thus $1-h/2-o(1)\le\lambda\le 1+o(1)$, $T^{h/2}\asymp L^{\mu_*}$, and
$$
 \|P'\|_2\lesssim_* L t^m.
$$
The minimum combines the horizon cap and the box estimate. No bound $V(s)\lesssim s^h$ at earlier times is assumed.

## 3. Clipping and interval averages

Let $\sigma>0$ be small. Define
$$
 a=
 \begin{cases}
 \max(0,\tfrac32\lambda+2m+\mu_*\lambda-2),& \lambda\le4/5,\\
 \max(0,\lambda+m-1),&\lambda>4/5 .
 \end{cases}
$$
Clip the self-adjoint probe $P'$ at absolute value $Lt^m Z$, $Z=t^{a+4\sigma}$, writing $P'=P_{\rm lo}+P_{\rm hi}$ for the spectral parts below and above that threshold. Both parts obey the same second-norm bound, and the support trace of the high part is $\lesssim_* Z^{-2}$.

For $\lambda>4/5$ use $\|\Delta_t Q\|_p\le C_p L$ for arbitrarily large fixed even $p$. This follows by expanding the even moment of a two-letter spin polynomial, as in [the charge smoothing argument](../../further/bound.md). The high part in (4) then costs
$$
 \lesssim_* t^{m-1} L Z^{-(1-2/p)} .
$$
This is power-small for sufficiently large $p$ and sufficiently small $\rho$.

For $\lambda\le4/5$, use $Q^{(v)}$ obtained by replacing each spin in the interval sum by a forward average of $v$ spins. The [same smoothing argument](../../advance/spatial/README.md) with the horizon cap gives
$$
 \|\Delta_t Q^{(v)}\|_2\lesssim_* L t^{\mu_*\lambda}/\sqrt v,\qquad
 \|\Delta_t(Q-Q^{(v)})\|_p\lesssim_p\sqrt{Lv}.
$$
For the first estimate, telescoping the continuity law gives $O(L)$ products of a transfer average with a spin average. The former has second norm at most $T^{h/2}$ and the latter can be clipped at $C\sqrt{\log(2T)/v}$ with negligible error by its subgaussian tail. For the second, the static coefficient difference is supported on $O(Lv)$ pairs near the ends or the diagonal, with bounded entries. The even trace moment is dominated by the corresponding bilinear Rademacher moment with absolute coefficients. At each site a nonzero trace requires even counts of both Pauli letters. Two Khintchine bounds yield the claim at time zero, hence also for the difference in time. By Hölder the high cost is
$$
 \lesssim_* t^{m-1}
 \left(L t^{\mu_*\lambda}/\sqrt v+\sqrt{Lv}\,Z^{-(1-2/p)}\right).
$$
Take $v=\lceil t^{2(\lambda+m+\mu_*\lambda-1+\sigma)}\rceil$. The exponent is strictly between $0$ and $\lambda$ uniformly for $h$ sufficiently close to $6/11$. Indeed at the limiting parameters $8/11\le\lambda\le4/5$, $m\ge4/15$, and $\lambda+2m+2\mu_*\lambda-2\le 4/3+3/5-2<0$ using $m\le\nu-\lambda/2$. The first cost gains $t^{-\sigma}$. The second gains at least $t^{-2\sigma}$ before the allowed losses if $p$ is large enough.

For the low part, the [interval identity](../../push/center/README.md) writes each charge change as
$$
 (B_a(t)+B_d(t))\times(S_{(a,d]}+U_t S_{(a,d]})/2+A_a(t)-A_d(t),
$$
using the Jordan product in cross products. The angular integral is
$$
 A_i(t)=\int_0^t \left[(U_vJ_i)\times B_i(v)+U_v(S_i+S_{i+1})/2\right]dv .
$$
The **averaged** endpoint products have second norm $\lesssim_* t^\nu$. To check this, fix $d$ for the term involving $B_a$. The spin sum on $(0,d]$ is common. Its clipped norm is $O(\sqrt{L\log(2T)})$, and the averaged transfer costs $\lesssim_* t^\nu/\sqrt L$. In the triangular part $a<j\le0$ partition the set of pairs $(a,j)$ into dyadic squares by bisecting the index interval recursively. At side $r$ there are $O(L/r)$ squares. The sum of transfers on a side has second norm $\lesssim_* \sqrt r\, t^\nu$, and the spin sum on the other side clips at $O(\sqrt{r\log(2T)})$. The tails are negligible by the same operator-norm and trace argument as above. With the averaging denominator $L$ this costs $\lesssim_* t^\nu$ including the logarithmic number of scales. The $B_d$ term has the same estimate using the opposite triangle, including diagonal singletons. Either common spin time and both product orders obey these bounds. The normalized endpoint cost is therefore
$$
 \lesssim_* t^{m+\nu-1}.
$$
The exponent is uniformly negative since $m\le 2/3-\lambda/2$ and $\lambda\ge8/11-o(1)$.

## 4. The angular terms

Take a dyadic $u\asymp t^\delta$, $0<\delta<\lambda$, to be chosen for each $t$. We use the [two-box time cancellation, equations (2)–(4)](../../further/bound.md). With
$$
 C_i(s)=u^{-2}\sum_{p,q=0}^{u-1}B_{i+1+p+q}(s),\quad
 D_i=u^{-2}\sum_{p,q=0}^{u-1}\sum_{j=1}^{1+p+q} S_{i+j},\quad
 F_i(s)=(U_sD_i)\times D_i ,
$$
the recursion is
$$
 (A+F)(2s)=(1+U_s)(A+F)(s)+E(s),
 \quad E=(U_sC)\times B+(U_sB)\times C-(U_sC)\times C .
$$
The required bounds are
$$
 \|[(A+F)^z(u)]^L\|_2\lesssim_* u^\nu\sqrt{u/L},\quad
 \|[F^z(t)]^L\|_2\lesssim_* \sqrt{u t^\nu},\quad
 \|[E^z(s)]^L\|_1\lesssim_*\min(s^\nu,s^{2\nu}/u).
$$
Here only (3) for the **width** is used. We detail why the bounds still hold at $\nu=2/3$ with horizon losses.

* The [fourth moment estimate](../../push/area.md) gives $\|B_i^a(s)\|_4^2\lesssim_* s^\nu$ and hence $V(s)\lesssim_* s^\nu$. The original dyadic recursion for $A$ has angular products $(U_sB)\times B$ of second norm $\lesssim_* s^\nu$. Length-$L$ averages gain $\sqrt{s/L}$ for $s\le u$ by centering and finite-speed localization, summing covariances only out to a sufficiently large constant times $s$ with exponentially small tails thereafter. The localized time-one term costs $O(1/\sqrt L)$. The dyadic sum for $A(u)$ therefore costs $\lesssim_* u^{\nu+1/2}/\sqrt L$ since $\nu>1/2$.
* For $F(t)=(B(t)-C(t))\times D$ use Hölder and $\|D_i^a\|_4\lesssim\sqrt u$. For $F(u)$ split the average into blocks of $u$ sites. In each block expand $D$ as a convex mixture of spin segments of length at most $2u$. For each segment length tile the resulting strip in the two site indices with maximal dyadic squares. At side $r$ there are $O(u/r)$ by the boundary length of the strip. Each square costs $\lesssim_* r u^\nu$ as in the endpoint estimate, now with $B-C$ and time $u$. Each block therefore costs $\lesssim_* u^{1+\nu}$ before division by $L$. Covariances beyond a fixed number of blocks are summable with exponentially small tails by finite propagation and rotational centering. This gives the required square-root gain.
* For $E$ use $V(s)$ and Hölder for the first bound. For the second, the doubly smooth term is immediate from the box estimate. In the mixed terms move one of the two averages onto the rough factor by reindexing the sum over the length-$L$ interval. Each factor then has second norm $\lesssim_* s^\nu/\sqrt u$, including a partial box of $r\le u$ sites with denominator $u$ whose cost is $\lesssim_*\sqrt r\,s^\nu/u$. The enlarged interval has at most $L+u$ sites.

Iterate the recursion from $u$ to $t$. There are at most $t/s$ translated terms at each dyadic $s$. The final $F(t)$ costs $\lesssim_* t^{m-1+(\delta+\nu)/2}$, strictly small because $m\le\nu-\lambda/2$, $\nu=2/3$ and $\delta<\lambda$. The other terms, using the clipped probe in second norm at the base and operator norm against $E$, cost at most
$$
 \lesssim_* t^m\left[
 u^{\nu-1/2}/\sqrt L+
 Z\sum_{u\le s<t,\ s\ {\rm dyadic}}\min(s^{\nu-1},s^{2\nu-1}/u)\right].
$$
The geometric sum is $O(u^{-1/2})$ by splitting at $s^\nu=u$. Thus it suffices to choose
$$
 2(m+a)<\delta<\min(\lambda,3\lambda-6m).                        \tag{5}
$$

Put $\lambda_*=\nu/(1/2+\mu_*)$. On $\lambda\le4/5$ the identity $m+a=\mu_*\lambda$ holds on both sides of $\lambda_*$. Indeed below the crossing $m=\mu_*\lambda$ and $a=0$, while above it $a=(1/2+\mu_*)\lambda-\nu$. Thus $2(m+a)<\lambda$ and $2(m+a)+6m\le 8\mu_*\lambda<3\lambda$. This is where the value $6/11$ arises. For $\lambda>4/5$ and $h$ close enough to $6/11$, $m=\nu-\lambda/2$ and $m+a=1/3$. Now $3\lambda-6m=6\lambda-4>4/5$. Both inequalities in (5) again hold with fixed slack.

Choose $\delta$ at the midpoint of (5), also capping its upper endpoint at one. For the fixed $h$ the slack is uniform, including $\lambda$ within $o(1)$ of either extreme. Choose $\sigma$ small enough to absorb $4\sigma$ in the exponent of $Z$, then $p$ large to control the two high parts, then $\rho>0$ small compared with all remaining margins. Since $\log t\asymp\log T$, every cost above is now power-small. Their sum over $O(\log T)$ times tends to zero, contradicting (4). This proves (1).

## 5. A lower constraint on both cumulative ratios

Continuity gives a complementary bound in terms of a width **upper** estimate. In particular, under the width hypothesis in (2) the full range of exponents satisfies
$$
 2\le \liminf_{x\to\infty}\frac{\log\mathcal M(x)}{\log x}
 \le \limsup_{x\to\infty}\frac{\log\mathcal M(x)}{\log x}
 \le 8/3.                                                         \tag{6}
$$
For a finite strictly positive $C=\limsup_{t\to\infty}W(t)/t^{2/3}$ over all real times, define $B=4C\sqrt{\Gamma(7/3)/3}$. Then
$$
 \liminf_{x\to\infty}\frac{\mathcal M(x)}{x^2}\ge \frac4{27B^3}.    \tag{7}
$$
This controls the ratios on the left and right of every sufficiently late atom. If the two ratios have a common positive finite limit $A$, the transfer amplitude $c$ and $A$ must also satisfy
$$
 c\le\sqrt{80/189}\, C,\qquad
 A\ge \frac{1}{2(4\Gamma(5/3)\Lambda\sqrt{80/189}\,C)^3},
 \qquad \Lambda=-\operatorname{Ai}'(0)/\operatorname{Ai}(0).          \tag{8}
$$

For the proof let $\mathbb E$ average over $t>0$ with either the exponential weight $e^{-t/T}/T$ or the triangular weight $2(1-t/T)_+/T$. Both have nonnegative cosine transform. Write $g_j(t)=\omega(B_0^z(t)B_j^z(t))$. For $j>0$, continuity applied to $N=\sum_{i=1}^j S_i^z$ gives
$$
 V(t)-g_j(t)=\tfrac12\|\Delta_t N\|_2^2=j/4-(N,U_t N).
$$
The last correlation has nonnegative average by the spectral theorem. The same bound for negative $j$ follows by symmetry. Thus for each positive integer $r$
$$
 \mathbb E W^2\ \ge\ \sum_{|j|<r}(1-|j|/r)\mathbb E g_j
 \ \ge\ r\mathbb E V-\frac{r^2-1}{12}.
$$
Choosing the nearest integer to $6\mathbb E V$ (at least one) yields $\mathbb E W^2\ge3(\mathbb E V)^2$. This uses cancellation from averaging in time and requires no pointwise positivity of the spin correlations.

For the exponential weight, $\mathbb E V=2m_0 R_J(1/T)=R_J(1/T)/4$. Thus $R_J(1/T)\le (B+o(1))T^{2/3}$. Use the other [trial inequality](../../advance/lanczos/README.md),
$$
 1/R_J(1/T)\le 1/x+\mathcal M(x)/T^2,
$$
with $T^{2/3}=2x/(3B)$ to get (7). For the exponent alone a dyadic width bound suffices since it extends to real times by binary subdivision, the cocycle, and $W(v)\le v/\sqrt8$ on the unit remainder. This gives $R_J(1/T)\le T^{2/3+o(1)}$ and hence the lower inequality in (6) by the [exponent dictionary](../../advance/inverse.md).

Finally under the amplitude hypothesis use the triangular weight. The moments of $t/T$ at orders $2/3$ and $4/3$ are $9/20$ and $9/35$, respectively. It follows that $3(9c/20)^2\le 9C^2/35$. This proves (8) via the [Airy relation](../../advance/inverse.md). The finite initial time range is harmless in both averages by $W(t)\le t/\sqrt8$ and $V(t)\le t^2/8$.

## 6. Scope

The argument imposes no sign assumption on spatial correlations and gives no lower bound for $V(v)$ at each individual time. The time-window conclusion needs only a box-width upper exponent, without a limiting scaling profile. To reach the desired mass $\mathcal M(x)\sim Ax^2$, a further improvement in the mass exponent would still leave the prefactor undetermined.
