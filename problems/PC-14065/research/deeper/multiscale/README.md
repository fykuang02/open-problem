# Time decay for the connected spectrum of the sum over doubling scales

[Frequency-band notation](../../advance/band.md) · [Angular identity](../../push/center/README.md) · [Spatial cancellation](../../further/bound.md) · [Arithmetic check](check.py)

## 1. A fixed observable, including cross terms between scales

Adopt the spin-half XXX normalization, tracial norms, Jordan cross products, evolution $U_t$, shifts $\tau_n$ and integrated currents $B_i(s)$ of the linked notes. Write $[X]^L_i=L^{-1}\sum_{j=0}^{L-1}X_{i+j}$. Assume the putative envelope
$$
 W(s)=\sup_{r\ge1}\sqrt r\,\|[B^z(s)]^r_0\|_2\le C s^\nu,\qquad
 0.657\le\nu\le 2/3,\quad s=1,2,4,\ldots .
$$
No additional mixing or frequency regularity is imposed. Define a **single** centered observable
$$
 Y_i=\sum_{s=1,2,4,\ldots}\frac{K_i^z(s)}{2s},\qquad
 K_i(s)=(U_s B_i(s))\times B_i(s).
$$
The sum converges in tracial second norm by $\|K_i^z(s)\|_2\lesssim s^\nu\log(2s)$ from the [fourth moment estimate](../../push/area.md). Let $\Sigma_Y$ be the joint translation and time spectral measure of $Y_0$. For the disconnected part $\Sigma_Y^{\rm pair}$ use a joint real centered Gaussian family with the full two-point covariance of the transfer components, as in [the band calculation](../../advance/band.md). The sum in this family also converges in second norm since the single-bond variance is $O(s^\nu)$. Write $\Sigma_Y^{\rm conn}=\Sigma_Y-\Sigma_Y^{\rm pair}$. This subtracts all ordered two-point products, including those between distinct scales.

Put
$$
 p=(1-\nu)/\nu,\quad q=\nu-1/2,\qquad
 f=\frac{1-\nu}{1+3q/2+q/p},\qquad \rho=1-\nu-f.
$$
For dyadic $t\ge2$ and integer $t^\nu\le L\le t$, set
$$
 \Phi_L(k)=L^{-1}\left|\sum_{j=0}^{L-1}e^{ikj}\right|^2,\qquad
 h_L(k)=\min(1,L^2 k^2),\quad -\pi\le k<\pi .
$$
Then, up to fixed powers of $\log(2t)$,
$$
 \int_{|\xi|\le2/t} h_L(k)\Phi_L(k)\,
 \big(d\Sigma_Y+d|\Sigma_Y^{\rm conn}|\big)
 \ \lesssim_{\log}\ L^{2\nu-1}(L/t)^{2\rho}.                 \tag{1}
$$
Here $|\Sigma_Y^{\rm conn}|$ is the total variation of the signed measure. On $|k|\ge L^{-1-\epsilon}$ one can drop $h_L$ at cost $L^{2\epsilon}$. The pointwise-in-scale estimate summed in norm before restricting frequency gives $O_{\log}(L^{2\nu-1})$ by splitting the sum at $s=L$. Thus (1) gains a power when $L/t$ tends to zero as a power. At the prior width threshold $2\rho=0.23952825\ldots$ and at $\nu=2/3$ it equals $14/57$.

The statement concerns the sum that enters the angular identity. It cannot be inverted to bound a diagonal entry $\Sigma_s^{\rm conn}$ at each fixed scale. Cross terms may cancel. In particular the proof does not establish the conjectured width exponent.

## 2. An interval bound against any unit probe

Write $\Delta_t=U_t-1$. For an integer $2L\le n\le3L$, take $Q$ to be the average of the $z$ component of the ordered charge $Q_{(a,b]}$ over independent endpoints $a=-L+1,\ldots,0$ and $b=n-L+1,\ldots,n$. We use the exact identity
$$
 \Delta_t Q=H(t)+(1-\tau_n)[A^z(t)]^L_{-L+1},                    \tag{2}
$$
where $H$ averages $(B_a+B_b)\times(S_{(a,b]}+U_t S_{(a,b]})/2$ in the $z$ component, and $A$ is the [angular integral](../../push/center/README.md).

First, one can gain from the endpoint average itself.
$$
 \|H(t)\|_2\lesssim_{\log} t^\nu.                                \tag{3}
$$
For the $B_a$ term fix $b$ and tile $\{(a,j):-L+1\le a\le0,\ a<j\le b\}$ by maximal dyadic squares in an enclosing box of side $O(L)$. There are $O(L/r)$ squares of side $r$ because the parent meets the boundary. Each contributes a sum of transfers with norm at most $C\sqrt r\,t^\nu$ times a spin sum at time zero or $t$. Clip the latter at $C_0\sqrt{r\log(2t)}$ by its product-trace distribution. Its remaining second norm is smaller than $t^{-10}$ with a sufficiently large constant, and the transfer sum has operator norm $O(rt)$. This bounds both product orders by $O_{\log}(r t^\nu)$ in second norm. Sum and divide by $L$. The $B_b$ term uses the reflected triangle with $a$ fixed.

For a dyadic $1\le u\le L$ use the smoothing of [the previous cancellation, equations (2)–(4)](../../further/bound.md). In its notation $C_i$ is the double box average of $B$ translated by one site, $D_i=B_i-C_i=\Delta_t M_i$, $M_i$ a convex mixture of forward spin segments of length at most $2u$, and $F_i(t)=D_i(t)\times M_i$. The same square tiling with $i$ in a length-$L$ block and $i<j\le i+b'$ for $b'\le2u$ yields
$$
 \|[F^z(t)]^L\|_2\lesssim_{\log} t^\nu.                           \tag{4}
$$
Indeed sums of $D$ obey the same transfer bounds up to a factor of two. The improvement over the single-position bound matters for $u>t^\nu$.

Let $G$ be an arbitrary operator of second norm one. Split at singular value $Z\ge1$ into $G_{\rm lo}$ and $G_{\rm hi}$ by spectral truncation of $|G|$. The high part has right support of trace at most $Z^{-2}$. Smoothing both legs of $Q$ over $v$ consecutive sites, $1\le v\le L$, gives
$$
 |(G_{\rm hi},\Delta_t Q)|\lesssim_{\log}
 L t^\nu/v+\sqrt{Lv}/Z.                                         \tag{5}
$$
In fact the smooth change costs $O_{\log}(Lt^\nu/v)$ by continuity and clipping the spin sums. The change of the discarded strip has tracial $r$-norm at most $C r\sqrt{Lv}$ for even $r\ge4$ by the two Rademacher bounds in [the strip argument](../../further/bound.md). Apply Hölder with the support projection, taking $r$ of order $\log(2t)$ and $Z\le t$, as will hold below.

For the low part use (2)–(4), with the angular doubling expansion started at $u$. The length-$L$ average of the base $(A+F)(u)$ costs $O_{\log}(u^\nu\sqrt{u/L})$ in second norm by the [block estimate](../../further/bound.md). At each later scale the residual
$$
 E(s)=(U_sC(s))\times B(s)+(U_sB(s))\times C(s)-(U_sC(s))\times C(s)
$$
has averaged second norm at most $O_{\log}(s^\nu)$ and averaged first norm at most $Cs^{2\nu}/u$ by moving one box onto each factor. These estimates hold for every time translate. Thus
$$
 \begin{aligned}
 |(G_{\rm lo},\Delta_t Q)|
 &\lesssim_{\log}t^\nu+t u^q/\sqrt L+
    t\sum_{u\le s<t,\ s\ {\rm dyadic}}\min(s^{\nu-1},Zs^{2\nu-1}/u)\\
 &\lesssim_{\log}t^\nu+t u^q/\sqrt L+t(u/Z)^{-p}.                \tag{6}
 \end{aligned}
$$
The last estimate splits the geometric series at $s^\nu=u/Z$ after extending over all positive dyadic scales.

Let $D=t/L\ge1$, $a=1+3f/2$, $b=a+f/p$. If $Z=t^{1-\nu} D^{-a}\ge1$ choose, up to rounding,
$$
 u=t D^{-b},\qquad v=t D^{-(1+f)} .
$$
Both lengths are at most $L$. Also $u\ge1$ because $b(1-\nu)\le a$, equivalent to $f\le a$. The two terms in (5) and the last two in (6) all equal $t^\nu D^f$ up to constants, using $1/2-bq=f$. When $Z<1$ discard the splitting entirely and use the whole-probe estimate $O_{\log}((L^2 t^\nu)^{1/3})$ from smoothing with $v\asymp(Lt^{2\nu})^{1/3}\le L$. This too is at most $O_{\log}(t^\nu D^f)$ by $t^{1-\nu}<D^a$. Taking the supremum over $G$ gives, uniformly in $n$,
$$
 \|\Delta_t Q\|_2+\|(1-\tau_n)[A^z(t)]^L\|_2
 \lesssim_{\log} t^\nu(t/L)^f .                                 \tag{7}
$$

## 3. Removing time translates and passing to the connected measure

On $|\xi|\le2/t$ the function $m(y)=(e^{iy}-1)/(iy)$, $m(0)=1$, is bounded away from zero at $y=t\xi$. In the expansion of $A(t)/t$, the spectral multiplier of $K(s)$ for $s<t$ equals
$$
 \frac1t\sum_{j=0}^{t/(2s)-1}e^{2ijs\xi}
 =\frac{m(t\xi)}{2s\,m(2s\xi)} .
$$
After division by $m(t\xi)$ this differs from $1/(2s)$ by at most $C/t$. The second norm of the error summed over scales is $O_{\log}(t^{\nu-1})$, even before spatial averaging, and the tail $s\ge t$ of $Y$ has the same bound. The averaged base at time one costs $O(1/\sqrt L)$ by locality and centering. Thus for the low-frequency projector $P_t$,
$$
 \|P_t(1-\tau_n)[Y]^L\|_2
 \lesssim_{\log} t^{\nu-1}D^f+L^{-1/2}
 \lesssim_{\log} L^{\nu-1}(L/t)^\rho .
$$
The last absorption uses $L\ge t^\nu$ and $\nu q\ge(1-\nu)\rho$ in the stated range. Squaring, multiplying by $L$ and averaging $n$ over $2L,\ldots,3L$ gives (1) for the full measure. Indeed the average of $|1-e^{ink}|^2$ is bounded below by $c h_L(k)$. For $L|k|\ll1$ this is Taylor's estimate, for $L|k|\gg1$ use the geometric sum, and in between use uniform Riemann convergence to the strictly positive integral over $[2,3]$ at scaled frequency bounded away from zero. Finitely many small lengths use consecutive integers.

For the Gaussian part use the [box-width pairing bound (8)](../../advance/band.md) before frequency restriction. The square root of its integral weighted by $\Phi_L$ is at most
$$
 C\sum_{s\ {\rm dyadic},\ s\ge1}\min(s,L)^{1/6}s^{4\nu/3-1}
 \le C' L^{4\nu/3-5/6}
 \le C' L^{\nu-1/2}(L/t)^\rho.
$$
The last comparison uses $\rho\le\nu/3$ and $L\ge t^\nu$. Both elementary parameter inequalities in this section follow, for example, from $0<\rho<0.13$ on the stated interval. Positivity of both measures gives $|\Sigma_Y^{\rm conn}|\le\Sigma_Y+\Sigma_Y^{\rm pair}$. This finishes (1).

## 4. Restricting the range of internal time scales

The same upper bound holds if the sum defining $Y$ retains **any subset** of the dyadic scales containing the entire interval
$$
 L (L/t)^{\rho/q}\le s\le L (t/L)^{\rho/(1-\nu)} .
$$
In fact the omitted scales below this range have combined norm after length-$L$ averaging and multiplication by $\sqrt L$ bounded by the geometric sum of $O_{\log}(s^q)$, by [the spatial propagation estimate (3)](../../push/area.md). Those above the range cost the sum of $O_{\log}(\sqrt L s^{\nu-1})$. Both are $O_{\log}(L^q (L/t)^\rho)$. The Gaussian comparison already used the triangle inequality and holds unchanged. In particular one can work with a finite window rather than an infinite series. The full interval of potentially dominant scales still has to be kept together.

## 5. What is still missing

For the [earlier frequency witness, equation (3)](../../advance/band.md), (7) implies
$$
 6-8\nu-o(1)\le \lambda=\frac{\log L}{\log t}
 \le\frac{2\nu-1+f}{1/2+f}+o(1).                                \tag{8}
$$
Indeed the previous estimates already ensure $t^\nu\le L\le t$ at a witness. Insert (7) in that equation and compare powers. The new upper bound approaches $62/81$ at $\nu=2/3$ and is strictly below the old $\nu/(3/2-\nu)$ in the stated interval. At the old cubic root $0.657113111778\ldots$ the endpoints in (8) coincide. In fact the upper minus lower threshold is
$$
 \frac{4(10\nu^3-29\nu^2+33\nu-12)}{6\nu^2-13\nu+9}.
$$
Thus the time decay is genuine for the summed spectrum, but the optimized width exponent has not increased. To reach $2/3$ using this estimate one would need, for example, (7) with $f$ replaceable by arbitrarily small positive numbers uniformly near the endpoint.
