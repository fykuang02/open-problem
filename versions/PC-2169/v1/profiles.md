# Long-wavelength probes and uniform lower bounds

Set $J=1$, $\xi=\min(1,\kappa)$, $D=\xi^{-2}$ and use the notation of [the uniform estimate](uniform.md). In particular $\eta=\beta/2$ in (R6) and $\gamma=\eta/(1+\eta)$. Define
$$
           B(t)=t(1+t/D)^{-\gamma}.
$$
The following bounds hold with absolute constants. Here $W(t)$ is the running maximum of the signed second-moment width. We use $I(k,t)$ for the fiber of the time-integrated current through a cut, as in [the lower proof](lower.md).
$$
 \begin{aligned}
 \sup_{-\pi\le k\le\pi}\|I(k,t)\|&\le C B(t),\\
 \left\|\int_0^t j_0^3(s)\,ds\right\|_2^2
          &\le C\min\{B(t),B(t)^2\},\\
 \frac{W(t)}{t}&\ge c(1+t/D)^{-(1-\gamma)/2}\quad(t>0).
 \end{aligned}                                                     \tag{F1}
$$
The middle line is in the trace norm $\|X\|_2^2=\omega(X^*X)$ for an operator at one **fixed cut**. The last line also holds for the root mean square over $[0,t]$ by (Y14). For sufficiently large $t$ at fixed $\kappa$ one should use the stronger lower bound in (Y1). The purpose of the last line is to have a strictly superdiffusive power beyond the scale $D$ without a range-dependent delay.

## 1. The primitive with an initial weight

We give the details of two variations of [the iteration](power.md). Retain all scales in (R2). For $X$ larger than the absolute threshold, take a root of $m$ slots with scale $d=R=DX$ and weight $f$ as in Section 1 there. For our applications $m=1,2$. Write $M=N_{\rho R}(f)$ and $B_\infty(f)$ for the ordered product with its current slot now using all positive bond lengths. In this paragraph use the truncated product $B(f)$ of that proof. Allow also the equivariance condition
$$
       f(\mathbf x+u{\bf1})=e^{iku}f(\mathbf x)\qquad(u\in\mathbb R).
$$
In this case the sum is read as the $k$-fiber, taking one translate of each configuration with the phase shown. Indeed for a word with anchor $b$, summing its translates with coefficient $e^{iku}$ gives the coefficient $e^{-ikb}$ at anchor zero, exactly the Fourier convention of the lower proof.

In (P2) all absolute values of derivatives are still invariant under simultaneous translation. Its shifted-lattice estimates, including (P3)–(P4), apply unchanged to the product of an invariant three-coordinate factor with the equivariant old weight. All norm estimates that count Pauli words use absolute values and the shifts of anchors contribute only unit phases. The bounded sector estimates (P5) are uniform in $k$ by the same row and column bounds. The local identities are calculations on absolute coordinates before translation and only the arguments of $f$ change. The arithmetic mean of the three new coordinates shifts by $u$, hence all new weights have the same equivariance. The entire tree estimate (P20) is thus unchanged.

By (R5)–(R6) there is a vector $P$ with
$$
       \|P\|\le CRM,\qquad
       \|B(f)-iL(k)P\|\le C X^{-\eta}M .                          \tag{F2}
$$
Indeed the sums of all root and descendant norms, and of terminal norms, are bounded by $2M$ and $2X^{-\eta}M$ respectively. The initial number of slots is bounded and every primitive contains **at least $m+2$ occupied sites**, since it replaces one slot by three distinct spins. Descendants only increase that count. We use (F2) with the truncated current throughout, estimating discarded initial long bonds separately.

## 2. The current at nonzero momentum

Take $m=1$ and $f(x)=e^{ikx}$. Then $M=\sum_{p\ge0}(\rho R |k|)^p/(p!)^2$ is bounded for $|k|R\le1$. The missing bonds in the left-end current cost $Ce^{-c\xi A}$ by (R3). In the fiber the actual cut current has coefficient $h_r\sum_{l=0}^{r-1}e^{ikl}$ on $C_{0,r}^3$. Replacing this coefficient by $rh_r$ incurs an error in norm at most
$$
       C |k|\left(\sum_{r\ge1}r^4 h_r^2\right)^{1/2}
             \le C|k|/\sqrt\xi\le C/X
$$
by (R4) when $|k|R\le1$. Consequently (F2) and unitarity imply
$$
               \|I(k,t)\|\le C(R+t X^{-\eta})\quad (|k|R\le1).
$$
For all $k\ne0$ the continuity equation also gives $\|I(k,t)\|\le 2\sqrt\chi/|e^{ik}-1|\le C/|k|$. Take $X=(t/D)^{1/(1+\eta)}$ above threshold. Then $R=DX\asymp B(t)$ and the two bounds cover all $k$. For smaller $t/D$ use $\|j(k)\|\le C$ from (R4) and increase the absolute constant. This proves the first line of (F1). Integrating $C\min(B(t)^2,k^{-2})$ over the Brillouin zone and using Plancherel proves the second.

Write $\widehat S(k,t)=\sum_x e^{ikx}\omega(S_x^3(t)S_0^3)$. It is real by reflection and traciality. The continuity equation in Section 5 of the lower proof implies
$$
     0\le \chi-\widehat S(k,t)
         =\tfrac12|e^{ik}-1|^2\|I(k,t)\|^2
         \le C\min\{1,k^2 B(t)^2\}.                              \tag{F3}
$$
Consequently if $\ell/B(t)\to\infty$ and $\ell\to\infty$, then for every $g\in C_c^\infty(\mathbb R)$,
$$
          \sum_x g(x/\ell)\,\omega(S_x^3(t)S_0^3)\to \chi g(0).
$$
Indeed apply Fourier inversion for $g$, bound the difference by $C B(t)^2\ell^{-2}\int p^2|\widehat g(p)|\,dp$ and use periodicity. This gives a subballistic bound for smooth probes without assuming that real-space correlations are nonnegative.

## 3. Dressing the two-end trial operator

Take $\tau=\tanh\kappa\asymp\xi$ and $Q_R$ as in (Y4). Use for $\phi$ the positive half of the Gevrey cutoff of Section 2 of the power proof. For $G=-\phi'$ put
$$
   U_R=\frac1R\sum_{x,n}G(|n-x|/R)
         \left(\sum_{1\le a\le A} a h_a C_{x,x+a}
                    \times\mathbf S_n\right)^3 ,
$$
where the cross product acts on each current term. Then
$$
           \|iL Q_R-\tau U_R\|\le C\,\tau R^{-1/2} X^{-\eta}.    \tag{F4}
$$
To check this directly in (Y5), the term with $h_c$ is exponentially small since $c>R$ on its support. The terms with $a>A$ in $h_a(\phi_c-\phi_b)$ are bounded in squared norm, excluding the prefactor $\tau^2$, by $C R^{-1}\sum_{a>A}a^2 h_a^2$, using $b\le2R$. For $a\le A$ the difference $\phi_b-\phi_{a+b}$ for the right-hand spectator equals $(a/R)G((a+b)/R)+O(a^2/R^2)$. For the left-hand spectator use $(a/R)G(b/R)$ with $b$ now the distance to the left bond endpoint. In each case there are $O(R)$ offsets. The squared Taylor loss is bounded by $C R^{-3}\sum_a a^4 h_a^2\le C/(\xi R^3)$ by (R4). These bounds give (F4), using the exponential estimate following (R4).

Split $U_R$ by order of the two slots and by component. Each piece is a root in (F2) with $m=2$, $k=0$, one old Pauli spectator and weight $\pm G(|n-x|/R)/(2R)$ in its order region, zero elsewhere. Its support has gap at least $R$ and $M\le C R^{-1/2}$. Indeed each derivative of order $p$ is bounded by $C^{p+1}(p!)^2 R^{-p-1}$ and the shifted sum has $O(R)$ terms. Decrease $\rho$ before choosing the contraction constants if necessary to allow these finitely many kernels as well. The estimates above use this common choice.

Sum the corresponding primitives into $P$. Then
$$
          \|P\|\le C\sqrt R,\quad
          \|U_R-iLP\|\le C R^{-1/2}X^{-\eta},\quad
          (\mathcal J,P)=0 .
$$
The last identity follows because every term has at least four occupied sites. Set $A_R=Q_R-\tau P$. By (Y4), (F4) and $R=DX$,
$$
    |(\mathcal J,A_R)|\ge1/8,\qquad
    \|A_R\|\le C\sqrt X,\qquad
    \|LA_R\|\le C D^{-1} X^{-1/2-\eta} .
$$
Use (Y13) and take $X=(t/D)^{1/(1+\eta)}$ above threshold. Both terms in the parenthesis in
$$
          t\le C W(t)(\sqrt X+(t/D) X^{-1/2-\eta})
$$
then have order $(t/D)^{(1-\gamma)/2}$. For bounded $t/D$ use Section 6 of the lower proof for $t\ge1$. For $t<1$ one may take $R=1$ directly in (Y4), (Y6), (Y13). This proves the last line of (F1).

## 4. A single cut and nonzero frequency bands

Fix $\kappa>0$. Let $A(t)=\|\int_0^t j_0^3(u)\,du\|_2^2$. Then
$$
 \begin{aligned}
      A(t)&=\sum_x |x|\,\omega(S_x^3(t)S_0^3),\\
 \frac1T\int_0^T A(t)\,dt&\ge c_\kappa W(T)^2/T
                              \ \ge\ c'_\kappa T^{1/5}
                  \qquad (T\text{ sufficiently large}).
 \end{aligned}                                                    \tag{F5}
$$
In particular the limsup of the logarithmic growth exponent of this average is at least $2-\sqrt3$ by (Y1). The absolute value in the first line applies only to displacement.

To prove that line, take the change of the total third spin on $[1,N]$. Its squared trace norm tends to $2A(t)$ at fixed $t$ since it is the difference of the integrated currents at the two cuts, which separate as $N\to\infty$. Their inner product tends to zero by the fixed-time localization (Y2) and centering. Expanding the squared norm with the tracial pairing and using the total-spin sum rule gives $2\sum_x\min(|x|,N)\omega(S_x^3(t)S_0^3)$. The fixed-time exponential tails justify the limit. For the second line, the Duhamel formula before (Y3) gives
$$
   \sup_{0\le s\le T}\|I(k,s)-I(0,s)\|\le C_\kappa |k|T W(T)
                    \quad(T\ge1).
$$
The root mean square at $k=0$ is comparable to $W(T)$ by (Y14). The same lower bound up to a constant holds on $|k|\le c_\kappa/T$ by the triangle inequality in space and time. Integrate the squared norm there and use Plancherel.

For clarity about the difference between a frequency scale and a support bound, let $\sigma_k$ be the spectral measure of $S_0^3$ under $L_\kappa(k)$, of mass $\chi$, and $\mu_\kappa$ the uniform current measure. As $k\to0$, $k\ne0$,
$$
      \frac{\omega^2}{|e^{ik}-1|^2}\,\sigma_k(d\omega)
                            \ \Longrightarrow\ \mu_\kappa(d\omega).
                                                                    \tag{F6}
$$
Indeed by the continuity equation the left side is exactly the spectral measure of the cut current in that fiber. Its vector converges in norm to $\mathcal J$ and the generators differ by a bounded operator of norm $O_\kappa(|k|)$. Duhamel convergence of the unitaries gives weak convergence of the finite measures, including convergence of total mass. Thus some fixed band $a\le|\omega|\le b$ with $0<a<b<\infty$ carries mass comparable to $k^2$ in $\sigma_k$ for all small $k$. Choose its endpoints free of atoms so the band has positive $\mu_\kappa$ mass, possible since the current has positive norm and no atom at zero. Divide (F6) on this band by $\omega^2$.

At the same time, for each fixed $0<\epsilon<1$ there is a $C_{\kappa,\epsilon}$ such that
$$
   \sigma_k\left(\{|\omega|>C_{\kappa,\epsilon}
                        |k|^{1/(1-\gamma)}\}\right)\le \epsilon\chi
$$
for all small $k$. Average (F3) over $[0,T]$ to bound $\int(1-\operatorname{sinc}(\omega T))\,d\sigma_k$ by $C_\kappa k^2 T^{2(1-\gamma)}$ for $T\ge1$. The kernel is at least $1/2$ on $|\omega|T\ge2$. Take $T=c_{\kappa,\epsilon}|k|^{-1/(1-\gamma)}$ with a small enough prefactor. In particular at positive fixed $\kappa$ the full support cannot shrink to zero with $k$ as it does at the [inverse-square point](all_q.md), even though almost all spin weight concentrates on a subballistic scale.
