# Differentiating the logarithmic correction to cosine diffusion

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91113](https://openrsi.foundation/openrsi-physics/commons/p/PC-091113/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with analysis, source comparison, drafting and checks. Partial result for independent review.

Use the notation of [Yohtaro Soga §§1–8](https://github.com/gawakkyu0603-bit/physics/blob/f739e3f4089678ff7e2f2417cbe485f202ccb809/OpenRSI-Physics/physics-commons-pc91113/solution.md), [#10501](https://github.com/OpenRSI-Foundation/physics-commons/issues/10501), building on Xinglang Zhang and Zhiqing Cui [#9752](https://github.com/OpenRSI-Foundation/physics-commons/issues/9752). Set $\ell=J_0$, $c=\alpha/\sqrt\ell$ and $b_*=\alpha^2/64$. Under the inputs specified below, we obtain
$$
 \frac{d\mathcal D_\gamma}{d\gamma}
 =\frac c{2\sqrt\gamma}+b_*\log(1/\gamma)+O(1).
$$
For the cell decomposition $\phi=f+D_{\rm odd}+P_{\rm even}$ use the pairing with weight $e^{-E}dx\,dp/2$. In Soga §1, $\mathcal D_\gamma=\|\phi_p\|^2$, $\mathcal D_0=\|f_p\|^2$ and $\langle f_p,(D_{\rm odd})_p\rangle=0$ by testing against $f$. The other cross terms vanish by parity. Thus
$$
 \mathcal D_\gamma-\mathcal D_0
 =\|(P_{\rm even})_p\|^2+\|(D_{\rm odd})_p\|^2
 =c\sqrt\gamma+b_*\gamma\log(1/\gamma)+O(\gamma).
$$
The last expansion is Soga's. The derivative estimate here gives separately
$$
 \begin{aligned}
 \|(P_{\rm even})_p\|^2&=\tfrac14 c\sqrt\gamma+\tfrac12 b_*\gamma\log(1/\gamma)+O(\gamma),\\
 \|(D_{\rm odd})_p\|^2&=\tfrac34 c\sqrt\gamma+\tfrac12 b_*\gamma\log(1/\gamma)+O(\gamma).
 \end{aligned}
$$
Differentiating a scalar $O(\gamma)$ error without additional estimates would not justify these conclusions.

## Inputs and status

These are conditional statements. I use the fixed version of #10501 linked above, an AI-checked contribution whose full proof I have not independently verified. In particular I assume

* §§1–2, the cell representation, integration by parts with weighted cutoffs, the primitive and trial identities (2), and the trace and radial control (3). The underlying diffusion representation and weighted estimates are from [Hairer and Pavliotis, Theorem 3.1, Proposition 6.5 and Theorem 6.7](https://arxiv.org/pdf/0707.2352), with Soga's scaling and normalization.
* §§3–5, the factorization and one-sided symbol expansions, (8)–(10), the limiting identity (11), and the undifferentiated weighted and variational estimates (12)–(15).
* §§6–8, the trace asymptotics (16)–(17) with the §8 error refinement, $z(0)=\alpha^2/2$ and $I=3\alpha^2/4$.

The extra work below controls two different derivatives of the explicit trial. [Xiao Huang's review #20353](https://github.com/OpenRSI-Foundation/physics-commons/issues/20353) prompted the expanded estimates, energy decomposition and dependency statement.

## Fixed physical energy

Put $\delta=\sqrt\gamma$, $\partial=\delta\,d/d\delta$, and $T_E=\partial_E^2+\partial_E$. Use Soga's physical primitive $H=\delta^2 X_*(\xi,E/\delta)$ and trial $K=\delta^2 U(\xi,E/\delta)$. Multiplying his forms by $\delta$ gives
$$
 Q(k,k)=\int e^E[w(T_E k)^2+\delta^{-4}w^{-1} k_\xi^2]\,d\xi\,dE,\qquad
 L(k)=-\bar k_E(0)-\bar k(0)+\int_{E>0} b T_Ek\,d\xi\,dE .
$$
Here $w,b$ are fixed functions in physical variables, and $Q$ integrates over $a+2E>0$. Use polarization and write $\|k\|_Q^2=Q(k,k)$. On the span of all solutions and trials at neighboring positive frictions, $Q(H,k)=L(k)$. For trials this is Soga (2). For a second solution at $\tilde\gamma$, test the odd equation with its odd correction. Moving $A$ (the kinetic transport here) to that correction uses $A D_{\rm odd,\tilde\gamma}=\tilde\gamma S P_{\rm even,\tilde\gamma}$. Thus the spatial cross term is $(\tilde\gamma/\gamma)\langle(P_{\rm even,\gamma})_p,(P_{\rm even,\tilde\gamma})_p\rangle$ by Soga §1, exactly as in $Q$. This integration uses the same fixed-friction weighted cutoff justifications as §1.

Subtracting equations at two nearby parameters and testing by the solution difference gives local norm continuity, since the norms are locally equivalent and only the second term varies. By symmetry the difference of $L(H)$ equals minus the form difference tested on the two solutions. Consequently
$$
 \partial L(H)=-(\partial Q)(H,H)=4\|(P_{\rm even})_p\|^2.
$$
Set $R(k)=L(k)-Q(K,k)$, $e=H-K$. Soga (15) and the square identity give $\|e\|_Q=O(\delta)$. We need the additional estimate, with $k$ held fixed,
$$
                  |(\partial R)(k)|\lesssim\delta\|k\|_Q.                 \tag{1}
$$
Indeed subtracting the derivative of $2L(K)-Q(K,K)$ from that of $L(H)$ gives $2(\partial R)(e)-(\partial Q)(e,e)=O(\delta^2)$. This only uses differentiation of the explicit trial, available in the form norm by its smooth cutoffs away from the turn and the bounds below. The identity $Q(H,\partial K)=L(\partial K)$ follows by difference quotients.

## Proof of (1)

From now on $A=W_{rr},D=W_\xi$ denote Soga's limiting fields, $r=E/\delta$. In physical variables (11) of that proof gives the constant
$$
 \int (A k_{EE}+\delta^{-2}D k_\xi)\,d\xi\,dE=-\bar k_E(0).
$$
It holds for our fixed tests by the same integrations by parts, since their turn conditions and decay bounds persist under a fixed change of scale. Subtract this constant from $Q(K,k)$ before differentiating. The coefficient differences paired against $T_Ek,\delta^{-2}k_\xi$ are
$$
 C_1=e^E w TU-A,\qquad C_2=e^E w^{-1}U_\xi-D,
$$
plus a term $A k_E$. Here $T=\partial_r^2+\delta\partial_r$. In Soga (12)'s two weighted $L^2(d\xi\,dr)$ norms,
$$
             \|C_i\|+\|(\delta\partial_\delta-r\partial_r)C_i\|
                 \lesssim\sqrt\delta .                                  \tag{2}
$$

### Two derivatives and the limiting fields

Write $Z=r\partial_r$, $\mathscr D=\delta\partial_\delta|_r$ and $\mathscr P=\mathscr D-Z$. Thus $\mathscr P$ acts at fixed $E=\delta r$, and $\mathscr D$ acts at fixed $r$. Let
$$
 d=\min(\xi,\ell-\xi),\quad a=\pi^2\xi(\ell-\xi)\ge 2\pi d,\quad
 \sigma=E/a,\quad w=(1+2\sigma)^{1/2},\quad \rho=(r^2+\delta^2)^{1/2}.
$$
In (2) the squared norms integrate $|C_1|^2e^{-E}/w$ and $|C_2|^2e^{-E}w$ over $a+2E>0$. In particular $\mathscr P$ leaves these weights unchanged.

Write $F_d=d^{-1/2}e^{-\kappa r^2/d}$ with $\kappa>0$ allowed to decrease a fixed number of times and $P_n=(1+|r|)^{-n}$. For every integer $n\ge 1$,
$$
 |A|+|D|+|ZA|+|ZD|\le C_n(F_d+P_n).
$$
For the last two terms use Soga (8) with $u=d/\ell$, $y=r/\sqrt\ell$. Reflection only changes the spatial derivative's sign. For the heat kernel, $yG'_u=-(y^2/2u)G_u$ is bounded in absolute value by $C G_{2u}$. The derivative of $g(-\cdot)$ has a point mass at zero and a bounded, rapidly decreasing density by §3. Convolution of the mass with $G_u$, multiplied by $y$, is uniformly bounded and rapidly decreasing. For the density use the bounded moments $\int (1+|y|)^{n+1}G_u\,dy\le C_n$ to obtain the same conclusion. The smooth remainder $S_u$ is uniformly Schwartz. For the other remainder,
$$
 \widehat{y Q'_u}(t)=-\partial_t(t\widehat Q_u(t)).
$$
For $|t|\ge1$ the leading term $-i/t$ disappears, leaving only derivatives of a uniformly rapidly decreasing symbol. At $|t|\le1$ use the uniform smooth cancellation at zero in (8). Thus for each $j$ the $L^1$ norm of $\partial_t^j\partial_t(t\widehat Q_u)$ is bounded uniformly. Fourier inversion gives the asserted $P_n$ bound, including at a possible jump since $y\delta_0=0$.

On $r<0$ the trace of $W$ at the seam vanishes, so integrating $ZD$ from the seam gives
$$
 |ZW|\le C_n(dP_n+\sqrt d\,e^{-\kappa r^2/d}).
$$
Here $\int_0^d F_s\,ds\le 2\sqrt d\,e^{-\kappa r^2/d}$. Everywhere $|ZW_r|=|rA|\lesssim 1$ and $|ZW_r|/\rho\le |A|$.

### Cutoffs

Take $M=16$ and $2Mc_0<\ell/4$. As in §5 set
$$
 U=\zeta W,\quad \zeta=\chi(E)\psi,\qquad
 \psi=1-\eta(r/\delta)\lambda(d/(M\delta\rho)).
$$
Here $\chi$ equals one for $|E|\le c_0/2$ and vanishes for $|E|\ge c_0$. The smooth cutoffs $\eta,\lambda$ go from one to zero on $[0,1]$ and $[1/2,1]$ respectively. For $Y=1,\mathscr P,\mathscr D$ (with $1$ the identity), uniformly on the strip $|E|\le c_0$,
$$
 |Y\partial_r^j\psi|\le C_j\rho^{-j}\quad(0\le j\le2),
 \qquad |Y\partial_\xi\psi|\le C/(\delta\rho).
$$
Indeed $\mathscr P(r/\delta)=-2r/\delta$, $\mathscr D(r/\delta)=-r/\delta$, $\mathscr P\log(\delta\rho)=2\delta^2/\rho^2$ and $\mathscr D\log(\delta\rho)=1+\delta^2/\rho^2$. Differentiating the ratios in $r$ costs at most $C/\rho$ per derivative where their respective cutoff varies, as $\rho\asymp\delta$ on the $\eta$ transition. Every term containing a derivative of $\psi$ is supported in $r\le\delta,\ d\le M\delta\rho$. The product rules are
$$
 TU=\zeta A+(2\zeta_r+\delta\zeta)W_r+(\zeta_{rr}+\delta\zeta_r)W,\qquad
 U_\xi=\zeta D+\zeta_\xi W .
$$

### Narrow and outer regions

In $N=\{|E|\le c_0,\ d\le M\delta\rho\}$ above the turn these rules give
$$
 |Y(TU)|+|Y U_\xi|
 \le C_n\left(F_d+P_n+\delta+(\delta\rho)^{-1/2}e^{-\kappa' |r|/\delta}\right)
 \quad(Y=1,\mathscr P,\mathscr D)
$$
for some $\kappa'>0$. To see the cutoff costs, for $|r|\le\delta$ use $|W|+|ZW|\lesssim\delta$ and $|W_r|+|ZW_r|\lesssim1$. This costs at most $C/\delta$ there. For $r<-\delta$ use the negative-side bounds (10) and the $ZW$ estimate. In terms multiplying $W$ or $ZW$, both $\rho^{-2}$ and $(\delta\rho)^{-1}$ are at most $(\delta\rho)^{-1}$, while $d\le M\delta\rho$ and $r^2/d\ge |r|/(\sqrt2 M\delta)$. For $W_r/\rho$ use $d/\rho\le M\delta$ and $\rho^{-1}\le(\delta\rho)^{-1/2}$. For $(ZW_r)/\rho$ use $|A|$ directly. Derivatives of $\chi$ in $r$ carry a factor $\delta$ each, and $|W|\lesssim1+|r|$.

The integral of $w+w^{-1}$ over the allowed spatial part of $N$ is $O(\delta\rho)$ by §5. Hence the square of the last term costs at most $C\int e^{-2\kappa' |r|/\delta}dr=O(\delta)$. The $P_n$ and $\delta$ terms cost $O(\delta)$ for $n\ge 3$. The Gaussian square with either weight costs $O(\delta)$ by the proof of (13), valid for any fixed $\kappa>0$ by the same $d=\delta^2s,\ r=\delta y$ rescaling near the tip. This proves the bound in (2) on $N$, since the limiting fields and their $Z$ derivatives obey the same square estimates.

In $R=\{|E|\le c_0,\ d>M\delta\rho\}$ both weights are comparable to one and $\psi=1$. With primes denoting derivatives of $\chi$ in $E$,
$$
 TU-\chi A=\delta(2\chi'+\chi)W_r+\delta^2(\chi''+\chi')W,\qquad U_\xi=\chi D .
$$
The displayed radial error and its $\mathscr P,\mathscr D$ derivatives are $O(\delta)$ by $|W_r|+|rA|\lesssim1$, $|W|+|ZW|\lesssim1+|r|$. Thus for $Y=1,\mathscr P$,
$$
 |YC_1|+|YC_2|\le C_n\left[\delta+
 (|\sigma|+|E|+\mathbf1_{\{|E|\ge c_0/2\}})(F_d+P_n)\right].
$$
The squared constant costs $O(\delta^2/\delta)$. The $\sigma^2$ contribution is $O(\delta)$ by (14), whose Gaussian part is bounded by $C\delta^2\int_{M\delta^2}^{\ell/2}s^{-3/2}ds$. The $E^2$ part costs $O(\delta^2)$ by the finite second moment, and the transition term is rapidly decreasing in $1/\delta$. Outside the strip $U=0$, so the tails of $A,D,ZA,ZD$ suffice by the spatial weight integral bound following (14). This proves (2).

Finally $dE=\delta\,dr$. Weighted Cauchy–Schwarz bounds each differentiated coefficient pairing by $C\sqrt\delta\sqrt\delta\|k\|_Q$, including the derivative of the prefactor $\delta^{-2}$. For the extra $ZA\,k_E$ term use (3) with $X=k/\delta^2$, $k_E=\delta X_r$, $B_\delta(X)=\|k\|_Q^2/\delta$. Its cost is at most
$$
 C\delta^{3/2}\|k\|_Q\int(1+\sqrt{|r|})\|ZA(\cdot,r)\|_2\,dr.
$$
The integral converges by the Gaussian estimate, since $\int F_d^2d\xi=O(1+|\log |r||)$ near zero and the tails decrease rapidly. This gives (1). On compact positive $\delta$ intervals the same bounds give integrable majorants after a fixed widening of the Gaussian and cutoff supports, justifying differentiation.

## Trial derivative in scaled variables

Write $G=2L_\delta(U)-B_\delta(U)$ in Soga's scaled notation. His §§6–8 give $G=c+2b_*\delta\log(1/\delta)+O(\delta)$. We claim
$$
                   \partial G=2b_*\delta\log(1/\delta)+O(\delta).
$$
### Quadratic part

Use $\mathscr D$ at fixed $r$ **before** splitting the integral. The trial vanishes near the turn, and we never differentiate a characteristic function of $N$ or $R$. On the support of the trial and its derivatives at $r<0$ we have $d\ge M\delta\rho/2$, so $1+2\sigma$ is bounded away from zero. For $r>0$ one has $0\le \sigma/(1+2\sigma)\le1/2$. Hence on the trial support
$$
 \mathscr D\log(e^Ew^{\pm1})=E\pm\frac{\sigma}{1+2\sigma}=O(1).
$$
By the preceding weighted square bounds on $N$, both the weight derivatives and the cross terms such as $2w(TU)\mathscr D(TU)$ cost $O(\delta)$ there.

On $R$, $\mathscr D w=\sigma/w=\sigma+O(\sigma^2)$ and $\mathscr D(w^{-1})=-\sigma/w^3=-\sigma+O(\sigma^2)$. Also $\mathscr D(TU)=(E\chi')A+O(\delta)$, $\mathscr D U_\xi=(E\chi')D$. Terms containing $\chi'$ times $A$ or $D$ are rapidly decreasing tails. Products with the remaining radial errors cost at most $C\delta\int |A|+C\delta^2|R|=O(\delta)$. The derivative of the exponential and replacing it by one in the main term cost $O(\delta)\int |r|(A^2+D^2)$. The $\sigma^2$ terms cost $O(\delta)$ by (14). Therefore
$$
 \mathscr D B_\delta(U)=\int_R \sigma(A^2-D^2)\,d\xi\,dr+O(\delta).
$$

### Linear part

Here $J(E)=\int w\,d\xi$ for $E>0$, $b=w/J(E)-1/\ell$, and
$$
 L_\delta(U)=-\bar U_r(0)-\delta\bar U(0)+\int_{r>0}b\,TU\,d\xi\,dr .
$$
At $r=0$ we have $\psi_r=\mathscr D\psi_r=0$ and $\mathscr D\psi$ is supported on a spatial set of length $O(\delta^2)$. By (10), the first trace differentiates at cost $O(\delta^2)$ and the second at cost $O(\delta)$.

Both $b$ and $\mathscr D b$ integrate to zero in $\xi$. For $0<E\le c_0$,
$$
 0\le\mathscr D w=\sigma/w\le w-1,\quad
 0\le\mathscr D J\le J-\ell\lesssim E(1+|\log E|),\qquad
 \int\frac{b^2+|\mathscr D b|^2}{w}\,d\xi\lesssim E .
$$
Indeed split at $d=E$ and bound $w-1$ by $C\min(\sqrt{E/d},E/d)$. This gives both the action bound and $\int(w-1)^2/w\lesssim E$. Substitute $\mathscr D b=(\mathscr D w)/J-w(\mathscr D J)/J^2$ and use $(\mathscr D J)^2=O(E)$.

For $0<r\le1$ the $N,R$ bounds imply
$$
 \int_{0<r\le1}w\big(|TU-A|^2+|\mathscr D(TU)|^2\big)\,d\xi\,dr=O(\delta).
$$
Cauchy–Schwarz against $\mathscr D b,b$ bounds the integrated errors by $O(\sqrt\delta)\,O(\sqrt\delta)=O(\delta)$. For $r>1$ we have $\psi=1$. Subtract the spatial means of $W,W_r$ since their coefficients pair with zero-mean functions. By (10) and its positive tail estimate, the remaining product-rule errors are $O_n(\delta P_n)$ and the terms $(\chi-1)A,(E\chi')A$ lie on rapid tails. The $L^1_\xi$ norms of $b,\mathscr D b$ are bounded by 2, since $\mathscr D w\le w$. Thus only $\int(\mathscr D b)A$ remains on the positive strip, up to $O(\delta)$.

Since $\bar A=0$ there,
$$
 \int (\mathscr D b)A\,d\xi
 =J^{-1}\int (\mathscr D w)A\,d\xi
 -(\mathscr D J)J^{-2}\int(w-1)A\,d\xi .
$$
The second term is bounded by $C E^{3/2}(1+|\log E|)\|\sqrt w A\|_{L^2_\xi}$, hence has $r$ integral $O(\delta)$ by $E^{1/2}(1+|\log E|)=O(1)$, the weighted square estimates on $0<r\le1$, and rapid tails afterwards. In the first term the part on $N$ costs $O(\delta)$ by the same weighted Cauchy–Schwarz argument for $0<r\le1$ and by the spatial weight bound $O(\delta\rho)$ times rapid decay for $r>1$. On $R$ replace $\mathscr D w$ by $\sigma$ at cost $C\int_{R,r>0}\sigma^2|A|=O(\delta)$. For $0<r\le1$ use (14) and $\int_{R,r\le1,r>0}\sigma^2=O(\delta)$ by Cauchy–Schwarz. For $r>1$ integrate $\sigma^2$ in $\xi$ to get $O(\delta r)$ and use the rapid tails of $A$. Consequently
$$
 \mathscr D L_\delta(U)=\int_{R,r>0}\frac{\sigma A}{J(E)}\,d\xi\,dr+O(\delta).
$$

### Combining the traces

The two displayed main integrals for the quadratic and linear terms are exactly those evaluated in Soga §§6–8. With $s_\delta=\delta\log(1/\delta)$ their values are $I s_\delta/(2\pi\ell)+O(\delta)$ and $z(0)s_\delta/(2\pi\ell)+O(\delta)$, respectively. Thus
$$
 \partial G=\frac{2z(0)-I}{2\pi\ell}s_\delta+O(\delta)
 =2b_*s_\delta+O(\delta),
$$
since $\ell=4/\pi$. The physical trial value is $\delta G$. Estimate (1) therefore gives
$$
 \partial L(H)=\partial(\delta G)+O(\delta^2)
 =c\delta+4b_*\delta^2\log(1/\delta)+O(\delta^2).
$$
Now $L(H)=\mathcal D_\gamma-\mathcal D_0$ and $\partial=2\gamma\,d/d\gamma$. Division by $2\gamma$ gives the derivative in the introduction. Division by four gives the even energy, and subtraction from the total gives the odd correction energy.

## Scope and verification

Uses the cell, trial, symbol and trace estimates of #10501 as inputs. The constant term of the derivative is not determined. Run `python check.py` in this directory with Python 3.10 or newer and mpmath. The diagonal two-mode check tests a finite-dimensional form identity only. The weighted Sobolev estimates and the imported trace asymptotics require analytic arguments.
