# An all-time solution by convergent series for a soft-sphere temperature quench

## Protocol and conclusions

I solve the isotropic, overdamped dynamical mean-field equations for the following protocol. Start from the uncorrelated fluid ($\beta_0=0$) and quench to a constant bath temperature $T>0$. Set the rescaled friction to one and write $\lambda=\widehat\varphi/2>0$. Use the scaled gap $h=d(r/\ell-1)$ and the short-range repulsion
$$
 F(h)=(1-e^h)_+^4,\qquad v(h)=\int_h^\infty F(y)\,dy,\qquad a=-F'=v''.
$$
This smooths the contact and bounds the maximal scaled force. The main construction also works for any nonnegative, nonincreasing bounded $C^3$ force with bounded derivatives through order three and $F=0$ on $[0,\infty)$.

1. Equations (1)–(5) below give the kernels, two-time displacement and response by an absolutely convergent series on **every** finite time interval, with a factorial truncation bound (8). The inputs at depth zero are zero. Each term only uses linear Volterra propagation, a scalar forced trajectory and Gaussian integration with known covariance. No stationary or separated-time ansatz enters the series.
2. There are bounds uniform out to infinite time. In particular for $\widehat\varphi=4$, $T=5$ the memory kernels decay at least exponentially in the lag, the stiffness starts at zero with slope $8/63$, and for **all** $t>s\ge0$,
$$
 \frac{45}{16}\le\frac{\Delta(t,s)}{t-s}\le\frac{289}{20}.
$$
The explicit error estimate for the full series can be very large. It is intended for convergence, not for efficient numerical evaluation at long times.

The input equations are [Agoritsas, Maimbourg and Zamponi, Eqs. (115)–(119)](https://arxiv.org/pdf/1808.00236), with no external bath memory. For the source in the response compare [Manacorda and Zamponi, Eqs. (5)–(8)](https://arxiv.org/pdf/2201.01161) at zero bath temperature. [Manacorda, Schehr and Zamponi's equilibrium numerical problem](https://arxiv.org/abs/2002.09216) uses time translation invariance. The [review of #6967](https://github.com/OpenRSI-Foundation/physics-commons/issues/6967#issuecomment-8057195734) is particularly relevant to the stiffness, source and displacement shift. I use no output data from those simulations.

## The iteration

Write $K=M_R$ on $0\le s\le t$ and $N=M_C$ on the full square. Values on the time diagonal of a causal kernel mean right limits of the response. Input continuous $K\ge0$ and continuous positive semidefinite $N$. Define
$$
 k(t)=\int_0^t K(t,u)\,du,\qquad
 (L_K b)(t)=\int_0^t K(t,u)[b(u)-b(t)]\,du.
$$
Let $G(t,s)$ propagate $\dot b=L_K b$ from a unit jump at $s$, with zero history before $s$. In particular $\partial_t G=-k(t)G+\int_s^t K(t,u)G(u,s)du$. Let $V(t,s)$ be the same propagator with additional damping $-a(h_t)b(t)$ along the realized gap trajectory. The scalar variation of constants expansion gives $0\le V\le G\le1$ and $G(t,0)=1$. For the upper barrier compare to the constant one with history one. Positivity follows by iterating the nonnegative retarded term with the diagonal loss integrated exactly.

Define the covariance and the shifted free path by
$$
 Q(t,s)=2T\int_0^{t\wedge s}G(t,u)G(s,u)\,du+
 \int_0^t\!\int_0^s G(t,u)N(u,v)G(s,v)\,dv\,du,\quad
 Z_t=Y_t+Q(t,t)/2,\quad Y\sim{\cal N}(0,Q). \tag{1}
$$
One realization is the linear equation with white driving of variance rate $2T$ and an independent centered Gaussian force of covariance $N$. The latter is square integrable in time on compact intervals in mean square and almost surely. This gives continuous $Y$. Equivalently construct the integrated force from its covariance and solve the linear integral equation. In particular $\mathbb E e^{-Z_t}=1$.

At fixed initial gap $x$ compute
$$
 h_t=x+Z_t+\int_0^t G(t,u) F(h_u)\,du. \tag{2}
$$
This scalar equation is globally Lipschitz in its state and has the usual convergent successive approximations. Set $\langle U\rangle=\int_{\mathbb R} e^x\mathbb E[U]\,dx$, with the **same** trajectory inside each product. The new kernels are
$$
 K^+(t,s)=\lambda\langle a(h_t)V(t,s)a(h_s)\rangle,\qquad
 N^+(t,s)=\lambda\langle F(h_t)F(h_s)\rangle. \tag{3}
$$
In particular $N^+$ is positive semidefinite. If $B\ge1$ bounds $|F^{(j)}|$ for $0\le j\le3$, both kernels lie in $[0,\lambda B^2]$. Indeed $h_t\ge x+Z_t$, so $\langle {\bf1}_{h_t<0}\rangle\le1$. Continuity follows by dominated convergence. On a compact interval the integrable envelope after the $x$ integral uses $\mathbb E\exp(\|Z\|_\infty)<\infty$, also seen by the pathwise linear equation and Gaussian tails of the Brownian supremum and of the $L^2$ norm of the colored force. For the latter one can use Jensen on the time average of $\exp(c\,\eta_t^2)$ at sufficiently small $c>0$.

Start at $(K_0,N_0)=(0,0)$, repeat (1)–(3), and use the following series with $U_j=(K_j,N_j)$:
$$
 (M_R,M_C)=\sum_{j=0}^\infty(U_{j+1}-U_j),\qquad
 \kappa(t)=\int_0^t M_R(t,u)\,du. \tag{4}
$$
For these summed kernels use (1) and the free propagator to obtain
$$
 R(t,s)=G(t,s)/2,\qquad C(t,s)=Q(t,s)/2,\qquad
 \Delta(t,s)=[Q(t,t)+Q(s,s)-2Q(t,s)]/2. \tag{5}
$$
The same telescoping prescription works directly for (5), starting with the free values. In particular the gap shift is $\Delta(t,0)$, unrelated to an imposed drift.

## Closure of the stiffness

For a displacement of the force argument by $-P_s$, the source in the trajectory response at $s$ is $a(h_s)$. Its propagated value is $V(t,s)a(h_s)$. Multiplication by $a(h_t)$ gives exactly the retarded kernel in (3). The instantaneous part is handled in the stiffness. Differentiating (2) in $x$ gives
$$
 J_t=\partial_x h_t=1-\int_0^t V(t,s)a(h_s)\,ds.
$$
Indeed $J-1$ starts at zero and evolves with the additional damping and source $-a(h_t)$. Integration by parts in the initial gap gives $\langle a(h_t)J_t\rangle=\langle F(h_t)\rangle$. The boundary at $-\infty$ vanishes by bounded force and at $+\infty$ by the contact cutoff for each fixed path. Consequently, even before convergence,
$$
 \lambda\langle v''(h_t)+v'(h_t)\rangle
 =\lambda\langle a(h_t)-F(h_t)\rangle
 =\int_0^t K^+(t,s)\,ds. \tag{6}
$$
This justifies eliminating the third unknown. At the limit $y=h-x-Q(t,t)/2$ obeys the required longitudinal stochastic equation. The factor $1/2$ in (5) follows either from the response source $\delta/2$ or by differentiating the free covariance in (1) off the diagonal and using the white-noise variance on the diagonal.

For the explicit force, putting $u=e^x$ gives $F=(1-u)^4$ and $a=4u(1-u)^3$ on $0<u<1$. Thus $N(0,0)=\lambda/9$ and $\kappa'(0+)=K(0,0)=4\lambda/63$. In particular the protocol is genuinely nonstationary.

## Convergence with explicit constants

Fix an arbitrary horizon $H>0$. Compare two inputs satisfying the above bounds. Write $e(t)$ for the larger of the two kernel difference sup norms on the part up to $t$, and $b_t=\int_0^t e(u)\,du$. Interpolate the inputs linearly. Dots in this section denote parameter derivatives. Variation of constants gives $|\dot G|\le 2H b_t$ up to $t$, since the change of generator acting on any path bounded by one at times up to $r$ has magnitude at most $2r e(r)$. Differentiating (1) gives
$$
 \|\dot Q\|_{[0,t]^2}\le L_Q b_t,\qquad
 L_Q=8TH^2+4\lambda B^2H^3+2H. \tag{7}
$$
Here the direct change of $N$ is integrated over two triangles. Two estimates on the products in (3) will suffice.

**Fixed path, varying generator.** At fixed $Z$ put $w=h-x-Z$. Then $\dot w$ solves the damped linear equation with forcing $(\partial L_K)w$. Since $|w|\le HB$, we have $|\dot w|\le D b_t$ for $D=2H^2 B$. Likewise $|\dot V|\le (2H+HBD)b_t$. The derivative of either product is bounded by
$$
 L_0 b_t\,{\bf1}_{x+Z_t\le0},\qquad L_0=2B^2D+B^2(2H+HBD)
$$
for a product evaluated at $t\ge s$. The indicator works because the factor at $t$ and its derivatives vanish outside contact.

**Fixed generator, varying Gaussian law.** The path derivatives below have kernels which are finite signed measures in the perturbation times. Use total variation on the full time product for second derivatives. This particular norm allows integration against an arbitrary covariance difference bounded in the supremum norm. For the first variation of (2), the operator is $I-Va$, where $Va$ denotes integration of $V(t,r)a(h_r)$ against the perturbation. The second is $-V[a'(h)(Dh)^2]$, with the square denoting the product on the two input slots. These identities follow by differentiating the integral equation twice and solving its linearization. Thus first and second derivatives of $h$ have bounds $P=1+HB$ and $HBP^2$. Each force or curvature factor has derivative bounds $c_1=BP$ and $c_2=BP^3$. For $V$ use $DV=-V(Da)V$ with causal operator products. Differentiating again gives bounds $v_1=Hc_1$ and $v_2=2H^2c_1^2+Hc_2$. Products of signed measures and integration preserve these estimates by the triangle inequality. Consequently the two derivative norms of either product in (3) are at most
$$
 L_1=2Bc_1+B^2v_1,\qquad L_2=2Bc_2+2c_1^2+4Bc_1v_1+B^2v_2,
$$
each times $\mathbf1_{x+Z_t\le0}$.

For a finite Gaussian vector, varying the mean differentiates a test by its first derivative and varying the covariance uses half its second derivative. This follows by differentiating the Gaussian density and integrating by parts twice. Singular covariances follow by adding an independent variance tending to zero. Apply this identity on a time mesh including both endpoints $s,t$ of the queried product, with linear interpolation of sampled paths. Interpolation has nonnegative weights summing to one, hence the sums of absolute first and second partials are bounded by the same measure norms. Interpolate the two Gaussian means and covariances linearly, keeping the generator fixed. At every interpolation parameter the mean at $t$ equals half the variance, so integration in $x$ and expectation remove the indicator at cost one. The resulting difference is bounded by $(L_1+L_2)\|\delta Q\|_\infty/2$. At fixed mesh the auxiliary independent variance can be removed with cost factor tending to one. To remove the mesh, interpolate the continuous sample paths of the two endpoint laws. At each endpoint law the indicator bound at the observed $t$ does not depend on the mesh. This proves the estimate without differentiating any matrix square root.

First vary the generator at the old Gaussian law, then the law at the new generator. Equations (3) and (7) give $e^+(t)\le L b_t$ with
$$
 L=\lambda[L_0+(L_1+L_2)L_Q/2].
$$
Since the first difference is bounded by $\lambda B^2$, iteration gives
$$
 \|U_{j+1}-U_j\|_{[0,H]}\le\lambda B^2\frac{(LH)^j}{j!},\qquad
 \|U-U_m\|\le\lambda B^2\sum_{j\ge m}\frac{(LH)^j}{j!}. \tag{8}
$$
For $m+1>LH$ one may bound the latter series by the first omitted term divided by $1-LH/(m+1)$. This proves convergence, the fixed point property and uniqueness in the nonnegative response class by the same Volterra estimate. Indeed any continuous solution in this class with covariance $N$ automatically satisfies the input bounds by (6) and positivity. Covariance positivity is closed under these limits. For errors in $\kappa,R,\Delta$ multiply the kernel error by $H,H^2,2HL_Q$ respectively. Restrictions to shorter time intervals give the same functions by causality.

Each finite depth can also be defined with ordinary finite-dimensional integrals and limits. Truncate $x$ below $-A$ at cost at most $B^2 e^{-A}$ per product. Above $A$ the cost is at most $B^2\mathbb E[e^{-Z_t}{\bf1}_{Z_t<-A}]$, a shifted Gaussian tail tending uniformly to zero since $Q(t,t)\le 2TH+\lambda B^2H^2$. Linear interpolation on refining time meshes converges by the path argument above. On a fixed compact gap interval Gaussian integrals can be truncated in standard normal coordinates and computed by Riemann sums. The remaining Volterra equations on compact domains converge by ordinary successive substitution with bounded coefficients and Lipschitz nonlinearity. These are iterated limits at fixed depth. Estimate (8) concerns the exact analytical terms and is not an error estimate for a Monte Carlo simulation.

### Why a signed response cannot yield a second solution

Consider any continuous solution of the original closure on $[0,H]$ with a Gaussian driving covariance. Initially retain its own bounded $\kappa$ in the diagonal loss, even if the retarded $K$ has no prescribed sign. The linear propagators are bounded by a constant $C_H$ from the ordinary integral inequality with bounded coefficients. Hence $h_t\ge x+Z_t-HB C_H$, and the contact mass is at most $\exp(HB C_H)$. This suffices also for the integration by parts in (6), whose argument for $J$ uses the propagator with the original diagonal loss and remains valid for signed $K$.

At fixed gap path, in the equation for $V$ keep both $\kappa$ and the realized $a(h)$ fixed and replace only the retarded term by its positive part. The resulting propagator $W$ is nonnegative, by variation of constants, and uniformly bounded. The difference estimate, with $m(t)=\sup_{s\le t}K^-(t,s)$, is
$$
 \sup_{s\le t}|V(t,s)-W(t,s)|\le C'_H\int_0^t m(r)\,dr .
$$
Indeed the change of retarded forcing at time $r$ has magnitude at most $H\sup|W|\,m(r)$. In (3), the contribution using $W$ is nonnegative. The difference obeys the same integrated estimate times $\lambda B^2\exp(HB C_H)$. Thus $m=0$ by Gronwall. Now (6) identifies the loss and all bounds used for uniqueness apply. This proves uniqueness among continuous physical solutions.

## Uniform lag bounds at positive density

Write $A=\|a\|_\infty$, $B_0=\|F\|_\infty$. Since contact is required at both times,
$$
 0\le K(t,s)\le\lambda A^2 E(t,s),\qquad
 0\le N(t,s)\le\lambda B_0^2 E(t,s),\qquad
 E(t,s)=\mathbb E e^{-\max(Z_t,Z_s)}
 =\operatorname{erfc}(\sqrt{\Delta(t,s)}/2). \tag{9}
$$
To verify this, tilt by $e^{-Z_t}$ on $Z_t\ge Z_s$. Under the tilt $Z_t-Z_s$ has mean $-\Delta$ and variance $2\Delta$. The other half is identical for positive variance, and at zero variance the expectation is one.

On $[0,H]$ define $\mu(t,r)=\int_0^r K(t,u)du$ for $r\le t$, zero elsewhere. Write $q_H$ for the larger maximal row or column integral. As an $L^2$ operator its norm is at most $q_H$ by Cauchy–Schwarz. For a deterministic force $f$, the free path velocity is $(I+\mu)^{-1}f$ because $L_K Y(t)=-\int_0^t\mu(t,r)\dot Y_r\,dr$. The inverse exists on each compact interval by the Volterra series. Hence the Gaussian increment variance in (1) is the variance of the force paired with $\psi=(I+\mu^*)^{-1}{\bf1}_{[s,t]}$. This follows first by deterministic duality and then by the Gaussian isometry for white noise. Using only the thermal contribution gives
$$
 \Delta(t,s)\ge T\|\psi\|_2^2\ge T(t-s)/(1+q_H)^2.
$$
Put $c=T/[4(1+q_H)^2]$. By (9), $\mu(t,r)\le\lambda A^2\int_{t-r}^\infty\operatorname{erfc}(\sqrt{cz})\,dz$. Both row and column integrals then give
$$
 q_H\le\lambda A^2\int_0^\infty z\,\operatorname{erfc}(\sqrt{cz})\,dz
 =6\lambda A^2(1+q_H)^4/T^2.
$$
The integral equals $3/(8c^2)$ by exchanging integrals in the Gaussian tail. The scalar inequality alone has a large branch. However $q_H$ starts at zero and is continuous in $H$. It cannot first reach $1/3$ if
$$
 \lambda A^2/T^2<9/512. \tag{10}
$$
This proves a uniform bound on the operator inverse and gives $c\ge9T/64$. On the full square the covariance operator $N$ has norm at most $\lambda B_0^2/c$, using $\int_0^\infty\operatorname{erfc}(\sqrt{cz})dz=1/(2c)$ on either side of the diagonal. Consequently
$$
 \frac{9T}{16}\le\frac{\Delta(t,s)}{t-s}
 \le \frac94\left(T+\frac{32\lambda B_0^2}{9T}\right).
$$
Use $B_0=1$, $A=27/64$, $\lambda=2$ and $T=5$ for the displayed example. Equation (9) now also bounds the two memories by their respective prefactors times $\operatorname{erfc}(\sqrt{9T(t-s)/64})$. From (6) the stiffness is bounded uniformly by $32\lambda A^2/(9T)$.

**Scope.** This solves the specified nonstationary protocol within the stated infinite-dimensional equations, with uniform lag estimates under (10). It does not prove convergence to a stationary kernel, a limiting diffusion coefficient, low-temperature aging, a hard-sphere limit or an interchange of long time and dimension. The density and temperature restriction in (10) is used only for the uniform lag estimates.

## Research record

[PC-3913](https://openrsi.foundation/openrsi-physics/commons/p/PC-003913/) · Proposed full solution · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. Checks exact initial moments and the high-temperature constants, the tilted Gaussian tail, the velocity and response formulas and the stiffness identity for three discrete paths with nonstationary input. The program tests identities. The convergence result is analytical.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
