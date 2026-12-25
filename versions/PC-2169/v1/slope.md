# Exact loss of current memory in the intermediate window

Use unit exchange, the conventions of [the uniform bounds](uniform.md) and the thermodynamic limit at every fixed $\kappa,t$. Let $\kappa\downarrow0$ and take times with
$$
              \kappa t\longrightarrow\infty,\qquad
              \kappa^2 t\longrightarrow0 .
$$
Then
$$
 \boxed{\displaystyle
 V_\kappa-C_\kappa(t)\ \sim\ \frac{\pi}{24}\kappa^2 t,\qquad
 V_\kappa-\frac{M_2(t)}{t^2}\ \sim\ \frac{\pi}{72}\kappa^2 t .}
                                                                  \tag{S1}
$$
Here $V_\kappa=\|\mathcal J\|^2$ can equivalently be replaced by $\pi^2/48$ because their difference is $O(\kappa)$. The corresponding spectral tail is
$$
 \boxed{\displaystyle
   \mu_\kappa(\{|\omega|>\Omega\})\sim\frac{\kappa^2}{12\Omega}
       \quad\text{if}\quad \kappa^2\ll\Omega\ll\kappa .}          \tag{S2}
$$
The double inequalities in (S2) mean strict separation in ratio. There is no assumption of a density for $\mu_\kappa$. These asymptotics describe the initial loss at times large compared with the interaction length and small compared with the crossover time. They do not assume existence of a scaling function at the crossover.

## 1. From a microscopic rotation to a relative velocity

Put $\tau=\tanh\kappa$ and use the unscaled cutoff $\phi$ from (Y4) of [the lower proof](lower.md). Let
$$
 Z_R=\sum_{i<j}\phi((j-i)/R) C_{ij}^3,\qquad
 Q_R=\sum_{i<j}\tau\big(\coth(\kappa(j-i))-1\big) C_{ij}^3+\tau Z_R .
$$
Thus $Q_R$ differs slightly from the generator used to prove the propagation limit. By Section 6 of that proof of the lower bound and (Y6),
$$
   \|Q_R-\tau Z_R-\mathcal J\|\le C\sqrt\kappa,\qquad
   \|L Q_R\|\le C\tau/\sqrt R .
$$
Write $\Delta_t=e^{itL}-1$. For $R=At$ this gives
$$
 \left|\frac{\|\Delta_t\mathcal J\|}{\tau\sqrt t}
                 -\frac{\|\Delta_t Z_{At}\|}{\sqrt t}\right|
         \le C\left((\kappa t)^{-1/2}+A^{-1/2}\right).            \tag{S3}
$$
At fixed $A$ the second term on the left has a limit. In fact put $f_A(y)=\operatorname{sgn}(y)\phi(|y|/A)$, assigning zero at zero, and let $v,w$ be independent with the velocity distribution of [the single-spin propagation theorem](velocity.md). By [the two-slot limit](area.md) and symmetry of that distribution,
$$
 \lim \frac{\|\Delta_t Z_{At}\|^2}{t}
    =\frac{1}{16}\,\mathbb E\int_{\mathbb R}
            |f_A(y+v-w)-f_A(y)|^2\,dy .                           \tag{S4}
$$
The factor is $|i/2|^2 \|s^+\|^2\|s^-\|^2=1/16$. Independence in this expectation results from a tensor product in the limiting norm. It is not an assumption about quasiparticles.

As $A\to\infty$, the integral for a fixed displacement $d=v-w$ tends to $4|d|$. On the interval where the arguments have opposite sign, both cutoffs eventually equal one. The integral on the remaining two rays is $O(d^2/A)$ by the derivative bound and compact support of the cutoff. For dominated convergence one can bound the full integral by $C |d|$, using the bounded supremum and uniformly bounded total variation of $f_A$. By [the velocity law](law.md), $v,w$ are uniform on $[-\pi/2,\pi/2]$, so $\mathbb E|v-w|=\pi/3$. Taking the successive limits in (S3) gives
$$
             \frac{\|\Delta_t\mathcal J\|^2}{\kappa^2t}
                                 \longrightarrow\frac{\pi}{12}.
$$
Use $V_\kappa-C_\kappa(t)=\|\Delta_t\mathcal J\|^2/2$. The second assertion of (S1) follows by integrating the first against $2(1-u)$ for times $ut$, $0\le u\le1$, using the uniform linear bound in (R1) and $2\int_0^1(1-u)u\,du=1/3$.

## 2. Frequency interpretation

Set $t=1/\Omega$ in the stated regime. Define a symmetric measure $\lambda_\kappa$ by pushing $\mu_\kappa/(\kappa^2t)$ forward under $\omega\mapsto t\omega$. By (S1) and (R1),
$$
 \int(1-\cos(ux))\,d\lambda_\kappa(x)
     \longrightarrow\frac{\pi}{24}|u|,\qquad
 \int(1-\cos(ux))\,d\lambda_\kappa(x)\le C |u| .
$$
The limiting function is the same integral for $dx/(24x^2)$, by $\int_{\mathbb R}(1-\cos y)y^{-2}\,dy=\pi$ (or Plancherel for an interval). For a smooth even test function $g$ compactly supported away from zero, use
$$
       g(x)=-\int_{\mathbb R}\widehat g(u)(1-\cos(ux))
                                               \,\frac{du}{2\pi}
$$
since $g(0)=0$. The uniform bound justifies integration and dominated convergence. Odd tests integrate to zero. This proves vague convergence on $\mathbb R\setminus\{0\}$. By (R8), $\lambda_\kappa(\{|x|\ge M\})\le C/M$ uniformly. Approximation on bounded intervals, using that the limit has no atom at $\pm1$, and then this tail bound give $\lambda_\kappa(\{|x|>1\})\to1/12$. This proves (S2).
