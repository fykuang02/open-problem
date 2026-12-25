# A microscopic scaling function for the onset of the loss

This calculation joins the short-time quadratic law and [the linear loss](slope.md) with an explicit function at times of order $1/\kappa$. The order-one loss occurs later, on the scale $1/\kappa^2$ in [the uniform theorem](uniform.md). Let $v,w$ be independent uniform variables on $[-\pi/2,\pi/2]$ and set
$$
 \begin{aligned}
 F(x)&=\coth x-x\operatorname{csch}^2x,\qquad F(0)=0,\\
 H(u)&=\frac1{32}\mathbb E\int_{\mathbb R}
                      |F(x+u(v-w))-F(x)|^2\,dx .
 \end{aligned}                                                   \tag{O1}
$$
Then for **every** sequence $\kappa\downarrow0$, $t>0$, $\kappa^2t\to0$, in unit exchange normalization,
$$
             V_\kappa-C_\kappa(t)\ \sim\ \kappa H(\kappa t).
                                                                    \tag{O2}
$$
The positive function for $u>0$ satisfies
$$
 \begin{aligned}
        H(u)&\sim \frac{\pi^2}{24}
                \left(\frac13-\frac{\pi^2}{45}\right)u^2
                                       &&(u\downarrow0),\\
        H(u)&\sim\frac{\pi}{24}u       &&(u\to\infty).
 \end{aligned}                                                    \tag{O3}
$$
This is a relative asymptotic, including when the loss is smaller than $\kappa$. It concerns the difference from the actual equal-time value $V_\kappa$.

## 1. A smooth ordered spin pair

First suppose that $u=\kappa t$ tends to a finite nonzero number $u_0$. Write $T=1/\kappa$. Apply the pair limit [equation (A11)](area.md) with large parameter $T$ and macroscopic time $u$. Its hypotheses hold because $\kappa\sqrt T\to0$. Use $R=AT$ for fixed large $A$ and the $Q_R$ from (S3). The coefficient on $C_{i,i+a}^3$ of $Q_R-\mathcal J$ is
$$
          q_a=\tau[\coth(\kappa a)-1+\phi(\kappa a/A)]-a h_a .
$$
Define the odd function
$$
        F_A(x)=F(x)-\operatorname{sgn}(x)[1-\phi(|x|/A)] .
$$
The replacement of $q_a$ by $\kappa F_A(\kappa a)$ costs $o(\sqrt\kappa)$ in per-site norm. Indeed $|\tau-\kappa|\le C\kappa^3$, $|\sinh^2\kappa-\kappa^2|\le C\kappa^4$. For $a\le1/\kappa$ the coefficient error is at most $C\kappa^2/a$. For $a>1/\kappa$ it is bounded by
$$
       C\kappa^3\left[{\bf1}_{\kappa a\le 2A}
                       +(1+\kappa a)e^{-2\kappa a}\right].
$$
The result follows by summing squares. The fixed function $F_A$ decays exponentially up to a linear prefactor. The compact-support restriction in (A11) is removed by truncating it first on $|x|\le M$, since the scaled input error is controlled by the $L^2$ tail via Riemann sums and unitarity.

Thus with $\Delta_t=e^{itL}-1$,
$$
       \lim_{\kappa\to0}
         \frac{\|\Delta_t(Q_R-\mathcal J)\|^2}{\kappa}
          = \frac1{16}\mathbb E\int
               |F_A(x+u_0(v-w))-F_A(x)|^2\,dx .
$$
Here $\kappa/\sqrt\kappa=T^{-1/2}$ is the factor of (A1). By (Y6), $\|\Delta_t Q_R\|/\sqrt\kappa\le C|u|/\sqrt A$. The translation difference of $F_A-F$ by $d$ has $L^2$ norm at most $C|d|/\sqrt A$ by its derivative. Send $A\to\infty$ and use $V_\kappa-C_\kappa(t)=\|\Delta_t\mathcal J\|^2/2$. This proves (O2) in the stated finite nonzero regime. The same proof works for arbitrary fixed negative $u_0$ by evenness.

## 2. The two ends of the function

The function $F$ is smooth and strictly increasing from $-1$ to $1$. Its derivative is $2(x\coth x-1)\operatorname{csch}^2 x$, extended continuously at zero. Hence its translation differences are continuous in $L^2$, with norm at most $|d|\,\|F'\|_2$. Its difference from the sign function belongs to $L^2$. As $|d|\to\infty$ the squared norm of a translation difference is therefore asymptotic to $4|d|$, as for the sign function. It is bounded by $4|d|$ at all displacements by total variation and supremum. Since $\mathbb E|v-w|=\pi/3$ this proves the second line of (O3), and (S1) gives (O2) if $\kappa t\to\infty$ and $\kappa^2t\to0$.

At zero the translation difference divided by its displacement converges to $F'$ in $L^2$. Hence, with $I=1/3-\pi^2/45$ evaluated in [the instantaneous variance calculation](crossover.md),
$$
      \lim_{u\to0}\frac{H(u)}{u^2}
       =\frac1{32}\mathbb E(v-w)^2\|F'\|_2^2
       =\frac1{32}\cdot\frac{\pi^2}{6}\cdot 8I
       =\frac{\pi^2}{24}I .
$$

## 3. No missing short-time weight

It remains to justify the relative assertion when $u=\kappa t\to0$, even if $t$ itself tends to zero or grows. Let $\rho_\kappa$ be the pushforward under $x=\omega/\kappa$ of $\omega^2\,d\mu_\kappa(\omega)/\kappa^3$. By the instantaneous variance calculation, its total mass tends to $m=\pi^2 I/12$. For each fixed $a>0$, Section 1 gives
$$
  \int \operatorname{sinc}^2(ax/2)\,d\rho_\kappa(x)
          =\frac{2(V_\kappa-C_\kappa(a/\kappa))}{\kappa a^2}
          \ \longrightarrow\ \frac{2H(a)}{a^2}.
$$
The right side tends to $m$ as $a\downarrow0$. The measures are therefore tight in the limit. Indeed for $|x|\ge4/a$ the kernel is at most $1/4$, so the limit superior of the mass there is at most $(4/3)(m-2H(a)/a^2)$. Consequently for **varying** $u\to0$, the integral of $\operatorname{sinc}^2(ux/2)$ tends to $m$ by uniform convergence on compact intervals. This proves (O2) also in this regime. The three cases suffice by subsequences.

The same conclusion for the second moment is
$$
      V_\kappa-M_2(t)/t^2
                 \ \sim\ 2\kappa\int_0^1(1-b)H(b\kappa t)\,db .
$$
Indeed (O2) is uniform in relative error on $0<s\le t$ along the stated sequences, since a violating sequence of such $s$ would also satisfy $\kappa^2s\to0$. Integrate with the nonnegative triangular kernel.
