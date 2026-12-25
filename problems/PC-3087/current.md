# Current loss and the intermediate-frequency spectral weight

Use the [width notation](lower.md), including $\chi=1/8$ and the normalized uniform current correlation $K(t)=K_U(t)$. By the spectral theorem let $\mu_U$ be the positive spectral measure of $\mathcal J/\sqrt\chi$ for the zero-momentum commutator generator $[H,\cdot]$. It is symmetric by trace cyclicity, with
$$
            K_U(t)=\int\cos(t\omega)\,d\mu_U(\omega),\qquad
            \mu_U(\mathbb R)=2.
$$
The conclusions apply equally to spin and eta charge.

## 1. First loss of current memory

In the joint limit $t\to\infty$, $U^2t\to0$ with $U\ne0$,
$$
          \frac{2-K_U(at)}{U^2t}
                    \longrightarrow \frac4{\pi^2}|a|               \tag{C1}
$$
locally uniformly for real $a$. To prove this, put $f_{U,t}(a)$ equal to the left side. By (L3), $0\le f_{U,t}(a)\le C|a|$. Moreover
$$
  \left|\sqrt{f_{U,t}(a)}-\sqrt{f_{U,t}(b)}\right|
        \le\sqrt{f_{U,t}(a-b)}\le C\sqrt{|a-b|},
$$
since $2-K_U(y)=\|\alpha_y\mathcal J-\mathcal J\|^2/(2\chi)$. This gives compactness on every bounded interval. For $a>0$, (L8) and the [second-moment correction (P2)](profile.md) give
$$
   2\int_0^a(a-b)f_{U,t}(b)\,db
        =\frac{2a^2-M_2(at)/t^2}{U^2 t}
        \longrightarrow\frac4{3\pi^2}a^3 .
$$
The free second moment is exactly $2(at)^2$. Differentiating the limiting integral twice identifies every subsequential limit, proving (C1) by evenness. In particular the argument requires no derivative estimate on the remainder in the profile expansion. Integrating (C1) against $e^{-a}$ on the positive half-line, using the same linear majorant, also gives
$$
        \int_0^\infty e^{-y/t} K_U(y)\,dy
               =2t-\frac4{\pi^2}U^2t^2+o(U^2t^2).                \tag{C2}
$$

## 2. The spectral tail between the interaction and hopping scales

Let $\Omega\to0$ with $U^2/\Omega\to0$ and $U\ne0$. Define $\nu_{U,\Omega}$ by sending $\omega$ to $\lambda=\omega/\Omega$ in $\mu_U$ and multiplying the resulting measure by $\Omega/U^2$. Then
$$
 \begin{aligned}
       \frac{\lambda^2}{1+\lambda^2}\,d\nu_{U,\Omega}(\lambda)
           &\ \Longrightarrow\
                 \frac4{\pi^3}\frac{d\lambda}{1+\lambda^2},\\
       \mu_U\{|\omega|\ge\Omega\}
           &\sim \frac8{\pi^3}\frac{U^2}{\Omega}.                  \tag{C3}
 \end{aligned}
$$
The arrow denotes weak convergence of finite measures. Away from zero this gives the density $4/(\pi^3\lambda^2)$ for the limit of the unweighted measures on compact subintervals. There is no assertion that a spectral density exists at fixed $U$.

Indeed by (C1) at $t=1/\Omega$,
$$
      \int (1-\cos(a\lambda))\,d\nu_{U,\Omega}(\lambda)
          \longrightarrow\frac4{\pi^2}|a|,
                 \qquad
      \int (1-\cos(a\lambda))\,d\nu_{U,\Omega}(\lambda)
          \le C|a|.                                               \tag{C4}
$$
For a smooth compactly supported test function away from zero, replace it by its even part and apply Fourier inversion, subtracting its value at zero from the inversion formula. The bound in (C4) permits dominated convergence. Since
$$
         \int_{\mathbb R}\frac{1-\cos(a\lambda)}{\lambda^2}
                                      \,d\lambda=\pi|a|,
$$
this gives convergence off the origin to $4\,d\lambda/(\pi^3\lambda^2)$. For tightness at infinity, average the bound in (C4) over $0\le a\le2/R$ and use $1-\sin(2\lambda/R)/(2\lambda/R)\ge1/2$ on $|\lambda|\ge R$. At the origin use (C4) with $a=1/r$ and $1-\cos z\ge c z^2$ for $|z|\le1$. This yields
$$
    \nu_{U,\Omega}\{|\lambda|\ge R\}\le C/R,\qquad
    \int_{|\lambda|\le r}\lambda^2\,d\nu_{U,\Omega}(\lambda)
                                  \le C r .
$$
These two bounds prove weak convergence with the indicated weight. Integrating the unweighted measures on $|\lambda|\ge1$, where the limiting boundary has zero mass, proves the second assertion of (C3).

## 3. What follows on the scale $U^2$

Let $\rho_U$ be the pushforward of $\mu_U$ by $\omega\mapsto\omega/U^2$, for $0<|U|\le1$. These measures of mass two are tight. Every subsequential weak limit $\rho$ as $U\to0$ satisfies
$$
 \begin{aligned}
 c r^{4(1-\gamma)/3}\le \rho([-r,r])\le C r^{2\gamma}
                       &\qquad(0<r\le1),\\
        \rho\{|x|\ge R\}\sim \frac8{\pi^3 R}
                       &\qquad(R\to\infty),                       \tag{C5}
 \end{aligned}
$$
where one may take the positive exponent in the [upper bound (U1)](upper.md), decreased so that $\gamma<1/4$. Thus every such limit has no atom at zero and has positive mass in every neighborhood of zero. We do not establish uniqueness of the limiting measure.

For tightness use (L3) to bound $2-K_U(a/U^2)\le C|a|$ and average as after (C4). To check the first line of (C5), for $0<h\le1$ put
$$
             A_U(h)=\int\frac{h^2}{h^2+x^2}\,d\rho_U(x).
$$
By the spectral comparison in (L8) at $t=1/(hU^2)$, this quantity is comparable to $\mathcal W(t)^2/t^2$ with absolute constants. Equations (L1) and (U1) give $c h^{4/5}\le A_U(h)\le C h^{2\gamma}$, and these inequalities pass to the same integral $A(h)$ for $\rho$. The upper bound on $\rho([-r,r])$ follows from $\rho([-r,r])\le2 A(r)$. For $0<h\le r$, bound the contribution outside $[-r,r]$ to $A(h)$ by $2(h/r)^2 A(r)$. Taking $h=c_0 r^{5(1-\gamma)/3}$ with a sufficiently small absolute $c_0$ makes this contribution at most half of the lower bound $c h^{4/5}$. This proves the first line.

Finally write $K_*(a)=\int\cos(ax)\,d\rho(x)$. We have $2-K_*(a)\sim4|a|/\pi^2$ as $a\to0$. In fact along any positive sequence $a_j\to0$ choose terms $U_j$ sufficiently far along the converging subsequence that $U_j^2/a_j\to0$ and $|K_{U_j}(a_j/U_j^2)-K_*(a_j)|\le a_j^2$. Apply (C1) at $t_j=a_j/U_j^2$ with its argument one. The bound $2-K_*(a)\le C|a|$ holds for all $a$ by the preceding tightness argument. Now the measures obtained by sending $x$ to $x/R$ in $\rho$ and multiplying by $R$ satisfy precisely (C4) as $R\to\infty$. Repeating its inversion and tail argument proves the second line of (C5).
