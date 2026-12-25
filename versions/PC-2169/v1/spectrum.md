# Closed onset formula and the spectrum of the current derivative

We evaluate the function in [the onset theorem](onset.md). Set $J=1$. For $u\ne0$,
$$
 \boxed{\displaystyle
   H(u)=\frac1{24}\left[
      (1+u^{-2})\big(\pi u\coth(\pi u)-1\big)-\frac{\pi^2}{3}\right].}
                                                                  \tag{T1}
$$
Use $H(0)=0$. The microscopic torque $i[H_\kappa,\mathcal J]$ has spectral measure $\omega^2 d\mu_\kappa(\omega)$. The finite measures obtained by dividing this measure by $\kappa^3$ and rescaling $x=\omega/\kappa$ converge weakly on the full real line to the density
$$
  \boxed{\displaystyle
      r(x)=\frac{x^2}{24}
        \left[\frac{1}{4\sinh^2(|x|/2)}+\log(1-e^{-|x|})\right] ,
         \qquad r(0)=\frac1{24}.}                                \tag{T2}
$$
In particular, away from zero, the current spectral measure rescaled on this frequency axis and divided by $\kappa$ converges vaguely to $r(x)\,dx/x^2$. This does not assert a density of the prelimit measure. The order-one current mass has much lower typical frequency, of order $\kappa^2$, by [the threshold estimates](uniform.md).

## 1. Fourier calculation

In this file the Fourier transform uses $e^{-ikx}$ and inverse measure $dk/(2\pi)$. For $F(x)=(x\coth x)'$ from (O1),
$$
            \widehat{F'}(k)=\frac{\pi^2 k^2}{2\sinh^2(\pi k/2)} .
                                                                  \tag{T3}
$$
One proof uses the elementary partial fractions
$$
            x\coth x=1+2\sum_{n\ge1}\frac{x^2}{x^2+\pi^2 n^2}.
$$
For example this follows by taking the cosine series of $\cosh(xy)$ on $0\le y\le1$ and evaluating at $y=1$. The constant coefficient is $\sinh x/x$ and the others are $2(-1)^n x\sinh x/(x^2+\pi^2n^2)$. After two derivatives the partial-fraction series converges in $L^2(dx)$ since the $n$th term has norm $O(n^{-3/2})$ by dilation. For $a=\pi n$ the twice-differentiated term has transform $2\pi a k^2 e^{-a|k|}$ by the transform of $(x^2+a^2)^{-1}$. Sum the geometric derivative to obtain (T3), with value two at zero.

Write $d=v-w$ for the difference of the two independent velocities in (O1). Its density is $(\pi-|d|)/\pi^2$ on $[-\pi,\pi]$. By Plancherel for translation differences, equivalently integrating $F'$ over the displacement,
$$
       H(u)=\frac1{16}\mathbb E\int_{\mathbb R}
            \frac{1-\cos(kdu)}{k^2}|\widehat{F'}(k)|^2
                                               \frac{dk}{2\pi}.
$$
Changing variables to $x=kd$ for $d\ne0$ gives
$$
   H(u)=\int_{\mathbb R}\frac{1-\cos(ux)}{x^2} r(x)\,dx,\qquad
   r(x)=\frac1{16\pi^3}\int_0^\pi
              d(\pi-d)|\widehat{F'}(x/d)|^2\,\mathrm d d .
                                                                  \tag{T4}
$$
For $x>0$, substitute $y=\pi x/d$ to get
$$
 \begin{aligned}
       r(x)&=\frac{x^2}{64}\int_x^\infty
                    (y-x)\operatorname{csch}^4(y/2)\,dy\\
           &=\frac{x^2}{24}\sum_{n\ge1}(n-1/n)e^{-nx}.
 \end{aligned}                                                    \tag{T5}
$$
Indeed $\operatorname{csch}^4(y/2)=\frac83\sum_{n\ge1}(n^3-n)e^{-ny}$, so the interchange of integral and sum is positive. Summing (T5) proves (T2), including the continuous value at zero. The total mass is $(\zeta(2)-\zeta(4))/6$. Substituting in (T4) gives
$$
 H(u)=\frac1{12}\sum_{n\ge1}
                    (1-n^{-2})\frac{u^2}{n^2+u^2}.
$$
Apply the same partial fractions at $\pi u$, using $\sum n^{-2}=\pi^2/6$. This proves (T1).

## 2. Identification of the spectral limit

Use the measures $\rho_\kappa$ of Section 3 of the onset proof. They are symmetric and tight with uniformly bounded total mass for small $\kappa$. For each fixed $u$ the bounded continuous test function $(1-\cos(ux))/x^2$, defined as $u^2/2$ at zero, has integral tending to $H(u)$ by (O2). Thus any weak subsequential limit has the same transform as (T4). Two derivatives in $u$ give the cosine transform of the finite measure, using bounded second derivative of the test function. Uniqueness of Fourier transforms of finite measures gives (T2) and convergence of the whole family. To recover the current measure on tests compactly supported off zero, divide the test by $x^2$.
