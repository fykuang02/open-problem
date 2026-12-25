# Fixed times and typical times

Take $J=1$, fix $0<\kappa<\infty$ and use the definitions of $w,W,\mathcal J,Q_R$ in [the lower bound](lower.md). Write $M_2(t)=\sum_x x^2\omega(S_x^z(t)S_0^z)$ for the actual spatial second moment, without division by the susceptibility. We have $M_2(t)=w(t)^2$. No absolute values or positive parts are inserted into the spatial sum.

## 1. An all-time lower bound

For all sufficiently large $t$,
$$
                             w(t)\ge c_\kappa \sqrt t .             \tag{P1}
$$
Take the unaveraged charge $Q_R$ with $R=C_0 t$ for a large fixed $C_0$. For $0\le u\le t$ the proof of (Y11) gives
$$
     \operatorname{Re}(\mathcal J,\alpha_{-u}Q_R)
               \ge\tfrac18-C u(R^{-3/2}+e^{-cR})\ge\tfrac1{16}.
$$
Indeed the separated factors in (Y7) stay outside the current's common range of influence, by (Y2) with negative time as well. Equivalently integrate $(\mathcal J,\alpha_{-s}iLQ_R)$ on this interval. Thus $t/16\le w(t)\|Q_R\|$ and $\|Q_R\|\le C\sqrt R$, proving (P1). In particular the signed second moment grows at least linearly at every sufficiently late time.

A useful conditional strengthening retains the first term in (Y13) exactly. Equations (Y11)–(Y13) give
$$
            1\le C\left(\frac{w(t)\sqrt R}{t}
                       +\frac{W(t)W(R)}{R^{3/2}}\right).
$$
If $W(t)\le C' t^\beta$ for all large $t$ with $0<\beta\le1$, take $R=C''t^{\beta/(3/2-\beta)}$ and choose the constant large enough to make the last term at most $1/2$. We obtain
$$
                    w(t)\ge c t^{1-\beta/(3-2\beta)} .            \tag{P2}
$$
Thus an upper exponent strictly below $3/4$ would imply faster than diffusive growth in the second moment at every sufficiently large time.

## 2. How often can the moment be small?

For every interval $I$ of length $H>0$ and every $\delta>0$,
$$
       |\{s\in I:w(s)\le\delta W(H)\}|\le C\delta H .              \tag{P3}
$$
Here and below bars on time sets denote Lebesgue measure. At negative times extend $w$ evenly. The constant in this estimate is absolute. Write $\mu$ for the spectral measure of $\mathcal J$ in the zero fiber. Then
$$
  w(s)^2=\int K_\lambda(s)\,d\mu(\lambda),\qquad
  K_\lambda(s)=4\sin^2(\lambda s/2)/\lambda^2,\qquad K_0(s)=s^2 .
$$
For any measurable $E\subset I$ of measure $pH$,
$$
  \int_E K_\lambda(s)\,ds\ge c p^3 H\min(H^2,\lambda^{-2}) .
$$
For $\lambda\ne0$, $\sqrt{K_\lambda}$ is at least $2/\pi$ times distance to the nearest point of $(2\pi/|\lambda|)\mathbb Z$. Intervals of radius $c_0p\min(H,1/|\lambda|)$ about these points cover at most $pH/2$ in $I$ for a sufficiently small absolute $c_0$, by counting at most $2+H|\lambda|/(2\pi)$ relevant centers. The zero-frequency case uses only the point zero. This proves the inequality. Since $W(H)^2\le4\int \min(H^2,\lambda^{-2})\,d\mu$, integration in frequency gives $\int_E w^2\ge c' p^3 H W(H)^2$. Taking $E$ to be the set in (P3) gives the claim.

Combining (P3) with $W(H)\gtrsim H^{3/5}$ gives the following consequences at fixed $\kappa$.

* On $[T,2T]$ the fraction of times with $w(t)\le T^{3/5-\epsilon}$ is $O_\kappa(T^{-\epsilon})$ for each $\epsilon>0$. For any fixed $B>0$ the fraction with $M_2(t)\le Bt$ is $O_\kappa(\sqrt B\,T^{-1/10})$.
* Outside a set of asymptotic density zero, $w(t)\ge t^{3/5}/\log t$ for large $t$. Apply (P3) on successive dyadic intervals and sum their exceptional lengths. In particular $M_2(t)/t$ diverges along a set of density one.
* A whole interval within $[T,2T]$ on which $M_2(t)\le Bt$ can have length at most $C_{\kappa,B} T^{5/6}$. This follows by applying (P3) to that interval itself.

The conclusion about density one does not exclude sparse exceptional times. A statement about $M_2$ also does not identify the width of the central part of a profile if its tails have a different scale.

## 3. Spectral mass at arbitrarily small frequencies

Here $\mu=\mu_\kappa$, $D=\max(1,\kappa^{-2})$, and $\gamma$ is the exponent of [the uniform theorem](uniform.md). Write $F(\Omega)=\mu([-\Omega,\Omega])$ for $\Omega>0$. Then for $0<\Omega D\le1$,
$$
 c(\Omega D)^{2(1-\gamma)^2/(1+\gamma)}
        \le F(\Omega)\le C(\Omega D)^{2\gamma}.                   \tag{P4}
$$
At each fixed $\kappa$ one can strengthen the low-frequency lower bound to
$$
 F(\Omega)\ge c_\kappa\Omega^{4(1-\gamma)/3},\qquad
 \liminf_{\Omega\downarrow0}\frac{\log F(\Omega)}{\log\Omega}
       \le \sqrt3-1 .                                            \tag{P5}
$$
In particular the mass divided by the interval length is unbounded as the interval shrinks. This refers to the measure with zero atom at zero and does not give a density at any frequency.

For the proof use the upper bound (R8) and sum geometrically on dyadic shells to obtain
$$
 \int_{|\omega|>\Omega}\omega^{-2}d\mu
               \le C D^2(\Omega D)^{-2+2\gamma}.
$$
Whenever $W(t)\ge c D(t/D)^\alpha$ for $t\ge D$, one has
$$
 c^2D^2(t/D)^{2\alpha}
       \le W(t)^2\le t^2 F(\Omega)+4\int_{|\omega|>\Omega}\omega^{-2}d\mu .
$$
Take $t/D=C_0(\Omega D)^{-(1-\gamma)/\alpha}$ for a sufficiently large $C_0$. This gives exponent $2(1-\gamma)(1-\alpha)/\alpha$ for a lower bound on $F$. Use $\alpha=(1+\gamma)/2$ from [the dressed trial](profiles.md) for (P4), and $\alpha=3/5$ from (Y1) for the fixed-parameter estimate. For the latter, change the constant on bounded time intervals by positivity and monotonicity of $W$. Finally, if $F(\Omega)=O_\kappa(\Omega^b)$ for some $\sqrt3-1<b<2$ at zero, then the same shell sum at $\Omega=1/t$ implies $W(t)=O_\kappa(t^{1-b/2})$, contradicting the limsup in [the lower proof](lower.md). This proves (P5).
