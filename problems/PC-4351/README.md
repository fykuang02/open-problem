# A negative noise integral forced by fast retarded diffusion

**Partial result for [Physics Commons PC-4351](https://openrsi.foundation/openrsi-physics/commons/p/PC-004351/).** I give a test on a single time interval well after a possible microscopic transient. In one dimension, at 5% tolerance, set $b=\hbar/(k_BT)$ and $s=b/100$. Write $G$ for the dynamic Kubo transform, $S$ for dynamic symmetrized noise and $H$ for the diffusion amplitude as defined below. If
$$
 \boxed{\quad G(0)\le10^6 H s^{-1/2},\qquad
 \int_s^{2s}S(t)\,dt\ \ge -\frac{bH}{8\pi\sqrt s}\quad}
 \tag{1}
$$
then the retarded onset time is at least $10^{-6}b$. The constant is conservative. The sign outside the window is unrestricted. A scale-dependent version below gives a forced negative integral on **every** qualifying window. There is also a higher-dimensional version assuming an ordering of the Kubo transform in a short initial interval.

[Denis Titov #849](https://raw.githubusercontent.com/DTitovAI/physics-commons-research/02a3c2fe72cc35419b2ed2366fd50922ea8d47df/pc-4351-retarded-onset/proof.md), reviewed in [#2568](https://github.com/OpenRSI-Foundation/physics-commons/issues/2568), gives larger constants for global nonnegativity or weighted control of the negative part. Here cancellations of either sign are allowed even inside the test interval. The price in (1) is a static condition relative to the tail amplitude. The method uses the **inverse** Kubo transform on a window. The fluctuation–dissipation identities are standard, see [Pappalardi, Foini and Kurchan](https://arxiv.org/pdf/2110.03497), especially Eq. (78c) on the time kernel. Compare the regulated correlator in [Qi, Milekhin and Delacrétaz](https://arxiv.org/abs/2602.17638) and the fluctuation constraints in [Delacrétaz](https://arxiv.org/abs/2310.16948).

## 1. Setting and statement at a variable scale

Adopt the thermodynamic, many-body diffusion assumptions of the question. Use the same local Hermitian connected density, with any fixed smearing, for all correlators. Assume finite variance, equilibrium detailed balance for the response dynamics (neutral observable in a grand canonical ensemble), and remove the zero-frequency atom. With $\beta=b/\hbar$ and a positive frequency measure $\sigma$ on $(0,\infty)$ the symmetrized correlation and the Kubo transform are
$$
 S(t)=\int\cos(\omega t)\,d\sigma,\qquad
 G(t)=\int\cos(\omega t)\frac{\tanh(b\omega/2)}{b\omega/2}\,d\sigma.
$$
The ratio of difference to sum of ordered weights is $\tanh(b\omega/2)$, so the ordinary retarded function of the question satisfies $R=\beta G'$ at positive times. Use the tail assumption of #849 with $p=d/2\ge1/2$,
$$
 |G'(t)+pH t^{-p-1}|\le0.05pH t^{-p-1}\qquad(t\ge\tau),\qquad H>0.
 \tag{2}
$$
This implies $G'\in L^1(0,\infty)$ since its spectral multiplier is bounded. The limit of $G$ is zero by Cesàro averaging, so $0.95Ht^{-p}\le G(t)\le1.05Ht^{-p}$ on the tail.

Choose $s\le b/100$, $T=\tau/s$ and $g(x)=G(sx)/(Hs^{-p})$.

* In $d=1$, if $T\le10^{-4}$ and $g(0)T^3\le10^{-6}$, then $\int_s^{2s}S<-bHs^{-1/2}/(8\pi)$. This gives (1), by testing (2) from $\tau=10^{-4}s$.
* In any $d$, if $T\le10^{-2}$ and $G(t)\ge G(\tau)$ for $0\le t\le\tau$, then
$$
 \int_s^{2s} S(t)\,dt
 <-\frac{bHs^{-p}}{2\pi}\ 0.35\,(2p)\,2^{1/2-p}.
 \tag{3}
$$

These are conditional implications for a retarded fit. They require neither an onset for a second thermal correlator nor frequency positivity stronger than equilibrium detailed balance.

## 2. Inverting on the window

Set $q=\pi s/b$, $K_a(x)=\log[\sinh(q(a+x))/|\sinh(q(a-x))|]$, and $L=K_1-K_2$. Then
$$
 \frac{2\pi}{bHs^{-p}}\int_s^{2s}S(t)\,dt=\int_0^\infty g'(x)L(x)\,dx .
 \tag{4}
$$
To verify this including the constant at infinity, write
$$
 K_a(x)=2q\min(a,x)+
 \sum_{m\ge1}\frac{e^{-2mq|x-a|}-e^{-2mq(x+a)}}{m}.
$$
Integration against $-g'$ gives $2q\int_0^a g$ from the first term, using the zero limit. The sum converges in $L^1$ and $g'$ has finite sine measure. Its integral against $-\partial_x\cos(wx)$ is computed by the odd extension of the exponentials. Including the first term, the multiplier of $\sin(wa)/w$ is
$$
 2q+\sum_{m\ge1}\frac{4q w^2}{(2mq)^2+w^2}
 =2q\,\frac{\pi w}{2q}\coth\frac{\pi w}{2q}.
$$
The last equality follows by logarithmic differentiation of the product for $\sinh$. This cancels the Kubo multiplier for $w=s\omega$. Subtract the $a=1$ primitive from the $a=2$ primitive to obtain (4). The logarithmic singularities are integrable.

## 3. Lower bound on the negative tail contribution

For $0<x<1$ the kernel $L$ is positive, for $x>2$ negative. Between the two singularities it changes sign once from positive to negative at $x_*$ given by $\tanh^2(qx_*)=\tanh(q)\tanh(2q)$. This follows by writing each quotient with hyperbolic tangents. Put
$$
 I_p(T)=\int_T^\infty p x^{-p-1}(L(x)-0.05|L(x)|)\,dx.
$$
Then $-\int_T^\infty g'L\ge I_p(T)$ by (2). By the sign change and monotonicity of $x^{1/2-p}$,
$$
 I_p(T)\ge 2p\, x_*^{1/2-p} I_{1/2}(T).
$$
For $p=1/2$ replace $K_a$ by $k_a=\log[(a+x)/|a-x|]$. The exact integral of $k_a$ against $\tfrac12 x^{-3/2}$ on $(0,\infty)$ is $\pi a^{-1/2}$. Indeed set $x=au^2$ and integrate by parts on both sides of 1. The boundary logs cancel, leaving $\int_0^\infty[2/(1+u^2)+2/(1-u^2)]\,du=\pi$ in principal value. Thus the full zero-$q$ lower bound is $\pi[1-1/\sqrt2-0.05(1+1/\sqrt2)]$ by the triangle inequality. Omitting $(0,T)$ loses at most $2\sqrt T/(1-T^2)$ since $k_1\le2x/(1-x^2)$ there.

For the thermal correction use $f(v)=\log(\sinh(v)/v)$ extended evenly. Its derivative is bounded by 1 and $0\le f''\le1$ because $f$ is the log moment generating function of a uniform random variable on $[-1,1]$. Differencing $f(q(a+x))-f(q(a-x))$ from $a=1$ to $2$ therefore costs at most $\min(2q,2q^2x)$. Integrate the second bound up to 1 and the first thereafter. Including tolerance, the loss is at most $1.05(2q^2+2q)$. Altogether
$$
 I_{1/2}(T)>0.38\quad (T\le10^{-2}),\qquad
 I_{1/2}(T)>0.56\quad(T\le10^{-4}).
$$

## 4. The interval before onset

By integration by parts the early contribution to the right side of (4) is
$$
 \int_0^T [g(T)-g(x)]L'(x)\,dx .
$$
$L'(x)>0$ for $0\le x<1$ since both terms of $K'_a(x)=q[\coth(q(a+x))+\coth(q(a-x))]$ decrease with $a>x$. This proves (3).

For the one-dimensional result without initial ordering, $L'(0)=2q/\sinh(2q)\le1$ and $|L'(x)-L'(0)|\le10x^2$ on $[0,0.01]$. Indeed the second derivative of $q\coth(qy)$ has absolute value at most $2(q+1/y)/y^2$ for $y>0$ by $\sinh(qy)\ge qy$ and $\coth(qy)\le1+1/(qy)$. Taylor expansion about 1 and 2 cancels linear terms. In particular $L'\le1.01$ here.

Take $h=0.01$, $v(y)=(1-2|y|/h)_+$ and $w(x)=\langle v,v(\cdot+x)\rangle/\|v\|_2^2$. This is nonnegative, supported in $[-h,h]$, bounded by 1, and $1-w(x)\le6x^2/h^2$ by the translation estimate using $\|v'\|_2^2=4/h$, $\|v\|_2^2=h/3$. Positive definiteness of $g$ gives $\int_0^h wg\ge0$ by the squared Fourier transform of $v$. Consequently
$$
 -\int_0^T wg\le\int_T^h g\le2.10\sqrt h .
$$
Replace $L'$ by $L'(0)w$, bounding the error by $|g|\le g(0)$. The early contribution is bounded above by
$$
 1.01(2.10\sqrt h+1.05\sqrt T)
 +(6.06/h^2+10) g(0)T^3/3 <0.243 .
$$
The remaining margin exceeds $1/4$, proving the first assertion.

## 5. Scope and checks

At the two-point level this test tolerates strong fast oscillations. In units $b=1$ start from $S=(1+t^2)^{-1/4}$ and add $\sqrt M e^{-t^2}\cos(Mt)$ as $M\to\infty$. Both spectra are positive by Gaussian mixing or frequency shifts. The extra window integral is $O(M^{-1/2})$ by integration by parts and its contribution to $G(0)$ is $O(M^{-1/2})$ by the Kubo multiplier, splitting the shifted Gaussian at frequency $M/2$. The original $H=1$ persists because the Kubo kernel in [#849, §2](https://raw.githubusercontent.com/DTitovAI/physics-commons-research/02a3c2fe72cc35419b2ed2366fd50922ea8d47df/pc-4351-retarded-onset/proof.md) has unit mass and exponential tails. The weighted negative and positive parts in that work have ratio tending to one by periodic averaging against its integrable kernel. A common rescaling can bound the variance without changing the tests. This distinguishes the hypotheses at the level of spectra. It supplies no microscopic counterexample. In particular finite local dimension alone has not been shown to imply (1).

Run `python -I -B -X utf8 check.py` for [rational lower margins and separate Gaussian transform diagnostics](output.txt). The numerical quadrature does not enter the inequalities.
