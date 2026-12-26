# PC-9420 · A finite-coupling ray coefficient and a logarithmic phase from two particles

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-009420/) · [Code](check.py) · [Output](check_output.txt) · [Research log](log.md)

In the homogeneous thermal case I compute a **connected fugacity coefficient before taking the ray limit**. Besides the leading linear-in-time attenuation it contains a logarithmic phase whose coefficient is the same at every fixed positive interaction. This provides two tests of a proposed finite-density hydrodynamic formula. I do not establish the interchange of low fugacity and long time.

Use $\hbar=2m=1$, so the two-particle interaction is $2c\delta(x_1-x_2)$ with $c>0$. Time evolution uses $H$, with the chemical potential entering only the Gibbs weight. Let $z$ be the activity and write $G=zG_1+z^2G_2+\cdots$ for $\langle\Psi^\dagger(x,t)\Psi(0,0)\rangle$, with connected coefficients on the infinite line. Put $w=\beta-it$ and $g_w(x)=(4\pi w)^{-1/2}e^{-x^2/(4w)}$, with principal square roots. For every fixed real $v$ and $\beta>0$,

$$
G_1=g_w(x),\qquad
\boxed{\displaystyle
\frac{G_2(vt,t)}{G_1(vt,t)}=
t A(v,c)+\frac{2i}{\pi}e^{-\beta v^2/4}\log(t/\beta)+O_{\beta,c,v}(1)
}
\tag{1}
$$

as $t\to+\infty$, where

$$
A(v,c)=-2\int_{\mathbb R}\frac{dk}{2\pi}e^{-\beta k^2}
|v-2k|\frac{c}{c+i|v/2-k|}.
\tag{2}
$$

The ratio is exactly the coefficient of $z$ in $\log[G/(zG_1)]$. Equation (2) uses the first thermal rapidity density $z e^{-\beta k^2}/(2\pi)$ after removing $z$. Its real part is negative. For $c\to\infty$ it gives the dilute impenetrable rate coefficient $-2\int |v-2k|e^{-\beta k^2}dk/(2\pi)$. The linear coefficient tends to zero as $c\downarrow0$ but the logarithmic term is nonuniform there. At $c=0$ there is only the bounded free exchange ratio.

## 1. The connected kernel

Compute the activity coefficients by the one- and two-particle heat kernels. In the two-particle term insert the one-particle propagator between the fields. With $K^{(2)}_w$ the boson-projected two-body kernel in full coordinates this gives

$$
\int_{\mathbb R^2}dy\,dz'\,
2K^{(2)}_w((0,y),(x,z'))g_{it}(z'-y)
$$

before subtracting the disconnected one-particle partition trace times $G_1$. The factor two comes from removing and replacing one of two bosons. On the line perform this subtraction at kernel level. One may replace $it$ by $\epsilon+it$ in the intermediate propagator and subtract the corresponding free spectator trace before taking $\epsilon\downarrow0$. Only finite connected integrals remain for $t>0$.

Write $R=(x_1+x_2)/2$ and $r=x_1-x_2$. The kinetic operator is $-\partial_R^2/2-2\partial_r^2$, with even relative wavefunctions satisfying $\partial_r u(0+)=a u(0)$, $a=c/2$. Then $2K^{(2)}_w$ is $g_{w/2}(R-R')$ times

$$
g_{2w}(r-r')+g_{2w}(r+r')
-2a\int_0^\infty e^{-a\eta}g_{2w}(|r|+|r'|+\eta)\,d\eta .
$$

Indeed the last term enforces the boundary derivative by integration by parts in $\eta$. It has zero interior initial data and the first two terms give the even image kernel. The heat equation first verifies this for real positive $w$, followed by analytic continuation. The first free product cancels the spectator term. The second gives $g_{2\beta-it}(x)$ by Gaussian convolution.

Set $s=y-(z'-x)$. At fixed $s$ the center displacement is $s/2-x$ and the propagator argument is $x-s$. Integrating over $y$, the sum $|y|+|y-s|$ stays at $|s|$ for an interval of length $|s|$, then its two outer pieces give unit combined Jacobian. Consequently

$$
\begin{aligned}
G_2={}&g_{2\beta-it}(x)\\
&-2\int_{\mathbb R}ds\,g_{w/2}(s/2-x)g_{it}(x-s)
\mathbb E_\eta\left[|s|g_{2w}(|s|+\eta)
+\int_{|s|+\eta}^\infty g_{2w}(u)\,du\right],
\end{aligned}
\tag{3}
$$

with exponential $\eta$ of rate $a$. The two terms inside the expectation have different ray asymptotics.

## 2. The interval term

Use $g_{w/2}(s/2-x)g_{2w}(s)=g_w(x)g_w(x-s)$ and set $y=s/t$. After division by $G_1$, the weight of $dy$ before the factor $-2$ is

$$
H_t(y)=t\,g_w(t(v-y))g_{it}(t(v-y))
=\frac{\exp[-\beta(v-y)^2/(4(1+i\beta/t))]}{4\pi\sqrt{1+i\beta/t}} .
$$

Its limit $H(y)=e^{-\beta(v-y)^2/4}/(4\pi)$ has Gaussian tails. The error is bounded by $C(1+y^2)e^{-c_1 y^2}/t$ for large $t$ and some $c_1>0$. The shifted Gaussian ratio is

$$
D_t(y,\eta)=\exp[-(2t|y|\eta+\eta^2)/(8w)] .
$$

It has modulus at most one and differs from $e^{-i|y|\eta/4}$ by at most $C(|y|\eta+\eta^2)/t$ by integrating the exponential along a segment in the closed left half-plane. Therefore the interval term equals

$$
-2t\int H(y)|y|\,\frac{a}{a+i|y|/4}\,dy+O(1)=t A(v,c)+O(1)
$$

after $y=v-2k$. The free exchange ratio in (3) remains bounded.

## 3. The tail integral and the logarithm

For $r>0$, two integrations by parts give, uniformly for $\operatorname{Re}w>0$,

$$
\frac{\int_r^\infty g_{2w}(u)\,du}{g_{2w}(r)}
=\frac{4w}{r}+O\!\left(\frac{|w|^2}{r^3}\right).
$$

Indeed after factoring the Gaussian at $r$ the remaining integral in the second integration is bounded using $\int_r^\infty u^{-4}du$ and the nonincreasing Gaussian modulus. For $r\le\sqrt t$, split the integral at $\sqrt t$, bound the short part in modulus and use the same estimate on the long part. This gives $O(\sqrt t)$ for the ratio throughout the inner region and also for all larger $r$.

In (3) use $r=t|y|+\eta$ and include $D_t$ to change the Gaussian denominator back to $g_{2w}(s)$. Thus $|y|\le t^{-1/2}$ contributes $O(1)$ to the normalized tail. Outside that interval, replacing $r$ in the leading denominator by $t|y|$ and discarding the remainder costs at most a constant times

$$
\int_{|y|>t^{-1/2}} e^{-c_1y^2}
\left(\frac{\mathbb E\eta}{t y^2}+\frac1{t|y|^3}\right)dy=O(1).
$$

Using the previous weight and phase estimates and $w/t=-i+O(1/t)$, the tail contribution is therefore

$$
8i\int_{|y|>t^{-1/2}}
\frac{H(y)}{|y|}\frac{a}{a+i|y|/4}\,dy+O(1)
=8i H(0)\log t+O(1).
$$

Both sides of $y=0$ contribute. The fixed choice of time unit changes only the bounded remainder. This proves (1).

## 4. Relation to existing limits and checks

[Granet, Eq. (75)](https://arxiv.org/pdf/2010.11184) gives a leading low-density expression from a form-factor expansion. The collision dependence in (2) has that physical setting. Here I evaluate the full connected second thermal coefficient directly, including the tail term and an $O(1)$ ray remainder after subtraction of the secular terms. [Pâţu and Klümper](https://arxiv.org/abs/1211.4200) treat the static thermal correlation lengths. [Senese and Essler](https://arxiv.org/abs/2508.17908) compute finite-temperature and GGE spectra by sampling. [The hydrodynamics perspective](https://arxiv.org/abs/2311.03438) motivates expressing asymptotics through macroscopic data. The numerical study and equal-time result concern different limits from (1).

Run `python -B -I -X utf8 check.py` with SciPy. For $r=|s|$, $u=r/\sqrt{8w}$, the expectation in (3) divided by $g_{2w}(s)$ is

$$
\sqrt{2\pi w}\left[(ar-1)\operatorname{erfcx}(u+a\sqrt{2w})
+\operatorname{erfcx}(u)\right].
$$

This follows by integrating the tail by parts in $\eta$ and completing the square. The script checks the expression against direct integration before measuring the residual logarithmic slope up to $t=10^6$ on three rays.

The calculation takes the connected coefficient first. Terms of higher order may grow with time. Exponentiating (1) at fixed density would need control of those terms. The finite-density rate, equal-time resummation and inhomogeneous GHD asymptotics remain unresolved here.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
