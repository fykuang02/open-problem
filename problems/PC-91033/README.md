# PC-91033 · A resolved boundary profile and a quadratic front correction

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091033/). I narrow both sides of the interval in [Zhang and Cui, #9206](https://github.com/OpenRSI-Foundation/physics-commons/issues/9206). I rely on their [proof, especially Sections 1–8](https://github.com/DelicateNorman/leader-gap/blob/a8a5e3df9ddf355c54a3d5514a1a0a8c66b70345/proof.md). The question of convergence remains open here. For historical background see [Krapivsky and Redner](https://arxiv.org/abs/cond-mat/9603176).

Let $D_N=\beta_N-\rho(m_N)$ as in the question, $\sigma=\pi/\sqrt6$, $a=1/(2\sigma)$, and set
$$
 B=\sigma^3-\zeta(3),\qquad
 Q=\frac{\pi^4/15+2\sigma^4}{2a}+\frac{\sigma^2}{a^3}.
$$
My bounds are
$$
 \int_0^\infty e^{-z} L(z)\,dz
 \le\liminf D_N\le\limsup D_N
 \le \frac{\sigma}{4}-\frac{B^2}{4Q},
 \qquad
 L(z)=\frac{\log z+2\gamma_E+2K_0(2\sqrt z)/I_0(2\sqrt z)}4.
$$
Here $I_0,K_0$ are modified Bessel functions and $\gamma_E$ is Euler's constant. Numerical values of the two endpoints are about 0.262333 and 0.315851. The integral and the displayed expression are the bounds. The decimals are diagnostics.

## 1. Retaining the whole normal coordinate

For clarity the inputs from the proposal are as follows. In the mixed Lebesgue–Gaussian form, $x$ is prey position, $y$ the Gaussian pursuer coordinates, $M=\max y_i$, $N\overline\Phi(b)=1$, $t=b(M-b)$ and $z=e^{-t}$. For the globally normalized ground state $f$, decompose each $y$-fiber as $f=d_1\psi_M+r$ with $\psi_M$ the unit wall ground state and $r$ orthogonal to it. The conditional squared mass $q$ weights $t$ asymptotically by the usual Gumbel law. The weighted wall shift has nonnegative lower limit. The other contributions are nonnegative pursuer energy $A$ and the mean of the nonnegative excited energy $B_y$, both bounded. On fixed $|t|\le R$, $\mathbb E[\mathbf1_{|t|\le R}(q-d_1^2)]\to0$ by the wall gap.

On this window and $0\le s\le l$ put $v(s)=\sqrt b\, r(M+s/b,y)$, $u(s)=\sqrt b\,\psi_M(M+s/b)$. Equations (5), (10) and (11) there give $u\to s/\sqrt2$ uniformly, $v(0)=0$, $2B_y\ge(1-o(1))\int_0^l|v'|^2$ and
$$
 A\ge(1-o(1))\mathbb E\left[\mathbf1_{|t|\le R}\frac z2
          \int_0^l e^{-s}|d_1 u+v|^2\,ds\right].
$$
Replacing $u$ by $s/\sqrt2$ costs $o(1)$ in the averaged lower estimate by weighted Cauchy–Schwarz and $\mathbb E d_1^2\le1$. Instead of projecting onto one test function, minimize the full quadratic form. Substitution $v=d_1(w-s)/\sqrt2$ gives a lower bound of $d_1^2 L_l(z)$ for the limiting frozen expression, where
$$
 L_l(z)=\tfrac14\inf_{w(0)=0}\int_0^l[(w'-1)^2+ze^{-s}w^2]\,ds.
$$
For $d_1=0$ use nonnegativity. The infimum is over absolutely continuous functions with square integrable derivative. The functions $L_l$ are continuous at positive $z$ by concavity and finiteness. They increase to the half-line infimum by weak compactness on each bounded interval and diagonal extraction of minimizers, using $w=s$ as a uniform competitor. Thus first use the weighted Gumbel limit at fixed $l,R$, then monotone convergence as $l,R$ grow. The limiting $z$ has the unit exponential law.

The half-line minimizer satisfies $w''=ze^{-s}w$, $w(0)=0$, $w'(\infty)=1$. With $u_0=2\sqrt z$ and $u_s=u_0e^{-s/2}$ it is
$$
 w(s)=2[K_0(u_s)-K_0(u_0)I_0(u_s)/I_0(u_0)].
$$
Indeed the modified Bessel equation gives the differential equation and the small-argument expansion gives $w=s-4L(z)+O_z((1+s)e^{-s})$ and $w'=1+O_z((1+s)e^{-s})$. These expansions follow also by substituting the series in the script. Integration by parts against any finite-energy variation has no upper boundary term because the variation grows at most as $\sqrt s$ and $w'-1$ decays. Strict convexity proves minimality. The energy times four integrated to $s$ is $w(s)w'(s)-2w(s)+s$, giving $4L(z)$ at infinity.

This improves the scalar bound strictly for $z>0$. Indeed the one-test lower bound follows by projecting $w$ on $s$ in $L^2(e^{-s}ds)$ and bounding the projection of $w-s$ by the derivative norm times $\|(1+s)e^{-s}\|_2$. Minimizing that scalar quadratic gives $z/[2(1+5z/8)]$. Equality in the first projection would require linear $w$, impossible in the differential equation and end conditions.

## 2. Allowing the trial to respond to front skewness

Use Sections 4–5 of #9206 with $c=m_N+\sigma/b$, wall profile $p$ extended linearly below $c$, $X=b(M-m_N)$ and $s=b(x-M)$. On $x>M$ take
$$
 f_\theta=p(x)-p(M)e^{-as}
       -\frac{\theta}{\sqrt{2b}}(X^2-\sigma^2)s e^{-as}
$$
and zero elsewhere. The boundary trace vanishes. The added term has squared norm $O_\theta(b^{-2})$. Its derivatives belong to the form domain in the sense that the trial has finite form norm. Indeed $\|\nabla_y M\|=1$ almost everywhere and all polynomial moments of $X$ stay bounded. The potential energy here is taken after subtracting $\rho(c)$, as in Section 4 of the proposal.

In the limit write $X$ for centered Gumbel and set
$$
 F=(X-\sigma)e^{-as}+\theta(X^2-\sigma^2)s e^{-as}.
$$
The upper estimate is
$$
 \limsup D_N\le\tfrac14\int_0^\infty
 \mathbb E[F_s^2+(F_X-F_s)^2]\,ds .
$$
To verify the factors, the correction is $1/\sqrt{2b}$ times the scaled profile, and the two derivatives introduce $b\partial_s$ and $b(\partial_X-\partial_s)$. The proposal gives $\sqrt{2b}p(M)\to X-\sigma$ and $\sqrt{2/b}p'(M)\to1$ jointly in distribution with $X$, with moment control by its Sections 2–3. The polynomial times exponential term preserves uniform integrability. The correction's pure potential cost is $o(1)$ by the Section 4 bound $O(b^{2/3}+H+H^2/b^2)$ with $H=|X-\sigma|+s$, times $O(b^{-2})$ after integration. The cross with $p$ reduces by integration by parts to its trace and an integral over $M<x<c$ if $M<c$, of the same vanishing order with extra polynomial moments. The trace is unchanged, giving $\mathbb E(X-\sigma)/4$ which cancels the wall shift $\sigma/4$. The norm tends to one.

Using $\mathbb E X^3=2\zeta(3)$ and $\mathbb E X^4=3\sigma^4+\pi^4/15$ from $\mathbb E e^{tX}=e^{-\gamma_E t}\Gamma(1-t)$, the right side is $(\sigma+2B\theta+Q\theta^2)/4$. In the mixed term the integral of $s(1-as)e^{-2as}$ vanishes. Choose $\theta=-B/Q$. The improvement is strict since $\sigma^3>\zeta(3)$.

Run `python -I -B check.py` for [diagnostics](check_output.txt). The endpoint bounds are analytic. No limiting equality between the two variational relaxations is asserted.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
