# PC-90823 · A quadratic pressure envelope for the doped Hirsch sign

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090823/). **Partial result.** In family A2, for **every even** $L\ge4$ and $0<\mu\le0.6$ with the specified $U=2$, $\delta=\Delta\tau=0.1$ and $\beta=L$, I get
$$
 R_L(0,\mu)+P_c(\mu)
 \le \inf_{0\le b\le\mu}\{P_s(b)+F(\mu-b)\}
 \le F(\mu)\le 0.26\mu^2 .
$$
Here $P_c,P_s$ are the charge and spin pressure increments from zero, centered at half filling. In particular $r(0,\mu)\le0.26\mu^2$ without assuming a bound on susceptibility. This does not decide strict positivity or A1.

[Wang, #4467](https://github.com/OpenRSI-Foundation/physics-commons/issues/4467) gives the endpoint $b=\mu$. I insert an exponential tilt of the actual auxiliary spins **before** Cauchy–Schwarz and bound the resulting loss in interaction pressure. See also [fermion sign bounds](https://arxiv.org/abs/2112.06139) and [Dirac systems](https://arxiv.org/abs/2211.00663).

## 1. Field tilt

Throughout, use exactly $h(0,0)$ in the question, including its seam factors. This is a real symmetric bipartite hopping with zero trace. The parity diagonal $(-1)^{x+y}$ negates it under conjugation even on seam links since $L$ is even. Write $D(\mu)$ for the up determinant at a given field and $Y=\sum_{l,r}\sigma_{l,r}$. Factoring out the determinant of the down product and taking the inverse transpose gives
$$
 D_\downarrow(\mu)=e^{\beta\mu N-\alpha Y}D(-\mu).
$$
Indeed inverse transpose preserves the product order and the parity conjugation restores the hopping sign. With $W^s_\mu$ the spin-field weight (opposite chemical potentials) we have
$$
 W^s_\mu=e^{-\beta\mu N-\alpha Y}D(\mu)^2,\qquad
 e^{-\beta\mu N}|W(\mu)|=\sqrt{W^s_\mu W^s_{-\mu}}.
$$
Field inversion interchanges the two spin weights. Cauchy–Schwarz with reciprocal factors $e^{-\lambda Y/2},e^{+\lambda Y/2}$ on the respective square roots therefore gives for real $\lambda$
$$
 e^{-\beta\mu N}\sum_\sigma |W(\mu)|
 \le \sum_\sigma e^{-\lambda Y} W^s_\mu .
$$

Let $X_i=n_{i\uparrow}-n_{i\downarrow}$ on Fock space, $X=\sum_i X_i$, $A=\sum_i X_i^2$ and $Q=\sum_i(n_{i\uparrow}+n_{i\downarrow}-1)$. Use the two-spin kinetic step $K=\exp(-\delta\,d\Gamma(h(0,0)\oplus h(0,0)))$ and
$$
 Z(g,b,u)=\operatorname{Tr}\left[(K^{1/2}\exp(gA+\delta bX+\delta uQ)K^{1/2})^M\right].
$$
At $g_0=\log\cosh\alpha=\delta U/2$ subtract $\log Z(g_0,0,0)$ from the log of this expression and divide by $\beta N$ to define $P_s(b)$ when $u=0$, $P_c(u)$ when $b=0$. Both increments are nonnegative by symmetry and convexity. For spin use exchange, for charge apply the bipartite particle-hole transformation on both species. The linear charges commute with the rest. In particular $P_s(b)=\int_0^b m_L(z)\,dz$ with $m_L(z)=P_s'(z)$ the spin polarization per site.

For $v=\mu-b$, set $t=\tanh(\delta v)$, $a=\tanh\alpha$, $\lambda=\operatorname{arctanh}(t/a)$. The local tilted sum, for $x=0,\pm1$, is
$$
 \tfrac12\sum_{\sigma=\pm1} e^{(\alpha x-\lambda)\sigma}
 =\cosh\lambda\,\exp\!\left[(g_0+\tfrac12\log(1-t^2))x^2-\delta vx\right].
$$
The determinant-trace identity follows by tracing all exterior powers of the one-body product. Applying the field sum independently at every slice and cycling the kinetic half-steps, the tilted right side divided by $2^{MN}$ equals $(\cosh\lambda)^{MN} Z(g_1,b,0)$ with $g_1=g_0+\tfrac12\log(1-t^2)>0$. The centered signed sum divided by $2^{MN}$ is $Z(g_0,0,\mu)$. No Trotter limit or change of order of limits is used.

## 2. Recovering part of the tilt cost

For fixed $b$, $\log Z(g,b,0)$ is convex in $g$. Indeed $Z^{1/M}$ is the Schatten $M$ norm of the positive one-step matrix. By duality it is the supremum over positive dual-unit matrices $B$ of
$$
 \operatorname{Tr}\left[K^{1/2}BK^{1/2} e^{gA+\delta bX}\right].
$$
Each is a sum of exponentials with nonnegative coefficients in the occupation basis. Taking the supremum preserves log convexity.

At $g=0$ the derivative of $\log Z$ is $M$ times the free expectation of $A$ by trace cyclicity. The two species are independent and their local occupations are $p_i,1-p_i$ by bipartite symmetry at opposite chemical potentials. Thus each site contributes $p_i^2+(1-p_i)^2\ge1/2$. Integrating the derivative between $g_1$ and $g_0$ gives
$$
 \log\frac{Z(g_1,b,0)}{Z(g_0,b,0)}
 \le \frac{MN}{4}\log(1-t^2).
$$
Together these inequalities yield the asserted envelope with
$$
 F(v)=\frac1\delta\left[-\tfrac12\log(1-t^2/a^2)+\tfrac14\log(1-t^2)\right].
$$
Indeed $t^2\le\delta^2 v^2\le0.0036$ and $a^2=1-e^{-0.2}>0.181$. The elementary log bounds give
$$
 F(v)\le\delta v^2\left[\frac{1}{2(0.181-0.0036)}-\frac14\right]<0.26 v^2
$$
for $v>0$. For a further explicit form set $p=P_s(\mu)$. Convexity gives $P_s(\mu-v)\le p(1-v/\mu)$. Taking $v=\min(\mu,p/(0.52\mu))$ improves the old pressure difference by at least $pv/\mu-0.26v^2$, strictly positive whenever $p>0$. The gain can depend on $L$. The uniform quadratic bound follows directly at $b=0$.

See the [checks](check.py), [output](check_output.txt) and [work log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
