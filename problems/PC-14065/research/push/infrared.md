# From the microscopic projected kernel to the transfer coefficient

[Four-point proof](area.md) · [Checks](check.py)

This excerpt retains sections 1 and 2, including the momentum and single-bond spectral identities used here.

Use the infinite XXX chain in the product trace with $J=1$, $S=\sigma/2$, $\chi=1/4$. All Fourier integrals on the Brillouin zone have measure $dk/(2\pi)$. The sharp initial magnetization is $\pm h/4$ to linear order in the bias. Here $h$ denotes the bias only. Write $\alpha=(19-\sqrt{73})/16$ and $\beta=0.21049929775\ldots$ as in [the power-window estimate](area.md).

## 1. An unconditional joint low-frequency constraint

Let $j=J_0^z$, $n=S_0^z$, $L_k=[H,\cdot]$ on translation fiber $k$, $Q=1-|n\rangle\langle n|/\chi$ and $G_k=QL_kQ$ on the complement. Use

$$
 D(k,s)=\chi^{-1}(j,s(s^2+G_k^2)^{-1}j)_k,\quad
 m_k(s)=(j,s^2(s^2+L_k^2)^{-1}j)_k,\qquad d_k=2\sin(k/2).
$$

The first is the projected memory at positive Laplace parameter $s$. The second involves the full generator. The density Schur complement and continuity give exactly
$$
 m_k(s)=\frac{\chi s D(k,s)}{1+d_k^2 D(k,s)/s},\qquad
 0\le m_k(s)\le \min\{\chi sD(k,s),\chi s^2/d_k^2\}.             \tag{11}
$$
Indeed the Laplace transform of normalized spin autocorrelation is $(s+d_k^2D(k,s))^{-1}$ and $iL_kn$ is the current times a phase difference of modulus $|d_k|$. Multiply the spin spectral measure by $\lambda^2$ to obtain (11) for $k\ne0$. At $k=0$ the current is orthogonal to the conserved density and the formula holds directly.

At **every sufficiently large** $T$, there exist $s\in[T^{-1},T^{-0.32}]$ and a wave number $k$ satisfying
$$
 |k|\le C s^\alpha\log(1/s)^\beta,\qquad
 D(k,s)\ge c s^{-(2\alpha-1)}\log(1/s)^{-2\beta}.                \tag{12}
$$

To see this, first derive the bound with $T^{-1/5}$ as upper endpoint by taking $s=1/t$ from (10) of the four-point argument. The Fejér kernels $\Phi_r(k)=r^{-1}|\sum_{j=0}^{r-1}e^{ikj}|^2$ are probability densities in our measure. The spectral bound $4\sin^2(x/2)/x^2\le 8/(1+x^2)$ yields
$$
 W(t)^2\le 8t^2\sup_r\int\Phi_r(k)m_k(1/t)\,\frac{dk}{2\pi}
 \le 8t^2\sup_k m_k(1/t).
$$
Choose a momentum giving at least half the supremum. Both conclusions follow from (11) and $|d_k|\ge 2|k|/\pi$. Equivalently the bound is on a positive spatial average of the full current spectral weight, before extracting a point. The exponent $2\alpha-1=0.3069995318\ldots$ approaches the predicted $1/3$. This does not control the ratio $k/s^{2/3}$ or the value at $k=0$. For that single momentum the [earlier result](../next/total/README.md) still implies $D(0,s)\ge c s^{-1/5}$ at every sufficiently small $s$ and $D(0,s)\ge c s^{-(2-\sqrt3)}$ on a sequence.

To obtain the stronger $0.32$ window, put
$$
 \mathcal A(t)^2=t^2\sup_r\int\Phi_r(k)m_k(1/t)\,\frac{dk}{2\pi}.
$$
This envelope is nondecreasing by its spectral multiplier. Also $\mathcal A(t)\le Ct$ and $W(t)\le\sqrt8\,\mathcal A(t)$. Repeat the proof of (10) for a dyadic terminal time $T_0$ using a hypothesized small bound on $\mathcal A(t)$ at dyadic times in $[T_0^{0.325},T_0]$. All uses of $W$ there are upper estimates. At earlier dyadic $v$ monotonicity at the first dyadic in the window gives $1+W(v)\le C\min(v,T_0^{0.325\alpha})$ for $v\ge1$. Their contribution in the proof of (4) is therefore at most
$$
 C t L^{-1/2}\log T_0
 \sum_{1\le v<T_0^{0.325},\ v\ \text{dyadic}}
 v^{-1/2}\min(v,T_0^{0.325\alpha})
 \le C t L^{-1/2}(\log T_0)\,T_0^{0.325\alpha/2}.
$$
It is still absorbed because $0.325\alpha<(2-2\alpha)(2\alpha-1)$. Thus some dyadic $t$ in this narrower window has $\mathcal A(t)\ge c t^\alpha(\log t)^{-\beta}$. Apply (11) as above. Rounding the original $T$ down to dyadic $T_0$ gives (12), since $T_0^{0.325}/2\ge T^{0.32}$ eventually.

The witness time need not be isolated. Choose a box length giving at least half the supremum defining $\mathcal A(t)^2$ and call the normalized box current $j_r$. Its spectral weight with multiplier $1/(1+\lambda^2 t^2)$ is $a_r=\int\Phi_r m_k(1/t)\,dk/(2\pi)$. The squared norm of its time integral is at most $8t^2 a_r$ for all durations up to $t$, and its mean over $[t/2,t]$ is at least $c t^2 a_r$. For the latter, the multiplier averaged over the duration is bounded below by $ct^2/(1+\lambda^2t^2)$ by continuity, positivity, and integration of the cosine at infinity. A fixed positive fraction of that half-window therefore witnesses $W(v)\ge c v^\alpha(\log v)^{-\beta}$, with the same box throughout and $[t/2,t]\subset[T^{0.32},T]$.

## 2. A one-number test independent of the shape

Let $\mu_j$ be the spectral measure of the single-bond current $j$ under the **full** tracial Liouvillian, of mass $\omega(j^2)=1/8$, and put $N(a)=\mu_j([-a,a])$. It needs no spatial Fourier resolution. Write $V(t)=b_0(t)=\|\int_0^t U_vj\,dv\|_2^2$. Define

$$
 I(s)=s^{-4/3}\int_{-\pi}^{\pi}
 \frac{\chi s D(k,s)}{1+d_k^2 D(k,s)/s}\,\frac{dk}{2\pi}.
$$

**Equivalence.** Each of the following finite limits exists if and only if the other two do, including a possible zero. Their constants satisfy
$$
 c_{\rm cut}=\lim_{t\to\infty}t^{-2/3}V(t)
 =\frac{2}{\Gamma(5/3)}\lim_{s\downarrow0} I(s)
 =\frac{8\pi}{3\sqrt3\,\Gamma(5/3)}
   \lim_{a\downarrow0}\frac{N(a)}{a^{4/3}} .                      \tag{13}
$$

This is a microscopic test for the coefficient alone. It requires neither KPZ, Gaussian statistics, convergence of a profile, nor monotonicity of $V(t)$.

For the proof, use (11), spatial Fourier inversion and the spectral theorem:
$$
 V(t)=\int\frac{2(1-\cos t\lambda)}{\lambda^2}\,d\mu_j,\qquad
 I(s)=s^{-4/3}\int\frac{s^2}{s^2+\lambda^2}\,d\mu_j
     =\tfrac12 s^{5/3}\int_0^\infty e^{-st}V(t)\,dt .
$$
The integrand for $V$ at $\lambda=0$ is $t^2$. The $V$ limit implies the $I$ limit by dominated convergence. For the converse to the spectral counting law let $I(s)\to I_*$ and push $\mu_j$ forward by $|\lambda|/s$, multiplying the resulting measure by $s^{-4/3}$ to obtain $\rho_s$. For all $z>0$,
$$
 \int\frac{z^2}{z^2+x^2}\,d\rho_s(x)=z^{4/3} I(sz).
$$
The measures satisfy $\rho_s([0,R])\le C R^{4/3}$ for all $R>0$, since $N(a)\le 2 a^{4/3}I(a)$ and $I$ is bounded also away from zero. In particular the tail of this transform beyond $R$ is $O_z(R^{-2/3})$ by summing dyadic shells. Every sequence $s\downarrow0$ has a vaguely convergent subsequence, and the transforms identify the same limiting measure. For uniqueness push forward by $x^2$ and apply uniqueness of Stieltjes transforms for measures with finite $(1+x^2)^{-1}$ integral in the original variable, or use the Laplace representation of $(z^2+x^2)^{-1}$ twice. Direct integration shows the limit is
$$
 d\rho(x)=\tfrac43 a_* x^{1/3}\,dx,\qquad a_*=\frac{3\sqrt3}{4\pi} I_* .
$$
In fact $\int_0^\infty x^{1/3}/(1+x^2)\,dx=\pi/\sqrt3$. There is no atom at one, so $\rho_s([0,1])\to a_*$. Finally the $N$ limit directly gives this same vague convergence and growth estimate. At $s=1/t$ integrate $2(1-\cos x)/x^2$ against $\rho_s$ to obtain $t^{-2/3}V(t)$. The uniform tail bound applies again, so the $V$ limit exists. The already proved identities give (13).

At the amplitude calibration in the [prior comparison](../next/normalization/README.md), the two predicted values of $N(a)/a^{4/3}$ are about **0.04155408** for the stationary KPZ profile and **0.04411787** for the matched time-only model. These are targets, not measured spectral limits. The mass convention counts both positive and negative frequencies.
