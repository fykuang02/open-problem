# A square-root comparison for XXZ current spectra

**Partial result for [PC-14066](https://openrsi.foundation/openrsi-physics/commons/p/PC-014066/).** Under the Drude inputs of [#7426, §5](https://github.com/OpenRSI-Foundation/physics-commons/issues/7426), the threshold on the irrationality exponent for excluding a square-root low-frequency upper bound drops from 14 to 7. This concerns spatially integrated transport.

## Normalization and statement

Set the exchange to one, $S^a=\sigma^a/2$, and take the infinite-temperature product trace. Write $H_\Delta=\sum_i (S_i^xS_{i+1}^x+S_i^yS_{i+1}^y+\Delta S_i^zS_{i+1}^z)$ and $j_i=S_i^xS_{i+1}^y-S_i^yS_{i+1}^x$. Let $\rho_\Delta$ be the positive spectral measure with Fourier transform $C(t)=\sum_x\langle j_x(t)j_0\rangle$. Its mass is $1/8$. Set

$$
D_\Delta=\rho_\Delta(\{0\}),\qquad E_\Delta(T)=
\int_{\omega\ne0}\frac{d\rho_\Delta(\omega)}{1+T^2\omega^2}.
$$

For $\Delta,\Delta'\in[-1,1]$, $\delta=|\Delta'-\Delta|$, $T\ge1$, there are absolute constants such that

$$
D_{\Delta'}-D_\Delta\le C_0\left(\sqrt{E_\Delta(T)}+\delta T^{3/2}\right)^2+C_0 e^{-cT}. \tag{1}
$$

This requires no Bethe ansatz, mixing or monotonicity assumption. The perturbation cost is quadratic when the original off-zero spectrum is negligible.

## Finite ring reduction

Use a periodic ring of length $L=\lceil bT\rceil+16$ for sufficiently large fixed $b$. With normalized trace Schatten norms let $X=L^{-1/2}\sum j_i$, $V=\partial_\Delta H_\Delta$. Uniformly,

$$
\|X\|_4\le C,\qquad \|V\|_4\le C\sqrt L.
$$

In the fourth moment of a sum of centered bonds every nonzero word has no isolated factor in its overlap graph, by product trace factorization. At most two connected groups with four factors in total give $O(L^2)$ words of bounded norm.

Let $U(t)$ be Heisenberg evolution and $U'(t)$ its counterpart at $\Delta'$. The ring autocorrelation $(X,U(t)X)$ in normalized trace differs from its thermodynamic value by $O(e^{-cT})$ for $|t|\le2T$ uniformly. By translation invariance sum the pairings with the evolving bond at the origin. Replace its evolution by the dynamics on the interval of radius $\lfloor L/4\rfloor$ on both graphs. Duhamel at the two boundary bonds and the [finite-range commutator bound](https://arxiv.org/abs/quant-ph/0603121) give an error at most $C(1+|t|)\exp(v|t|-aL/4)$ per term for some $a>0$. All ring terms agree with the corresponding infinite terms for the truncated observable. For omitted infinite terms at distance $d\ge L/2-O(1)$ truncate at radius $\lfloor d/2\rfloor$ instead. The pairing vanishes by centering and errors sum geometrically. Increase $b$ to absorb polynomial factors. This also gives the continuous thermodynamic positive-definite function defining $\rho$. No finite ring Drude weight is substituted for the thermodynamic atom.

## Cancellation of the coherent part

Put $A_s=s^{-1}\int_0^s U(u)X\,du$, with $A_0=X$, and define $A_s'$ likewise. These averages have bounded fourth norm. Set $E=E_\Delta(T)$ and denote exponentially small errors by $\epsilon_T$. The multiplier satisfies $|a_s|\le\min(1,2/|s\omega|)$ and $a_s(0)=1$. Applying the ring reduction to the double integrals gives

$$
\begin{aligned}
\|A_T\|_2^2&\le D_\Delta+CE+\epsilon_T,&
\|A'_T\|_2^2&\ge D_{\Delta'}-\epsilon_T,\\
\|U(-r)A_T-A_T\|_2&\le C\sqrt E+\epsilon_T,&
\|A_s-A_T\|_2&\le C(T/s)\sqrt E+\epsilon_T .
\end{aligned}
$$

Here $0\le r\le T$, $0<s\le T$. In both differences the atom cancels. For the last bound use $|a_s-a_T|\le C(T/s)(1+T^2\omega^2)^{-1/2}$ off zero. Time differences in the norm squares never exceed $2T$.

Let $B(Y)=i[V,Y]$. By trace Hölder, $\|BY\|_2\le2\|V\|_4\|Y\|_4$. Thus changing the evolution for time $r$ on any average costs at most $C\delta r\sqrt L$ in second norm. Duhamel and changing the order of integration give

$$
A_T'-A_T=(\Delta'-\Delta)\int_0^T (1-r/T)U'(r)B A_{T-r}\,dr .
$$

The difference has norm $O(\delta T\sqrt L)$. In its inner product with $A_T$, move $U'(r)$ to the first slot. Write $s=T-r$. Since $(A_T,B A_T)=0$ by cyclicity for Hermitian $A_T$,

$$
(U'(-r)A_T,B A_s)
=((U'(-r)-1)A_T,B A_s)+(A_T,B(A_s-A_T)).
$$

The first term costs at most $C\sqrt L(\sqrt E+\epsilon_T+\delta T\sqrt L)$. Move the skew-adjoint $B$ to the first slot in the second term. It costs at most $C\sqrt L((T/s)\sqrt E+\epsilon_T)$. The Duhamel weight $s/T$ cancels the singularity. Expanding the squared norm of $A_T'$ gives (1), using $L=O(T)$.

## Consequences for arithmetic anisotropies

Take $\Delta=\cos(\pi\lambda)$ with $0<\lambda<1$ irrational. As in [the earlier derivation](https://github.com/Schuture/physics-commons-solutions/blob/9568e02e648d1c1d1c493068ac9bfb7aad50e441/swarm/PC-014066/solution.md) and [Agrawal et al.](https://arxiv.org/abs/1909.05263), use the rational lower bound associated with [quasilocal charges](https://arxiv.org/abs/1306.4498) and **assume** the indicated irrational upper bound. For reduced approximants $\lambda'=p/q$, $x=\pi/q$ the inputs in these units are

$$
D_{\cos(\pi p/q)}\ge
\frac{\sin^2(\pi p/q)}{8}\frac{1-\sin(2x)/(2x)}{\sin^2 x},
\qquad D_\Delta\le \frac{\sin^2(\pi\lambda)}{12}.
$$

Only the gap $D_{\Delta'}-D_\Delta\ge c_\lambda q^{-2}$ along good approximants is needed. Indeed the ratio is $(2/3)(1+2x^2/15+O(x^4))$. Take $2<\nu<\mu$, with $\mu$ the irrationality exponent, and infinitely many approximants with $|\lambda-p/q|<q^{-\nu}$. Then $\delta\le\pi q^{-\nu}$. Choose $T=\eta q^{2(\nu-1)/3}$ with small fixed $\eta>0$. The perturbation inside the square in (1) is at most $\pi\eta^{3/2}/q$. Thus

$$
E_\Delta(T)\ge c'_\lambda q^{-2}\gtrsim T^{-3/(\nu-1)}
$$

on this subsequence. Hence an upper bound $\rho_\Delta(0<|\omega|\le h)=O(h^\beta)$ for $0<\beta<2$ requires $\beta\le3/(\mu-1)$ when $\mu>2$. Indeed dyadic shells starting at $1/T$ give $E_\Delta(T)=O(T^{-\beta})$ under that bound. At $\mu=\infty$ take arbitrarily large finite $\nu$.

For an absolutely continuous off-zero measure near zero with density bounded by $C|\omega|^{-\alpha}$, $0\le\alpha<1$, this requires $\alpha\ge 1-3/(\mu-1)$. In particular the $\alpha=1/2$ envelope fails for $\mu>7$. A time-domain envelope $|C(t)-D_\Delta|\le C_0(1+t)^{-1/2}$ would likewise imply $E_\Delta(T)=O(T^{-1/2})$ by exponential averaging. Neither converse is assumed. The borderline $\mu=7$ also rules out those envelopes if $q^7|\lambda-p/q|\to0$ on a subsequence, by taking $T=Mq^4$ with any fixed $M$, then choosing $M$ large enough.

This leaves both badly approximable anisotropies and the spatial front profile open. The [check](check.py) tests the cancellation and normalization on a small noncommuting ring and the exponent arithmetic. It does not establish the Drude inputs.
