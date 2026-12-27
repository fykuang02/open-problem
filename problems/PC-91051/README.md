# PC-91051 · An Airy lower bound and a continuous interval upper bound

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091051/). **Partial result.** For the successive limits in the question, put $Q_\varepsilon=(Ad-F(\varepsilon))/\varepsilon^{2/3}$. I obtain
$$
\frac{2A\Gamma(1/3)}{6^{1/3}\Gamma(2/3)}
\le \liminf Q_\varepsilon
\le \limsup Q_\varepsilon
\le 3A\left(\frac{64\log 64}{9\pi}\right)^{1/3}.
$$
In particular these bounds make the interval in [proposal #9229](https://github.com/OpenRSI-Foundation/physics-commons/issues/9229) narrower at both ends. I cannot prove that the two limits coincide. The Airy expression is a bound from one trial ensemble.

## Input and normalization

I use the reduction $F(\varepsilon)=A c_\varepsilon$ in Sections 1–5 of [Zhang and Cui's note](https://github.com/DelicateNorman/slow-trap-survival/blob/34d3d1d3b45d8aeb44900f39fe4a01ba2b4f1d67/proof.tex). In their homogeneous formulation $X$ is standard Brownian motion, $R$ consists of two independent BES(3) paths from zero, one on each side, and
$$
H(X,s)=\mathbb E_R\sum_{\sigma=\pm1}
\sup_{0\le t\le T}\{\sigma(X_t-X_s)-\varepsilon R(t-s)\},\qquad
c_\varepsilon=\lim_{T\to\infty}\frac{-1}T
\log\mathbb E_X\exp\left(-\int_0^T H(X,s)\,ds\right).
$$
This is the homogeneous free energy after removal of the leading mobile-trap term. For background on that term see [Bray and Blythe](https://arxiv.org/abs/cond-mat/0205381). I keep $\varepsilon>0$ fixed through the long-time limit and put $L=\varepsilon^{-2/3}$.

## 1. A full wall-deficit calculation

Confine $X$ to $(-w/2,w/2)$ for duration $T$, where $w=\pi^{2/3}$. Write $\lambda(w)=\pi^2/(2w^2)$, so $w+\lambda(w)=d$ and $-\lambda'(w)=1$. The two deficits from the walls sum in expectation to $w-H$. In particular the upper-wall deficit before Bessel averaging is
$$
\inf_{0\le t\le T}\left[w/2-X_t+\varepsilon R(t-s)\right].
$$
The lower wall has the same mean. Jensen conditional on confinement bounds $d-c_\varepsilon$ below by the limiting lower time average of the two mean deficits, since the exponential confinement rate is $\lambda(w)$.

To compute a lower bound, first take a window $[s-ML,s+ML]$ for fixed $M$. As $T$ grows with $s/T$ fixed strictly between zero and one, the confined law on this window converges in total variation to the stationary taboo process $X^*$ in the interval. Indeed the killed Brownian kernel on either side, after factoring its ground exponential, tends uniformly in the window endpoints to the first normalized sine projection by the Dirichlet series. The survival normalization cancels the outside projection coefficients. Equivalently the stationary transformation has density $\varphi^2$ and kernel $e^{\lambda(w)t}p_t(x,y)\varphi(y)/\varphi(x)$ with $\varphi$ the normalized positive ground state.

By Brownian scaling $L\varepsilon R(Lu)$ has law $R(u)$. For deficit threshold $z/L$, a violation outside the window requires $\inf_{|u|\ge M}R(u)\le z$. This has probability at most $2\sqrt{2/\pi}\,z/\sqrt M$ by the radial hitting probability $\min(1,z/r)$ from radius $r$. Thus it suffices to evaluate the inner-window no-violation probability, subtract this error and ultimately let $M$ grow. The comparison is uniform for fixed $z,M$ in the slow-trap limit. More explicitly, couple the penalty on the rescaled window to a single $R$ and first take $T\to\infty$ at fixed $L,M$. Averaging in $s/T$ uses bounded convergence.

For any fixed continuous nonnegative function $h$ on $[-M,M]$,
$$
\Pr\left(w/2-X^*_{Lu}>h(u)/L\ \text{throughout }[-M,M]\right)
\ \longrightarrow\ \exp\left(-\int_{-M}^M h(u)\,du\right).
$$
For a step function, this probability is a matrix element between two copies of $\varphi$ of a product of killed semigroups on intervals narrowed by $h_i/L$ at the top, extended by zero to the original interval, with the compensating exponential $e^{2ML\lambda(w)}$. Each segment of rescaled length $\Delta_i>0$ contributes
$$
 \exp\{-L\Delta_i[\lambda(w-h_i/L)-\lambda(w)]\}
$$
times its ground projection plus an exponentially small normalized error by the uniform gap. Each projection converges in norm to the original projection, and the exponential tends to $e^{-\Delta_i h_i}$. This proves the formula on fixed partitions. Upper and lower step approximations establish it for continuous $h$, without any boundary regularity of the graph of $h$.

Apply the formula conditional on $R$ with $h(u)=(z-R(u))_+$. The taboo path is strictly inside on compact intervals. Use bounded convergence, then $M\to\infty$ in the error estimate. Finally integrate over $z$ by the layer-cake formula and Fatou (or truncate at any finite threshold before increasing it). The two independent Bessel sides and the two walls give
$$
\liminf_{\varepsilon\downarrow0} L(d-c_\varepsilon)\ge
2\int_0^\infty U(z)^2\,dz,\qquad
U(z)=\mathbb E_0\exp\left[-\int_0^\infty (z-R(u))_+\,du\right]
$$
where $R$ in this last expectation is one-sided. Independence of the **walls** is unnecessary.

## 2. Evaluation

For a Bessel start at radius $r$ denote the last expectation by $u(r)$ at fixed $z$. The radial equation for $v(r)=r u(r)$ is
$$
 v''(r)=2(z-r)_+v(r),\qquad v(0)=0,\qquad v'(z)=1.
$$
The last boundary condition matches the exterior linear solution with $u(\infty)=1$. To verify the representation, solve the linear ODE with these data, extend linearly outside and use the bounded radial function $v(r)/r$ in the exponential killing martingale. It extends regularly at zero since $v''(0)=0$. Transience and bounded convergence give the claimed expectation.

Let $G,H_1$ solve $y''=2xy$ with initial data $(1,0),(0,1)$ respectively at zero. Reversing the interval gives $v(z-x)=v(z)G(x)-H_1(x)$. Thus $v(z)=H_1(z)/G(z)$ and $U(z)=v'(0)=1/G(z)$ by the unit Wronskian. It follows that
$$
 \int_0^\infty U(z)^2 dz=\lim_{z\to\infty}H_1(z)/G(z)
 =-\frac{\operatorname{Ai}(0)}{2^{1/3}\operatorname{Ai}'(0)}
 =\frac{\Gamma(1/3)}{6^{1/3}\Gamma(2/3)} .
$$
For the ratio, expand the decaying Airy solution $\operatorname{Ai}(2^{1/3}z)$ in the two initial-value solutions and divide by $G(z)\ge1$. See [DLMF §9.2](https://dlmf.nist.gov/9.2) for the initial values.

## 3. Continuous boxes for the opposite bound

Partition $T=nh$ into blocks of length $h$, with raw upper and lower extrema $u_i,l_i$. At $s$ in one block, use the maxima and minima on its union with the next block as test times for the two suprema. Repeat with the previous block and average, using the block alone at missing neighbors. The range identity for two blocks yields
$$
 \int H(X,s)\,ds\ge C(u,l)-T\varepsilon B\sqrt h,\qquad
 B=\frac{16}{3\sqrt\pi},
$$
$$
 C(u,l)=h\sum_i(u_i-l_i)+\frac h2\sum_{i<n}
 (|u_{i+1}-u_i|+|l_{i+1}-l_i|).
$$
Indeed each adjacent pair receives weight one half on the entire union. For a fixed extremum time $t$ the mean of $\sqrt{|t-s|}$ over that union is at most $(2/3)\sqrt{2h}$, attained at an endpoint. Multiply by the two extrema and the mean radial factor $2\sqrt{2/\pi}$. The two single end contributions use the smaller length.

Integrate over all enclosing intervals $[b_i,a_i]$. Increasing each upper endpoint or decreasing each lower endpoint by $y$ raises $C$ by at most $2hy$. Thus
$$
 e^{-C(u,l)}\le (2h)^{2n}
 \int_{a_i\ge u_i,\ b_i\le l_i} e^{-C(a,b)}\,da\,db .
$$
For a specified sequence of boxes of widths $w_i=a_i-b_i$ the probability of confinement starting at zero is at most
$$
 {\bf1}_{b_1\le0\le a_1}\,C_0 h^{-1/4}\sqrt{w_n}
 \prod_{i=2}^n e^{-h\lambda(w_i)} .
$$
Indeed the first killed kernel has row $L^2$ norm bounded by a constant times $h^{-1/4}$ by comparison to the free kernel. Subsequent operator norms give the stated exponentials, with the final constant function on the last interval of norm $\sqrt{w_n}$. No per-block prefactor is needed.

Absorb $\sqrt{w_n}$ into $e^{-h(w_n+\lambda(w_n)-d)}$ at a finite cost for fixed $h$. Extract $e^{-(n-1)hd}$ on blocks 2 through $n$. Integrate backwards over all next endpoints after dropping width restrictions in the transition penalties. Each pair costs at most $(4/h)^2$. The first box has finite integral because it contains zero and retains $e^{-h w_1}$. With the prefactors this costs at most a fixed constant depending on $h$ times $64^{n-1}$. Taking $n\to\infty$ gives
$$
 c_\varepsilon\ge d-B\varepsilon\sqrt h-(\log64)/h .
$$
Taking $h=(2\log64/B)^{2/3}L$ proves the claimed upper bound. The confinement trial and box summation allow different endpoint motion. Controlling the full cost of that motion would be necessary to identify a common limit.

See the [checks](check.py), [output](check_output.txt) and [work log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
