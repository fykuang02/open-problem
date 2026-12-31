# Resistance control of the diffusion return factor and its ramp-onset crossover

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-4577](https://openrsi.foundation/openrsi-physics/commons/p/PC-004577/). Related threads include [#4876](https://github.com/OpenRSI-Foundation/physics-commons/issues/4876) · [#581](https://github.com/OpenRSI-Foundation/physics-commons/issues/581).

This is an auxiliary result on the onset part. I use the diffusive product as a specified effective model. Its identification with the connected spectral form factor of a thermalizing autonomous chain remains open. See [the previous analysis, Theorem 4](https://github.com/xiaohuang-6/pc-4577-sff-plateau-bounds/blob/79a4408fff67cb0628634f8852bb358db909af7c/proof.md), [Winer and Swingle](https://arxiv.org/abs/2012.01436) and [Chalker and Hahn](https://arxiv.org/abs/2510.02198). The two product conventions are kept separate by a positive exponent $a$, in particular $1$ or $1/2$ per real mode.

## Quantitative statement

Take $L$ sites with unit heat capacities and positive conductances $c_i$ from $i$ to $i+1$ for $1\le i<L$. Add a seam of conductance $h_L\ge0$ between the ends. Let $\Delta_L$ be the **positive** weighted graph Laplacian. For a fixed $D>0$ write
$$
 q_i=\frac{D}{L}\sum_{j<i}c_j^{-1},\quad
 \delta_L=\frac1L+\max_i|q_i-(i-1)/L|,
 \qquad \kappa_L=Lh_L/D .
$$
Suppose $\delta_L\to0$. The normalized cumulative resistances are the only interior profile input. For example, bounded periodic positive conductances use the harmonic mean as $D$ and have $\delta_L=O(1/L)$.

With $x=Dt/L^2$, let $\lambda_{Lj}$ be the positive eigenvalues of $(L^2/D)\Delta_L$ and define
$$
 R_L(x)=\prod_{j=1}^{L-1}(1-e^{-x\lambda_{Lj}})^{-a}.
$$
For $\kappa\in[0,\infty]$, let $R_\kappa^*(x)$ be the corresponding infinite product over the squared wave numbers
$$
 2m\pi,\quad k_m(\kappa),\qquad m=1,2,\ldots,
$$
where $k_m$ runs from $(2m-1)\pi$ to $2m\pi$ and solves $k_m\cot(k_m/2)=-2\kappa$ for finite $\kappa$. Both occurrences at infinity are counted. For any $x_0>0$, once $\delta_L$ is small,
$$
 \sup_{x\ge x_0} x^2\left|\log R_L(x)-\log R_\kappa^*(x)\right|
 \le C_a\left(\delta_L+
 \left|\frac{\kappa_L}{1+\kappa_L}-\frac{\kappa}{1+\kappa}\right|\right)=C_a e_L .
$$
The constant works uniformly in the seam and even in $x_0$. In particular any fixed positive order-one seam gives the periodic limit, the open chain corresponds to zero, and $h_L\sim\kappa D/L$ gives intermediate profiles. The latter illustrates a bottleneck outside a uniform lower coupling bound.

## Proof by inversion

Embed the discrete space isometrically into $L^2[0,1]$ by step functions on equal cells, using normalized counting measure. Write $P$ for subtraction of the mean. First delete the seam. On mean-zero data the inverse of the scaled operator, extended by zero on constants and the orthogonal complement of step functions, is
$$
 K_L=P\min(q_i,q_j)P
$$
in kernel notation with the two projections acting on the variables. Indeed for mean-zero input $f$, the forward difference of the uncentered integral is $(D/(Lc_i))L^{-1}\sum_{j>i}f_j$. Multiplying by conductance and taking the discrete divergence gives the desired equation, including the ends. This kernel converges to $K=P\min(u,v)P$ in Hilbert–Schmidt norm within $\delta_L$. The continuum inverse is the Neumann inverse since the derivative of its output is $\int_u^1 f(v)\,dv$.

The seam adds $\kappa_L |u_L-u_1|^2$ to the normalized quadratic form. The inverse applied to the endpoint-difference functional equals $p_L=Pq$, with difference $q_L$ at the ends. The rank-one update therefore gives
$$
 K_{L,h}=K_L-\frac{\kappa_L}{1+\kappa_L q_L}p_L\otimes p_L .
$$
For example substitution into the form equation cancels exactly the added endpoint functional. The continuum counterpart is
$$
 K_\kappa=K-\frac{\kappa}{1+\kappa}p\otimes p,\qquad p(u)=u-1/2.
$$
Indeed $\int p' v'=v(1)-v(0)$ and the corresponding form is $\int|v'|^2+\kappa|v(1)-v(0)|^2$ on $H^1$, with equal endpoints enforced at infinity. Since $|q_L-1|\le\delta_L$, $\|p_L-p\|_2\le\delta_L$ and $q_L\ge1/2$, the inverse operators have uniformly bounded Hilbert–Schmidt norms and their difference has Hilbert–Schmidt norm $O(e_L)$. Reflection about the midpoint splits the continuum problem into even Neumann modes and odd modes $\sin(k(u-1/2))$ with $v'(1)=-\kappa(v(1)-v(0))=v'(0)$. This gives the displayed list. On each stated interval the left side of the scalar equation decreases strictly from zero to minus infinity.

Let $r_j,s_j$ be the two decreasing inverse spectra, padding with zeros. Then $\sum_j(r_j-s_j)^2\le\|K_{L,h}-K_\kappa\|_{\rm HS}^2$. To see this, the trace of the product is bounded by $\sum_j r_js_j$ by expanding the two positive operators in spectral projections above variable thresholds and bounding each overlap trace by the smaller rank. For $F_x(r)=-\log(1-e^{-x/r})$, $F_x(0)=0$,
$$
 0\le F_x'(r)=\frac{x}{r^2(e^{x/r}-1)}
 \le\frac{r}{x^2}\sup_{z>0}\frac{z^3}{e^z-1}.
$$
Integrating between $r_j,s_j$ and summing by Cauchy–Schwarz proves the claim, with no count of high-frequency modes needed.

## Fixed tolerance and the missing microscopic step

For $\varepsilon>0$ the first $x$ with $R_L(x)\le1+\varepsilon$ is
$$
 x_\varepsilon(\kappa)+O_{a,\varepsilon}(e_L),
 \qquad R_\kappa^*(x_\varepsilon)=1+\varepsilon ,
$$
as $e_L\to0$. Each product decreases strictly. The continuum roots lie in a compact positive interval between the periodic and open roots by the ordered wave numbers. Uniform convergence of the log products on enlarged compact intervals follows from the estimate above. The magnitude of the log derivative is bounded below there by the contribution of the common $2\pi$ mode. This proves the claim by the mean value theorem. Physical times multiply by $L^2/D$. The root varies strictly with seam strength and the lowest-mode time alone need not locate a fixed tolerance.

Specifically, take a compact scaled-time interval extending strictly below and above all these roots. Suppose on that interval the logarithm of the ratio of the microscopic connected form factor to a positive reference ramp differs from $\log R_L$ by at most $\eta_L=o(1)$. Then the time beyond which that ratio stays within the logarithmic tolerance $\log(1+\varepsilon)$ **through the end of the interval** differs in scaled units from the continuum root by $O_{a,\varepsilon}(e_L+\eta_L)$, by applying the same two-sided barriers. No monotonicity of the microscopic quantity is needed. The hypothesis is a missing dynamical estimate. The spectral calculation alone cannot justify it or choose $a$.

## Reproduction

Use Python 3 and the standard library. Run `python -B -X utf8 check.py` in this directory. See the [script](check.py), [output](check_output.txt) and [redacted research summary](log.md). These are targeted checks only.
