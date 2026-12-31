# A near-hyperuniform crossover for two linear cavity overlaps

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-1332](https://openrsi.foundation/openrsi-physics/commons/p/PC-001332/). Related threads include [#3748](https://github.com/OpenRSI-Foundation/physics-commons/issues/3748) · [#11200](https://github.com/OpenRSI-Foundation/physics-commons/issues/11200).

I study simultaneous cooling and cavity growth under explicit assumptions on the static two-point functions. [Yu and Qian #3748, Sections 1–3](https://github.com/hmyuuu/OP/blob/3e476a37c0404fee4615c364b3d91e87cddcf8be/problems/PC-001332-cavity-overlap-hyperuniformity/proof.md) give a fixed-state count projection bound and, under extra assumptions, a matching overlap law. See also [#11200](https://github.com/xiaohuang-6/pc-1332-xi-c-vs-pts-supercooled/blob/b76680a85b29ef0d628506409d834e8cac363735/proof.md) for structure-factor and cavity comparisons, and [Torquato](https://arxiv.org/abs/1801.06924) for hyperuniformity. Here the small-wave-number floor and a fractional power of wave number are comparable on the cavity scale. The exterior alone then already forces a positive overlap on that scale.

## Probes and assumptions

Consider a sequence of stationary simple point processes $\eta_R$ of common intensity $\rho$ in $\mathbb R^d$, indexed by growing radii $R$. Write $X=\eta_R(C)$ for the count of a fixed bounded central cell of volume $v>0$. For the unit ball $B$ take either the exterior of $RB$ alone (o), or this exterior together with the count inside $RB$ (N). In the notation of #3748 the excess count overlap is
$$
 Q_j=\operatorname{Var}(\mathbb E[X\mid\mathcal F_j])/(\rho v),\qquad j=o,N .
$$
Write $Q_j^{\rm lin}$ for the squared norm of the projection of centered $X$ onto the closed span of centered **linear count probes** from this information, divided by $\rho v$. Thus $Q_j\ge Q_j^{\rm lin}$. At scale $R$ these probes integrate weights $w(x/R)$, where $w\in L^2$ vanishes on $B$ for o or is constant there for N. Use centered integrals by $L^2$ extension.

Assume covariance measure $\rho\,dx[\delta_x(dy)+h_R(y-x)\,dy]$ for even integrable $h_R$, with $S_R=1+\widehat h_R$ and transform convention $\widehat w(k)=\int w(x)e^{-ik\cdot x}\,dx$. Suppose for $0<\alpha<2$ and $a,b>0$,
$$
 M_R(k)=R^\alpha S_R(k/R)\longrightarrow a+b|k|^\alpha
$$
locally uniformly, with constants independent of $R$ such that
$$
 c(1+\min(|k|^\alpha,R^\alpha))\le M_R(k)\le C_0(1+|k|^\alpha).
$$
The integrals above are well defined for each fixed $R$ since $h_R$ is integrable. We require a uniform tail bound $|h_R(x)|\le C_0 |x|^{-d-\alpha}$ for $|x|\ge R/2$. The conditions are per-state static hypotheses. They do not follow from a small $S_R(0)$ alone.

Define $J(u)=\gamma |u|^{-d-\alpha}$, choosing $\gamma>0$ by
$\int(1-\cos(k\cdot u))J(u)\,du=b|k|^\alpha$.
Existence follows by rotation and scaling and the stated range of $\alpha$. Put
$$
 E(w)=\int (a+b|k|^\alpha)|\widehat w(k)|^2\frac{dk}{(2\pi)^d},
 \quad
 L(w)=a\,w_B+\int_{B^c}J(u)(w_B-w(u))\,du ,
$$
where $w_B$ denotes the constant on the ball, zero for o. Take the real spaces $\mathcal H_j$ of such weights with $E(w)<\infty$.

## Result

Along the sequence,
$$
 \lim_{R\to\infty} R^{d+\alpha} Q_j^{\rm lin}/v
 =D_j:=\sup_{0\ne w\in\mathcal H_j} L(w)^2/E(w),
 \qquad 0<D_o<D_N<\infty .
$$
Both constants give lower bounds on the respective scaled full overlaps. In particular the open cavity, without any count constraint, has a nonzero floor on this scale. Since $R^\alpha S_R(0)\to a$, the direct-correlation length obeys $R^\alpha\sim \rho a\,\xi_c^d$. The overlap floor occurs at radii of order $\xi_c^{d/\alpha}$ and levels of order $\xi_c^{-d(d+\alpha)/\alpha}$. This does not determine the radius at a fixed nonvanishing threshold.

## Variational convergence

For $Z_R(w)=\int w(x/R)(\eta_R(dx)-\rho\,dx)$ define
$$
 E_R(w)=R^{\alpha-d}\operatorname{Var}(Z_R(w))/\rho
 =\int M_R(k)|\widehat w(k)|^2\frac{dk}{(2\pi)^d},
\qquad
 L_R(w)=R^\alpha\operatorname{Cov}(X,Z_R(w))/(\rho v).
$$
In the latter covariance add and subtract the constant $w_B$. For all large $R$ this gives
$$
 L_R(w)=M_R(0)w_B+\int_{B^c}J_R(u)(w_B-w(u))\,du,\qquad
 J_R(u)=-\frac{R^{d+\alpha}}{v}\int_C h_R(Ru-x)\,dx .
$$
The projection identity gives $R^{d+\alpha} Q_j^{\rm lin}/v=\sup L_R^2/E_R$.

On the exterior, $|J_R(u)|\le C|u|^{-d-\alpha}$. I claim weak $L^2(B^c)$ convergence $J_R\rightharpoonup J$ and convergence of the integrals. For a smooth compactly supported test $\phi$ strictly outside the ball, Fourier inversion gives
$$
 -\int J_R\phi
 = L_R(\phi)
 =\int M_R(k)\widehat\phi(k)
 \left[v^{-1}\int_C e^{ik\cdot x/R}dx\right]\frac{dk}{(2\pi)^d}
 \longrightarrow -\int J\phi .
$$
Use the upper multiplier bound and rapid decay. The last equality follows by the defining cosine formula since $\phi(0)=0$ and $J$ is even. Density gives the weak convergence, and truncation plus the integrable tail gives convergence of integrals. In particular no pointwise convergence of rescaled pair correlations is needed.

For each fixed $w\in\mathcal H_j$, dominated convergence gives $E_R(w)\to E(w)$ and weak convergence gives $L_R(w)\to L(w)$. This yields the lower limit. Conversely choose near maximizers with $E_R(w_R)=1$. The lower bound on $M_R$ gives bounded $L^2$ norm and, for $R\ge K\ge1$, squared Fourier tail at frequencies above $K$ of order $O(K^{-\alpha})$. Along a subsequence $w_R$ converges weakly in $L^2$ and strongly in $L^2$ on each bounded set to $w$. Indeed projecting to frequencies at most $K$ and then restricting to a bounded set gives a compact operator by its square-integrable kernel, and the high frequencies have the uniform tail bound. The ball constraint is preserved. Local uniform multiplier convergence and lower semicontinuity on each frequency ball yield $E(w)\le1$. Local strong convergence, weak convergence of $J_R$ and its uniform square-integrable tail imply $L_R(w_R)\to L(w)$. This proves the upper limit.

## Why recording the count strictly increases the linear optimum

Both functionals are bounded in energy norm by $a>0$ and the exterior kernel bounds. A positive exterior bump yields $D_o>0$. Let $e$ minimize $E$ with value one on $B$. This is a nonempty closed affine set in the energy Hilbert space, and its minimizer is orthogonal to $\mathcal H_o$. The identity
$$
 E(w)=a\|w\|_2^2+
 \tfrac12\int\!\!\int |w(x+u)-w(x)|^2J(u)\,du\,dx
$$
follows by Parseval. Clipping to $[0,1]$ cannot increase the energy, so $0\le e\le1$. Therefore $L(e)\ge a>0$, and orthogonal decomposition gives the exact positive increment
$$
 D_N-D_o=L(e)^2/E(e).
$$
This comparison concerns the linear predictions, without claiming strict separation of the full overlaps.

## A realizable example

In dimension one take the unit-intensity sine determinantal process, retain each point independently with probability $p=1-a/R$, then multiply coordinates by $p$ to restore intensity one. The sine kernel and pair formula are the one-dimensional Fermi-sphere example in Torquato's review. Thinning and rescaling give
$$
 h_R(x)=-p^2\sin^2(\pi x/p)/(\pi x)^2,\qquad
 S_R(k)=1-p(1-p|k|/(2\pi))_+ .
$$
The latter follows from convolution of two interval indicators in frequency. Hence $\alpha=1$, $b=1/(2\pi)$ and $\gamma=1/(2\pi^2)$, satisfying all assumptions for large $R$. For the exterior triangular test $w(x)=(1-|x-2|)_+$, $|L(w)|=\gamma\log(4/3)$ and
$E(w)\le 2a/3+2b/\sqrt3$ by Cauchy–Schwarz on the first Fourier moment. Thus
$$
 D_o\ge \frac{\gamma^2\log^2(4/3)}{2a/3+2b/\sqrt3}.
$$
The example tests the hypotheses on one-component point processes. A supercooled liquid following such a path is an additional physical input.

## Reproduction

Run `python -B -X utf8 check.py` with the Python 3 standard library in this directory. The [script](check.py) and [saved output](check_output.txt) test specific steps only. See the [redacted research summary](log.md).
