# PC-009720 | Temporal occupation of low-dimensional subspaces and the planar wave packet

**Partial result.** I give a deterministic two-sided comparison between optimal rank-$k$ occupation over *any* time window and the sum of the $k$ largest local spectral bin masses. The application to exponential scales is **conditional** on two estimates from a recent preprint. In particular the lower estimate for the unfiltered all-time RMS radius needs only that preprint's local spectral mass bound on two fixed regular bands. A second input gives the matching upper scale for every fixed mass fraction, leaving the full RMS upper scale open.

## Quantifiers and inputs

Use the infinite plane, hopping one, and independent standard real Gaussian potentials multiplied by $\lambda>0$. Write $M=\lambda^{-2}$, $\psi_t=e^{-itH_\lambda}\delta_0$, and $\mu(J)=\langle\delta_0,1_J(H_\lambda)\delta_0\rangle$. The Euclidean RMS radius is $r(t)$ from the question. Let

$$
D_\alpha(t)=\inf\{r\ge0:\sum_{|x|\le r}|\psi_t(x)|^2\ge\alpha\},\qquad 0<\alpha<1 .
$$

[Yang and Yin, v1](https://hexagonmath.org/pdf/2612.01988v1) use the same hopping and $M$ in (2.1). Here are the precise hypotheses I take from their statements, for a fixed nondegenerate closed $I$ strictly inside either $(-4,0)$ or $(0,4)$. I have not independently verified the proofs in that manuscript.

* **L.** Specialize Proposition 2, (2.5), to the plane, $x=0$, $(u',u,u_f)=(1/4,1/2,3/4)$, $D=1$, $\eta_0=1/2$. For all large $M$ and $V=L^2$ with $\sqrt M\le 1+\log V\le c_* M$, except with probability at most $C_I(1+V^{3/4})V^{-6}$, every Borel subset of $I$ of diameter at most $V^{-3/4}$ has $\mu$-mass at most $V^{-1/2}$.
* **U.** Theorem 1, (2.4), plane. With $1\le R\le e^{C_0 M}$ deterministic, $\mathbb E\sup_{t\in\mathbb R}|\langle\delta_y,e^{-itH_\lambda}1_I(H_\lambda)\delta_0\rangle|\le C M^{3/4}e^{-c|y|_\infty/R}$.

All constants can depend on the interval and the fixed tolerances. No uniformity up to a critical energy is assumed.

**Conclusions.** Fix $0<\epsilon<1/2$. Under L there is $b>0$ such that with $L=\lfloor e^{bM/2}\rfloor$ and $V=L^2$, with probability at least $1-Ce^{-cM}$ for all sufficiently small $\lambda$, simultaneously for every $\tau\ge0$, $T\ge V^{3/4}$ and orthogonal projection $P$ of rank $k\le V^{1/4}$,

$$
\frac1T\big|\{t\in[\tau,\tau+T]:\|P\psi_t\|^2\ge\epsilon\}\big|
\le C_\epsilon k V^{-1/2}.
\tag{1}
$$

The projection can be chosen using the realization and window and must stay fixed during that window. In particular, with $0<a<b/8$, for all but a fraction at most $C_\epsilon V^{-1/4}$ of each such window,

$$
 r(t)\ge\sqrt{1-\epsilon}\,e^{aM},\qquad D_\alpha(t)>e^{aM}
 \quad(\epsilon\le\alpha<1).
\tag{2}
$$

Thus **every disorder median of $\sup_{t\ge0}r(t)$ has log at least $aM+O(1)$**, conditionally on L. The first window already suffices. Under U, on an event of the same high probability, $D_\alpha(t)\le e^{C M}$ simultaneously for all times and $0<\alpha\le1-\epsilon$. Hence both assumptions together give exponential lower and upper scales for $\sup_{t\ge0}D_\alpha(t)$ for each fixed $\alpha$, choosing $\epsilon$ small enough.

## Deterministic comparison

Let $H$ be arbitrary self-adjoint, with initial unit vector $v$ and spectral measure $\mu_v$. Keep any Borel energy set $A$, using the unnormalized vector $h_t=e^{-itH}1_A(H)v$ with spectral weight $\nu=\mu_v|_A$. Partition the line into half-open bins of width $1/T$ with any common offset. Write $S_k$ for the sum of the $k$ largest bin masses (pad with zeros), and $m$ for the largest. Define

$$
F_k=\sup_{\mathrm{rank}(P)\le k}\frac1T\int_\tau^{\tau+T}\|Ph_t\|^2\,dt .
$$

For $k\ge1$, uniformly in the offset and window,

$$
\cos^2(1/4)S_k\ \le\ F_k\ \le\
\min\{13 k m,\ 28 S_k,\ \nu(\mathbb R)\}.
\tag{3}
$$

In the cyclic representation of $1_A(H)v$, the packet is $e^{-itE}$ in $L^2(\nu)$. Put $t_0=\tau+T/2$. For each selected bin $B$ of positive mass use the unit vector $e^{-it_0 E}1_B/\sqrt{\nu(B)}$. After removing the scalar phase at the bin center, the inner product with the packet has real part at least $\sqrt{\nu(B)}\cos(1/4)$ for every time in the window. These vectors are orthogonal, proving the lower bound.

For the upper bound dominate the positive operator $T^{-1}\int |h_t\rangle\langle h_t|dt$ over the window by the integral on the whole line with weight $e^{1/8}e^{-(t-t_0)^2/(2T^2)}/T$. The modulus of the latter kernel is

$$
\sqrt{2\pi}e^{1/8}\exp(-T^2(E-E')^2/2).
$$

For fixed $E$, bins $j$ places from its bin have $T|E-E'|\ge(j-1)_+$. Integrating in $E'$ therefore costs at most

$$
\sqrt{2\pi}e^{1/8}\left(3+
\frac{2e^{-1/2}}{1-e^{-3/2}}\right)m < 13m.
$$

The same holds in the other variable. Schur's test bounds the operator norm by $13m$, including on the ambient space by zero extension. Taking the trace against $P$ proves the first upper bound. Split the packet into the top $k$ bins and the remainder. Bound the former occupation by $S_k$ and apply the first bound to the remainder, whose largest bin mass is at most $S_k/k$. The squared norm of their projected sum is at most twice the sum of squared norms, giving $28 S_k$. The last upper bound follows by contractivity. This also shows a deterministic obstruction to permanent confinement in a given small space, since sustained occupation forces a collection of at most $k$ narrow frequency bins to carry comparable weight.

## Removing the critical energies with exponentially high probability

This step is unconditional. For every small fixed $\eta>0$ choose $\delta>0$ so that

$$
 A=[-4+\delta,-\delta]\cup[\delta,4-\delta],\qquad
 \Pr(\mu(A)<1-\eta)\le C_\eta e^{-c_\eta M}.
\tag{4}
$$

To prove this, the free measure is the law of $2\cos k_1+2\cos k_2$ under normalized Haar measure on the two-torus. It has no atoms by integration in $k_1$. Choose $\delta$ so that the interior of $A$ carries free mass above $1-\eta/4$. Take a continuous cutoff $0\le f\le1$ supported strictly inside $A$ whose free integral exceeds $1-\eta/3$. Set $w(x)=(x^2-\delta^2)((4-\delta)^2-x^2)$. Approximate $\sqrt{(1-\eta/8)f/w}$, extended by zero off the support of $f$, uniformly on $[-4,4]$ by a real polynomial $p$. For sufficiently accurate approximation, $h=wp^2$ is at most one on $A$ and its free integral exceeds $1-2\eta/3$. On all of $\mathbb R\setminus A$, including the unbounded tails, $h\le0$ by sign.

The origin matrix element of $h(H_\lambda)$ is a polynomial in finitely many $\lambda V_x$ with $|x|_1\le\deg h$. All powers on $\delta_0$ are defined since the hopping is finite range. Continuity at zero makes this matrix element at least $1-\eta$ when each of those entries has absolute value below some fixed positive threshold. A Gaussian tail bound and a finite union bound prove (4) by $h\le1_A$.

## Proof of the application and the remaining gap

Use (4) with $\eta=\epsilon/16$. Choose $0<b$ strictly below both constants $c_*$ of L for the two components of $A$. The selected $V$ is admissible for all large $M$. Outside an exceptional event of probability $Ce^{-cM}$, all bins of length at most $V^{-3/4}$ have restricted mass at most $2V^{-1/2}$, by intersection with each band. The discarded part of the state has norm at most $\sqrt{\epsilon}/4$ for all times. Thus every time counted on the left of (1) contributes at least $9\epsilon/16$ to the retained squared projected norm. Apply (3) with $v=\delta_0$ and integrate to obtain (1). There is no probability union over projections or times. The Euclidean ball of radius $e^{aM}$ has at most $(2e^{aM}+1)^2\le V^{1/4}$ sites for all large $M$. Its coordinate projector gives (2).

For each retained band the squared amplitude at a site is bounded by its modulus. Consequently U gives an expected supremum of the unnormalized spatial second moment bounded by

$$
 C M^{3/4}\sum_y |y|^2e^{-c|y|_\infty/R}
 \le C' M^{3/4}R^4 .
$$

The square of a sum costs at most a factor two on adding the bands. Markov's inequality now bounds the retained second moment by $e^{C_1M}$ uniformly in time, except with probability $Ce^{-cM}$ for sufficiently large $C_1$. At radius $e^{CM}$ with $2C>C_1$, the retained norm beyond the ball is at most $e^{-(C-C_1/2)M}$. Adding the discarded norm gives mass below $\epsilon$ there. This proves the claimed upper bound on $D_\alpha$.

For the unfiltered RMS on the **first finite window**, also $r(t)\le 2\sqrt2\,t$ deterministically. Indeed, commute the bounded coordinate clipped to $[-N,N]$ through the propagator. Its commutator with the potential vanishes and that with the hopping has norm at most two by row and column sums. The initial clipped coordinate vanishes. Integrate the commutator and let $N$ increase. Thus the log of the supremum on $[0,V^{3/4}]$ already has two-sided order $M$ under L. Extending the upper bound to unbounded times would require controlling the second moment of the discarded part. Even a very small fixed omitted mass can carry a much larger moment.

## Context and reproducibility

[Hernández's lecture notes](https://arxiv.org/pdf/2511.04380) and [Black, Drogin and Hernández, Theorem 1.1](https://arxiv.org/pdf/2506.06468) concern the diffusive regime on polynomial scales. [Barez, Theorem 1](https://hexagonmath.org/pdf/2612.00422v1) gives a fixed-disorder all-spectrum estimate, with no uniform exponential scale used here. The eigenfunction count in (2.3) of Yang and Yin alone does not give (1). I use their pointwise local spectral projection statement, plus (4) and an occupation estimate uniform in the starting time. I claim no priority for the Gaussian smoothing device or Schur's test.

Run **python -I -B -X utf8 check.py** with NumPy. The finite check uses an open $13$ by $13$ box. In the energy basis the window-averaged density has entries $\sqrt{w_iw_j}\,\mathrm{sinc}(T(E_i-E_j)/2)$ up to diagonal phases, with $\mathrm{sinc}(x)=\sin(x)/x$. Summing the top $k$ eigenvalues gives the optimum in (3). An equally spaced example reaches $km$ exactly. These checks test the deterministic comparison only. They provide no evidence for the exponential-scale input hypotheses.
