# Phase passage and late relaxation in a local two-branch zipper

Partial result for [PC-1359](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1359)

Feng-Yuan Kuang, Huazhong University of Science and Technology

In one fixed chain with nearest-neighbor hard constraints, bounded single-site rates and an extensive first-order transition, three unconditioned Gibbs preparations reach the low phase in strictly decreasing mean time as the initial temperature increases. Their late chi-square distances first increase and then decrease. I give an analytic comparison for the entire low spectral band. There is a **size-independent finite time $T$** such that the strict late ordering holds simultaneously for all $t\ge T$ and all sufficiently large $N$.

[Titov, #2523](https://github.com/OpenRSI-Foundation/physics-commons/issues/2523) and [review #2529](https://github.com/OpenRSI-Foundation/physics-commons/issues/2529) already establish spectral criteria and much more freedom in ranking by splitting jumps directly into target states. Here the passage requires order $N$ successive local moves. The temperature-dependent weights of the two moving fronts affect passage and late-time projection differently. This is a dynamical specialization of the question in [Teza et al.](https://arxiv.org/abs/2502.01758), using a variant of [Kittel's molecular zipper](https://wwwusers.ts.infn.it/~milotti/Didattica/Biophysics/handouts/Kittel_1969.pdf).

[Huang, #13631](https://github.com/OpenRSI-Foundation/physics-commons/issues/13631) reports finite-size disagreements with early onset in the mean-field Blume–Capel model and a short-range two-dimensional negative control. My example uses a different microscopic mechanism. It gives an analytic uniform-in-size theorem in a one-dimensional spatially local model **with hard constraints** and branch-dependent attempt rates. It does not establish the effect for an unconstrained finite-energy short-range Blume–Capel model. The floating-point spectral check below is supplementary. The strict signs follow analytically.

## 1. Model and passage

An open prefix of length $l$ is followed by a closed suffix on $N$ sites. Each open site has a binary color and one of two branch labels, slow or fast. Neighboring open sites must have the same branch, and a closed site cannot precede an open one. These are nearest-neighbor constraints. Each open site costs energy one. A fast open site at position one costs three additional units. The empty prefix is one root state.

With $y=e^{-\beta}$ and $Q=2y$ the partition function is

$$
Z_N(y)=1+(1+y^3)\sum_{l=1}^N Q^l .
$$

The limiting log partition function per site is $\max(0,\log 2-\beta)$ and the open fraction jumps from zero to one on heating. Use $y>1/2$ for preparation and $y_f=1/8$ for the final bath. Write $r=\sqrt{2y_f}=1/2$, $b=y_f^3$.

Close the last open site at rate $a=1$ on slow or $a=4$ on fast. The reverse rate for **each** specified color is $a y_f$ times the factor $b$ if creating a fast first site, times one otherwise. These moves are decided locally by the updated site, neighbors and the end condition. They connect the allowed states and obey detailed balance. Uniformity within each branch and length persists from Gibbs data. Consequently the full chi-square distance equals the one on the root and two arms of lengths $1,\ldots,N$. Each arm moves toward the root at rate $a$ and outward at $a r^2$, with outward moves suppressed at the tip. The root sends rates $r^2$ and $4br^2$ to the arms.

Use first entry into $l\le\lfloor N/2\rfloor$ with time zero included. Let $T_N(y)$ be the mean. Starting at $l$ above the threshold the mean is the sum over $j=\lfloor N/2\rfloor+1,\dots,l$ of

$$
\frac{1-r^{2(N-j+1)}}{a(1-r^2)} .
$$

These successive differences solve the backward equation with reflecting tip. The tip deficit $N-l$ conditional on either arm has weights proportional to $Q^{-k}$, $0\le k<N$, with bounded mean. The root mass is exponentially small. Thus

$$
\frac{T_N(y)}{N}\ \longrightarrow\
\frac{p(y)+(1-p(y))/4}{2(1-r^2)},\qquad p(y)=\frac1{1+y^3}.
\tag{1}
$$

This limit decreases strictly with $y$.

## 2. Late profile

Let $\pi$ be the final Gibbs law and $\rho_t^y$ the time-$t$ distribution. Put $D_N(t,y)=\sum_i(\rho_t^y(i)-\pi_i)^2/\pi_i$. Let $\lambda_1$ be the first positive rate of the **lumped** generator. Define

$$
A(y)=p(y)(1-1/Q)\frac{1-r^2/Q}{(1-r/Q)^2},\qquad
Z_\infty=1+(1+b)\frac{r^2}{1-r^2}.
$$

For every fixed $y>1/2$ in the positive-temperature range and every $\tau>0$, uniformly in $s\ge\tau$,

$$
N^3r^{2N} e^{2\lambda_1 sN^2}D_N(sN^2,y)
=
\frac{2\pi_{\rm circ}^2 Z_\infty}{(1-r)^2} A(y)^2
\sum_{j\ge1}j^2e^{-2r\pi_{\rm circ}^2(j^2-1)s}+o(1).
\tag{2}
$$

Here $\pi_{\rm circ}$ denotes the circle constant, written simply as $\pi$ in trigonometric expressions below. In particular any two starts with distinct $A$ are ordered by $A$ on that whole time interval. The $j=1$ term is one.

### Spectrum near the slow edge

For an eigenfunction $\phi$ of the negative backward generator set $u_l=r^l\phi_l$ on either arm and $u_0=\phi_0$. Suppress branch indices unless needed. On an arm,

$$
(1+r^2-\lambda/a)u_l=r(u_{l-1}+u_{l+1}),\qquad
u_{N+1}=r u_N .
$$

The root equation is

$$
(r^2+4br^2-\lambda)u_0=r u_{s,1}+4br u_{f,1}.
$$

These equations become symmetric on multiplying fast coordinates by $\sqrt b$. The full matrix in tip-to-tip order is tridiagonal with nonzero couplings, hence simple spectrum by the endpoint recurrence.

Removing the root leaves two Dirichlet arms. The slow Dirichlet eigenvalues are $\lambda(\theta)=1+r^2-2r\cos\theta$ where

$$
S_N(\theta)=0,\qquad
S_k(\theta)=\frac{\sin((k+1)\theta)-r\sin(k\theta)}{\sin\theta}.
$$

Indeed the solution with tip one is $u_{s,N-k}=S_k(\theta)$. Equivalently $N\theta+\psi(\theta)=j\pi$, $\psi(\theta)=\arg(e^{i\theta}-r)$, $1\le j\le N$. The function $\psi$ increases strictly from zero to $\pi$ as $\theta$ runs from zero to $\pi$, by $\psi'=(1-r\cos\theta)/|e^{i\theta}-r|^2>0$. The fast arm has four times these rates. Its bottom is above one.

Choose a small fixed $\theta_0>0$ so $\lambda(\theta_0)<1/2$. By symmetric interlacing, each positive full rate $\lambda_j\le\lambda(\theta_0)$ lies between the $j$th and $(j+1)$st slow Dirichlet rates for large $N$. The rates below one cannot coincide with a Dirichlet rate. In fact at a slow Dirichlet eigenvalue, solvability against its eigenvector forces $u_0=0$ since the first coordinate of that eigenvector is nonzero. Then the fast part vanishes and the root equation forces the slow part to vanish as well.

Let $\theta$ correspond to a low full rate. Write $B_N$ for the slow Dirichlet matrix. Then

$$
u_f=r(B_N-\lambda/4)^{-1}e_1u_0,\qquad
m_N=u_{f,1}/u_0>r.
$$

The inverse norm is uniformly bounded by the gap to $1/4$. For the strict inequality, at $\lambda=0$ the solution is $u_{f,l}=r^l u_0$ and the resolvent diagonal is strictly increasing in $\lambda$. As $\lambda>(1-r)^2=r^2$, the root equation now gives $r u_{s,1}/u_0<0$.

Normalize the slow tip to one. Since $S_{N-1}/S_N<0$, interlacing and the sine representation imply

$$
j\pi<N\theta+\psi(\theta)<j\pi+\theta .
\tag{3}
$$

In particular $u_0=S_N=O(1)$ and $\|u_f\|_2=O(1)$ uniformly in this band. For fixed $j$, $N\theta\to j\pi$ and

$$
N^2(\lambda_j-(1-r)^2)\to r j^2\pi^2,\qquad
N^{-3}\sum_{k=0}^{N-1}S_k(\theta)^2\to\frac{(1-r)^2}{2j^2\pi^2}.
$$

The second limit is a Riemann sum using $S_k=|e^{i\theta}-r|\sin(k\theta+\psi)/\sin\theta$. Throughout the band the same sum is bounded below by a constant times $N^3/j^2$. Indeed $\theta\asymp j/N$ by (3) and bounded $\psi'$, and the sine-square sum is at least $N/2-1/(2\sin\theta)$ by the geometric series. Its lower bound is a positive fraction of $N$ since the smallest angle has $N\sin\theta\to\pi$.

### Gibbs projections and the tail

The squared equilibrium norm of this unnormalized eigenfunction is

$$
\|\phi\|_\pi^2=(u_0^2+\sum u_{s,l}^2+b\sum u_{f,l}^2)/Z_N(y_f).
$$

The initial expectation multiplied by $r^N$ gets a vanishing contribution from the root and fast arm. For the fast arm, the terms with deficit $k$ are bounded by a constant times $(r/Q)^k|u_{f,N-k}|$, and $u_{f,N-k}\to0$ at fixed $k$. To see this, expand the inverse of $B_N-\lambda/4$ as a geometric series in $I-(B_N-\lambda/4)/3$. Its norm is bounded strictly below one uniformly and the first $N-k-1$ powers have zero $(N-k,1)$ entry by tridiagonality.

For the slow arm $|S_k|\le 2k+1$, and at any fixed $j,k$ its limit is $1+(1-r)k$. Consequently

$$
r^N\mathbb E_y\phi\to p(y)(1-1/Q)\sum_{k\ge0}(r/Q)^k(1+(1-r)k)=A(y).
$$

These scaled expectations are uniformly bounded across the band. By reversibility, $D_N$ is the sum of $e^{-2\lambda_j t}(\mathbb E_y\phi_j)^2/\|\phi_j\|_\pi^2$ over all positive rates. The limits just proved give each summand of (2). After scaling, for $s\ge\tau$ the terms of sufficiently large index in the low band are bounded by $C j^2 e^{-c_1\tau j^2}$ using (3) and $1-\cos\theta\asymp\theta^2$. Outside that band the gap above $\lambda_1$ is bounded away from zero and $r^{2N} D_N(0,y)$ is bounded by the reciprocal of the minimum equilibrium weight times $r^{2N}$ on the lumped space. The entire omitted part therefore vanishes uniformly. At fixed $j>1$ exponential convergence in the displayed formula is uniform over $s\ge\tau$ because the scaled rate difference tends to a strictly positive number. This proves (2).

## 3. A size-independent onset bound

In fact whenever $A(y_2)>A(y_1)$, there is a finite $T$ depending on this pair but independent of size such that $D_N(t,y_2)>D_N(t,y_1)$ for every $t\ge T$ and all sufficiently large $N$. This strengthens the ranking obtained from the diffusive-time profile. The argument needs the **whole band**, since the first mode alone has scaled mass of order $N^{-3}$.

For low modes with slow tip normalized to one we have, uniformly for $0<\theta\le\eta\le\theta_0$,

$$
r^N\mathbb E_y\phi=
p(y)(1-1/Q)\sum_{k=0}^{\infty}(r/Q)^k S_k(\theta)+o_N(1).
$$

Indeed all bounds used for the initial projections, including the fast-arm inverse decay and $|S_k|\le 2k+1$, are uniform on this band. The series is continuous down to zero and its weighted value there is $A(y)$. As both limiting amplitudes are positive we can choose fixed $\eta>0$ small enough, then $N$ large enough, to ensure that the difference of the two squared scaled expectations exceeds a fixed $c_2>0$ on **every** mode in the band.

On the smaller interval $[\eta/4,\eta/2]$ there are at least $c_3N$ eigenangles for large $N$ by the Dirichlet phase count and interlacing. The squared equilibrium norm of each tip-normalized eigenfunction there is at most $c_4N$, since the denominator $\sin\theta$ stays bounded away from zero. Thus this interval contributes at least $c_2c_3 e^{-2\lambda(\eta/2)t}/c_4$ to $r^{2N}(D_N(t,y_2)-D_N(t,y_1))$. All the other low modes through $\eta$ contribute nonnegatively. The negative contribution from outside the band is at worst $-C e^{-2\lambda(\eta)t}$ by the uniform bound on the scaled initial distances. Since $\lambda(\eta)>\lambda(\eta/2)$ a fixed $T$ suffices. This gives existence and does not estimate the smallest such time.

## 4. Comparisons in the same bath

| $y$ | Limit of $T_N/N$ | $A(y)$ |
|---|---:|---:|
| $3/5$ | $527/912$ | $125/392$ |
| $4/5$ | $94/189$ | $375/847$ |
| $19/20$ | $12953/29718$ | $33000/80899$ |

The middle start reaches the phase sooner than the coolest start and lies farther from equilibrium late. The hottest reaches it sooner than the middle one and lies closer late. This is a comparison of means and chi-square distances for sufficiently large finite chains. It does not assert first-passage stochastic dominance or a result for unconstrained one-dimensional interactions.

[check.py](check.py) checks the table exactly and independently diagonalizes finite tridiagonal matrices for an auxiliary profile check using NumPy and SciPy. See [output](check_output.txt) and [record](log.md).

## Reproduce the checks

From this folder run `python -B -X utf8 check.py` using Python 3 with numpy, scipy. Compare with [check_output.txt](check_output.txt).
