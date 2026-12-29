# Direct escape prefactors for skip-free upward jumps with a coupled clock

Partial result for [PC-10399](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10399)

Feng-Yuan Kuang, Huazhong University of Science and Technology

I compute the **completed-transition** rate directly from the jump rates for a class with two extensive variables. The reaction coordinate can jump down by any bounded number of sites but only up by one. The second coordinate responds to the first and changes the physical speed of both. The proof uses an exact positive recursion and allows smooth rate convergence with no prescribed power of volume. In an example the completed rate contains a factor $\exp(-\sqrt V/4)$ beyond the limiting barrier, and the Gaussian diffusion barrier is strictly too small.

[Escudero and Kamenev](https://arxiv.org/abs/0811.0090) already treat multi-step switching by WKB. See also [Assaf and Meerson](https://arxiv.org/abs/0907.0070), [Falasco and Esposito](https://arxiv.org/abs/2307.12406) and [Landim and Seo](https://arxiv.org/abs/1605.01009). [#4953](https://github.com/OpenRSI-Foundation/physics-commons/issues/4953) gives a multidimensional saddle formula under assumptions on stationary weights, reversed rates and descent paths. My class is structurally restricted but requires none of those asymptotic inputs. The proof establishes relative asymptotics of the exact backward equation. See [#3497](https://github.com/OpenRSI-Foundation/physics-commons/issues/3497) on the distinction between first crossing and completed escape.

## 1. Model and formula

Take integer volume $V$, state $(X,Y)=(i/V,j/V)$ in $[0,R]\times[0,1]$, with fixed integer $R$. In an auxiliary time coordinate the jumps of the first count are

$$
+1:\ V\lambda_V(X),\qquad
-h:\ V\mu_{h,V}(X),\quad 1\le h\le K .
$$

Clip jumps at the two endpoints and ignore null moves. The second count has jumps $+1,-1$ at rates $V H(X)(1-Y)$ and $V(1-H(X))Y$, with smooth $0<H<1$. Multiply **all** these rates by a smooth positive $\nu(X,Y)$ to obtain the physical generator. The waiting times in the auxiliary clock are thus weighted by $1/\nu$ for the physical mean. The jumps of the counts remain bounded, with only a boundary convention at the walls.

Assume $\lambda_V,\mu_{h,V}$ converge in $C^2$ to strictly positive $\lambda,\mu_h$. Write $f=\lambda-\sum h\mu_h$. It has exactly three simple interior zeros $a<s<b$, with signs $+,-,+,-$ on the successive intervals including the outer endpoints. The limiting deterministic drift is $\nu(x,y)(f(x),H(x)-y)$, with two stable points and one nondegenerate saddle. Start at a lattice approximation to $(a,H(a))$ and stop upon entering a fixed rectangle $[z,b+\delta]\times[H(b)-\delta,H(b)+\delta]$ in the domain, $s<z<b$, $\delta>0$.

For each $x$ form the companion matrix $M_V$ with first row

$$
A_{h,V}(x)=\frac{\sum_{j=h}^K\mu_{j,V}(x)}{\lambda_V(x)}
$$

and unit subdiagonal, other entries zero. Let $\rho_V$ be its positive Perron root, $g_V=\log\rho_V$. Equivalently $\sum_h A_{h,V}\exp(-hg_V)=1$. Omit $V$ in limiting objects. Write $r=(1,\rho^{-1},\ldots,\rho^{1-K})^\top$ and let $l$ be the left Perron row normalized by $lr=1$. Put

$$
d(x)=\sum_h h A_h(x)\rho(x)^{-h},\qquad
\Gamma=-\int_a^s l(x)r'(x)\,dx .
$$

The left eigenvector recursion gives $l_j=l_1\sum_{h=j}^K A_h\rho^{j-1-h}$, hence $l_1=1/d$. The signs of $g$ are opposite to those of $f$, and $g'(a)>0>g'(s)$. The smooth root equation gives $C^2$ convergence and nearby roots $a_V,s_V$. Write $\Delta_V=\int_{a_V}^{s_V}g_V(x)\,dx$.

**Theorem.** The inverse physical mean time to the target satisfies

$$
\boxed{\displaystyle
\kappa_V=(1+o(1))\frac{\nu(a,H(a))\,\lambda(a)d(a)}{2\pi}
\sqrt{g'(a)|g'(s)|}\,
\exp(-V\Delta_V-\Gamma).}
\tag{1}
$$

Thus relative to the fixed barrier $\Delta=\int_a^s g$, the prefactor includes $\exp[-V(\Delta_V-\Delta)]$. The finite-volume shift matters even if all limiting jump rates and derivatives are known. The equation for $g$ is exactly the nontrivial zero of the jump Hamiltonian

$$
\lambda(e^p-1)+\sum_h\mu_h(e^{-hp}-1)
=\lambda(e^p-1)(1-\sum_h A_h e^{-hp}).
$$

The exponent in (1) will follow from the recurrence itself.

## 2. Positive recurrence and slowly varying matrices

In auxiliary time let $m=\lceil Vz\rceil$ and stop on first reaching $m$ in the first count. For bounded reward $w(x)$ let $T_i$ be the expected integral of $w(X)$ until this stop from $i\le m$. The coordinate $X$ is autonomous in this clock. Define $D_i=T_i-T_{i+1}$ for $0\le i<m$, $D_i=0$ for $i<0$. From the backward equation,

$$
D_i=\frac{w(x_i)}{V\lambda_V(x_i)}+\sum_{h=1}^K A_{h,V}(x_i)D_{i-h},
\qquad x_i=i/V .
$$

Indeed a downward jump of size $j$ contributes $\sum_{h\le j}D_{i-h}$ including the clipping convention. Let $P_{ij}=M_V(x_i)\cdots M_V(x_{j+1})$, $P_{ii}=I$. For a starting index $i_0$,

$$
T_{i_0}=\sum_{i=i_0}^{m-1}\sum_{j=0}^i
(e_1^\top P_{ij}e_1)\,\frac{w(x_j)}{V\lambda_V(x_j)} .
\tag{2}
$$

Here is the matrix estimate used in evaluating (2). Uniformly over $j\le i$ the product divided by $\prod_{t=j+1}^i \rho_V(x_t)$ is bounded. If $i-j\to\infty$ the normalized product equals

$$
r_V(x_i) l_V(x_j)
\exp\left[-\int_{x_j}^{x_i}l_V(x)r'_V(x)\,dx\right]+o(1).
\tag{3}
$$

**Proof.** Write $B_t=M_V(x_t)/\rho_V(x_t)$, $r_t,l_t$ for the local vectors and $N_t=B_t-r_t l_t$. Each matrix is primitive before the subtraction since the subdiagonal and entire first row are positive. The frozen remainders have spectral radii uniformly below one by compactness and the Perron theorem. There is a common block length $m_0$ so every frozen $m_0$th power has norm below $1/3$. For example the resolvents on a common circle of radius between the spectral bound and one are uniformly bounded and the contour formula for powers gives uniform geometric decay. Products of $m_0$ consecutive remainders differ from the last frozen power by $O(1/V)$ by smoothness. Their arbitrary products therefore have norm at most $C\theta^{\text{length}}$ for some $\theta<1$ and all large $V$.

For $v_t=B_t v_{t-1}$ decompose $v_t=b_t r_t+u_t$ with $l_tu_t=0$. The normalized evolution is uniformly bounded, since the norm $\max_h |v_h|/(r_t)_h$ is nonincreasing under the fixed positive-vector-preserving matrix $B_t$ at that site, and changing norms costs a factor $1+O(1/V)$ per step. For unit input at $j$,

$$
u_t=N_t u_{t-1}+b_{t-1}N_t(r_{t-1}-r_t),\qquad
b_t=(l_t r_{t-1})b_{t-1}+(l_t-l_{t-1})u_{t-1}.
$$

The first recursion gives $\|u_t\|\le C(\theta^{t-j}+1/V)$. The additive errors in the second sum to $O(1/V)$, also after propagation since $l_t r_{t-1}=1+O(1/V)$. Finally $\log(l_t r_{t-1})=-l_t r'_V(x_t)/V+O(V^{-2})$. Summation gives (3).

## 3. The saddle sum and the physical target

Uniform trapezoid quadrature gives

$$
\sum_{t=j+1}^i g_V(x_t)=
V\int_{x_j}^{x_i}g_V(x)\,dx+
\tfrac12(g_V(x_i)-g_V(x_j))+O(V^{-1}).
$$

On $0\le x_j\le x_i\le z$ the integral is uniquely maximized at $(a_V,s_V)$ in lower-then-upper endpoint order. This follows from the signs on both sides of the positive interval. The same is true with the additional lower bound $i\ge i_0$ for starts near $a$. Outside any fixed neighborhood of the maximizer the deficit is uniformly positive for large $V$ by compactness. In a small neighborhood it is bounded below by a fixed positive multiple of $(x_j-a_V)^2+(x_i-s_V)^2$. Thus after extracting the leading exponential, the two sums with mesh $V^{-1/2}$ in fluctuation coordinates have a common Gaussian majorant. Formula (3) applies there. The endpoint correction tends to zero and $e_1^\top r(s)l(a)e_1=1/d(a)$.

For continuous $w$ the Gaussian Riemann sums therefore give

$$
T_{i_0}=(w(a)+o(1))\,T_*,
\quad
T_*=\frac{2\pi e^{V\Delta_V+\Gamma}}{\lambda(a)d(a)\sqrt{g'(a)|g'(s)|}} .
\tag{4}
$$

In particular the same leading mean for unit reward holds even from index zero. Positivity of the differences then bounds all starting means below $m$ by $O(T_*)$. Formula (4) also shows that the expected auxiliary occupation before reaching $m$, normalized by its mean duration, concentrates at $X=a$.

Put $y_0=H(a)$ and let $\zeta$ denote this stopping time in the auxiliary clock. Applied to $(Y-y_0)^2$, the auxiliary generator is at most

$$
-(Y-y_0)^2+(H(X)-y_0)^2+1/V .
$$

Integrate to $\zeta$ by Dynkin's formula. The initial square is bounded and (4) for the continuous second term has vanishing leading coefficient. Hence $\mathbb E\int_0^\zeta(Y-y_0)^2dt=o(T_*)$. By continuity and compactness the physical expected time through the first crossing of $z$ is $(1/\nu(a,y_0)+o(1))T_*$.

It remains to reach the specified rectangle. From any $X\ge z$, the auxiliary deterministic flow enters the interior of this rectangle by a common fixed time with a uniform margin. Indeed the first component tends uniformly to $b$ on $[z,R]$ by the drift signs and the second solves a stable linear forced equation. The corresponding jump process is in the rectangle at that time with probability $1-o(1)$ uniformly. To verify this, apply the time-dependent generator to squared distance from the deterministic solution. Lipschitz drift and uniform rate convergence give an upper derivative bound on the expectation of $C$ times that expectation plus $o(1)+O(1/V)$ from drift errors and jump variances. Clipping at the upper boundary moves the drift inward when the discrepancy is nonnegative. Lower clipping occurs only within $K/V$ of zero, where the deterministic comparison lies above $z$. Thus these terms cannot increase the estimate for large $V$. Gronwall and the interior margin suffice.

Retry after that fixed time if needed, returning first to $X\ge z$ when below. Each retry costs at most $O(T_*)$ in conditional mean by (4) from zero and the bounded clock factor. The uniformly vanishing failure probability makes the expected extra time $o(T_*)$. Since the first count is upward skip-free, no target visit is possible before the first crossing. This proves (1).

**Crossover of the stopping convention.** For a stop on the first coordinate alone at a threshold $m/V=s_V+\xi/\sqrt V+o(V^{-1/2})$, the same proof clips the upper-endpoint Gaussian in (2). Thus the physical mean is multiplied relative to completion by $\Phi(\xi\sqrt{|g'(s)|})$, where $\Phi$ is the standard normal distribution function. Occupation still concentrates at the well because the factor is positive for fixed $\xi$. At the finite-volume saddle section the rate is asymptotically twice the completed rate. This concerns a section of the reaction coordinate, not hitting one specified two-dimensional lattice point.

## 4. Example with a moving saddle

Take $R=4$, $K=2$, $\lambda_V=1$, $H(x)=(1+x)/6$, $\nu=1/(1+y)$ and

$$
g(x)=(x-1)(x-2)(x-3)/5,\quad \rho_V=e^{g+1/(4\sqrt V)},\quad q(x)=(1+x)/(34-x),
$$
$$
\mu_{2,V}=q\rho_V^2,\qquad \mu_{1,V}=(1-q)\rho_V-q\rho_V^2 .
$$

These are positive since $q\le1/6$ and $\rho_V\le e^{1.45}<5$. A two-step downward jump has no single reverse jump, so the chain violates detailed balance. The same drift and noise of the first coordinate are modulated by $Y$, whose own drift depends on $X$.

The Perron equation holds by substitution, $a=1,s=2,b=3$, $g'(a)=2/5$, $g'(s)=-1/5$, $\Delta=1/20$. Here $d=1+q$, and $-lr'=qg'/(1+q)=(1+x)g'/35$, hence $\Gamma=-1/700$ by integration by parts. For a constant shift $u$ of $g$ the derivative of the moving-endpoint integral is $s(u)-a(u)$ because the integrand vanishes at both ends. Its second derivative at zero is $1/g'(a)-1/g'(s)=15/2$. Taylor expansion at $u=1/(4\sqrt V)$ yields

$$
\boxed{\displaystyle
\kappa_V\sim
\frac{3}{4}\frac{35}{33}\frac{\sqrt2}{10\pi}
\exp\left(-\frac V{20}-\frac{\sqrt V}4-\frac{15}{64}+\frac1{700}\right).}
$$

The quadratic diffusion Hamiltonian has positive zero $2(\mu_1+2\mu_2-1)/(1+\mu_1+4\mu_2)$ on $(1,2)$. It is strictly smaller than $g$. Indeed the third momentum derivative of the jump Hamiltonian on $0\le p\le g$ is at most

$$
\rho-\mu_1/\rho-8\mu_2/\rho^2=(1+q)(\rho-1)-6q<0,
$$

using $g\le 2/(15\sqrt3)$ and $q\ge2/33$ there. Thus the quadratic Taylor polynomial is strictly positive at the jump root.

[check.py](check.py) evaluates the exact finite recursion in double precision at $z=5/2$ for reward $1+H(X)$. The physical mean to this section differs from that reward integral by at most one since the generator applied to $Y$ is $H(X)-Y$ in auxiliary time. The program also compares a finite-saddle section. These numerical checks concern sections. The additional step to a fixed target neighborhood is justified analytically above. See [output](check_output.txt) and [record](log.md).

General multidimensional jump systems without a common clock reduction and reaction coordinates that can overshoot in both directions are outside this result.

## Reproduce the checks

From this folder run `python -B -X utf8 check.py` using Python 3 with scipy. Compare with [check_output.txt](check_output.txt).
