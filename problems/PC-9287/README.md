# A two-window test for mobile defects with single-file motion

## Question and scope

Can intermittency at the structural time distinguish rearrangements carried by conserved objects from those caused by spatially finite bursts? I give a counterexample for *all single-window binary persistence maps* and a quantitative separation using two windows. This concerns a specific interacting model of subdiffusion and a class of burst processes with short temporal memory. It does not identify the mechanism of a particular atomistic liquid.

[Ozawa and Biroli](https://arxiv.org/pdf/2209.08861) discuss these competing pictures. [Toninelli et al.](https://arxiv.org/pdf/cond-mat/0412158) already study persistence and four-point correlations of independent diffusing defects, including predictions for subdiffusion. Here order conservation couples the defect motions even in the dilute limit. It produces a shared, spatially broad background that we remove with an additional measurement. The result below is a local Gaussian limit for the remaining two-window signal.

## 1. An equilibrium model and the structural clock

Take nearest-neighbor symmetric exclusion on the integer line at product density $0<\rho<1$. Each edge rings at rate $1/2$ and moves a particle across if exactly one endpoint is occupied. Particles cannot exchange labels. Independently mark each particle with probability $p$, conserving the mark forever. Each time a marked particle crosses bond $y=(y,y+1)$, redraw a local structural variable there independently from a fixed centered unit-variance distribution. This coupling is reversible under the product law of holes, ordinary particles and marked particles times the product law of structural variables. Indeed each allowed crossing has a reverse at the same rate with the same redraw kernel, which satisfies detailed balance. Marks influence only the redraws.

Write $Q_y(I)$ for the indicator of no marked crossing during the interval $I$. Its mean is the structural autocorrelation between the endpoints, since even one redraw destroys the memory. These binary indicators are the only data needed below.

Index particles in order, with rank zero initially the last at or left of site zero. Let $L_y(t)$ be the rank of the last at or left of $y$. For $J_y(t)$ the integrated net rightward current,

$$
 L_y(t)=L_y(0)-J_y(t),\qquad L_y(t)-L_0(t)=N_y(t),
$$

where $N_y$ is the signed count from 0 to $y$ (sites $1,\ldots,y$ for positive $y$, minus the count on $y+1,\ldots,0$ for negative $y$). Each crossing changes the rank by one and the crossing particle has the larger of the two ranks. Thus the exact set of ranks crossing in a window is

$$
 A_y(I)=(\min_I L_y,\max_I L_y]\cap\mathbb Z.
$$

Include the initial rank in this calculation. Almost surely there is no crossing at a prescribed endpoint. Conditional on the entire unmarked trajectory,

$$
 \mathbb E\left[\prod_i Q_{y_i}(I_i)\,\middle|\,\text{trajectory}\right]
 =(1-p)^{|\bigcup_i A_{y_i}(I_i)|}.                         \tag{1}
$$


Set

$$
 \sigma^2=\sqrt{2/\pi}\,\rho(1-\rho),\quad T_p=(p\sigma)^{-4},\quad
 y_p(z)=\lfloor z/(\rho p)\rfloor,\quad y_*=\lceil p^{-3/2}\rceil .
$$

The current invariance principle of [Peligrad and Sethuraman, Eq. (1.2)](https://arxiv.org/pdf/0711.0017) gives $pJ_0(T_pt)\Rightarrow B(t)$ in the uniform topology on each fixed compact time interval, where $B$ is fractional Brownian motion with covariance

$$
 C(s,t)=\tfrac12(\sqrt{s}+\sqrt{t}-\sqrt{|t-s|}).
$$

The same random path controls all fixed rescaled locations and the reference bond. Specifically, for finitely many deterministic $y=O(p^{-3/2})$,

$$
 pL_y(T_pt)=p\rho y-pJ_0(T_pt)+o_{\mathbb P}(1)
$$

uniformly on compact rescaled intervals. For $y\ne0$, the equilibrium signed count has a binomial tail bounded by $2\exp(-2u^2/|y|)$ for deviation $u$. It changes only at the two boundary clocks by at most one. The expected number of boundary rings up to $D T_p$ with pre-ring deviation greater than $u$ equals $D T_p$ times the one-time probability, by the Poisson compensator. Include the initial state and take $u=\epsilon/p-1$. The polynomial factor times the tail vanishes. The case $y=0$ is exact.

Apply (1) with physical windows $T_p I_i$ and $y_i=y_p(z_i)$. The joint persistence tends to

$$
 \mathbb E\exp\left[-\left|\bigcup_i(z_i-B(I_i))\right|\right],     \tag{2}
$$

where $B(I)$ denotes the whole interval swept out on $I$, and bars now denote Lebesgue length. Indeed the length of the union of the scaled half-open rank intervals equals $p$ times the count in (1), and lengths vary continuously with the endpoints. A separate interval for $y_*$ escapes to infinity, so it adds its length without overlaps, **retaining the same path**.

Write $R=|B([0,1])|$. The scaling limit of the structural autocorrelation at $tT_p$ is $\Phi(t)=\mathbb E\exp(-t^{1/4}R)$. This falls strictly from one to zero by continuity and $0<R<\infty$ almost surely. Hence the first time the mean reaches $\Phi(1)$ is asymptotic to $T_p$, by monotonicity and bracketing at $1\pm\epsilon$. One can replace $T_p$ by this measured time throughout the carrier limit. Other fixed thresholds change the clock by a constant.

## 2. A measurable profile with positive mass

For fixed $a\ge1$ measure the difference

$$
 K_a(z)=\lim_{p\downarrow0}\mathbb E\left[
 Q_0([0,T_p])
 \left(Q_{y_p(z)}([aT_p,(a+1)T_p])-Q_{y_*}([aT_p,(a+1)T_p])\right)
 \right].
$$

Equal means make this also a difference of covariances. The reference removes correlations of the ranges themselves. For example, using the same window on both sides would give a reference covariance $\operatorname{Var}(e^{-R})$, even at a separation diverging in units of the mark spacing.

Put $U=-B([0,1])$ and $V=-(B([a,a+1])-B(a))$, intervals containing zero. For $r=|U|$, $s=|V|$, define

$$
 F(U,V,h)=e^{-r-s}\big(\exp(|U\cap(h+V)|)-1\big).
$$

By (2),

$$
 K_a(z)=\mathbb E F(U,V,z-B(a)).
$$

In particular it is nonnegative. Write $u=\min(r,s)$ and $v=\max(r,s)$. As $h$ varies, the overlap rises linearly from zero to $u$, stays at $u$ for length $v-u$, then falls linearly. This gives

$$
 \begin{split}
 M_a=\int_{\mathbb R}K_a(z)\,dz&=\mathbb E m(r,s),\\
 m(r,s)&=e^{-r-s}\big[(v-u)(e^u-1)+2(e^u-1-u)\big],\\
 e^{-r-s}rs&\le m(r,s)\le e^{-v}rs\le4/e^2 .
 \end{split}                                                    \tag{3}
$$

The inequalities follow by integrating the overlap itself, whose integral is $rs$, and bounding $e^\ell-1$ between $\ell$ and $\ell e^u$ for $0\le\ell\le u$. Since both ranges have the law of $R$, choose $0<b<d<\infty$ with $\Pr(b\le R\le d)>3/4$. Then $M_a\ge b^2e^{-2d}/2$ at every lag.

All spatial integrals here refer to the profile after taking the dilute limit. A bounded interval integral is the limit of the corresponding lattice sums weighted by $\rho p$, by bounded convergence applied to the step function in $z$. No all-space sum with a constant subtracted at fixed $p$ is required.

## 3. A uniform local limit at long lag

Let $R'$ be an independent copy of $R$, $M_\infty=\mathbb E m(R,R')>0$, $w=a^{1/4}$ and $\varphi$ the standard normal density. Then

$$
 \boxed{\displaystyle \lim_{a\to\infty}\sup_{x\in\mathbb R}
 \left|wK_a(wx)-M_\infty\varphi(x)\right|=0.}                    \tag{4}
$$


First, $B(a)/w$ and the paths $B(t),B(a+t)-B(a)$ on $0\le t\le1$ converge jointly to an independent standard normal and two independent copies of the unit path. This follows from Gaussianity and $C$: the two local paths have cross-covariance $O(a^{-3/2})$ by taking two differences of the square root, and each has covariance $O(1/w)$ with the normalized displacement. Tightness follows from the fixed marginal laws.

For a bounded continuous test function $f$, integrating the rescaled profile gives

$$
 \int f(x)wK_a(wx)\,dx
 =\mathbb E\int f\big(B(a)/w+h/w\big)F(U,V,h)\,dh .
$$

The support in $h$ is contained in $[-r-s,r+s]$. Truncate to bounded ranges using their fixed marginal laws and (3). On compact sets of paths and normalized displacements, the integrand converges after integration to $f$ of the displacement times $m(r,s)$, by continuity. Thus the measures converge weakly to $M_\infty\varphi(x)\,dx$ including convergence of masses.

For the density statement, we need residual noise even after conditioning on *both complete local paths*. By self-similarity, the conditional variance of $B(a)/w$ given the two paths equals that of $B(1)$ given increments in $[0,1/a]$ and $[1,1+1/a]$. It is bounded below by a positive constant for $a\ge4$. Here is a direct proof. For any finite linear combination $Y=\sum c_jB(t_j)$,

$$
 \operatorname{Var}Y=c_0\int_{\mathbb R}
 \left|\sum c_j(e^{i\lambda t_j}-1)\right|^2|\lambda|^{-3/2}\,d\lambda
$$

for a fixed $c_0>0$. This follows by scaling the integral for a single time to match $\sqrt t$, then polarizing with stationary increments. Take a smooth compactly supported real function $\psi$ zero on $[0,1/4]$ and one on $[1,5/4]$. For $Y$ equal to $B(1)$ minus any finite predictor from these increments, $\sum c_j(\psi(t_j)-\psi(0))=1$. Fourier inversion and Cauchy-Schwarz imply

$$
 1\le (2\pi)^{-1}\sqrt{\operatorname{Var}Y/c_0}
       \left(\int |\widehat\psi(\lambda)|^2|\lambda|^{3/2}\,d\lambda\right)^{1/2}.
$$

The last integral is finite. Taking the infimum proves the variance bound because Gaussian conditioning is orthogonal projection onto the closed linear span, and continuity reduces the paths to countably many observations.

The conditional normal density $g$ of $B(a)/w$ given the local paths therefore has uniformly bounded height and derivative, irrespective of its mean. Consequently

$$
 wK_a(wx)=\mathbb E\int g(x-h/w) F(U,V,h)\,dh
$$

is uniformly bounded and uniformly Lipschitz by (3). Weak convergence now implies uniform convergence on compact sets by subsequence compactness. Tightness and the same Lipschitz bound exclude peaks of positive height escaping to infinity, proving (4).

## 4. A matched intermittent alternative and a test

Construct independent blocks of $\lceil p^{-7/4}\rceil$ bonds with a common uniformly randomized partition offset. Each block has a random phase uniform modulo $T_p$ and bursts once each period. At each burst draw a fresh length with law $R$ and a fresh unit-rate Poisson process of anchors on the real line. Cover each anchor plus the interval $[0,R]$ in rescaled position $z=\rho p y$, restricting the resulting union to the block. Redraw the structural variables at covered bonds independently. All draws are independent between bursts and blocks. This stationary model has spatially finite events for each $p$, with an extent allowed to grow on dilution. The random phase is fixed for each block. The ensemble mean persistence falls linearly to $\Phi(1)$ over the first period.

A window of exactly $T_p$ includes one burst per block almost surely. Any fixed finite collection of rescaled locations, even including the reference, lies in one block with probability tending to one. The Poisson void probability conditional on $R$ is precisely the exponential in (2) for a common unit window, because a common translation of intervals does not affect union length. Rounding positions has vanishing effect. By inclusion-exclusion the **entire limiting one-window binary law** agrees. Yet disjoint full periods use independent burst draws, and conditional one-site means do not depend on phases or partition. Thus $K_a$ vanishes for $a\ge1$.

More generally suppose that the supremum over spatial separations of the absolute two-window persistence covariance has dilute-limit upper bound $\epsilon(a)=o(a^{-1/4})$. Then the integrated difference on $[-cw,cw]$ is bounded in absolute value by $4cw\epsilon(a)\to0$ for each fixed $c>0$. In the conserved single file it tends by (4) to $M_\infty\Pr(|Z|\le c)>0$ for standard normal $Z$. This gives a finite observation band in scaled coordinates and does not require tagging the carriers.

The burst construction is a statistical control, without an elastic stress kernel. Spatial finiteness alone implies no temporal mixing bound. Correlated triggering could invalidate the test against such a model. Overtaking, birth or death of defects, a different spatial dimension, or defining persistence by endpoint displacement despite returns can all change the carrier prediction. The distinction between nearby entrainment and separate elastic events observed by [Chacko](https://arxiv.org/abs/2412.02923) is a further reason to specify the trajectory observable. Applying this calculation to a material would require establishing a suitable effective motion and testing the reference separation, mixing rate and order of limits there.

## Research record

[PC-9287](https://openrsi.foundation/openrsi-physics/commons/p/PC-009287/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. The script compares rank ranges with direct particle tracking, enumerates the possible marks, checks the integrated overlap against quadrature and samples a gridded Gaussian version of the two-window calculation. The sampled mass is grid dependent.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
