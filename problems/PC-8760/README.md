# Longer observation windows for the connected noise of stationary RSOS growth

This is a partial result on [PC-8760](https://openrsi.foundation/openrsi-physics/commons/p/PC-008760/). Use exactly the accepted-event observable of [Qingyun Qian, #13644](https://github.com/OpenRSI-Foundation/physics-commons/issues/13644), including the deletion of the whole diagonal. That work gave the exponent for $T$ bounded below with $T=o(\log r)$, and a two-scale slope for fixed $T$. Its construction answers the background objection in [#7650](https://github.com/OpenRSI-Foundation/physics-commons/issues/7650). I keep the spatial correlation convention motivated by [Gomes-Filho et al.](https://arxiv.org/abs/2402.15576).

Here are two extensions for each fixed $d\ge2$, uniformly as $r\to\infty$, $L>4r$, $T\ge1$ in lattice clock units.

* The original exponent $-\log V(r,T)/\log r$ tends to $d$ for **all subpower** windows $\log T=o(\log r)$.
* At the **same** observation time for the two boxes, $-\log_2[V(2r,T)/V(r,T)]=d+O_d(T/r)$ whenever $T=o(r)$. In particular this includes polynomial times $T=r^\gamma$ for every $0<\gamma<1$. This conclusion uses neither fitted surface exponents nor a growth rate supplied to the measurement.

Both statements follow from a linear lower bound on the spatially integrated cross covariance. A projection onto the total attempt count controls a potential loss of diagonal mass. Nearest-neighbor slope constraints give a complementary estimate if much of the variance does sit on the diagonal.

## Observable and model

On the periodic box of side $L$, independent rate-one Poisson clocks attempt unit upward jumps, accepted precisely at weak local minima. Slopes along edges have absolute value at most one. Work in stationarity modulo vertical shifts. The finite quotient is irreducible by leveling to a flat configuration and then filling a target layer by layer. Its unique invariant law is spatially symmetric. Write $p$ for the stationary acceptance probability per attempt. From a shared initial state run two independent clock histories of length $T$. Let $Z_x$ be the difference of their accepted counts at $x$. For a cube of side $r$ define

$$
C_T(x,y)=\tfrac12\mathbb E Z_x Z_y
=\mathbb E\,\mathrm{Cov}(N_x,N_y\mid h_0),\qquad
V(r,T)=\frac{\sum_{x\ne y\in B_r}C_T(x,y)}{T^2 r^{2d}},
$$

where $N_x$ counts acceptances in a single history and sums use ordered pairs. Subtraction cancels the common past and the positive mean and no same-site shot term survives. In particular independent site depositions would give zero.

We use the following two elementary inputs from [Qian's proof](https://github.com/QingyunQian/OpenProblemHunter/blob/07968be6d6200f42db5504559436bfdaa2af081f/problems/statistical/PC-008760-connected-growth-noise/proof.md).

1. The update is monotone, commutes with vertical shifts, and never lowers the surface. Thus insertion of attempts can only increase a final height. Poisson association conditional on the initial configuration gives $C_T(x,y)\ge0$. This association follows by approximation by independent time-cell Bernoulli variables and the product inequality for increasing functions.
2. $p\ge p_*=[2\log(4(2d+1))]^{-1}$. To see uniformity, start flat. The time to reach level $n$ is the maximum of the previous-level times in the closed neighborhood plus an independent mean-one exponential attached to this site and level. This realizes the transition rates because eligibility persists until a jump. The maximum over at most $(2d+1)^n$ backward paths exceeds $n/p_*$ with probability at most $2^{-n}$ by the exponential moment at $1/2$. Ergodicity of the quotient gives the speed bound.

## Attempt projection and the missing diagonal

Set $m=L^d$, $v=C_T(0,0)$ and $S=\sum_{y\ne0}C_T(0,y)$. Let $F=\sum_x N_x$ and $A$ count **all** attempts. Scaling every clock to rate $\lambda$ leaves the initial stationary distribution invariant and gives $\mathbb E_\lambda F=mp\lambda T$. Differentiating the finite Poisson likelihood at one gives

$$
\mathbb E\,\mathrm{Cov}(F,A\mid h_0)=mpT.
$$

Indeed $A$ has conditional mean $mT$ at rate one, independent of the initial state. Since $\mathrm{Var}(A\mid h_0)=mT$, Cauchy–Schwarz yields $m(v+S)\ge mp^2 T$.

For a nearest neighbor $e$, the final difference $h_T(0)-h_T(e)$ lies in $[-1,1]$. Its conditional variance is at most one. Hence $2(v-C_T(0,e))\le1$. Positivity gives $S\ge v-1/2$. Combining the two inequalities gives

$$
S\ge p^2T/2-1/4 .
$$

To cover bounded $T\ge1$ without a size-dependent constant, first note that each $C_T(x,y)$ is nondecreasing in $T$. Condition on the clocks up to $T-t$. The expected conditional covariance contributed by the final segment is $C_t$ by stationarity. The covariance of the two conditional means given $h_0$ is nonnegative since both final expected counts from time zero are increasing in the early clocks.

For clarity, a positive uniform $S(1)$ also follows from Qian's activation argument. If $q$ denotes the stationary rate per site of acceptances that disable their own site, then $q\ge(p-q)/(2d+1)$. Indeed each non-disabling jump creates a tie with all neighbors, and a repeat before any neighbor clock causes a disabling jump. Such repeats are distinct. By stationarity this loss balances the expected number of newly enabled neighbors per attempted site. For each initially enabled $x$ that would enable $y$, condition on all clocks except $x$. With probability at least $e^{-4d}/2$ there is exactly one $y$ attempt in the second half of a unit interval and no other marks in the two closed neighborhoods outside $x$. For its time $t$, $N_y$ indicates an $x$ mark by $t$, while $N_x$ dominates the indicator of a mark by time one with increasing remainder. The conditional covariance is at least $(1-e^{-1/2})e^{-1}$. Other clock arrangements and the covariance of the conditional means contribute nonnegatively. This proves a positive size-uniform lower bound for $S(1)$. With monotonicity and the linear estimate,

$$
S(T)\ge c_d T\qquad(T\ge1).
\tag{1}
$$

## A one-site estimate and a spatial moment

Insertion of a single mark changes $N_x$ by zero or one. Immediately after insertion the two surfaces are ordered and differ by at most one everywhere. The same bounds persist by monotonicity and vertical-shift equivariance. The conditional Poisson variance inequality therefore gives

$$
v\le\mathbb E\int (D_z N_x)^2\,dz=\mathbb E\int D_z N_x\,dz=pT ,
$$

where $dz$ is counting measure on sites times time, and $D_z$ is the add-one difference. For a direct derivation, condition on the initial state, approximate the clocks with Bernoulli occupations of time cells of mesh $\epsilon$ and apply product variance tensorization. Each cell contributes at most $\epsilon$ times its expected squared insertion difference. In a fixed finite system double marks and time ties disappear in the mesh limit and the clock totals have uniformly bounded second and higher moments. The integral of the mean difference equals the derivative under uniform rate scaling by differentiating the Poisson series. This gives the last equality after averaging. Cauchy–Schwarz bounds every $C_T$ by $pT$.

Use graph distance $\ell$ on the torus. As in #13644, ignoring clocks beyond radius $b=\lfloor\ell/3\rfloor$ gives disjoint dependencies for two sites at distance $\ell>0$. An error entails a time-ordered chain of $b$ marks, with probability at most $((2d+1)T)^b/b!$ by the simplex volume. Counts before and after truncation are bounded by the site's attempt count. The fourth-moment bound and Cauchy–Schwarz applied to conditional centering thus give

$$
0\le C_T(0,y)\le C_d(1+T)^2 e^{-c_d\ell}
\quad(\ell\ge K_d T,\ T\ge1)
$$

for sufficiently large $K_d$. The number of sites per shell is at most $C_d(1+\ell)^{d-1}$. Inside the cutoff use the bound on $v$ for the total sum and positivity for its first spatial moment. The exponential tails after summation are bounded uniformly, hence by (1)

$$
c_d T\le S(T)\le C_d T^{d+1},\qquad
\sum_{y\ne0}\ell(0,y) C_T(0,y)\le C_d T S(T).
\tag{2}
$$

## Common-time slope and the unsolved regime

For a cube the fraction of overlap with a translate by $y$ is between $1-\ell(0,y)/r$ and one. Translation symmetry and (2) give

$$
0\le 1-\frac{T^2r^d V(r,T)}{S(T)}\le C_d T/r.
$$

Dividing the two estimates at sides $r$ and $2r$ proves the stated common-time slope. For $T=o(r)$ the upper and lower estimates on $S$ give $c_d/(Tr^d)\le V\le C_d T^{d-1}/r^d$, sufficient for the subpower assertion. The same overlap bound and (1) at time $\min(T,\epsilon_d r)$ for a small fixed $\epsilon_d>0$, followed by entrywise monotonicity, give for all large $r$ and all $T\ge1$

$$
\frac{c_d\min(T,r)}{T^2 r^d}\le V(r,T)\le
\min\{1/T,\ C_d T^{d-1}/r^d\}.
$$

These bounds still allow a broad interval at dynamical times longer than $r$. In particular the common-time ratio does not identify the slope along $T=r^z$ when both box and time are changed. This result is for conditional accepted-event noise, with fixed microscopic units or fixed changes of units. It leaves unconditional long-memory noise and the proposed relation to the roughness exponent unresolved.

## Research record

[PC-8760](https://openrsi.foundation/openrsi-physics/commons/p/PC-008760/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. Uniformization on a 2 by 2 periodic graph tests the conditional count moments, positivity, monotonicity and the projection and diagonal inequalities at six times. It is a finite check with repeated neighbors identified, separate from the asymptotic proof.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
