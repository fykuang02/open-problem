# PC-91072 · The critical moment suffices for cone exponents above two

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091072/) · [Zhang and Cui, proposal #9480](https://github.com/OpenRSI-Foundation/physics-commons/issues/9480) · [Their strict-moment proof](https://github.com/DelicateNorman/cone-persistence/blob/acea1c7d2d63011416a204aac5a5ff029e456682/proof.md) · [Hoang and Raschel, vanishing drift](https://arxiv.org/abs/2612.30979)

**Partial theorem.** Under exactly the hypotheses of the question with $p>2$,
$$
 \Pr_{j,x}(\tau=\infty)\sim
 k(p)V(x)h(m_j),\qquad k(p)=\frac{2^{1-p}\pi^{d/2}}{\Gamma(p+d/2)}.
$$
There is no angular restriction. This includes families with no uniformly bounded moment of any order above $p$. I leave $p\le2$ open.

I use the Brownian normalization and two-block comparison of Zhang and Cui, Sections 4–11. Their proof takes three exponents strictly above $p$. Here the weight is critical. The two changes are a truncation estimate on exceptional events and allowing controlled growth of the weighted mass. It suffices to make its growth exponent smaller than the comparison exponent.

## 1. Brownian normalization

Suppress the row index for $j>0$ and write $m=m_j$. Let $f(y)$ be the probability of never leaving $C$ for Brownian motion with drift $m$ and covariance $\Sigma$ starting at $y$, extended by zero outside $C$. It is increasing in cone order, meaning $f(y+v)\ge f(y)$ for $v\in C$, by translating paths. Fix an interior unit vector $e$. For fixed $y\in C$,
$$
 f(y)\sim k(p)h(y)h(m).
 \tag{1}
$$
Here are the details needed for angular uniformity. Write $A=\Sigma^{-1/2}$. The path
$$
 (1-s)Ay+sAm+(1-s)B_{s/(1-s)},\qquad 0\le s<1,
$$
for standard Brownian $B$ extends to a unit-time bridge. By conic scaling $f(y)$ is its probability of staying in $AC$, the ratio of killed to free densities between the endpoints. This holds at each interior endpoint by the bridge law up to $1-\epsilon$ and the approximate identity as $\epsilon\downarrow0$.

Use [Bañuelos and Smits, Lemma 1](https://www.math.purdue.edu/~banuelos/Papers/cones.pdf). For $r=|Ay|,s=|Am|$ the killed kernel is
$$
 e^{-(r^2+s^2)/2}(rs)^{1-d/2}\sum_i
 I_{\nu_i}(rs)\phi_i(Ay/r)\phi_i(Am/s),
\quad \nu_i=\sqrt{\lambda_i+(d/2-1)^2}.
$$
The angular eigenfunctions are orthonormal, with $\phi_1=\phi$. On the fixed smooth spherical domain, iterating global Dirichlet $W^{2,q}$ estimates and Sobolev embedding to $q>d-1$ bounds the $C^1$ norms by a polynomial in $1+\lambda_i$. The Hopf lemma and compactness therefore give $|\phi_i|\le C(1+\lambda_i)^b\phi$ for some finite $b$. The first eigenvalue is simple, and domain comparison with the sphere gives $\lambda_i\ge c i^{2/(d-1)}-C$. The Bessel series has leading term $(rs/2)^{\nu_i}/\Gamma(1+\nu_i)$ with uniform relative error $O((rs)^2)$ for $rs<1$. Thus the sum above the first mode is relatively $o(1)$ uniformly in both endpoint directions, by the gap and the summable inverse gamma factor. Since $\nu_1=p+d/2-1$, division by the free kernel gives (1).

For real $n\ge1$ use
$$
 b_n=nm+\sqrt n\,e,\qquad F_n=f(b_n).
$$
Uniformly in $n$ and $a\ge1$, one has
$$
 F_{an}\le C_0 a^{p/2} F_n,\qquad
 f(nm+\sqrt n\,v)\le C F_n(1+|v|)^p.
 \tag{2}
$$
Indeed run Brownian motion from $b_n$ for $(a-1)n$ units and require the centered path from $\sqrt n\,e$ to stay in $C$ and finish in $\sqrt{an}(e+C)$. Its probability is at least $c a^{-p/2}$ for large $a$ by scaling to unit time and integrating the preceding kernel over a small ball around $3Ae$ from $Ae/\sqrt{a-1}$. The deterministic drift contribution is already in the cone and the endpoint dominates $b_{an}$. Monotonicity of $F$ covers bounded $a$ by comparison with a fixed large one. Taking $\sqrt a=C'(1+|v|)$ so $\sqrt a\, e-v\in C$ proves the second estimate. Also $1\le F_1/f(e)\le f(2e)/f(e)$ for large rows, uniformly bounded by (1). The exact power in (2) uses fixed covariance.

## 2. A critical estimate on rare events

Write $\xi=Z_j-m_j$ and $S_N$ for a sum of $N$ independent copies. We have $\sup_j\mathbb E|\xi|^p<\infty$. For **any** event $E$, possibly involving other variables on a coupling space,
$$
 \mathbb E[|S_N/\sqrt N|^p;E]\le C\{\Pr(E)^{1/2}+N^{1-p/2}\}.
 \tag{3}
$$
Split at $|\xi|=\sqrt N$ and recenter both parts. The small part has second moment bounded by a constant and $2p$ moment at most $C N^{p-1}$, by bounding powers above two on the truncated support before recentering. By Rosenthal's inequality its normalized sum has bounded $2p$ moment. Apply Cauchy–Schwarz on $E$. For the large part the second moment is at most $C N^{1-p/2}$ and the $p$ moment is bounded. Its normalized sum has $p$ moment at most
$$
 C\{N^{1-p/2}+(N^{1-p/2})^{p/2}\}
$$
again by Rosenthal, giving (3). For a standardized Gaussian sum the first term alone suffices. Constants depend on $p,d$ and the moment bound.

For clarity the path coupling still saves a power depending only on $p$. Take $r=\min(p,3)$ and $u=(r-2)/(2r)$. Over $\ell$ steps the endpoint normalized by $\sqrt\ell$ couples to its Gaussian counterpart with mean Euclidean error $O(\ell^{-u})$. Smooth a 1-Lipschitz function at Gaussian scale $\delta$. The error is $O(\delta)$ and derivative bounds of orders two and three are $O(\delta^{-1})$ and $O(\delta^{-2})$. The quadratic Taylor remainder after subtracting terms through order two is bounded by $C|h|^r\delta^{1-r}$ by interpolating the bounds for orders two and three. Replace the summands one at a time. Mean and covariance cancel and the total error is $O(\delta+\ell^{1-r/2}\delta^{1-r})$. Use $\delta=\ell^{-u}$ and first Wasserstein duality.

Split $N$ steps into $\lfloor N^\beta\rfloor$ nearly equal blocks with independent endpoint couplings, filling in conditional paths. In units $\sqrt N$ the expected maximum accumulated endpoint discrepancy is at most $C N^{\beta/2-u(1-\beta)}$. The expected maximum within-block excursion over both centered paths and all blocks is at most $C N^{-\beta(1/2-1/r)}$ by Doob and Rosenthal and summing the $r$th moments. Choose $\beta=u/(2(1+u))$. Both exponents are strictly negative. Markov's inequality gives an $\eta>0$ such that the sup discrepancy of the linearly interpolated walk and Brownian path in these units exceeds $N^{-\eta}$ with probability at most $C N^{-\eta}$. Identical drift may be added to both.

## 3. The two recursions

Fix an integer $R\ge2$, to be chosen large. At $n=R^k$ put
$$
 Y_n=(X_n-nm)/\sqrt n,\quad U_n=\mathbb E[f(X_n);\tau>n],\quad
 W_n=F_n\mathbb E[(1+|Y_n|)^p;\tau>n].
$$
Choose $\lambda=\min(\eta/2,p/2-1)>0$, **independent of** $R$. First,
$$
 |U_{Rn}-U_n|\le C_R n^{-\lambda}(W_n+W_{n/R}),\qquad k\ge1 .
 \tag{4}
$$
We include the averaging step because the comparison must be relative even for drift nearly tangent to the boundary.

From $y=nm+\sqrt n\,v\in C$, couple the next $(R-1)n$ steps as above. On the good event translated Brownian paths from $y\pm d_n\sqrt n\,e$, $d_n=C_R n^{-\eta}$, bracket the walk in cone order. Convexity preserves survival under interpolation, so the same ordering holds for terminal $f$ with killing, using zero for a translated start outside. The translated Brownian expectations with killing equal their initial $f$. On the bad event, (2) at $Rn$, followed by (3) and its Gaussian version, bounds all terminal contributions by
$$
 C_R F_n (1+|v|)^p n^{-\lambda}.
$$
This follows by separating the deterministic offset, which costs a factor $\Pr(E)$, from the normalized centered sum. Thus the absolute one-block discrepancy is bounded by this error plus
$$
 f(y+d_n\sqrt n\,e)-f(y-d_n\sqrt n\,e).
$$

For that nonnegative difference drop killing between $n/R$ and $n$. Conditional on $Y_{n/R}=w$, couple the free endpoint to its Gaussian version with scaled offset $w/\sqrt R+G$ where $G$ has covariance $(1-1/R)\Sigma$. Monotonicity on the good event bounds the difference by the Gaussian difference with shift enlarged to $\pm C_R' n^{-\eta}e$ in scaled coordinates. On the bad event apply (3) again, with cost at most $C_R F_n(1+|w|)^p n^{-\lambda}$. Transfer the two shifts to the Gaussian density and use its gradient bounded by $C_R(1+|z|)e^{-c_R|z|^2}$ also for bounded translates. By (2), integration costs at most $C_R F_n(1+|w|)^p n^{-\eta}$. Averaging and applying (2) between $n/R$ and $n$ proves (4).

Second, for all sufficiently large $n$,
$$
 W_{Rn}\le B_0 W_n+C_R U_n
 \tag{5}
$$
with $B_0$ finite and **independent of** $R$. To see this condition at $Y_n=v$ on survival. Without further killing, the $L^p$ norm of $1+|Y_{Rn}|$ is at most $C+|v|/\sqrt R$ by Rosenthal. For $|v|\ge C\sqrt R$ this gives a contribution at most $2^p C_0 F_n(1+|v|)^p$ by (2). Fix $B_0=\max(1,2^p C_0)$.

For the remaining offsets $|v|\le C\sqrt R$, if $y$ is within $\epsilon\sqrt n$ of the boundary, there is a supporting half-space with inward unit normal $a$ satisfying $a\cdot y\le\epsilon\sqrt n$. Thus $0<\sqrt n\, a\cdot m\le C\sqrt R+\epsilon$. By the path coupling the conditional survival probability is bounded by the bad-event probability plus the probability of Brownian survival in this half-space over scaled time $R-1$ from height $\epsilon+O_R(n^{-\eta})$. This tends uniformly to zero as $n\to\infty$ then $\epsilon\downarrow0$, by the one-dimensional reflection formula with bounded drift and projected variance bounded away from zero. Applying (3) on the survival event makes its weighted contribution at most $F_n$ for sufficiently small fixed $\epsilon=\epsilon(R)$ and sufficiently large $n$.

For bounded offsets with clearance at least $\epsilon\sqrt n$, one has $f(y)\ge c_R F_n$. In scaled units require the centered Brownian fluctuation over time one to stay in a sufficiently thin tube about the line from zero to $2e-v$. The segment from $y/\sqrt n$ to $\sqrt n\,m+2e$ has clearance uniformly bounded below by convexity. The drift adds a cone vector, and the endpoint dominates $b_n$ in original units. The tube probability is bounded below by full support and compactness. Hence the remaining weighted contribution is at most $C_R f(y)$, completing (5).

## 4. Allowing the critical weight to grow

Normalize $U_{R^k},W_{R^k}$ by $f(e)$ and denote the ratios by $a_k,b_k$. Choose $R$ so large that $R^\lambda>B_0+1=:B$. For any fixed initial range both sequences are uniformly bounded by (2) and the uniform moment bound. Iteration of (5) from its fixed starting index gives
$$
 b_k\le C_R B^k M_k,\qquad M_k=1+\max_{i\le k}a_i .
$$
Equation (4) then yields
$$
 M_{k+1}\le M_k\left(1+C_R(B/R^\lambda)^k\right).
$$
The product is bounded and the successive errors in $a_k$ are uniformly summable. This closes the argument without a contraction of the critical weight.

For fixed $j>0$, the strong law gives $X_n/n\to m_j\in C$. Hence on infinite survival $f(X_n)\to1$ since the distance to the complement tends to infinity and a fresh Brownian path with drift from zero is eventually inside $C$ almost surely. Its initial compact piece fits after translation for all sufficiently large $n$. Dominated convergence identifies the limit of $a_k$ as $\Pr_{j,x}(\tau=\infty)/f_j(e)$.

For fixed $n$ the step laws converge pointwise on the lattice, and the question's uniform integrability of $|Z_j|^p$ gives uniform integrability of the corresponding fixed-length path weights by (2) and the finite sum inequality. Thus (1) gives the other iterated limit at fixed $n$ as $\mathbb E_{0,x}[h(X_n);\tau>n]/h(e)$. Uniform summability permits interchange. The latter expression tends to $V(x)/h(e)$ by [Denisov and Wachtel, Theorem 2](https://arxiv.org/pdf/2112.10244) in whitened coordinates. The centered harmonic function is positive at $x$ by its interior asymptotic and irreducibility. Equation (1) proves the claim.

Run `python -I -B -X utf8 check.py` for exact checks on a family outside the strict-moment hypothesis and on the power balances. The script does not estimate an infinite-time probability.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
