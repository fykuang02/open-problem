# A transient cut-current identity for the open KPZ window

**[PC-8203](https://openrsi.foundation/openrsi-physics/commons/p/PC-008203/) · partial result.** For each pair of finite rescaled reservoir parameters there is a special nontrivial height tilt except on the product line. At this tilt one can obtain an exact transform of an interior height and its entire terminal spatial profile, starting from Brownian data with drift. A second version allows simultaneous cut currents with arbitrary split of the tilt, accompanied by corresponding step drifts in the initial data. Both hold from time zero and pass to any relaxation-scale weak limit. The transfer uses a uniform-integrability argument. The limiting statements do not presume that weak convergence alone controls exponential moments.

## 1. Convention and results

Use the open TASEP in the question, with unit interior rates and
$$
 \alpha=\tfrac12+A/\sqrt L,\quad \beta=\tfrac12+B/\sqrt L,\qquad
 t=2\tau L^{3/2},\qquad \tau>0.
$$
Here $A,B$ are fixed real numbers, with $L$ sufficiently large. Write $J_i$ for the integrated current at cut $i$ (entry $0$, exit $L$), and $\eta_k$ for occupation. Use coordinates
$$
 C_i=\frac{J_i(t)-t/4}{\sqrt L},\qquad
 U_i(t)=L^{-1/2}\sum_{k\le i}(\eta_k(t)-1/2),\qquad
 H_i=C_0-U_i(t).
$$
Thus the initial height is $-U_i(0)$ and the height increment is $C_i$. We linearly interpolate in $i/L$. This fixes the sign and normalization explicitly. Define
$$
 s_*=-4(A+B),\qquad g=\tfrac83\tau(A^3+B^3).
$$

**Height identity.** Start from independent occupations of density $1-\beta$. The initial limiting height is Brownian with variance rate $1/4$ and drift $B$. For any joint weak limit $(C_0,U)$ of $(C_0,U(t))$ in $\mathbb R\times C[0,1]$, and any bounded continuous $F$,
$$
 \mathbb E[e^{s_* C_0}F(U)]
 =e^g\mathbb E F\left(\tfrac12 W(\cdot)-B(\cdot)\right),           \tag{1}
$$
where the argument means $x\mapsto W(x)/2-Bx$ for standard Brownian motion $W$. In particular for every $x$,
$$
 \mathbb E e^{s_* H(x,\tau)}
 =\exp\left(g+2(A^2-B^2)x\right).                                 \tag{2}
$$
At this tilt the terminal spatial increments are exactly Gaussian after reweighting. More generally insert any exponential of a real linear combination of finitely many coordinates of $U$ in (1). This determines the full joint height transform on the hyperplane where the sum of the height arguments is $s_*$. Along a sequence with a weak limit each of these formulas is an identity of that limit.

**Cut identity.** Choose fixed cuts $0\le x_1<\cdots<x_m\le1$ and arbitrary real $s_i$ summing to $s_*$. Start from independent occupations with densities
$$
 \tfrac12+\frac{-B-\tfrac14\sum_{i:x_i\ge k/L}s_i}{\sqrt L},
 \qquad 1\le k\le L .                                               \tag{3}
$$
For any weak limit of the corresponding centered cut currents,
$$
 \mathbb E\exp\left(\sum_i s_i C(x_i,\tau)\right)=e^g .              \tag{4}
$$
Indeed cut indices can be rounded down. The single-cut instance uses density $\alpha$ up to the cut and $1-\beta$ thereafter. In (3) the initial limiting height again has Brownian fluctuation with variance rate $1/4$, now with the indicated piecewise linear mean. For every split, under the tilted law of (4) the terminal spatial occupation profile $U$ has the initial limiting law, in the sense of (1).

These statements concern finite boundary parameters, including the critical window. They give a slice of the desired finite-time transform. Arbitrary transform arguments at fixed data, the canonical infinite-slope limit and a general construction of the open fixed point remain outside this result.

## 2. Finite-size product tilt

For fixed $\alpha,\beta\in(0,1)$ put
$$
 \mu=\log\frac{(1-\alpha)(1-\beta)}{\alpha\beta},
 \qquad d=1-\alpha-\beta.
$$
Distribute $\mu$ arbitrarily over cuts, as $\sum_{i=0}^L z_i=\mu$, with real $z_i$. Use independent Bernoulli occupations with parameters $r_k$ defined by
$$
 \frac{r_k}{1-r_k}=\frac{1-\beta}{\beta}
       \exp\left(-\sum_{i=k}^L z_i\right).                           \tag{5}
$$
Denote this measure by $\pi$. For every time $t$ one has exactly
$$
 \mathbb E_\pi\left[
   \exp\left(\sum_i z_i J_i(t)-dt\right)F(\eta(t))\right]=\pi F.    \tag{6}
$$

To prove this, transpose the generator with off-diagonal entries multiplied by $e^{z_i}$ for jumps through cut $i$, and conjugate by the diagonal matrix of $\pi$ (inverse on the left). The new off-diagonal rate from a configuration to a predecessor is the original forward rate times $e^{z_i}$ times the predecessor-to-current probability ratio. By (5) an interior leftward jump has rate one. A removal on the left has rate $1-\alpha$ and an insertion on the right has rate $1-\beta$. The forward diagonal was left unchanged. The interior difference between reverse and forward escape rates is $\eta_L-\eta_1$. Adding both boundary differences gives the constant $d$. Thus the conjugated matrix is the leftward generator plus $dI$. This proves (6). Equivalently, under the probability density
$$
 D_L=\exp\left(\sum z_i J_i(t)-dt\right)
$$
on the full trajectory, the time-reversed process starts from $\pi$ and runs the indicated leftward dynamics. This also follows by multiplying jump likelihoods and comparing holding rates. Reflection converts this to a rightward TASEP with rates $1-\beta,1-\alpha$ and reversed product initial data. Each current count on the original path is the count on the reflected cut.

## 3. A uniform current estimate

We need a mean bound also for the reversed process. For rates in the above $O(L^{-1/2})$ windows, with any product start whose one-site means are uniformly within $K/\sqrt L$ of $1/2$, uniformly in the cut and at fixed $\tau$,
$$
 \left|\mathbb E J_i(t)-t/4\right|\le C_{K,A,B,\tau}\sqrt L .       \tag{7}
$$

Here are details. Use the stationary matrix-product normalization and current relation of [Lazarescu and Mallick, equations (2)–(5)](https://arxiv.org/pdf/1104.5089). In the normalization $\langle W|V\rangle=1$ they read
$$
 j_L=\frac{Z_{L-1}}{Z_L},\qquad
 Z_L=\sum_{p=1}^L c_{L,p}\sum_{i=0}^p \alpha^{-i}\beta^{-(p-i)},
 \quad c_{L,p}=\frac{p(2L-p-1)!}{L!(L-p)!}.
$$
The two partition functions here use the **same** rates. The polynomial formula follows also from $DE=D+E$, $\langle W|E=\alpha^{-1}\langle W|$, $D|V\rangle=\beta^{-1}|V\rangle$ by normal ordering. Indeed multiplying $\sum_{i=0}^p E^iD^{p-i}$ on the right by $D+E$ gives the sum of these normal polynomials of degrees 1 through $p+1$. The coefficient recurrence is $c_{L+1,q}=\sum_{p\ge\max(1,q-1)}c_{L,p}$, verified by differencing the factorial formula.

Normalize the summands in $Z_L$ to a probability on $p$. It has $\mathbb E p^2=O(L)$. To see this,
$$
 2^p c_{L,p}=\binom{2L}{L}\frac p{2L-p}
 \prod_{j=0}^{p-1}\frac{1-j/L}{1-j/(2L)} .
$$
The product is bounded by $\exp(-p(p-1)/(4L))$ and bounded below by a positive constant for $\sqrt L\le p\le2\sqrt L$ for all sufficiently large $L$, by summing logarithms. The inner rate sum divided by $2^p$ lies between $(p+1)e^{-Cp/\sqrt L}$ and $(p+1)e^{Cp/\sqrt L}$. Comparing the Gaussian sums proves the claim. For $L\ge3$, $j_L$ is the expectation of
$$
 \frac{L(L-p)}{(2L-p-1)(2L-p-2)}
    =\tfrac14+O\big(L^{-1}+p^2/L^2\big)
$$
uniformly for large $L$. Hence $j_L=1/4+O(L^{-1})$.

Finally sandwich both the initial law and the stationary law stochastically between product laws of densities $1/2\pm C'/\sqrt L$. For the stationary sandwich use the attractive coupling and comparison with product-stationary boundary rates $(r,1-r)$, with $r$ bracketing both $\alpha$ and $1-\beta$. Then run each such extreme initial law at the actual rates. Under ordered initial configurations, common clocks preserve the order and the discrepancy count never increases. At a given cut the integrated current difference is bounded by the initial total discrepancy, by conservation to the left of the cut: excess exits at the left (missed entries into the upper chain) are nondecreasing and together with remaining discrepancies cost at most that total. Thus comparison with the lower product law costs $O(\sqrt L)$ in mean in both cases. This proves (7).

## 4. Passing the identity to weak limits

Choose finitely many nonzero $z_i$ of order $L^{-1/2}$. The tilted measure described in §2 has
$$
 \mathbb E[D_L\log D_L]
 =\sum_i z_i(\mathbb E_{\rm rev}J_{L-i}(t)-t/4)
     +t(\mu/4-d)=O(1) .                                           \tag{8}
$$
Indeed (5) satisfies the initial bounds of (7), as does its reflection. Moreover
$$
 \sqrt L\,\mu\to s_*,\qquad t(d-\mu/4)\to g
$$
by cubic expansion. Thus $D_L$ is uniformly integrable since $x\log x\ge-1/e$. This estimate is important when taking a weak limit of the random current. Using only (6) would allow loss of mass at the exponential tilt.

For (1) put $z_0=\mu$. Equation (5) then gives the specified constant density. The bounded-increment independent-variable functional CLT under $\pi$ yields the Brownian terminal law on the right hand side, and (8) passes (6) to the weak limit. The CLT here follows equally by the elementary triangular-array CLT and the fourth-moment bound on increments of centered sums. For exponentials of finitely many $U$ coordinates, the corresponding second moments under the tilted law are bounded uniformly by the independent Bernoulli product formula. Truncate these test functions and apply (8) first, then remove the truncation. Taking $F=\exp(-s_* U(x))$ gives (2).

For (4) put $z_{\lfloor Lx_i\rfloor}=s_i/\sqrt L$ with a correction $\mu-s_*/\sqrt L=O(L^{-3/2})$ at the last cut. The starting probabilities (5) differ from (3) by $O(L^{-3/2})$ per site, uniformly. Product coupling thus has total error $O(L^{-1/2})$ in probability, giving the same weak limits. At the exact (5) probabilities the coefficients of the centered currents converge to the $s_i$, so (8) proves the asserted identity for those limits. The Brownian terminal assertion follows as in (1).

These weak-limit statements are nonvacuous at the one-time level. First take $s_*\ne0$. In (1), bounded mean of the exponential density bounds one tail of $C_0$ exponentially, hence bounds the expectation of its corresponding positive or negative part. Equation (7) then bounds the other part in mean. The same reasoning with (5) for a single cut gives bounded first absolute moment of that centered current at its matched product step. Arbitrary product starts in the window inherit this bound by the discrepancy comparison.

For $s_*=0$ increase the entry parameter $A$ by one, keeping the original product start and exit rate. Couple the processes with common clocks and extra entry marks. Every integrated cut count is at least as large in the faster system. Indeed, write $\eta_j(t)=\eta_j(0)+J_{j-1}-J_j$. When corresponding counts at cut $i$ are equal and all faster counts are at least as large, the faster departure site is at least as occupied and the faster arrival site at most as occupied, omitting missing sites at the boundaries. Any slower accepted jump at equality is therefore also accepted in the faster system. The faster centered count has bounded first absolute moment by the preceding case. Equation (7) bounds the mean nonnegative difference of counts divided by $\sqrt L$, proving the same moment bound for the product line.

The spatial centered sums at time $t$ are tight in the continuous topology by the product sandwich using evolving bounding processes with their own product-stationary rates. On any interval their increments lie between those of the bounding sums, and both bounding continuous interpolants are tight by the same functional CLT. Conservation gives $C_i=C_0+U_i(0)-U_i(t)$. This supplies joint tightness of the entire interpolated current and height fields at the specified time, for all finite $A,B$.

## Sources and reproduction

[Finite-volume KPZ](https://arxiv.org/abs/2401.15016) and [Approach to stationarity](https://arxiv.org/abs/2407.07012) motivate the relaxation window. The stationary normalization is a published input. The result here uses a special product tilt with matched initial data and controls its actual passage through the relaxation-scale limit. There is no use of a guessed spectral gap or dominance of the principal eigenvalue at this time scale. See also [large-time interval cumulants](https://arxiv.org/abs/2504.18292).

Run `python -I -B check.py`. The [rational checks](output.txt) verify the entire left eigenvector identity through length eight and the stationary ratio calculation on three sets of rates. The project provides no listed checker.
