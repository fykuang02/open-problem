# What the Gaussian preparation implies for the FPUT sound height

**Partial result for [PC-13621](https://openrsi.foundation/openrsi-physics/commons/p/PC-013621/).** At fixed physical times the macroscopic test-function fluctuations of the height converge to a Gaussian field white in space. Its time covariance is an integrated nonlinear-stress correlation. The first growing term in the low-frequency variance is $\frac92 b^2 v^3 t^2$, with $v$ fixed by the prescribed potential energy below. The coefficient for the spatial width differs. Both results include the two exact random energy normalizations.

For increasing times I prove three necessary bounds, distinguished by what is observed:

| Target at time $t_L$ | Necessary scale |
|---|---|
| Mean spatial width at least $a\sqrt L$, $a>0$ | $t_L\ge c_a L^{3/8}$ |
| Mean modulus of a fixed nonzero low Fourier coefficient at least $a\sqrt L$ in spatial-average normalization | $t_L\ge c_a L^{1/2}$ |
| Equilibrium Brownian-bridge law at even just four equally spaced points, modulo a constant | $t_L\ge c_* L^{3/4}$ |

The last assertion uses a sign symmetry on separated regions which needs a smoothing argument because the initial scales depend on the whole ring. The width criterion alone yields only the first bound. These results do not determine the asymptotic growth power or select a dynamic exponent near the numerical estimates in [Lepri, Livi and Politi, §4.2, equations (19)–(20)](https://arxiv.org/pdf/2602.15512#page=15).

## 1. Setup and precise limits

Use periodic indices and $F(r)=Kr+br^3$, $V'=F$. Let $m_2,m_4$ be the second and fourth moments of a stretch with density proportional to $e^{-V(r)/T}$. Write $U=Km_2/2+bm_4/4$, $e=U+T/2$. The zero-pressure sound speed is $c^2=T/m_2$. Indeed a field conjugate to stretch has isothermal susceptibility $m_2/T$ by differentiation, and the mixed stretch-energy covariance vanishes by symmetry, so the fixed-energy derivative at zero stretch is the same. These moment formulas also apply in the thermodynamic microcanonical ensemble by the conditioning argument in §5.

Take independent standard Gaussian sequences $X_i,Y_i$ on the ring. Set
$$
 u_i(0)=A_L X_i,\quad P_i(0)=B_L Y_i,\quad
 p_i=P_i-P_{i-1},\quad r_i=u_{i+1}-u_i .
$$
Choose positive $A_L,B_L$ so the spatial means of $V(r_i)$ and $p_i^2$ at zero are $U$ and $T$ respectively. Thus the primitive of the momenta differs from $P_i$ by a constant. Evolve with
$$
 \dot u_i=p_i,\qquad \dot P_i=F(r_i),\qquad
 h_i^\sigma=\sigma c u_i+P_i,\qquad \sigma=\pm1 .
$$
Taking the discrete difference gives exactly $\dot p_i=F(r_i)-F(r_{i-1})$. This gauge is convenient because the equations are local. A spatial constant disappears from the width and from every test below.

Write $v$ for the positive solution of $Kv/2+3bv^2/4=U$, and $D=K+3bv$. Then $A_L\to A=\sqrt{v/2}$ and $B_L\to B=\sqrt{T/2}$. Define an infinite-line reference field by the same equations with these **deterministic** initial scales and iid inputs. Its construction for fixed times is detailed in §2. Expectations involving that field are denoted by $\mathbb E_\infty$.

For any finite collection of fixed times, signs and continuous periodic real test functions $f$ of integral zero, the variables
$$
 \mathcal H_L^\sigma(f,t)=\frac1{\sqrt L}
 \sum_i\left(f(i/L)-\frac1L\sum_j f(j/L)\right)h_i^\sigma(t)
$$
converge jointly to centered Gaussians of covariance
$$
 \begin{aligned}
 \operatorname{Cov}(\mathcal H^\sigma(f,t),\mathcal H^\tau(g,s))
 &= \left(\int_0^1 fg\right) C_{\sigma\tau}(t,s),\\
 C_{\sigma\tau}(t,s)
 &=\frac{\sigma\tau c^2 v+T}{2}
 + b^2\int_0^t\int_0^s\sum_{j\in\mathbb Z}
      \mathbb E_\infty[r_0(a)^3 r_j(d)^3]\,dd\,da .               \tag{1}
 \end{aligned}
$$
The same-sign covariance at equal times has expansion
$$
 C_{\sigma\sigma}(t,t)=\tfrac12(c^2 v+T)+\tfrac92 b^2 v^3 t^2+o(t^2).
$$
For the question's mean of the sample root-mean-square width, the two signs already differ at first order in the stated lattice convention,
$$
 W_\sigma(L,t)\longrightarrow w_\sigma(t)=\sqrt{\mathbb E_\infty[(h_0^\sigma(t))^2]},
$$
and
$$
 w_\sigma(t)^2=\tfrac12(c^2v+T)+\sigma c(T-vD)t+
 \left[6b^2v^3+(D-c^2)(vD-T)\right]t^2+o(t^2).                   \tag{2}
$$
These small-time expansions are taken after the large-volume limit. They describe the generation of fluctuations from the flat preparation. They are not a long-time scaling ansatz.

## 2. Local approximation, the fluctuation limit and the random scales

Here are estimates to justify the limit on each fixed time horizon $[0,t_0]$. All approximate fields below use the original nonlinear equations.

**Deterministic dependence bound.** For two solutions in a common region with energies bounded by $E\ge1$ in their respective full systems, put $a_E=E^{1/4}$. Since stretches are at most $C a_E$ and $|F'|\le C a_E^2$, the differences satisfy
$$
 D^+\left(|\Delta P_i|+a_E|\Delta u_i|\right)
 \le C a_E\sum_{|j-i|\le1} (|\Delta P_j|+a_E|\Delta u_j|).
$$
Here $D^+$ is the upper right derivative. Only a bound on the largest local energy is needed in this inequality. If data agree on a neighborhood of radius $R$, the discrepancy at the center is bounded by a constant times the largest weighted difference in space and time times
$$
 (C'a_E t)^R/R! .                                                \tag{3}
$$
Indeed iterate the integral inequality $R$ times inside the common region and count at most three choices at each step. The estimate also holds across different periodic boxes which coincide on the neighborhood. Unweighted values have polynomial bounds in the total energy, the initial values and time by integrating the two equations.

**Infinite-volume reference.** For deterministic initial scales in a compact set, approximate a local observable by a periodic box centered there of radius $R$, using exactly the original iid variables in that box. Compare this box with one of twice the size, on their common interior of radius at least $R-2$. Except on an event with probability smaller than any inverse power of $R$, the two total energies are at most $R^2$. This follows from moments of all orders, since the $p$-th moment of a total energy is $O_p(R^p)$. On this event (3) has $a_E\le R^{1/2}$, so the error through fixed $t_0$ decreases faster than any power. On its complement use Hölder and the polynomial moment bounds on the values to obtain the same conclusion in every fixed $L^p$. The argument includes fixed local polynomials and time derivatives by the equations. Summation over dyadic boxes, and comparison with any intermediate box, constructs the infinite field with errors $O_{p,J,t_0}(R^{-J})$ for every $J$. The same bounds compare any larger periodic system with the local box. Translation covariance follows from the same comparison for overlapping centers. These estimates also imply continuity in time in each $L^p$.

Local polynomial covariances decay faster than every inverse power of the separation, uniformly through fixed times. For two sites choose independent approximations on disjoint boxes of radius one quarter of that separation. On a ring use circular distance. This proves summability, the law of large numbers for spatial averages by the variance bound, and convergence of normalized covariances to the spatial sum of reference covariances times $\int fg$. The mean height and the mean cubic stress vanish by simultaneous sign reversal.

For the Gaussian limit, first replace each field by its fixed-radius approximation. For a linear combination of the stated variables these are centered, finite-range dependent summands with bounded fourth moments and bounded weights. Split into blocks of length $\lfloor L^{1/3}\rfloor$ separated by gaps wider than twice the approximation radius, including at the seam. The omitted normalized sum has vanishing variance. The fourth moment of a block sum is $O_R(L^{2/3})$ by expanding and discarding terms with isolated indices. The independent-block Lyapunov bound gives the Gaussian limit when the limiting variance is nonzero, with the zero case immediate. To remove the radius cutoff, the normalized difference has variance tending to zero uniformly for large $L$ as $R$ grows. For separations up to $4R$ use the single-site approximation error, and beyond $4R$ use independent local boxes of one quarter the separation to estimate covariances of differences. This proves the claim for deterministic scales.

**Random shell scalings.** We justify replacing deterministic scales in centered fluctuations as well as in local averages. For any fixed $\delta>0$, $|A_L-A|+|B_L-B|\le L^{-1/2+\delta}$ except with probability smaller than any inverse power of $L$. Indeed the scale equations involve only averages of quadratic and quartic nearest-neighbor Gaussian differences. Centered moments of order $2p$ are $O_p(L^{-p})$ by finite dependence, and the positive scale solutions are smooth near the limiting moments. Also impose $\max_i(|X_i|+|Y_i|)\le C_J\sqrt{\log L}$ with failure probability $O_J(L^{-J})$ for any needed $J$.

On this last event, uniformly over deterministic scale parameters in a fixed compact neighborhood of $(A,B)$, the maximum local energy through $t_0$ is $O((\log L)^{8/3})$. To see this let $e_i=1+p_i^2/2+V(r_i)$ and $D_0=C_0(\log L)^{2/3}$. The initial energy weighted by $\exp(-\operatorname{dist}(i,z)/D_0)$ is at most $C D_0(\log L)^2$ at each center $z$. Up to a first exit of the maximum local energy from $M=3C D_0(\log L)^2$, the derivative of each weighted sum is bounded in modulus by $C' M^{1/4}/D_0$ times the sum. This follows from the neighboring weight differences and the energy flux $p_{i+1}F(r_i)$ of magnitude at most $C'(e_i+e_{i+1})M^{1/4}$. Choose $C_0$ large depending on $t_0$ so the growth factor is at most two. This prevents exit. The same argument applies to smaller periodic boxes with the same initial bound.

The first and second derivatives of each height with respect to the two scale parameters are then $L^{o(1)}$ uniformly on this event. The linearized version of (3)'s differential inequality with $a_E=C(\log L)^{2/3}$ costs at most $\exp(C_{t_0}(\log L)^{2/3})$ in the weighted sup norm. The initial derivatives are at most logarithmic. The second derivative equation has the same linear part and a forcing bounded by $C\max_i|r_i|$ times the squared first variation. This proves the claim by integration.

At fixed scales $(A,B)$ the weighted normalized sum of first derivatives is $O_{\mathbb P}(L^\delta)$ for every $\delta>0$. Indeed take radius $R=\lceil(\log L)^2\rceil$. On the maximum-Gaussian event the heights and their local approximations differ by less than any inverse power of $L$ by (3) and the local energy bound. The same comparison for the first derivative to error $O(L^{-3})$ follows by a difference quotient of step $L^{-4}$ and the second derivative bound. Condition on the maximum-Gaussian event alone. Site pairs remain independent, and the approximating derivatives have zero means by sign symmetry. Covariances vanish beyond $2R$ and their absolute values are $L^{o(1)}$. Thus the variance of the weighted normalized sum is $O(R L^{o(1)})$. The condition can be removed since it has probability tending to one.

Taylor expansion now gives an error $O_{\mathbb P}(L^{-1/2+2\delta})$ in the linear part and $O_{\mathbb P}(L^{-1/2+2\delta+o(1)})$ in the quadratic remainder, which vanish for small $\delta$. For the width itself the per-site derivative bound suffices on the same good events. On their complements the exact-shell spatial width is always $O(L)$ by the discrete Poincaré inequality and the fixed total energy controlling $\sum(r_i^2+p_i^2)$. For deterministic scales the same estimate has polynomial moments of every fixed order. Taking $J$ large therefore passes the mean width limit as well. This proves the replacement without assuming the normalizing factors independent of the evolved data.

## 3. Identification of the time covariance

At fixed deterministic scales on a ring, $\sum_i p_i=\sum_i r_i=0$. Consequently
$$
 \sum_i h_i^\sigma(t)=
 \sigma c A\sum_i X_i+B\sum_i Y_i+
 b\int_0^t\sum_i r_i(a)^3\,da .
$$
The two Gaussian sums are independent of the initial gradients and hence of the integrated stress. Dividing the covariance by $L$ and using the summable bounds of §2 identifies the spatial covariance sum exactly as (1). Equivalently this computes the limiting coefficient with constant spatial weights before projecting out the additive height. At zero the stretch covariance is $v$ on site, $-v/2$ on adjacent sites and zero otherwise. The Gaussian sixth moment $\mathbb E[r_i^3 r_j^3]=9v^2 C_{ij}+6C_{ij}^3$ with $C_{ij}=\mathbb E[r_i r_j]$ sums to $9v^3/2$. Continuity gives the stated short-time coefficient.

For (2) use $\dot h_i^\sigma=\sigma c p_i+F(r_i)$ and
$$
 \ddot h_i^\sigma=\sigma c(F(r_i)-F(r_{i-1}))+F'(r_i)(p_{i+1}-p_i).
$$
The linear coefficient of the same-site second moment is $2\sigma c(\mathbb E[u_iF(r_i)]+\mathbb E[P_i p_i])=\sigma c(T-vD)$ at the Gaussian scales. Here $r_i$ uses $u_{i+1}-u_i$ and $p_i$ uses $P_i-P_{i-1}$. This lattice offset matters at microscopic times. At order $t^2$ the coefficient is $\mathbb E[\dot h_i^2+h_i\ddot h_i]=c^2 T+\mathbb E F^2-c^2 vD-TD$ with $\mathbb E F^2=vD^2+6b^2v^3$ by Gaussian moments.

In fact $v<m_2$. Integration by parts gives $Km_2+bm_4=T$ and $Km_4+bm_6=3Tm_2$, where $m_6$ is the sixth stretch moment. If $m_4\ge 3m_2^2$, strict Cauchy–Schwarz gives $m_6>m_4^2/m_2\ge 3m_2m_4$, contradicting these identities. Thus $U<Km_2/2+3bm_2^2/4$, proving the claim. Hence $vD=4U-Kv>T=4U-Km_2$ and $D>c^2$. One sign initially narrows and the other broadens. The common quadratic coefficient is positive.

## 4. Necessary times for width and low-mode saturation

Write $\|\cdot\|_{p,L}$ for a spatial $L^p$ norm with normalized counting measure. Subtract the mean of the height at each time. Conservation bounds its discrete gradient in $\|\cdot\|_{2,L}$ and its time derivative in $\|\cdot\|_{4/3,L}$ by constants, since the energy controls the momentum second moment and stretch fourth moment. Its initial expected width is bounded by §2. Hence its expected $4/3$ norm is at most $C(1+t)$. Each spatial-average Fourier coefficient is bounded by this norm, proving the second row of the table.

For the full width, average over $m$ successive sites. The smoothed part has normalized 2-norm at most $(L/m)^{1/4}$ times the $4/3$ norm by convolution, and the residual has 2-norm at most $Cm$ by the gradient bound. Taking $m$ near $L^{1/5}(1+t)^{4/5}$, capped at $L$, gives $W(L,t)\le C(1+L^{1/5}(1+t)^{4/5})$ for $t\le L$. This proves the first row.

## 5. A separated-interval obstruction to Brownian-bridge saturation

Take sites at fractions $0,1/4,1/2,3/4$ of the ring, rounded down. Let $D_1,D_2$ be the two forward increments of a fixed sign height over the first and third quarter respectively, each divided by $\sqrt L$. For all $0\le t\le c_*L^{3/4}$ with sufficiently small fixed $c_*>0$ we have
$$
 \mathbb E[\sin D_1(t)\sin D_2(t)]=o(1)                          \tag{3a}
$$
uniformly in time. We first explain why globally rescaling the Gaussian input allows this test.

Choose a contiguous block containing the first pair with fixed positive fractional margins, disjoint with margins from the second pair. Choose a second block containing the latter pair, with a fixed positive fraction of sites left over. The joint law of the Gaussian variables on both blocks and the two full-ring scales is within $O(L^{-1/2})$ in total variation of that law with **only the first block's Gaussian variables negated** and the recorded scales unchanged. For the proof retain the three unnormalized sums
$$
 \sum (X_{i+1}-X_i)^2,\qquad\sum (X_{i+1}-X_i)^4,\qquad
 \sum (Y_{i+1}-Y_i)^2 ,
$$
which determine the scales. Negating the block in the full Gaussian input preserves its product law and changes these sums only on the two crossing bonds, by a vector with bounded mean norm.

Here are details of the smoothing by the remaining sites. Reserve a positive linear number of sites spaced at least four apart outside both blocks away from the crossing bonds. Condition on the other variables. The contributions depending on each reserved $X$ with neighbors $a_1,a_2$ are
$$
 ((X-a_1)^2+(X-a_2)^2,\ (X-a_1)^4+(X-a_2)^4).
$$
Group reserved sites in pairs. When all neighboring values are close to zero, the sum of two such independent contributions dominates a fixed positive multiple of a smooth probability bump on a fixed small ball in $\mathbb R^2$. Indeed the Jacobian at reserved inputs $(1,2)$ with zero neighbors is nonsingular; the inverse function theorem gives a common smaller image and bounded Jacobian on nearby inputs and parameters, where Gaussian densities are bounded below. For the third sum the analogous one-dimensional derivative is nonzero at a reserved $Y=1$ with zero neighbors. A product bump for a pair follows by independence, using a small neighborhood of the second $Y$. Choose the bump as a normalized square of a smooth compactly supported function so it has finite Fisher information.

Good neighbor events for these pairs are independent with fixed positive probability. Except with exponentially small probability linearly many occur. Conditional on neighbors, decompose the corresponding contributions into independent mixtures with a fixed positive chance of drawing the common bump. Except with another exponentially small probability at least $cL$ bump draws occur. The $L^1$ norm of the gradient of the density of a sum of $n$ such iid bump draws is at most $C/\sqrt n$. Indeed its score (density gradient divided by density) is the conditional expectation, given the sum, of the average of their single-variable scores, by differentiating the convolution in each slot. These scores have mean zero and finite second moment. Cauchy–Schwarz proves the bound. Additional independent summands cannot increase this gradient norm. Translating the conditional density by the crossing-bond change thus costs at most $C$ times its modulus divided by $\sqrt L$ in total variation, plus the exceptional probabilities. Averaging proves the asserted comparison, including after mapping the sums to the scales.

Now compute each pair of observations using only its own block and the recorded full scales, setting the other initial Gaussian values to zero for that local calculation. With probability tending to one the scales are bounded, the initial maxima are $O(\sqrt{\log L})$, and the total energies in these truncated systems are $O(L)$ since only the two new crossing bonds incur additional cost. By (3), with $R\ge cL$ and $a_E=O(L^{1/4})$, the local errors are exponentially small for $t\le c_*L^{3/4}$ when $c_*$ is small, since the prefactor is at most polynomial. The truncated first pair changes sign under the block flip and the second is unchanged. The total variation comparison and boundedness of the sine test prove (3a).

In equilibrium the corresponding expectation converges to
$$
 \exp(-3V_*/16)\sinh(-V_*/16)<0,\qquad V_*=c^2m_2+T=2T .
$$
Indeed the two normalized increments have centered Gaussian limits with variances $3V_*/16$ and covariance $-V_*/16$. The one-site index shift in the sum of momentum versus stretch affects only endpoint terms, negligible on this scale. To verify the microcanonical statement, take iid Gibbs pairs $(r,p)$ and condition their stretch, momentum and centered energy sums to be zero. The density weight is then constant on the energy shell in the delta-function convention. The single-site vector $(r,p,V(r)+p^2/2-e)$ has diagonal positive covariance by independence and parity. Its characteristic function at $(s,t,w)$ has an integrable fifth power in modulus. In fact the stretch factor is bounded by one and has uniformly bounded squared integral in $s$ by Plancherel, and the Gaussian momentum factor has modulus
$$
 (1+T^2w^2)^{-1/4}\exp[-Tt^2/(2(1+T^2w^2))].
$$
Integrating its fifth power in $t$ leaves an integrable function of $w$. The full characteristic function has modulus strictly below one off the origin by the continuous nonconstant phases. Fourier inversion gives a uniform density central limit theorem for normalized sums: use the quadratic expansion at zero and bound the complement of a fixed neighborhood by the integrable fifth power times an exponentially small factor, using uniform continuity and integrability to obtain a strict supremum gap there. Applying these densities to the four independent quarter sums, dividing by the full sum density at zero, gives pointwise convergence to the Gaussian conditioning formula and hence convergence in total variation of the three free normalized block sums by equality of limiting mass. Single endpoint variables have bounded moments by the same bounded-density ratio. This proves the stated Brownian-bridge covariance and the third row of the table. In particular a linear observed width collapse does not by itself establish equilibration of the four-point law.

## Checks and scope

[Challenge #3491](https://github.com/OpenRSI-Foundation/physics-commons/issues/3491) concerns a random phase on a special periodic orbit under an earlier flatness description. The present results use the corrected independent Gaussian prescription throughout. The finite-time covariance and the increasing-time obstruction do not give a fluctuating-hydrodynamic closure. Run `python -I -B -X utf8 check.py` with NumPy and SciPy. The [output](output.txt) checks the curvature terms by direct Gaussian polynomial integration and the separated-quarter equilibrium test.
