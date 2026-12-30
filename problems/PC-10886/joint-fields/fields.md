# Separated limits and the energy random distribution

Use the model, normalizations and conditional inputs H and G of the [main note](README.md). The proof starts from the one-bond prediction statement. It never requires error rates in that statement.

## 1. Predictions and separated points

Let $L_r(z)$ be the spins strictly outside the closed Euclidean ball of radius $r$ about $z$. G Proposition 5.1 gives regular variation of $d_r$ of index $-E$. By H Theorem 1.1 and Lemma 3.8 the lattice spin correlations in H's units converge locally uniformly at distinct points. Indeed H's bounded analytic approximations give equicontinuity up to a vanishing grid error. Every subsequential limit has the stated integrals against smooth functions in disjoint boxes. This identifies it. At the axial pair, $a_R$ times H's $b_R$ tends to $\sqrt{c_\sigma}$, with $c_\sigma$ the two-point coefficient in H. Thus dividing by $a_R$ uses unit two-point coefficient. Taking an axial pair at distance $\lfloor xR\rfloor$ instead gives $a_{\lfloor xR\rfloor}/a_R\to x^{-\Delta}$ locally uniformly on $(0,\infty)$. In particular the volume average $A_R$ of the spin pair used in H (14.21) is comparable to $a_R^2$. This also follows by summation over dyadic shells since $2\Delta<3$.

For fixed bounded factors of radius, the radii in regular variation may be changed by bounded rounding errors. For either sequence $k_r=a_r,d_r$ of index $-D$, and any $\alpha>D$ and $0<\alpha'<D$, we have
$$
  C^{-1}(R/r)^{\alpha'}\le k_r/k_R\le C(R/r)^\alpha
       \quad(1\le r\le R).
 \tag{1}
$$
This follows by iterating the ratio at 2 outside a fixed interval, then using the uniform bounds at ratios between 1 and 2 and treating the finite initial terms separately.

H Corollary 14.10 implies the following. If a variable $U$ depends on a ball of radius $r$ and $D$ consists of spins outside a concentric ball of radius $L$, with $L$ a sufficiently large multiple of $r\ge1$, then for fixed $0<\kappa<\Delta$,
$$
 \|\mathbb E[U\mid D]-\mathbb EU\|_\infty
       \le C(r/L)^\kappa\mathbb E|U| .
 \tag{2}
$$
Indeed the conditional density relative to the marginal is between $\exp(\pm C\sqrt{A_{cL}/A_{Cr}})$ for suitable absolute scale factors. The upper density is bounded by a constant also for sets of diameter at most $C_1 L$ and gap at least $c_1L$, with bounds depending on $C_1,c_1$. All uses on infinite exteriors follow by finite exhaustion.

Write $U_z=\sigma_z,B_{zy}$ or $\varepsilon_z$ with scale function $k_r=a_r,d_r,d_r$, respectively. Then
$$
 \|\mathbb E[U_z\mid L_r(z)]\|_\infty\le C k_r .
 \tag{3}
$$
For the spin, use H (14.21) directly with the inner ball of radius one and $A_r\asymp a_r^2$. For a bond, first predict on $L_{r/2}(z)$ with second norm $d_{r/2}$. By the nearest-neighbour Markov property that prediction is supported in the boundary layer just outside radius $r/2$. Use the bounded density across the remaining gap and (1). Sum over the six bonds for the star. Small radii cost a constant. The same proof gives at (3) the conditional expectation against any smaller exterior sigma field.

### Identification

For any list of distinct limiting points, allow each position to move by $o(R)$ in lattice units. For spins use $\sigma_z/a_R$, for any incident bond $B_e/d_R$, and for the star $\varepsilon_z/(6d_R)$. We claim convergence of the product expectation to the separated moment of the unit spin $\Phi$ and unit scalar primary $V$ of G §5 in the indicated slots.

Choose a fixed radius $u>0$ smaller than one twentieth of the minimum gap. For each bond slot, G Proposition 5.1 gives, at any accuracy $\eta>0$, a thickness $0<\alpha\le\eta$ and a polynomial $P$ in smooth spin smears supported in the annulus $(e^{-\alpha}u,e^\alpha u)$. After its prescribed translation and centering, the prediction of the bond on the exterior at $e^{-\alpha}uR$, divided by $d_{e^{-\alpha}uR}$, differs in second norm by at most $\eta$ from this lattice polynomial for all sufficiently large $R$. In the continuum the polynomial is within $\eta$ of $v_{x,u}$, the unit germ of $V$ on that sphere.

In this use of G, its [§§4–6 and (4.1)](https://hexagonmath.org/pdf/2612.07009v1#page=16) take the Gaussian test $h(x)=\exp(-|x|_2^2)$ to have unit variance, as in [H (1.1)](https://hexagonmath.org/pdf/2612.02399v2#page=4). This differs from the unit two-point convention of G (2.1) and of the present note. In our notation the lattice polynomial is $P((a_R b_R)X_R)$, and the continuum polynomial is $P(\sqrt{c_\sigma}\,\Phi)$. Indeed $a_R b_R\to\sqrt{c_\sigma}$ by the axial pair above. Fixed polynomial errors from replacing this factor by its limit are $o(1)$ in second norm by moment convergence. The unit germ $v_{x,u}$ is unchanged by this invertible change of spin units.

By the Markov property all slots can be predicted simultaneously on their disjoint balls. For an incident bond use its first endpoint in the positive coordinate direction as centre, a shift by at most one lattice unit. Spin predictions on balls of radius $uR$ divided by $a_R$ have bounded supremum by (3). In the bond slots the norm factors converge to $(e^{-\alpha}u)^{-E}$. Replacing all normalized predictions by polynomials costs at most $C_u\eta$ by telescoping. To see that $C_u$ is independent of polynomial degrees, use the bounded density between separated annuli successively to bound an absolute product by a constant times the product of first norms. All these norms are bounded by $1+\eta$. This application keeps the spin predictions bounded and does not multiply an error by a diverging point-spin normalization. Return the spin slots to their original point values after this replacement by the Markov property.

For fixed polynomials, convergence of the mixed expression with point spins follows from spin convergence alone. Expand the polynomials. At separated positions use the spin result above. For collisions among integrated slots, the Ising Wick bound is a sum over pairings, with each pair bounded using (1) by $C((1+|z-w|)/R)^{-2\alpha}$ for a fixed $\Delta<\alpha<3/2$ on a compact set. Such products are uniformly integrable on the grid by taking a power slightly larger than one. Each integrated variable occurs in at most one pair, and fixed point spins are separated from the supports and each other. This proves convergence by removing small diagonal neighbourhoods. It also handles translations of the smears converging to fixed positions.

Finally use the bounded density across separated continuum regions in H (36.1) and the preceding text to replace the polynomials by $v_{x,u}$. Point spins for this step can be represented on their own small spheres by H §§35–36. The additional cost is $C_u\eta$. Send $\eta\downarrow0$, so the factor becomes $u^{-E}$. This is exactly the germ representative in G §5. H Theorem 36.1 makes the result independent of $u$, and the primary transformation law H (36.5) gives the scalar weights $\Delta,E$. The two-point coefficient of the scalar is $\langle v,v\rangle=1$. Indeed its pairing at zero and infinity is its radial norm squared by reflection in the unit sphere, and this pairing is the coefficient of the scalar two-point function by inversion and dilation. Summing incident bonds proves the star assertion. All arguments apply to any sequence converging to a separated configuration, hence convergence is locally uniform. In particular, writing $r=|x|_2$,
$$
 H(x)\sim36d_r^2\quad(r\to\infty)
 \tag{4}
$$
uniformly over lattice directions. This yields the same separated limits with the exact axial normalization $\sqrt{H(Re_1)}$.

## 2. Bounds at collisions and a counting lemma

Let a finite list have slots $z_i$ with raw observables $U_i$ of the types in (3). Put $r_i=1\vee\min_{j\ne i}|z_i-z_j|_2$. For $n\ge2$,
$$
 |\mathbb E\prod_{i=1}^n U_i|\le C^n\prod_i k^{(i)}_{r_i}.
 \tag{5}
$$
Predict each sufficiently isolated insertion on the exterior at radius $r_i/5$ and use (3) and (1). The balls have no common sites or adjacent sites. All remaining microscopic slots, including repetitions, have uniformly bounded size and avoid these balls. Conditioning on their common exterior makes the interiors independent. The constant per slot is absolute.

Use counting measure $R^{-3}\sum_z$ on a fixed compact box in rescaled variables $z/R$. A normalized energy slot uses the radial kernel
$$
 K_R(z)=R^3 d_{1\vee |z|_2}/N_R ,
$$
and a spin slot uses $J_R(z)=a_{1\vee |z|_2}/a_R$. Constant factors in (5) absorb the sums over incident bonds. Both kernels have uniformly bounded second norm on any fixed box of displacements. For $J_R$, and for $K_R$ if $E<3/2$, this follows from (1) with exponent below $3/2$. In the remaining case use (4), GKS positivity, and $V_{cR}=O_c(V_R)$ for any fixed $c>0$, proved below. Bounded changes at the first few lattice distances have no effect on boundedness since $V_R\ge H(0)>0$.

In the case $E\ge3/2$,
$$
 R^3d_R^2=o(V_R),\quad V_{cR}/V_R\longrightarrow1,\quad
 \|K_R\|_1\longrightarrow0,\quad
 \|1_{\{|z|_2>\delta R\}}K_R\|_2\longrightarrow0
 \tag{6}
$$
on fixed boxes for any $c,\delta>0$. For $E>3/2$ the covariance is summable. At equality, for each fixed $m$ the annuli of radii $2^{-j-1}R,2^{-j}R$, $0\le j<m$, each contribute asymptotically $36\cdot4\pi\log(2)\,R^3d_R^2$ by (4) and regular variation. Let $m$ increase. This gives the first assertion whether or not the full sum converges. Every fixed multiplicative shell has mass $O(R^3d_R^2)$, proving the second and fourth assertions. Cauchy–Schwarz on a small ball and the fourth assertion off it give the third.

Choose for each slot its nearest other slot, breaking ties by the smallest index. For a fixed cutoff retain only arrows of length at most that cutoff. There are no directed cycles of length greater than two. Indeed the lengths on a cycle would all agree, and at the largest-index vertex the preceding vertex would choose its other neighbour instead. Each component is therefore a tree pointing to a sink or pointing to a mutual pair. With $q$ unpaired arrows and $m$ mutual pairs there are at most
$$
 C^n n^{q+m}
 \tag{7}
$$
such graphs. Choose the sets of mutual, one-arrow and sink vertices in at most $3^n$ ways. Pair the $2m$ vertices in at most $(2m)^m$ ways and choose targets of the $q$ others in at most $n^q$ ways. For a fixed graph, remove leaf vertices first, paying the first norm for each one-arrow edge, then the scalar product of radial kernels for each mutual pair and the box volume per remaining root. Equivalently, one root position per component and all undirected edge displacements give integer coordinates of determinant one. Dropping the extra nearest-neighbour conditions is safe in this upper bound.

Taking all arrows and applying this rule gives $\|\int f\,dY_R\|_{2n}\le C_f n$, and the same bound for spins. We refine it next to justify convergence of exponential moments.

### Uniform moment bounds

For a box and $\|f\|_\infty\le1$ supported there,
$$
 \|Y_R(f)\|_n+\|X_R(f)\|_n\le C\sqrt n\qquad (n\ge2).
 \tag{8}
$$
It suffices to take even $n$ and treat either type separately. If $n\ge R^3$ the deterministic maximum is $O(R^{3/2})$ by (1) or $V_R\ge H(0)$. Otherwise cut arrows at $\rho R$ with $\rho=n^{-1/3}$. Kernels at larger displacements are at most $C\sqrt n$. Indeed their size is comparable on a shell of comparable radius by (1), and their local second norms are bounded. For a shell of radius below a fixed constant in lattice units use the single-site second norm bound. On the cutoff ball the first norm is at most $C n^{-1/2}$ and the mutual-pair cost at most $C$. With $n-q-2m$ sinks the bound from (7) becomes
$$
 C^n n^{q+m}n^{-q/2} n^{(n-q-2m)/2}=C^n n^{n/2}.
$$
Sum over the at most $(n+1)^2$ possible counts and absorb the factor into $C^n$.

For $E<3/2$ the limiting energy will satisfy the sharper bound
$$
 \|Y(f)\|_n\le C n^{E/3}.
 \tag{9}
$$
Indeed (5) at separated points becomes an upper bound $C^n\prod_i\min_{j\ne i}|x_i-x_j|^{-E}$ after normalization and passage to the limit. At cutoff $\rho=n^{-1/3}$ in the continuum the sink, leaf and pair costs are respectively $C n^{E/3}$, $C n^{-1+E/3}$ and $C n^{-1+2E/3}$. With (7) the resulting product is $C^n n^{nE/3}$. The same statement holds for $\Phi$ with exponent $\Delta/3$. The passage to integrated correlations is justified next.

## 3. The case $E<3/2$

For any fixed number of slots, use (5) with the full nearest-neighbour graph. All normalized kernels have a bounded $2+\epsilon$ norm on the compact box of displacements for some $\epsilon>0$. Apply the graph rule to the power $1+\epsilon/2$ of the majorant. This gives uniform integrability including all coincident lattice points. The contribution of configurations with any distance smaller than $\delta R$ tends to zero as $\delta\downarrow0$ after the upper limit in $R$. The separated convergence of §1 now gives convergence of every integrated moment, with no contact terms. The limiting moments are exactly the integrals of those separated moments.

Testing spin and energy together, (8) gives uniform integrability of any fixed real exponential of the absolute values of the test variables and uniqueness by joint moments. This proves finite-dimensional convergence. For a Möbius map $g$ with length factor $\lambda_g=|\det Dg|^{1/3}$ and tests supported away from its pole, the joint field transforms by
$$
  (\lambda_g^\Delta g^*\Phi,\lambda_g^E g^*Y)
                 \ \overset{\rm law}=\ (\Phi,Y).
$$
Here the pullback of a function is composition and the equality is on compact tests off the pole. Apply the scalar law for separated moments, then change variables. The lack of contact terms and moment determinacy give the assertion. Since (4) gives nonzero variance on a nonzero nonnegative test and (9) grows strictly slower than $\sqrt n$, the energy random field is non-Gaussian.

### Reading the random field from the spin

Use the jointly limiting pair and H's spin germ variables $v_{x,u}$ of §1, functions of $\Phi$ of norm one. For a bounded compactly supported Riemann-integrable $f$, set
$$
 Y_u(f)=\int f(x)u^{-E}v_{x,u}\,dx.
$$
This is an $L^2$ integral. The translations act continuously in second norm, first for continuous bounded test cylinders by stationarity and test continuity, then for all square-integrable functions by density. One has
$$
  \|Y(f)-Y_u(f)\|_2^2\le C_f u^{3-2E}\qquad (0<u\le1).
 \tag{10}
$$

For the second moment of $Y_u(f)$, the kernel off $|x-y|\le 3u$ is $|x-y|^{-2E}$ by the disjoint-sphere formula. Inside that band the trivial bound is $u^{-2E}$. For the cross moment of $Y(f)$ with $u^{-E}v_{x,u}$, first restrict $f$ to $|y-x|>3u$. The cross kernel is again $|x-y|^{-2E}$. For clarity, approximate $v_{x,u}$ in second norm by an annular polynomial from G Proposition 5.1 supported between $u/2$ and $2u$. Against that polynomial the joint moment is the integral of the one-energy and spin correlations proved above. At a separated $y$ this is the pairing of its representative $(u/4)^{-E}v_{y,u/4}$ with the polynomial. This follows first for separated spin points and then for smooth smears by integrating, using the spin Wick bound and the bounded density across the gap. One may equally use the discrete prediction on the ball about $y$ from §1 and send its accuracy to zero. The error from the polynomial approximation tends to zero for fixed $u$ by Cauchy–Schwarz, uniformly over $|x-y|>3u$. This proves the cross formula on the restricted test. Inside the band the second norm of $Y(f1_{B_{3u}(x)})$ is at most $C_f u^{3-E}$ by the limiting covariance integral. Thus the discarded cross term after multiplication by $u^{-E}$ is $O_f(u^{3-2E})$ per $x$. The same order controls the integral of the exact kernel in that band. Subtracting the three second moments proves (10). In particular $Y$ is measurable with respect to $\Phi$, first on each test and then on a countable determining family.

## 4. The case $E\ge3/2$

We prove convergence of mixed moments to those of $\Phi$ and an independent white noise. Take $k$ energy and $\ell$ spin slots, with arbitrary bounded compact Riemann-integrable weights. Use the full nearest-neighbour graph in (5). The following analysis is for fixed $k,\ell$. A lone centered observable needs no graph.

A one-arrow energy edge costs $\|K_R\|_1=o(1)$ by (6). A mutual pair consisting of one energy and one spin also costs $o(1)$, since the second mass of $K_R$ concentrates at zero and $J_R$ has uniformly integrable square. Consequently only graphs pairing **every** energy with a distinct energy can contribute in the limit. The spin vertices can still have edges ending at a pair.

Fix $0<\delta<1$ and then $0<\xi<\delta/100$. For each partition of the energy slots into pairs, take the region where the two positions of each pair are at distance at most $\xi R$ and all other distances are at least $\delta R$. These regions for different partitions are disjoint. The absolute moment outside their union, in the limit superior as $R\to\infty$, tends to zero with $\delta$, uniformly in the resulting bounds for every fixed $\xi$ in this range. Here and below $R$ goes to infinity first. Indeed, in each surviving graph the product bounds are dominated by independent root and displacement measures as in §2. Every energy-pair displacement longer than $\xi R$ has vanishing mass by (6). For any other pair of vertices their difference contains a root difference or at least one independent spin displacement with coefficient $1$ or $-1$. Such a displacement has density $J_R$ or $J_R^2$ with a uniform $1+\epsilon$ bound. The same holds trivially for the root position. Conditional on the other variables, the mass in any translated $\delta R$ ball tends uniformly to zero with $\delta$ by Hölder. This also proves that odd $k$ gives zero in the limit.

On a chosen paired region put $r=1\vee|z-w|_2$ for an energy pair. The projection of $\varepsilon_z\varepsilon_w$ onto the exterior of a ball of radius $4r+10$ at $z$ has supremum at most $C d_r^2$. For large $r$ first predict separately on disjoint balls of radius $r/5$, using (3), then project again. Bounded radii use the trivial estimate. The first projection onto the large concentric exterior is supported on its adjacent layer by the Markov property. Hence (2) shows that its projection on the exterior at radius $\delta R/5$ differs from $H(z-w)$ by at most
$$
 C\left(\frac{r}{\delta R}\right)^\kappa d_r^2 .
$$
Take $\xi/\delta$ sufficiently small for (2). These large balls and the balls of radius $\delta R/5$ about each spin are mutually separated. Condition on the common exterior. Products of the conditional means then give the exact expectation. Replacing each pair projection by $H(z-w)$, and undoing the remaining spin projections, gives the product of covariances times the unmodified spin moment. After normalization and summation the total error has upper limit at most $C_{k,\ell,\delta}(\xi/\delta)^\kappa$. Indeed (3) bounds the normalized spin projections at fixed $\delta$, and each pair has bounded integrated mass from the squared kernel in §2.

For this factored expression the restrictions can now be dropped. A weighted energy pair has the form
$$
 \frac{1}{R^3}\sum_z f(z/R)
       \sum_w \frac{H(z-w)}{V_R}\,g(w/R).
$$
The displacement kernel is nonnegative and has asymptotic mass one on any fixed multiple of the $R$-ball, and vanishing mass on each fixed multiplicative shell. By (6) this tends to $\int fg$, first for continuous tests and then by upper and lower step approximations for Riemann-integrable tests. Distinct pairs and the spin factors have vanishing contribution from excluded collisions, by the same independent-root argument just used, with (4) for the pair displacements and (5) for the spin list alone. Send $\xi\downarrow0$ at fixed $\delta$, then $\delta\downarrow0$. Summing over pairings gives the Wick polynomial times the limiting pure spin moment. Equation (8) gives uniqueness and convergence of all joint real exponential moments. White noise has the stated conformal weight by a change of variables in its covariance. Independence gives joint covariance in law.

## 5. Topology

For each compact cube multiply by a smooth cutoff identically one there and periodize on a larger cube. The expected squares of the Fourier coefficients of either field are bounded independently of the frequency and of $R$ by (8), applied to their real and imaginary parts. The expected squared $H^{-s'}$ norm is bounded for each $s'>3/2$. For $s>s'$ the corresponding balls are compact in $H^{-s}$ after closure by Fourier truncation. Use an exhaustion and summable probability errors to get local tightness. The test convergence identifies every limit. This proves the asserted joint convergence in $H^{-s}_{\rm loc}$. The Riemann-integrable tests used above are defined in the limit by second-mean extension, which agrees with smooth tests by the covariance formulas.
