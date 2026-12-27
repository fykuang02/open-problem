# PC-11093 · Certified pair integrals through saturation in three-dimensional RSA

**Partial answer to [the hard-sphere question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011093/).** I give finite-dimensional integrals with a terminating accuracy test for the saturation fraction and every fixed positive-width radial bin, uniformly from a specified positive time through saturation. They also control the pair density in weighted local $L^1$. At each finite time there is a pointwise bound at every separation. For example at time $1/200$ and distance $3/2$ the interval for $g_2$ is $[1.00104966,1.00134689]$. The earlier density claim is withdrawn. The classical covering estimate gives $\phi_s\ge\tau_3/8\approx0.1790$.

The construction gives an almost-everywhere representation at saturation. The integrated error does not imply effective pointwise errors there or evaluate the contact singularity. The finite-dimensional procedure can be very expensive.

Use diameter one. For diameter $D$ substitute $r/D$ and $tD^3$ for separation and trial time. Trial proposals form a Poisson process of unit intensity per space-time volume. Ignore overlaps at exact equality, and accept a proposal only if **accepted** predecessors are at distance at least one. Write $v=4\pi/3$ for the exclusion volume. The occupied fraction is $v\rho_t/8$ for center intensity $\rho_t$. This is the homogeneous infinite-volume RSA model. The finite-time local construction below also follows from taking large boxes with a fixed number of independent trials at the indicated density of trials. For fixed buffered regions the binomial input converges locally to the Poisson input and the factorial chain bound below holds by bounding falling factorials by powers.

[Zhang and Torquato](https://arxiv.org/pdf/1402.4883) simulate saturated packings. [Torquato, Uche and Stillinger](https://arxiv.org/pdf/cond-mat/0608402) distinguish true and ghost RSA, and [Jadrich, Lindquist and Truskett](https://arxiv.org/pdf/2204.08979) develop a replica approach. [Schreiber, Penrose and Yukich](https://arxiv.org/pdf/math/0610680) establish stabilization for saturated packing. My aim is an explicit finite integral error certificate for the infinite-volume pair observable.

## 1. Two inserted proposals

Let $p(s)$ be the probability that a proposal inserted at the origin at time $s$ is accepted, and $p_r(s,u)$ the probability of accepting both specified proposals at distance $r$ and times $s,u$ in a fresh Poisson background. Include their effects on later decisions. By the Poisson factorial moment formula,
$$
 \rho_t=\int_0^t p(s)\,ds,\qquad
 H_t(r)=\rho_t^2 g_2(r;t)=\int_{[0,t]^2}p_r(s,u)\,ds\,du. \tag{1}
$$
Indeed in a bounded window one may condition on the number of proposals and sum over all ordered distinct choices, cancelling the corresponding factorials in the Poisson weights. The infinite-volume limit is justified next. For $r<1$ the second expression vanishes.

An acceptance decision depends on earlier decisions reached by successive steps of length less than one and strictly decreasing times. From one given proposal by time $t$, the expected number of chains through $m$ background proposals is at most $(vt)^m/m!$, by integrating these positions and ordered times. Thus all ancestors lie in a finite random region almost surely. For a pair, any ancestry leaving the union of the radius-$m$ balls must contain such a chain from the **last** inserted proposal it visits. Truncate to that union, with no exterior input. The absolute error in $H_t$ is at most $2t^2(vt)^m/m!$. The single insertion has error at most $t(vt)^m/m!$. These estimates are uniform in $r$.

For any bounded computational box $B$ containing the buffers, use the integral
$$
 e^{-|B|t}\sum_{j=0}^J\frac1{j!}
 \int_{(B\times[0,t])^j} F(z_1,\ldots,z_j)\,dz_1\cdots dz_j . \tag{2}
$$
Here $F$ runs the time-ordered acceptance rule including any insertions, then returns the chosen indicator or count. If $|F|\le M$, the omitted part is at most $M\mathbb P(\operatorname{Pois}(|B|t)>J)$. For (1) multiply this error by the volume of the insertion time domain. For rational or algebraic parameters the regions of constant output have polynomial inequalities. Subdivision with certified sign tests after real quantifier elimination, or upper and lower Darboux sums on semialgebraic cells, gives arbitrary precision since boundaries have measure zero. The exponential and Poisson tails have elementary interval bounds.

## 2. A short-time bound with small integrals

For $r\ge1$ let $w=v(4+r)(2-r)^2/16$ for $r\le2$ and $w=0$ beyond. This is the intersection volume of two unit balls, by spherical caps. Define
$$
 L_t=(1-e^{-vt})/v,\qquad
 B_t(r)=2\int_0^t\int_0^u e^{-vs-(v-w)u}\,ds\,du.
$$
Then
$$
 L_t\le\rho_t\le L_t+v^2t^3/6,\qquad
 B_t(r)\le H_t(r)\le B_t(r)+v^2t^4/3 . \tag{3}
$$
For the first inserted center at time $s<u$, require its ball empty of proposals up to $s$. Require the part of the second ball outside the first empty up to $u$. This suffices because the first acceptance rejects all later proposals inside its ball. If both are accepted without this sufficient condition, some proposal in a forbidden region was rejected by an even earlier **background** proposal. The first insertion cannot cause that rejection, by the specified region and time. An ordered-pair count gives probability at most $v^2(s^2+u^2)/2$. Integrating gives (3), and a single insertion uses the first term alone. The [test](check.py) encloses the exponentials by alternating Taylor polynomials.

## 3. The classical saturation lower bound

As the [reviewer](https://github.com/OpenRSI-Foundation/physics-commons/issues/9237#issuecomment-8107193084) noted, my previous $93/608$ estimate is weaker than the classical Coxeter–Few–Rogers covering bound (1959), see [Eq. (43) and its definition of $\tau_d$](https://arxiv.org/pdf/1009.1443#page=19). I withdraw the claim to a new saturation lower bound.

Indeed the closed balls of radius one cover space almost surely at saturation, by the argument below on countably many compact boxes. The covering density is $v\rho_\infty=8\phi_s$. For a direct passage to intensity, the centers in a cube of side $R+2$ cover the concentric cube of side $R$. Repeat this finite covering with period $R$. Counting possible repeats only increases density, so the covering bound gives $v\rho_\infty(R+2)^3\ge\tau_3 R^3$ after expectation. Let $R$ tend to infinity. The simplex formula uses a regular tetrahedron of side two, volume $2\sqrt2/3$, circumradius $\sqrt{3/2}$ and solid angle $3\arccos(1/3)-\pi$ at each vertex. Thus
$$
 \tau_3=\frac{4(3/2)^{3/2}(3\arccos(1/3)-\pi)}{2\sqrt2}
 \approx1.4323.
$$
This comparison is independent of the finite-time enclosures and the stopping certificate.

## 4. A terminating saturation certificate

Fix $W=[0,1]^3$, a rational $R>1$ and $K=[-R,1+R]^3$. For any measurable $E\subset[0,R]$ count ordered distinct accepted pairs with first center in $W$ and separation in $E$. Its expectation is
$$
 M_t(E)=\int_E 4\pi r^2 H_t(r)\,dr. \tag{4}
$$
Use monotone convergence in time for (1) and (4), including $t=\infty$. This defines a locally integrable saturated density with radial measure $4\pi r^2dr$. All realized counts in $K$ are at most a deterministic integer $P$, for example any integer greater than the volume of $K$ enlarged by $1/2$ on every face divided by $v/8$. Ordered pair counts are at most $P^2$.

For an integer $T$ enlarge $K$ by one on each face to $K'$, then by another $m$ to a box $B$. Process the proposals in $B$ up to $T$. With probability of error at most
$$
 e_T=|K'|T\,\frac{(vT)^m}{(m+1)!},
$$
every decision in $K'$ agrees with the infinite process up to that time. This follows by integrating the ancestry estimate over all possible root times and sites in $K'$. Let $U_T$ be the finite-box probability that **closed** unit balls around accepted centers in $K'$ fail to cover $K$ by $T$. This is a semialgebraic predicate in (2) since the uncovered point is an existentially quantified variable.

For any time $t$, use the finite-box process stopped at $\min(t,T)$. Denote its expected pair and $W$ counts by $M^B_{\min(t,T)}(E)$ and $\rho^B_{\min(t,T)}$. Then simultaneously
$$
 \begin{aligned}
 0&\le M_t(E)-M_T(E)\le P^2(U_T+e_T) &&(t\ge T),\\
 |M_t(E)-M^B_{\min(t,T)}(E)|&\le P^2(U_T+e_T),\\
 |\rho_t-\rho^B_{\min(t,T)}|&\le P(U_T+e_T).
 \end{aligned} \tag{5}
$$
On agreement and coverage there can be no future acceptance in $K$ almost surely. The uncovered candidates at exact distance one lie on a finite union of null surfaces. Before $T$ agreement alone suffices. The same coupling controls integration of any test bounded by one in absolute value with an extra factor two.

Take $m=T^2$, so $e_T\to0$. Almost surely only finitely many centers are ever accepted in $K'$, by packing. Their closed unit balls cover $K$ almost surely. Otherwise a relatively open part of $K$ with positive volume would remain uncovered, contradicting the almost sure presence of proposals in every rational open subbox at arbitrarily late times. Thus the true failure probability tends to zero and its difference from $U_T$ is at most $e_T$. Compute $U_T$ by (2) to error at most $1/T$, for example, including truncation. Increasing $T$ until the resulting upper error in (5) is small enough must terminate. There is no need to assume a power law for the approach to saturation.

For $t\ge t_0>0$, (3) gives the common positive lower bound $L_{t_0}$ on $\rho_t$. Thus (5), with the integration errors in (2), gives arbitrarily short enclosures of
$$
 \frac{M_t([a,b])}{\rho_t^2\,4\pi(b^3-a^3)/3},\qquad 0\le a<b\le R ,
$$
as well as $\phi_s$. The finite algorithm applies directly to algebraic endpoints. The uniform-in-time truncation can also be combined with (1) at the single cutoff time $T$ to obtain weighted $L^1$ accuracy for the whole saturated curve. Indeed $H_\infty-H_T\ge0$ and its weighted integral is bounded by the first line of (5). This last distinction matters at contact, where small integrated errors can hide arbitrarily large pointwise errors.

[Code](check.py) · [Output](check_output.txt) · [Record](log.md). Run `python -B -I -X utf8 check.py`. The checks concern explicit low-dimensional bounds. The general saturation quadratures have not been evaluated at high dimension.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
