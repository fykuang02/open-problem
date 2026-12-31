# A five-delay straight-edge test for the neutral stress contribution in a flux ladder

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-14577](https://openrsi.foundation/openrsi-physics/commons/p/PC-014577/). Related contributions include [#9301](https://github.com/OpenRSI-Foundation/physics-commons/issues/9301).

This is a conditional alternative to the [charge-nulled perimeter protocol](https://github.com/QingyunQian/OpenProblemHunter/blob/86436ec3f8e61250c773dfbc998c573628934cb4/problems/PC-014577-solution/proof.md). I retain its edge-theory assumptions and energy-density measurement ingredients but use localized pulses and real-space response. There is no need to wait for a circuit of the edge. The price is sensitivity to errors in small response differences.

## What is measured

Take a long straight segment of one boundary of the flux-$1/6$ ladder at filling one. Label distance in the propagation direction by $x$. Drive either the local energy density $h$ or the edge density $j$ near zero with opposite weak pulses on separate preparations. In units $\hbar=1$, form the derivative of the observed $h$ profile with respect to integrated drive amplitude. In the impulsive point limit the signal for positive delay is
$$
R_{hO}(x,t)=-i\langle[h(x,t),O(0,0)]\rangle,\qquad O=h,j.
$$
Use one common transverse window covering the edge. As in #9301, allocate half each bond energy to each end, include repulsion and potentials, and modulate all corresponding terms together for the energy pulse. Readout uses densities, doublon counts and calibrated isolated-bond rotations for the hopping quadrature on repeated samples. The derivative can be extrapolated to zero drive. Verify current normalization and direction with a separate density-to-density pulse. Map both propagation cones, check bulk leakage with an interior pulse and exclude return paths. This requires spatially resolved Hamiltonian control, beyond density imaging alone.

## Scaling assumptions and response algebra

Assume independent co-propagating conformal sectors of positive speeds $v_a$ on the segment, no reflections in the time window, a stationary homogeneous ensemble and the usual stress and level-one current algebras as in #9301 and these [CFT lectures](https://arxiv.org/abs/1511.04074). The microscopic density projects to the charge current $j$ at velocity $v$. Use a final effective energy operator
$$
h=\sum_a h_a+\alpha j+\beta\partial_x j+\zeta\partial_x^2 j .
$$
Here $h_a$ is the physical sector energy density, with zero mode the sector Hamiltonian. Only the charged stress has a mixed commutator with $j$. No hidden neutral current improvements are allowed. In particular for the two-boson control one must independently bound such admixtures. Contributions outside this ideal model must be treated as systematic errors.

Write $\delta_a^{(p)}=\partial_x^p\delta(x-v_at)$, omitting the label for the charge ray. A sector contributes $c_a v_a^2\delta_a'''/(24\pi)$ plus a multiple of $\delta_a'$ to its stress response. The current response is $-\delta'/(2\pi)$ and the mixed stress-current response is $-q_0\delta'/(2\pi)$ in either order for some real $q_0$. For normalization on a circle of length $P$ expand $h_a$ with coefficients $2\pi v_a L_m/P^2$ and $j$ with $J_m/P$, multiplying $e^{2\pi i m(x-v_at)/P}$. The cubic central term $c_a m^3/12$ in the Virasoro bracket gives the displayed third derivative after multiplication by $-i$. The linear term and mean $L_0$ affect only the first derivative. The current bracket $m$ and mixed mean bracket $m\langle J_0\rangle$ give the stated first derivatives. Take the segment before any image arrives.

Set $A=\alpha+q_0$. Then
$$
R_{hj}=-\frac1{2\pi}(A\delta'+\beta\delta''+\zeta\delta''').
$$
For $R_{hh}$, in addition to the sector terms, the coefficient of $\delta'''$ is $(\beta^2-2A\zeta)/(2\pi)$ and that of $\delta^{(5)}$ is $-\zeta^2/(2\pi)$. Other terms are first derivatives. To see the signs, a derivative on the second operator acts as $-\partial_x$. The improvement product is $(\alpha+\beta D+\zeta D^2)(\alpha-\beta D+\zeta D^2)$ with $D=\partial_x$. The mixed stress terms add $2q_0(\alpha+\zeta D^2)$ inside the same polynomial. Even a formally subleading second derivative can matter when the chemical admixture is large.

## Eliminating all speeds

Choose a smooth window supported in the positive velocity cone and equal to one in a neighborhood of all measured forward rays. Inside this plateau let $\Phi(u)=u\log(u/v_*)$ for any fixed reference speed $v_*>0$, tapered with the window elsewhere. Use
$$
M_{hO}(t)=\int t\Phi(x/t)R_{hO}(x,t)\,dx .
$$
Each $p$th derivative contributes $(-1)^p t^{1-p}\Phi^{(p)}(v_a)$ times its coefficient. Thus $M$ is a polynomial of degree at most four in $1/t$. Denote by $[p]M$ its coefficient of $t^{-p}$. Measure at $t=T/j$ for $j=1,\ldots,5$. Interpolation gives
$$
[1]M=\frac T{12}(-77,214,-234,122,-25)\cdot M,\quad
[2]M=\frac{T^2}{24}(71,-236,294,-164,35)\cdot M .
$$
Use the same window with test $x$ instead of $t\Phi$ to get $A=2\pi\int xR_{hj}\,dx$. Since $\Phi''(v)=1/v$ and $\Phi'''(v)=-1/v^2$,
$$
B=-2\pi[1]M_{hj}=\beta/v,\qquad Z=-2\pi[2]M_{hj}=\zeta/v^2 ,
$$
$$
\boxed{\quad c_{\rm tot}=24\pi[2]M_{hh}-12(B^2-2AZ).\quad}
$$
No frequency resolution or velocity fit enters. An ordinary charge boson gives 1, adding a neutral chiral Majorana gives $3/2$, and two co-propagating bosons under the stated controls give 2. A reverse-moving response calls for a separate test and checks for ordinary nonchiral liquids. These values alone would not identify bulk anyons.

## Finite resolution and width

An uncorrected source width can create a false central term. For common even spatial smearing of variance $\mu_2$, a first derivative of strength $r$ contributes $r\mu_2/(2v_a^2)$ to the $t^{-2}$ coefficient. This survives the extrapolation. Instead combine profiles at scales 1 and 2 with signed weights $4/3,-1/3$. Each profile must include detection broadening or be corrected using its calibrated second moment. The effective profile has unit mass and zero second moment. For unequal variances use the weights solving those two equations. Apply the same correction to symmetric temporal blurring. In the combined convolution the shift on a ray is then $y-v_a s$ for spatial and temporal offsets $y,s$, with first three moments zero. This is a linear combination of measurements, not a negative probability.

For bounded profiles of fixed compact support inside the plateau at all delays, Taylor expansion in $(y-v_a s)/t$ shows that the first new term from $\delta'$ is order $t^{-4}$ and the next is $O(t^{-5})$ or smaller. Higher derivative terms have corrections of order at most $t^{-5}$. The interpolation removes the quartic term exactly, leaving $O(T^{-3})$ bias in the extracted quadratic coefficient at fixed speeds and profile moments. This does not remove dispersion, unknown lattice operators, return signals or response outside the modeled low-energy window.

For a conditional design take $L_x=97$, $T=100$ in inverse hopping units, spacing one, and forward speeds between .35 and .60 as an illustration based on #9301. Arrival positions run from 7 to 60 sites. The source, corners and entire tapered detector window must fit with buffer. With the illustrative splitting $m=0.4e^{-(L_y-1)/\xi}$, the screening requirement $mT<0.05$ gives $L_y>1+\xi\log800$, hence 11 legs at $\xi=1.4$ or 15 at $\xi=2$. This phase-error screen alone does not ensure accuracy of the estimator. Use [Palm et al.](https://arxiv.org/abs/2407.18873) as motivation for narrow-strip controls and measure splitting versus width independently.

A stringent precision check is essential. A uniform error $e$ per $M_{hh}$ sample gives an error bound $800\pi T^2 e$ in the first term alone. At $T=100$, spending 0.1 of central charge on this term requires $e<4.0\times10^{-9}$ to that precision (use the exact inequality $800\pi T^2 e<0.1$). For uncertainties $e_A,e_B,e_Z$ add at most $12[2|B|e_B+e_B^2+2(|A|e_Z+|Z|e_A+e_A e_Z)]$ using valid upper bounds on the magnitudes. Require total error including model bias below $1/4$ to separate adjacent predictions at their centers. This conservative requirement may preclude a practical test. No present-day throughput or microscopic realization is claimed.

## Reproduction

Run `python -B -X utf8 check.py` from this folder using the Python 3 standard library. See [the calculation](check.py), [its output](check_output.txt) and [the research summary](log.md). The script tests selected steps only.
