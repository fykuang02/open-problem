# A dynamical cost above the one-time entropy bound for persistent hard-sphere fluctuations

Work on the unit three-torus with elastic hard spheres of diameter $\epsilon$, activity $\mu=\epsilon^{-2}$ and empirical measure $\pi_t=\mu^{-1}\sum_i\delta_{(x_i(t),v_i(t))}$. Use the grand-canonical measure in [Bodineau, Gallagher, Saint-Raymond and Simonella (BGSS)](https://arxiv.org/pdf/2008.10403), Eq. (1.1.6). Let $M$ be the unit-temperature centered Maxwellian of mass one. Start from a probability density $f_0$ with $\ell=\log(f_0/M)$ bounded continuous, including small spatial perturbations. Write $H(F|f_0)=\int F\log(F/f_0)$ for unit-mass densities.

[Qingyun Qian, #11106](https://github.com/OpenRSI-Foundation/physics-commons/issues/11106) proves an arbitrary-time upper bound on probabilities from the largest entropy along a history, and matching exponents on its regular equality class. See the [proof](https://github.com/QingyunQian/OpenProblemHunter/blob/9512dcec30792e0c8439ea2690ae80cd0e146f8f/problems/mathematical-physics/PC-003824-long-time-deviations/proof.md). Here I consider paths **outside** that class. The gas is required to maintain a spatially homogeneous, non-Maxwellian velocity law. The cost of doing so exceeds the static cost, even for the weak empirical topology. If total kinetic energy is also measured there is a matching exponent for a family indexed by the time horizon.

## Statement

Choose a smooth bounded nonconstant $h$ with bounded first derivatives (for instance $h(v)=\eta\cos v_1$, $\eta\ne0$), and put $F=M e^h/\int M e^h$. For $0<s\le1$ set $F_s(v)=s^{-3}F(v/s)$. Write $C_{\rm lo}, C_{\rm hi}$ for the local lower and upper **costs** of any specified path, i.e. take the liminf and limsup as $\epsilon\to0$ of $-\mu^{-1}\log P$ of a radius-$\delta$ path ball and then let $\delta\downarrow0$. Use weak finite-measure convergence and Skorokhod $J_1$. At the constant target this gives the same shrinking neighborhoods as uniform weak distance. In the energy version intersect the event with

$$
 |E(\pi_0)-E(F_s)|<\delta,\qquad E(\nu)=\int |v|^2/2\,d\nu .
$$

The extra scalar is conserved by the exact flow. Use $d\lambda=((v-v_*)\cdot\omega)_+\,dv\,dv_*\,d\omega$ and elastic primes. Define
$$
 D(F)=\tfrac14\int(\sqrt{F'F_*'}-\sqrt{FF_*})^2\,d\lambda>0.
$$

There exists $t_*>0$ depending only on $F$ such that for **every** fixed $T>0$ and $0<s\le1$ with $sT\le t_*$, the constant history $F_s$ on $[0,T]$ satisfies, with $B=H(F_s|f_0)$ and $J=sT D(F)$,

$$
 B+s^2J\le C_{\rm lo}^{\rm weak}\le C_{\rm hi}^{\rm weak}\le B+J,\qquad
 C_{\rm lo}^{\rm energy}=C_{\rm hi}^{\rm energy}=B+J. \tag{1}
$$

For $s<1$ and $T>0$ the first inequality in (1) is strict. For the **fixed** profile $F$ at any $T$, the lower bound on weak cost is $H(F|f_0)+\min(T,t_*)D(F)$, by restricting the observation to an initial segment. This is a strict improvement over $B$ in #11106 for these histories. The zero-time cost may include preparation of the atypical profile. No uniformity as $s\downarrow0$ in the microscopic limit is used. Long exact observations here still have short duration in the slow particles' kinetic units.

## 1. Making a stationary trajectory an exposed short-time target

Set $Z=\int\sqrt{FM}$, $G=\sqrt{FM}/Z$ and $p=\log(F/G)=\tfrac12\log(F/M)+\log Z$. Use $G$ as auxiliary initial density. It satisfies the BGSS Gaussian hypothesis, and $G e^p=F$. For the BGSS Hamiltonian
$$
 \mathcal H(F,p)=\tfrac12\int FF_*(e^{\Delta p}-1)\,d\lambda,\qquad
 \Delta p=p'+p_*'-p-p_*,
$$
one has $FF_* e^{\Delta p}=\sqrt{FF_* F'F_*'}$. The collision involution with normal reversed preserves $d\lambda$ and leaves this last product fixed. Hence $\partial_p\mathcal H=0$, so the constant trajectory is a strong solution of BGSS (1.4.6)–(1.4.7). Convexity and the same involution give the exact dynamical cost per unit time $-\mathcal H(F,p)=D(F)$. This is positive: otherwise the continuous $h$ is a collision invariant. In fact $h(a+z)+h(a-z)$ must depend only on $|z|$ for each $a$ because reflections realize all relative directions. Its second-order expansion implies a scalar Hessian at every $a$, hence a constant Hessian by vanishing mixed derivatives. Boundedness would force constancy. Changing variables gives $D(F_s)=sD(F)$.

Apply BGSS Theorems 3, 8 and 9 to the constant target, with $r>\|p\|_{W^{1,\infty}}$. For a fixed duration $0<t\le t_*$ the weak cost from $G$ is exactly
$$
 H(F|G)+tD(F). \tag{2}
$$
Here and below $t_*$ can be shortened to leave strict margins in the testing bounds.

For clarity, (2) also holds with the energy observation. The lower bound on cost follows by inclusion. For the other direction use the BGSS exponential tilt in §§7.1 and 7.3.2. The exposing test $g$ solves their (7.1.17), with final value $p$ and transport derivative $D_u g=\partial_F\mathcal H(F,p)$, of at most linear growth by (7.1.18). Let
$$
 A_g(\pi)=\langle\pi_t,g(t)\rangle-\int_0^t\langle\pi_u,D_u g\rangle du.
$$
Tilt by $\exp(\mu A_g-\mu I_\epsilon(t,g))$ with $I_\epsilon$ the normalized log moment. The identities (7.1.19)–(7.1.20) and (7.3.5) give $A_g(F)-I(t,g)$ equal to (2). For the energy, take the variation $\tilde g=|v|^2/2$, with $D_u\tilde g=0$. Small positive and negative multiples are allowed in $g+\lambda\tilde g$ by the quadratic envelope (7.0.2), enlarging the constant and shortening $t_*$ beforehand if necessary. Thus Theorem 5 and the directional derivative identity (7.3.9) apply, as for smooth bounded variations. Chernoff's inequality with both signs and differentiability at zero imply convergence under the tilt of $A_{\tilde g}(\pi)=E(\pi_t)$ to $E(F)$. The same argument applies to $A_g$ and total mass.

Here are details for passing to path balls. Finite smooth space-time tests of compact velocity support can be written as $A_{\tilde g}$ by solving backward transport with final value zero. These tests thus converge under the tilt. Tightness also transfers: the second moment of the tilt density is at most $\exp(C\mu)$ since $|A_g|\le r\,\pi_0(1)+Ct(\pi_0(1)+E(\pi_0))$ by conservation, and the original grand-canonical law has a Gaussian velocity envelope. Shorten $t_*$ for the factor 2. Cauchy–Schwarz now transfers the superexponential modulus bound (7.3.13). On bounded mass and energy sets the Fourier–Hermite tests separate measures and the modulus gives weak equicontinuity by compactness, as in #11106. Mass and energy are tight by the preceding test argument. Consequently all subsequential limits are continuous and identified by the space-time tests, giving convergence in probability to the constant path. Restricting to the joint ball and $|A_g(\pi)-A_g(F)|<\delta$ under this tilt and undoing the tilt proves the required bound.

## 2. Changing temperature and controlling energy that escapes weak detection

Let $G_s=s^{-3}G(v/s)$. Starting from $G_s$ amounts to multiplying all initial velocities by $s$ and running the same hard-sphere dynamics at time $su$. The spatial exclusion and activity stay fixed. For each fixed $s>0$ the scaling is a homeomorphism on the weak path spaces in question and preserves the additional energy topology up to a constant factor. Thus (2) transfers to $G_s$ on $[0,T]$ with cost $H(F_s|G_s)+J$.

For all normalized one-particle laws used here the grand partition function has log equal to $\mu+o(\mu)$. Indeed the upper bound drops exclusion, and for the lower bound retain $N=\lfloor\mu\rfloor$ and insert points successively. The loss in log is at most $O(N^2\epsilon^3)=o(\mu)$ by bounded position density, in addition to $O(\log\mu)$ by Stirling. Hence the log likelihood per $\mu$ for changing from $G_s$ to $f_0$ equals
$$
 \langle\pi_0,\log(f_0/G_s)\rangle+o(1),\qquad
 \log(f_0/G_s)=b_s(x,v)+(s^{-2}-1)|v|^2/2
$$
with $b_s$ bounded continuous at each fixed $s$. On the joint ball this transfers (2) with the exact cost $B+J$, proving the energy assertion and the upper bound on weak cost.

The missing term in a weak neighborhood is controlled by splitting according to excess energy. Fix $e>0$. On $E(\pi_0)\le E(F_s)+e$, the preceding likelihood and the **weak** estimate from $G_s$ give a lower cost bound
$$
 B+J-(s^{-2}-1)e. \tag{3}
$$
On the complement the initial law alone gives cost at least $B+e$. Indeed for $0<\lambda<1$ and bounded continuous $h_0$, exponential Markov applied to $h_0+\lambda |v|^2/2$ at time zero gives at least
$$
 \langle F_s,h_0\rangle+\lambda(E(F_s)+e)
 -\int f_0(\exp(h_0+\lambda|v|^2/2)-1).
$$
The log-moment upper bound follows by dropping exclusion in the numerator. Optimize over $h_0$ by truncating $\log(F_s/f_0)-\lambda |v|^2/2$ (integrability follows from the Gaussian bounds). This yields $B+\lambda e$, then let $\lambda\uparrow1$. Equating the two bounds by $e=s^2J$ proves (1). This split avoids assuming weak convergence controls particle energy.

## 3. Strict improvement for each fixed cold profile

For $s<1$, write $a=s^{-2}-1>0$ and $e_0=s^2J>0$. Under the exposing tilt in Section 1 at time $sT$, the event that energy exceeds its target by $e_0/(2s^2)$ has a positive exponential cost $c$ at speed $\mu$. Indeed the directional derivative for the terminal energy test equals its target mean, so a sufficiently small fixed positive Chernoff parameter gives a strictly positive gap. In physical velocities this threshold on the excess is $e_0/2$.

On a weak path ball with excess bounded above by $e_0+1$, undoing this tilt in scaled coordinates costs the same exponent as at the target, up to an error going to zero with the ball radius. To see this, $g(t)$ is bounded continuous, and the time integrand $D_u g$ is continuous with at most linear velocity growth. At fixed $s$ the scaled energies are bounded throughout by conservation. Cutting the integrand at speed $R$ therefore incurs a uniform $O_s(1/R)$ error. On the remaining compact set uniform weak closeness suffices by uniform approximation in time. This controls $A_g$ itself without assuming convergence of the energy.

Split now at physical excesses $e_0/2$ and $e_0+\eta$ with $0<\eta<\min(1,c/(2a))$. Below the first split use (3), gaining $a e_0/2$ over $B+e_0$. Between the splits use (3) with $e=e_0+\eta$, **adding** the tilted cost $c$ by the previous paragraph. The gain is at least $c-a\eta$. Above the second split the initial entropy estimate gains $\eta$. All three gains are strictly positive, proving the assertion.

## An explicit test and limits

For $h=\eta\cos v_1$ the incoming velocities $(1,0,0),(-1,0,0)$ can scatter to $(0,1,0),(0,-1,0)$, changing the pair sum of $h$ on an open set. The programmed checks compare the involution identity on elastic collision pairs, verify thermal scaling of the flux and balance the two costs. They do not estimate gas probabilities.

The extra dynamic cost is observed for every finite horizon. The full weak cost for $s<1$ remains undetermined within the bounds (1). The proof does not add costs of disjoint windows or establish the full long-time principle for a fixed thermal speed. In particular it does not transfer chaos from a tilted window to subsequent unconditioned motion.

## Research record

[PC-3824](https://openrsi.foundation/openrsi-physics/commons/p/PC-003824/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Checks an elastic scattering and reversal, strict pair dissipation, velocity scaling and the energy-threshold balance. The program does not simulate a rare microscopic path.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
