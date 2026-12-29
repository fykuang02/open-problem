# Squared-rapidity tests in a two-particle kinetic model without backflow

Feng-Yuan Kuang · Huazhong University of Science and Technology

[Physics Commons PC-9422](https://openrsi.foundation/openrsi-physics/commons/p/PC-009422/) · Partial result · Theory and synthetic controls

## Objective

The two Newton's cradle experiments highlighted in [the GHD perspective](https://arxiv.org/pdf/2311.03438) showed similar relaxation in ordinary momentum. I derive a test on the **change** of the rapidity profile. **Scope.** In the paired kinetic model **without backflow** specified by (1), for centered incoming pairs all transverse transitions by two oscillator quanta, including reverse events, give zero change against every periodic function of suitably scaled squared rapidity. For nonzero pair centers I give a bound quadratic in their spread, uniform in the relative rapidity. A second set of tests reconstructs the net transfer between energy intervals in the same centered, no-backflow model. None of these transverse conclusions, including (2) and (3), is asserted for the general finite-coupling Lieb–Liniger gas.

For comparison I treat a specific elastic channel available to an integrability-breaking interaction. Every nonpermuting elastic three-body outcome from two ideal narrow beams has strictly positive loss of a particular cosine observable. Even agreement through the seventh rapidity moment need not obscure the distinction. These are kinematic statements. I do not calculate the frequency of this channel in dysprosium, infer experimental rates, or assume that all dipolar collisions have this form.

## 1. The profile observable and the trap

Use wave-number rapidity $\theta$, with axial energy $\hbar^2\theta^2/(2m)$ in the Lieb–Liniger description. For the transverse test let $y=\theta/\theta_*$ with $\theta_*=\sqrt{2}/\ell_\perp$, $\ell_\perp=\sqrt{\hbar/(m\omega_\perp)}$. Take all populated transverse bands together, with identical axial mass and known axial force. Use a rapidity density $f(x,y,t)$ per initial particle in these coordinates and define $P_t(dy)=\int f(x,y,t)\,dx\,dy$. Sum over tubes where appropriate. Assume a conservative kinetic balance

$$
 \partial_t f+\partial_x J+\partial_y(af)=I,\qquad
 a=F_x/(\hbar\theta_*) ,
$$

where $F_x$ denotes the axial force, and spatial fluxes have no net contribution at the ends. Force terms that are subtracted must be specified consistently to avoid counting them again in $I$. For $h$ a function of squared rapidity define the loss on an observation interval by

$$
 D[h]=\int h(y^2)(P_{t_0}-P_{t_1})(dy)
       +\int_{t_0}^{t_1}\!\!dt\int dx\,dy\,2y h'(y^2) a f
     =-\int_{t_0}^{t_1}\!\!dt\int dx\,dy\, h(y^2) I .
$$

This follows by integration by parts with sufficient decay. It can be applied to successive windows without a relaxation-time fit. Ignoring the force term costs at most $2\|h'\|_\infty\int |ya|f\,dt\,dx\,dy$. A homogeneous window or a separate spatially resolved calibration may be needed. Two global snapshots alone generally do not fix the force term. Other sources, including losses and rapidity drift during readout, must likewise be bounded or included.

## 2. The transverse collision rule without backflow

Adopt the bare two-particle rapidity map in [Møller et al., Eq. (5) and following text](https://arxiv.org/pdf/2006.08577). Two incoming rapidities in the scaled coordinate, $u\pm r$, become $u\pm s$ upon depositing $2\hbar\omega_\perp$ in transverse excitation. Here $r^2=E\ge1$, $s^2=E-1$. A deexcitation reverses the map. Define positive event measures $W_+$ and $W_-$ on $(u,E)$ by counting the participating particle mass in each direction divided by the initial particle count, integrated over the window. A particle can contribute repeatedly. Put $W=W_+-W_-$ and $B=W_++W_-$. I assume a paired gain and loss description in the weak form

$$
 D[h]=\int [A_h(u,r)-A_h(u,s)]\,dW,\qquad
 A_h(u,r)=\frac{h((u+r)^2)+h((u-r)^2)}2 .                   \tag{1}
$$

**What (1) excludes.** Only the two specified rapidities change in each event. All other rapidities remain fixed, and momentum and energy balance close on this pair and the transverse excitation. At finite Lieb–Liniger coupling the spectators can also shift. [Møller et al., discussion of Eq. (30)](https://arxiv.org/pdf/2212.12349#page=7) explicitly describe neglect of backflow in the kinetic collision term. Their [derivation on p. 29](https://arxiv.org/pdf/2212.12349#page=29) shows shifts of both momentum and energy in the more general balance. With those shifts the outgoing pair center and relative energy need not be the values in (1), and the spectators themselves contribute to the test. Centering the incoming pair does not suppress these effects in general. In particular the [reviewer's finite-ring observation](https://github.com/OpenRSI-Foundation/physics-commons/issues/12006#issuecomment-8174452439) lies outside this closure.

The rate may depend on position, time, particle and hole factors, the state of other tubes, and the excitation history. The same event must be counted on both sides of the map. This is an assumption about the source. It should be checked when using simplified multiband closures, since energy balance can be imperfect there, as discussed in [the dissipative GHD benchmarks](https://arxiv.org/pdf/2212.12349). The test is independent of any fit to that rate.

For the linear function $h(e)=e$, (1) gives $D[h]=\int dW$. Under the same no-backflow assumption, for any twice differentiable one-periodic $h$ with bounded second derivative,

$$
 \boxed{|D[h]|\le 2\|h''\|_\infty\int u^2\,dB.}             \tag{2}
$$

Indeed periodicity aligns the arguments at their common base $z=E+u^2$. For fixed $z$, put $g(p)=[h(z+\sqrt p)+h(z-\sqrt p)]/2$. The difference quotient for $h'$ gives $|g'(p)|\le\|h''\|_\infty/2$ including the limit at zero. Apply this to $p=4u^2r^2,4u^2s^2$, separated by exactly $4u^2$. Thus there is no relative-energy prefactor in the bound. For a jump of $j$ such energy units the same proof inserts a factor $j$ inside the integral.

In particular $h(e)=\cos(2\pi e)$ gives $8\pi^2\int u^2\,dB$. The constant cannot be lowered uniformly. At integer $E>1$ the single forward loss is $-8\pi^2u^2+O(u^4)$ as $u\to0$ at fixed $E$. If all events are forward, the positive mass of $B$ is measured by the linear loss. With both signs the linear loss measures only net mass. An independent upper bound on the total event weight and its center spread is then needed. The relevant spread is event weighted, so simply substituting the width of the initial cloud could underestimate the error.

## 3. Recovering a net rate profile from the same measurements

Continue to assume (1), including fixed spectators. Take a smooth test $g$ compactly supported in $(0,\infty)$, and extend it by zero below zero. Define

$$
 h_g(e)=\sum_{j\ge0}g(e-j).
$$

The sum is locally finite and uniformly bounded along with the first two derivatives, because only a bounded number of translates overlap. At zero center the difference $h_g(E)-h_g(E-1)=g(E)$ gives

$$
 D[h_g]=\int g(E)\,dW .
$$

This determines the net energy-resolved flux measure on $[1,\infty)$, including any threshold atom. Equivalently a bin in the high energy can be recovered by summing the observed signed losses on all its integer upward translates. This last statement uses the centered case, finite total event measure and an actual signed loss measure, so the sum telescopes and its upper tail vanishes. Forward and reverse fluxes at the same energy cannot be separated without more information.

For finite $u$, expand the symmetric pair about its common base $r^2+u^2$ and bound the base shift separately. Then

$$
 \left|D[h_g]-\int g(E)\,dW\right|
 \le \int \big[2\|h_g'\|_\infty+
       2(2E-1)\|h_g''\|_\infty\big]u^2\,dB.               \tag{3}
$$

The same proof applies to smooth bins of width less than one without any amplification of derivative norms by the translates. This is useful where periodic tests give no discrimination. A profile consistent with a centered forward-only process must reconstruct a nonnegative measure. Negative reconstructed mass outside the error estimate signals reverse events or failure of that model.

### Sensitivity to breaking the two-particle rule

There is a conditional way to expose the missing term. Use the same incoming events to form the nominal output from (1), in each direction of the transition. Compare the **entire** outgoing squared-rapidity measure, including spectators, with that prediction. For each event $e$ let $\pi_e$ couple the two equal-mass outgoing measures in the per-initial-particle normalization. Define
$$
\mathcal B=\sum_e\int |z-z'|\,d\pi_e(z,z')
$$
for actual and nominal squared rapidities $z,z'$ (integrate over events in a continuum description). Since the inputs cancel, the mean value theorem gives
$$
|D_{\rm actual}[h]-D_{\rm pair}[h]|\le \|h'\|_\infty\mathcal B .
$$
This adds $\|h'\|_\infty\mathcal B$ to (2), or $\|h_g'\|_\infty\mathcal B$ to (3), for that matched event history. No estimate of $\mathcal B$ from a physical state or coupling is supplied here. This bookkeeping inequality does not give a closed finite-coupling prediction.

For a kinematic countercheck take one centered pair with squared rapidities $(2,2)$ and a centered spectator pair $(1,1)$. The bare model sends all four squared rapidities to one. Instead let the first pair leave with squared rapidity $1+\epsilon$ each and the second with $1-\epsilon$ each, retaining opposite signs in each pair. For $0<\epsilon<1$ the momentum and total axial energy change agree with those of the bare process. Yet the cosine loss per initial particle is $1-\cos(2\pi\epsilon)$, equal to $1/2$ at $\epsilon=1/6$. Here $\mathcal B=\epsilon$. This synthetic control illustrates the insufficiency of the two total conservation laws. It does not simulate Bethe rapidities.

For readout errors couple the measured coordinate $y+\xi$ to the true $y$. In a normalized snapshot the absolute error in the observable is at most

$$
 \|h'\|_\infty\left(2\sqrt{\mathbb E y^2\,\mathbb E \xi^2}
                 +\mathbb E\xi^2\right).
$$

Add the two snapshot errors and any force uncertainty. No independence of the error is assumed. This is relevant because [the intertube expansion study](https://arxiv.org/pdf/2510.05212) reports broadening during the readout itself.

## 4. A comparison on a dipolar collision scale

[Tang et al.](https://arxiv.org/pdf/1707.07031) report a nominal pair energy up to $h_{\rm P}\times9.0$ kHz and transverse frequency $19$ kHz, with $h_{\rm P}$ Planck's constant. This ratio to the two-quantum gap is about 0.237. For this comparison, choose $\theta_*$ equal to the incident beam wave number, **not** the much higher transverse threshold. This scale choice for an elastic sample is separate from the oscillator calibration for the transverse test. The test function remains $\cos(2\pi y^2)$ in each sample's specified units.

Suppose three rapidities $(1,1,-1)$ undergo an elastic redistribution with conserved sum and sum of squares. Include the reflected process as well. The possible final triples for the positive-sum input are

$$
 v_j=\frac{1+4\cos(\phi+2\pi j/3)}3,\qquad j=0,1,2 ,
$$

the circle of intersection of the plane and sphere. The cosine loss per participating particle is

$$
 L(\phi)=1-\frac13\sum_j\cos(2\pi v_j^2).
$$

This is positive except for permutations. Equality would require every squared rapidity to be an integer. The partitions of 3 into at most three nonnegative integers are $(3,0,0),(2,1,0),(1,1,1)$. Only the last allows signed square roots summing to 1. Thus **any** positive angular rate supported away from pure permutations gives a signal at the onset in the sharp two-beam limit. There is no uniform positive gap when arbitrarily small deflections are allowed. If some mass emerges with $v_j^2$ a distance at least $\delta\le1/2$ from an integer, that mass contributes at least $2\sin^2(\pi\delta)$ per unit mass. For broadened incoming beams subtract at most $2\pi^2$ times the incoming mass integral of $(y^2-1)^2$ from this lower bound, since $1-\cos z\le z^2/2$.

The elastic comparison is conditional. The microscopic dipolar system may exchange energy with interaction correlations, may scatter between tubes, and need not consist of elastic triplets. [The near-integrable BBGKY analysis](https://arxiv.org/pdf/2408.00593) tracks rapidity dynamics and correlations. A convincing application would have to evaluate the source against this observable, or bound the other channels independently. A violation of (2) alone would not uniquely identify dipole scattering.

## 5. Equal low moments can hide a difference

Take the elastic event above at $\phi=0$, with output $(5/3,-1/3,-1/3)$ and average equally with its reflection. For comparison take centered transverse events without backflow of positive weight $w=64/105$ at $p=31/27$ and reverse events of the same weight at $q=66/27$, per unit elastic participating mass. For moment $2j$ the respective losses are

$$
 1-\frac{(25/9)^j+2(1/9)^j}{3},\qquad
 w[p^j-(p-1)^j-q^j+(q-1)^j] .
$$

They agree exactly at $j=0,1,2,3$ and all odd moments vanish. The fourth and sixth losses are $-128/81$ and $-4480/729$. Both changes can start from the same normalized rapidity distribution in these scaled coordinates. For instance use mass $1/3$ for the elastic input and $w/3$ each for the transverse inputs at squared rapidities $p,q-1$, symmetrize, and put the remaining positive mass in spectators. Let just the designated channel act in each example, with the appropriate transverse population for the reverse process. These are kinematic examples with the same initial longitudinal profile and no trap impulse.

Per unit elastic participating mass the cosine losses are approximately 0.431421 and exactly zero. Still within (1), even at transverse event-weighted RMS center 0.03, the transverse absolute loss is bounded by $2w\,8\pi^2(0.03)^2<0.08663$ for that same total event weight. This last robustness comparison relaxes exact moment matching. The two controls have different microscopic channels by construction. Matching low rapidity moments does not guarantee identical ordinary atomic momentum distributions.

## 6. Checks and limits

Run [check.py](check.py) with Python 3 and its standard library. It checks (2) and (3) on 4000 seeded pairs, the approach to the coefficient in (2), the elastic conservation shell and the matched moments by exact rational arithmetic. The uniform angle average in [the output](check_output.txt) is an illustrative quadrature, without a physical scattering weight.

A prospective experiment could report the linear loss, the first two periodic harmonics, and smooth reconstructed energy bins per crossing. At early times the center bound can be informative if (1) applies or an independent bound on the missing terms is available. Later, same-beam scattering, repeated excitations and broad packet centers can render it inconclusive. Missing are time-resolved rapidity data for both protocols, a rate calculation through thermalization and independent bounds on the experimental corrections.
