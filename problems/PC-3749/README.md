# Continuous winding and charge-one coherence have different regularity

For [PC-3749](https://openrsi.foundation/openrsi-physics/commons/p/PC-003749/) I obtain an obstruction at a fixed **spatial** cutoff with continuous time. However weak the positive white noise, the unwrapped phase at a site exists almost surely on compact intervals but has infinite second moment of its increments, even after any deterministic centering. In contrast, the first-order coherence has a discrete exponential expansion. I identify its leading cluster at weak hopping and give the leading correction explicitly for a single cell. I do not take a continuum limit or solve the long-ring phase-only KPZ problem.

## The microscopic process

Use Eq. (1) of [Amelio, Chiocchetta and Carusotto](https://arxiv.org/abs/2303.03275) at zero Kerr coefficient on $n$ cells of spacing $a=L/n$. Write
$$
 dz_j=\left[i\kappa(z_{j+1}+z_{j-1}-2z_j)
 +\tfrac12(P/(1+|z_j|^2/n_s)-\gamma)z_j\right]dt+\sigma\,dW_j,
$$
where the real and imaginary Brownian motions are all independent standard ones, $\kappa=1/(2ma^2)$ and $\sigma^2=D/a$ with the circular noise convention of that equation. Indices are periodic and $P>\gamma>0$, $n_s,\sigma>0$. The drift is globally Lipschitz and has at most linear growth. This interpretation of unwrapping retains rare small-density excursions. Excluding them or using time-sampled principal increments changes the observable.

The [KPZ finite-volume statistics](https://arxiv.org/abs/2401.15016) and [large torus variance estimates](https://arxiv.org/abs/2111.03650) concern height fields. In the microscopic process passage close to the origin matters, as suggested by [Gaussian winding theory](https://arxiv.org/abs/0904.0582). Below the site process need not itself be Gaussian or Markovian.

## A winding obstruction on every ring

First start driftless planar Brownian motion of noise scale $\sigma$ at radius $r_0>0$. Points are polar (stop the harmonic logarithm at inner and outer circles and send the inner radius to zero, then the outer to infinity). Let $r_t$ be the radius, $\Theta_t$ the continuous angle increment and $A_t=\sigma^2\int_0^t r_s^{-2}ds$. The radial and tangential Brownian drivers are independent by orthogonal transformation and the Brownian characterization. The radial equation depends only on the radial driver, with strong uniqueness away from zero. Hence conditionally on the radial path the angle is centered normal of variance $A_t$.

For $0<\nu<1$ Itô's formula gives
$$
 E[r_t^\nu \exp(-\nu^2 A_t/2)]=r_0^\nu .
$$
The drift cancels and the stopped expressions are dominated by an integrable power of the running maximum. Subtract this identity from $E r_t^\nu$ and divide by $\nu$. The limit is $E\log r_t-\log r_0>0$. Indeed conditional on the displacement length $s$ the angular average of the final logarithm is $\log\max(s,r_0)$ by the circle mean formula. The Gaussian law assigns positive mass to $s>r_0$. Differentiation is justified by integrability of the logarithm at zero and Gaussian tails. Replacing $r_t^\nu$ on the left of
$$
 E[r_t^\nu(1-\exp(-\nu^2 A_t/2))]/\nu
$$
by 1 changes the limit by zero by the same domination and finiteness of $A_t$ almost surely. This is a positive one-sided cusp of $1-E\cos(\nu\Theta_t)$. A finite first absolute moment would give derivative zero by dominated convergence. Thus $E|\Theta_t|=\infty$ at every positive time.

Now compare the full drifted vector process started at any deterministic finite vector to driftless Brownian motion on a short interval. The density $Z$ of the latter with respect to the former has finite second moment there. Indeed on the drifted process set $u=b(z)/\sigma$ for the vector drift $b$. Gronwall bounds $\int_0^h|u|^2ds$ by $Ch(1+|z(0)|^2+\sup_{s\le h}|W_s|^2)$ for $h\le1$. Thus for small enough $h$, Novikov holds even with $4u$ and $E\exp(6\int |u|^2)<\infty$. Write $Z^2$ as the square root of the exponential martingale with integrand $-4u$ times $\exp(3\int |u|^2)$ and apply Cauchy–Schwarz. Equivalence also transfers avoidance of zero, iterating on finite intervals. Transition laws have densities, hence so does a stationary law.

If a site increment had a finite second moment under the drifted law, Cauchy–Schwarz would give a finite first absolute moment under driftless motion. For longer times condition just before the last short interval. The earlier increment and any deterministic centering then supply a fixed shift, which cannot restore the second moment. Thus there is no finite microscopic half-variance rate under this convention. A weak-noise approximation that discards rare excursions prior to taking moments cannot be justified by small typical density fluctuations alone.

## A finite-dimensional diffusion with a discrete coherence spectrum

Let $T_t$ act on functions by conditional expectation. Use the centered Gaussian measure $\mu$ with covariance $(\sigma^2/\gamma)I$ in real coordinates. Dropping the bounded gain gives an Ornstein–Uhlenbeck transition $Q_t$ preserving $\mu$, with mean a rotation times $e^{-\gamma t/2}z$. For each $t>0$, $T_t$ is Hilbert–Schmidt on $L^2(\mu)$.

Here are details. The joint reference density $q(x,y)$ of initial and final points relative to $\mu\otimes\mu$ belongs to $L^{2+\delta}$ for some $\delta>0$. After rescaling and rotating, the joint Gaussian covariance has largest eigenvalue $1+e^{-\gamma t/2}<2$, so the Gaussian integral for exponent 2 is strictly convergent. For the full process the density becomes $q\,E[Z_g\mid x,y]$, with $Z_g$ the gain Girsanov weight on reference paths. It has moments of all positive orders uniformly over starting points because the gain is bounded. To integrate the square of the density, take expectation of $q\,E[Z_g\mid x,y]^2$ under the reference joint law. Hölder with first exponent $1+\delta$ proves finiteness. Also $|T_t f|^2\le e^{Ct}Q_t|f|^2$ by conditional Cauchy–Schwarz at the starting point, giving boundedness and, by density of bounded continuous functions, strong continuity at zero.

The kernels are positive almost everywhere. Compact positivity gives a simple positive leading eigenvalue with positive left eigenfunction and no other peripheral eigenvalues (the positivity-improving compact kernel theorem). Since $T_t1=1$ the leading eigenvalue equals 1. The normalized left density $h$ gives a stationary probability, invariant for the full semigroup by commutation and simplicity. Equivalence of transition laws gives uniqueness. The stationary coherence is
$$
 C(t)=\langle h z_0,T_t z_0\rangle_\mu/
          \langle h z_0,z_0\rangle_\mu ,
$$
where index zero denotes the observed cell. The functional is bounded: for fixed small $s>0$, $T_s^*$ maps $L^2$ to some $L^p$, $p>2$. Indeed its kernel belongs to $L^{2+\delta'}$ by the preceding Hölder argument with a slightly smaller exponent margin, and Cauchy–Schwarz in the integrated coordinate gives this assertion. Apply it to $h$.

Only charge one (functions acquiring $e^{i\alpha}$ under global rotation) occurs. For any lag $\tau>0$, order the nonzero eigenvalues of $T_\tau$ there by decreasing modulus. Each isolated cluster gives terms $p_j(t)e^{\lambda_j t}$, where $e^{\tau\lambda_j}$ is the eigenvalue, and $p_j$ comes from a finite Jordan matrix contracted with the displayed vectors. Indeed the Riesz spaces are invariant under all $T_s$, and their continuous finite-dimensional semigroups are exponentials. After retaining all moduli above a separating radius $r>0$ not meeting the spectrum, the remainder is $O(r^{t/\tau})$ by the spectral radius formula on the complement, writing $t=l\tau+s$ with $0\le s<\tau$. This also specifies the next correction by the next visible cluster, allowing ties and cancellations. All charge-one moduli are strictly below one. This is an implicit procedure, without a guarantee of a particular dominant pole for arbitrary hopping.

## A nonempty regime with visible leading poles

For one cell the hopping vanishes. Its invariant planar density is proportional to
$$
 w(r)=(1+r^2/n_s)^{Pn_s/(2\sigma^2)}
                 \exp(-\gamma r^2/(2\sigma^2)).
$$
In angular sector $m$ the positive decay operator is
$$
 H_m u=-\frac{\sigma^2}{2rw}(rw u')'+
              \frac{\sigma^2 m^2}{2r^2}u
$$
with the regular finite-energy boundary condition (Friedrichs form). The law is reversible by the gradient drift. After the ground-state transformation on the plane the potential grows quadratically at infinity, hence the resolvent is compact. The radial eigenvalues are simple by the separated radial equation. Write $E_0<E_1<\cdots$ and $u_j$ for sector one, normalized with radial probability measure $d\pi_r\propto rw\,dr$. Then
$$
 C(t)=a_0 e^{-E_0t}+a_1 e^{-E_1t}+O(e^{-E_2t}),
 \qquad a_j=\frac{|\int r u_j\,d\pi_r|^2}{\int r^2d\pi_r}.
$$
Both displayed weights are positive. The ground eigenfunction is positive. The next eigenfunction has one sign change by Sturm oscillation. If it were orthogonal to $r$, it would also be orthogonal to $H_1 r=r(\gamma-P/(1+r^2/n_s))/2$. Subtract the factor evaluated at its node times $r$. The resulting function has exactly the same sign change, a contradiction. This identifies the rate and first correction by scalar radial eigenproblems.

At zero hopping on $n$ cells the product spectrum in total charge one has lowest energy $E_0$ with multiplicity $n$, one excitation per possible cell. The angular ground energy increases strictly with $|m|$ by the centrifugal form and every nonconstant radial excitation costs positive energy. The next distinct charge-one energy $E_*>E_0$ follows by summing the one-cell spectra subject to total charge one. These spectra apply also in the Gaussian space: the product stationary weight is a polynomially bounded multiple of the Gaussian and dominates a positive multiple of it. Every generalized eigenfunction for a nonzero lag eigenvalue in Gaussian space belongs to the product stationary space since $T_\tau$ improves integrability as above and acts invertibly on that finite-dimensional subspace. The reverse inclusion of these eigenspaces follows from the weight comparison.

For each fixed $n$ and any $E_0<b<E_*$, all sufficiently small hoppings therefore give
$$
 C(t)=\sum_{p=0}^{n-1} a_p(\kappa)e^{\lambda_p(\kappa)t}
                 +O(e^{-bt}),
 \qquad a_p(0)=a_0/n,\quad \lambda_p(0)=-E_0 ,
$$
where the $a_0$ on the right denotes the one-cell ground weight. Each pole is specified by the **simple** eigenvalue in translation momentum $2\pi p/n$ continued from zero, and its coefficient by the corresponding Riesz projection in the coherence formula. This gives the decay rate of the envelope $-\max_p\Re\lambda_p$ (negative limsup of $t^{-1}\log|C(t)|$). Equal exponents cannot cancel for small hopping because the weights have positive real parts. Distinct frequencies on the leading line have positive mean square after the common decay is removed.

For clarity, norm continuity of the lag operator follows by comparing paths at $\kappa=0$ and at small $\kappa$ on a fixed lag, starting from $\mu$. The drift difference is linear times $\kappa$. The Gaussian supremum bound used above, now on the fixed lag with a lag-dependent constant, gives uniformly bounded moments of any prescribed finite order of the likelihood ratio for sufficiently small $\kappa$, and convergence to 1 in that norm. Conditional expectation then gives convergence of the joint densities in $L^2(\mu\otimes\mu)$ by Hölder using the $L^{2+\delta'}$ margin at zero hopping. Compact spectral projections and the normalized stationary left density vary continuously. The eigenfunctions in the leading spaces have uniform $L^p$ bounds by the same kernel margin, justifying multiplication by the coordinate in the coherence pairing. Translation commutes with the dynamics and splits the $n$-fold level into one dimension per momentum. This proves the cluster assertion without interchanging a large-ring limit with a small-hopping limit.

## A weak-noise comparison with the variance rule

For one cell let $r_*^2=n_s(P/\gamma-1)$. Then
$$
 E_0\sim \sigma^2/(2r_*^2),\qquad \sigma\downarrow0.
$$
Indeed the normalized radial weight concentrates at its unique positive maximizer of the exponential rate, $r_*$. A smooth radial trial equal to one near $r_*$ and zero near zero and infinity gives the upper bound with this leading coefficient by the radial form. For the lower bound conjugate the full generator by the square root of the stationary density. Its negative becomes
$$
 -(\sigma^2/2)\Delta+ |b|^2/(2\sigma^2)+(\nabla\cdot b)/2 ,
$$
where $b$ is the radial drift vector. The divergence is uniformly bounded and for any fixed $\delta>0$ the drift magnitude is bounded below away from zero on $r\ge r_*+\delta$. By the upper bound the normalized ground state in charge one thus has mass $O_\delta(\sigma^2)$ there. The angular term alone in the original radial form gives $E_0\ge \sigma^2(1-O_\delta(\sigma^2))/(2(r_*+\delta)^2)$. Send $\delta$ down to zero.

For a fixed positive sampling lag $h$ take the principal phase change in $(-\pi,\pi]$ on each step of the stationary one-cell process and sum those sampled increments. Their cross covariances vanish by the Markov property and reflection symmetry about the current field direction. The variance per unit time is asymptotic to $\sigma^2/r_*^2$ as $\sigma\downarrow0$. To see this, restrict the radial path on a single step to $[r_*-\delta,r_*+\delta]$ with $0<\delta<r_*$. The complement has probability exponentially small in $1/\sigma^2$ by stationary concentration, inward deterministic radial flow and the Lipschitz Gronwall comparison to that flow over fixed $h$. It contributes at most $\pi^2$ times its probability to the second moment. On the good radial event the conditional angle is centered normal with variance $\sigma^2\int_0^h r_s^{-2}ds$ since the drift is radial. Wrapping this Gaussian changes its second moment by an exponentially small amount. Squeeze between the two radii and let $\delta\downarrow0$. Thus the sampled variance rule is asymptotically exact for a single cell in this order of limits, even though continuous unwrapping at any positive noise has the obstruction above. The large-$L$ linewidth of a phase-only effective model and the many-cell sampled variance law remain open.

Run `python -I -B -X utf8 check.py` with NumPy and SciPy for [radial discretization checks](output.txt). They illustrate the spectral formulas and do not establish continuum discretization errors.
