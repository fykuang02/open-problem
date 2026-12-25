# A profile limit with coherent collisions

The [single-collision calculation](collision.md) can be extended to a complete limiting profile for any fixed mean number of particles in the ballistic window. The parameter in this limit is not required to be small. Our proof uses wave packets only to approximate the initial **mixed** state and to control separated scattering events. The limiting collision rule keeps the internal quantum state. Replacing the gates by independent classical choices does not follow from the argument.

## 1. Scaling and collision prescription

Use time units $|g|^{-1}$. We consider two backgrounds.

* In the $t$–$J$ chain use the vacancy as the background and let $r=n$ be the probability of an electron. Its two spin labels are the doublet of interest.
* In EKS use one specified singly occupied color as the background. Let $r$ be the combined probability of **all three** other colors. Conditional on being one of these, the probabilities are $\alpha/2,\alpha/2,1-\alpha$ for the two measured colors (doublon and vacancy) and the remaining singly occupied color. Here $0<\alpha\le1$. In the first model take $\alpha=1$.

An EKS limit in this section is thus close to a **polarized** singly occupied background. Generic EKS product states, including the balanced single spins of the numerical study, are covered by the separate fixed-filling estimates in [the lower](lower.md) and [upper](upper.md) bounds.

Use an even background in both cases. This is an exact change of representation for EKS. Replace every site parity $d$ by $1-d$ and conjugate by the diagonal unitary multiplying each basis configuration on a finite interval by $(-1)^{\sum_j j d_j}$. On an adjacent swap the two sign changes give the single overall factor $-1$. The longitudinal density and the state are unchanged. Reversing exchange sign has no effect on the spin response since the Hamiltonian is real and the initial measurement and state are diagonal. We can therefore take the adjacent graded swap with coefficient one. The two measured colors are now odd in both chains.

Write $f_x(t)=C(x,t)/\chi$ for the normalized spin response, $\chi=r\alpha/4$. For any continuous function $\varphi$ of polynomial growth, the following limit holds as $t\to\infty$, $rt\to\lambda\in[0,\infty)$,
$$
        \sum_x f_x(t)\,\varphi(x/t)
                    \longrightarrow \mathcal F_{\lambda,\alpha}(\varphi).
                                                                    \tag{K1}
$$
Here and below the functionals are signed. They are defined by the following experiment on the time interval $[0,1]$.

1. Put one marked particle at zero and other particles at the points of a Poisson process of intensity $\lambda$ on the line. Give them independent momenta uniform on $[-\pi,\pi]$. Each center moves at constant velocity $v(k)=-2\sin k$. The marked color starts at $+$ in one experiment and $-$ in the other. All other colors start in the specified diagonal conditional mixture.
2. Keep the internal tensor factors in **instantaneous spatial order**. At a crossing the left incoming momentum $k$ and right incoming momentum $l$ obey $v(k)>v(l)$. With $z=e^{ik},w=e^{il}$ and $P^{\rm exc}$ the graded swap on the non-background colors, apply to the two adjacent internal factors the unitary
$$
     R(k,l)=-\left[I-\Pi+
              \frac{1+zw-2w}{1+zw-2z}\Pi\right],
       \qquad \Pi=(I+P^{\rm exc})/2.                              \tag{K2}
$$
The outgoing momenta in spatial order are $l,k$. The ratio has modulus one for real momenta, apart from a null exceptional set. Crossing times are distinct almost surely in each bounded window. Gates act on the entire internal quantum state, including its possible entanglement with earlier collision partners.
3. At final ordered coordinates $y_j$ measure $\sum_j\varphi(y_j)s_j$ on the internal factors. Subtract the expectation starting with $-$ from that starting with $+$ and average over the trajectories. This defines the right side of (K1).

This definition needs only finitely many points. The difference of the two states can affect an output only along a directed path from the origin, hence only in $[-2,2]$. Backward paths from these outputs start within $[-4,4]$ since all segments have speed at most two. Thus one may use any larger interval of initial points, with no boundary condition. The functional has total mass one by conservation. It is entire in $\lambda$ for each test function, by the Poisson series on the finite interval. Its absolute expectation at fixed particle count is bounded by the count times the sup norm on $[-2,2]$. The formula extends to $\alpha=0$ using fixed marked colors and the limiting distribution of the other colors. One can also take $\alpha$ converging to any point of $[0,1]$ in (K1).

## 2. Reduction to finitely many particles

Write $\omega_\pm$ for product states with the origin conditioned on a specified doublet member. Then
$$
                  f_x(t)=(\omega_+-\omega_-)(\alpha_t s_x).
                                                                    \tag{K3}
$$
Here $\alpha_t$ denotes time evolution, separate from the scalar $\alpha$. There is no small denominator in (K3). By the local expansion (4) in [the width proof](lower.md), the difference for $|x|>Vt$ is bounded by $C e^{-c|x|}$ for sufficiently large $V$, uniformly in the probabilities. Indeed restricting the evolution to an interval avoiding zero makes the two expectations identical. For $|x|\le Vt$ the other initial particles may be restricted to $[-At,At]$, filling the exterior with the background, at aggregate cost exponentially small in $t$ for $A$ sufficiently large. Choose $V>3$ and $A>\max(5,2V)$ sufficiently large throughout. Replace the test by a continuous compactly supported function equal to it on $[-V,V]$. These changes do not affect the limit.

On a configuration with exactly $m$ particles, including the marked one, the tested operator has norm at most $m\|\varphi\|_\infty/2$. The dynamics on such configurations agrees with the Hamiltonian on the infinite ordered lattice of $m$ positions after subtracting the vacuum energy. To see this, subtract the identity on each bond. Only bonds touching particles act, the row and column sums are bounded by $C m$, and each application moves each particle by at most one site. The exponential series therefore gives the finite-interval limit on finitely supported states, agreeing with the local dynamics. The number of other particles in our interval is binomial with mean tending to $2A\lambda$. It converges to a Poisson variable and has uniformly bounded exponential moments on bounded $rt$. Condition on any fixed count. The other positions are uniform distinct sites excluding zero. It remains to prove (K1) in this sector.

## 3. Packet representation of the diagonal ensemble

Let $b=\sqrt t$. Take a smooth compactly supported momentum envelope of width $1/b$, normalized in $L^2(dq/(2\pi))$ on the circle, translated to center $k$. Use the factor $e^{-iqX}$ for an integer packet center $X$. Equivalently the Fourier envelope is the periodization of $b^{1/2}h(b(q-k))e^{-iqX}$ for a fixed smooth $h$ of compact support normalized in this measure. Averaging the one-particle projector over uniform $k$ gives a **diagonal** position distribution $\nu_b(x-X)$, since the position amplitude is modulated by $e^{ik(x-X)}$. Its moments of order $j$ in absolute distance are bounded by $C_j b^j$, by Fourier differentiation for even powers and interpolation.

Choose the marked center at zero and the remaining centers independently uniform on the initial lattice interval, allowing repetitions at this step. Sample independent uniform packet momenta. Form the product of the packets and restrict to the chamber in which coordinates are in the strict order of their initial centers, relabeling internal factors into that order. In this construction use unnormalized restrictions and discard equal centers. Their averaged trace loss tends to zero. We give the details because inserting a wave packet in place of the conditioned spin at a single site without averaging can change an observable.

* For fixed centers, momentum averaging before or after the order restriction gives the same diagonal ensemble projected onto that order. The probability of losing the original ordering or getting coincident positions is $O_m((1+b)/t)$, since for each pair this requires the center separation to be no greater than the sum of the absolute displacements. At least one center of the pair is uniform.
* After independent displacements, subtract the marked displacement from **all** positions by translation. The cost in the tested expectation tends to zero by uniform continuity of the compactly supported test at scale $1/t$ and the bound by the number of particles. Conditional on the displacements, each other uniform interval has been shifted by a distance of mean $O(b)$. Its total variation distance from the original uniform law has mean $O(b/t)$. Conditioning on no coincidences among other positions or with zero adds $O_m(1/t)$. Thus this ensemble and the one of Section 2 give the same limit for the evolved test, using just the sector norm bound.

Consequently we may use the restricted incoming packets and average **after** evolution. Couple the random centers divided by $t$ to independent uniform continuum centers by rounding, with the marked center fixed at zero. For almost every choice of these centers and momenta, the initial and final centers are distinct, velocities differ, no scattering denominator vanishes, and no two crossings have the same time. We now fix such a choice.

## 4. Control of a crossing

Away from adjacent particles the coordinate evolution, after subtraction of a constant, consists of independent hops of amplitude one. At adjacent coordinates $x,x+1$ two inward hops are forbidden. The extra diagonal and color term there is $I+P^{\rm exc}$ because the pair shares one affected bond. The extra terms add over adjacent pairs. Thus the free equation restricted to the ordered chamber solves the contact equation if the free continuation satisfies
$$
     \psi(\ldots,x,x,\ldots)+\psi(\ldots,x+1,x+1,\ldots)
                   =(I+P^{\rm exc})\psi(\ldots,x,x+1,\ldots).
                                                                    \tag{K4}
$$
For an incoming plane wave with momenta $k,l$ and arbitrary internal vector, add the wave with momenta $l,k$ and internal multiplier $R(k,l)$. Substitution in (K4) gives
$$
          (1+zw)(I+R)=2\Pi(wI+zR).
$$
Formula (K2) satisfies this identity. In particular an incoming packet plus its exchanged image with (K2) applied as a momentum multiplier solves the contact equation **exactly** for this pair, throughout the free propagation. There is no hypothesis about completeness of scattering waves or absence of bound states in the lattice model.

Here are quantitative details for using this construction on the other coordinates. Partition the unit time interval into a finite number of intervals with endpoints away from all crossings, each containing at most one crossing. On each such interval all pairs except possibly the crossing pair have a strictly positive macroscopic separation throughout. For the image wave, the two crossing trajectories exchange their coordinate assignments, and all other trajectories stay away from both. Use the product free wave on intervals with no crossing. On each crossing interval use the sum just constructed, restricted to ordered positions. Previous smooth scattering multipliers can be carried along with the free wave.

For both terms at microscopic time $0\le u\le t$ the $L^2$ norm after multiplication by
$$
             (x_j-X_j-v(k_j)u)^h
$$
is at most $C_h b^h$ for every nonnegative integer $h$, with centers and momenta assigned according to that term. Indeed in momentum variables conjugate $i\partial_{q_j}$ by the initial position phase and the free propagation phase with energy $2\cos q_j$. After subtraction of the center the operator is $i\partial_{q_j}+u(v(q_j)-v(k_j))$. In the variable $b(q_j-k_j)$ each application divided by $b$ has bounded smooth coefficients on the fixed support since $t=b^2$. The finitely many matrix multipliers and their derivatives are bounded there for this fixed generic sample. This proves the estimate by Plancherel. The norm in a region a fixed fraction of $t$ off the corresponding trajectory is therefore $O_h(t^{-h/2})$. This estimate applies as well to values on the contact sets of the unwanted pairs and their nearest neighbors. Restricting a free wave to these sets cannot increase its tail norm.

It follows that the residual in the lattice Schrödinger equation due to the other contacts is $O_h(t^{-h/2})$ in norm, uniformly on each interval. Each forbidden hop uses only a fixed number of neighboring values, and (K4) takes care of the active pair. At the left endpoint of a crossing interval the exchanged image lies in the wrong order up to the same tail error. At the right endpoint the incident term lies in the wrong order. On intervals with no crossing the residual is estimated directly by the same tails. By Duhamel's formula the sum of all errors is $O_h((1+t)t^{-h/2})=o(1)$ for sufficiently large $h$. Thus the outgoing state is approximated by the ordered free packets with the successive internal multipliers. Each multiplier can now be replaced by its central value in norm at cost $O(1/b)$ for the fixed sample. This proves the collision prescription, with no uniform separation assumption across samples.

## 5. Passage to the profile and the current

At the final time each packet is localized in $x/t$ about its classical endpoint by the moment estimate. Hence its tested spin expectation tends to the corresponding expression in Step 3 of Section 1. Apply bounded convergence first at fixed particle count and then the uniform count tail bound. This gives (K1). The compact support of the limiting functional follows from the directed paths, independently of the larger speed used in the locality estimate.

There is also a current limit without a second scattering calculation. Set
$$
      m_\alpha(\lambda)=\mathcal F_{\lambda,\alpha}(y\mapsto y^2),
      \qquad H_\alpha(\lambda)=\lambda^2 m_\alpha(\lambda).
$$
Let $K_{r,\alpha}$ denote the current correlation divided by $\chi$, in exchange-one units. Then
$$
      K_{r,\alpha}(\lambda/r)\ \longrightarrow\
                \tfrac12 H_\alpha''(\lambda)                     \tag{K5}
$$
locally uniformly for real $\lambda\ge0$ as $r\downarrow0$. To verify this, the Bernstein estimate (C4)–(C6) of [the force calculation](collision.md) works also in the stated EKS background. Conditional on $m$ non-background particles their labels are independent with the specified mixture. The state is stationary and the static variance of the total current is $m\alpha/2$ by the same bond calculation. Thus use $4/(m\alpha)$ in the coefficients of (C4), with bound two as before. In (C5) the current vanishes unless at least one measured color is present, giving a factor $r\alpha$. This yields
$$
        0\le 2-K_{r,\alpha}(u)\le C r(1+|u|)
$$
by the first-derivative bound and the free value at zero density. Cauchy–Schwarz on the evolved uniform current gives
$$
  |K_{r,\alpha}(v+u)-K_{r,\alpha}(v)|\le
                            2\sqrt{2-K_{r,\alpha}(u)} .
$$
The scaled correlations are therefore bounded and asymptotically equicontinuous on compact intervals. Any sequence has a subsequence converging uniformly there, by extracting on a dense set and using this estimate. Twice integration with kernel $2(\lambda-y)$ gives $r^2 M_2(\lambda/r)$, whose limit is $H_\alpha(\lambda)$ by (K1). This identifies each subsequential limit uniquely, proving (K5). All bounds persist along converging sequences of the color split, using its limiting value in (K5).
