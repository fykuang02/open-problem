# PC-13583 · Arnold drift through a transverse channel in the double-well Klein–Gordon chain

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013583/). **Proposed solution to the existence question.** Take the usual quartic double well $V(q)=(q^2-1)^2/4$ with a harmonic spring of stiffness $\epsilon>0$ between each nearest pair. For all sufficiently small $\epsilon$ there is a bounded, spatially periodic orbit on $\mathbb Z$ with two observed sites exchanging an amount of uncoupled action bounded below independently of $\epsilon$. The same orbit works on every ring of length divisible by four. There is also a finite-energy approximation preserving the drift at the observation times.

The result concerns drift between visits to a regular action chart. It gives neither arbitrary spatial itineraries nor a time bound. The construction uses one saddle and two well oscillations in a symmetry reduction. The moving invariant manifold and its homoclinic excursions are within this reduction. No normal hyperbolicity in the full infinite lattice is required.

[Giuliani and Guardia, remark 4 on p. 6](https://arxiv.org/pdf/2204.10602#page=6) ask about physical Klein–Gordon interactions. Compare [the Fourier cascade](https://arxiv.org/abs/2304.07146) and [localized pendulum couplings](https://pure.psu.edu/en/publications/arnold-diffusion-in-a-pendulum-lattice/). I use the [normally hyperbolic manifold and Melnikov framework of Gidea and de la Llave](https://arxiv.org/pdf/1710.01849) and [Gidea, de la Llave and Seara's scattering shadowing theorem](https://arxiv.org/pdf/1405.0866#page=9). The model-specific step is a nondegenerate channel carrying sustained drift for the actual quadratic spring.

## 1. Reduction and an invariant manifold

Repeat the cell $A,B,C,B$ with the same pattern for momenta. The two $B$ sites have equal accelerations. With $h(q,p)=p^2/2+V(q)$ the reduced Hamiltonian and symplectic form are
$$
 H_0+\epsilon P=h_A+2h_B+h_C+\epsilon[(q_A-q_B)^2+(q_C-q_B)^2],
 \qquad
 \Omega=dq_A\wedge dp_A+2dq_B\wedge dp_B+dq_C\wedge dp_C .
$$
In particular $\dot p_B=-V'(q_B)+\epsilon(q_A+q_C-2q_B)$. These equations lift exactly to the lattice.

At zero coupling take the central saddle $q_B=p_B=0$, and the two outer oscillators in the right well with $h_A+h_C\le b$, for fixed small $0<b<1/4$. This is a compact symplectic normally hyperbolic invariant manifold $M_0$ with boundary. Normal rates are $e^{\pm t}$ and tangential derivatives grow at most linearly in time. For the latter, the single well period is smooth down to its minimum. In the period integral the local variable $(q^2-1)/\sqrt 2$ turns the potential into half the variable squared, with analytic Jacobian whose odd powers integrate to zero. Differentiating the identity after an integral number of periods leaves a term linear in that number and the flow on a bounded time interval.

To handle the boundary choose an outer energy $e_*>0$ sufficiently small with $2e_*<b$ and an interval about $E_*=1/2+2e_*$ strictly inside $(1/2,1/2+b)$. Temporarily replace $P$ by $\chi(H_0)P$ with smooth cutoff equal to one on this interval and supported strictly inside $(1/2,1/2+b)$. The perturbation is zero near the boundary of $M_0$. For modified total energy sufficiently near $E_*$, the **whole** trajectory is physical. Indeed $|H_{\rm mod}-H_0|\le C\epsilon$ globally by compactness of the support, and the modified energy is conserved.

Use the classical persistence and stable-fiber theorems for normally hyperbolic manifolds, as in [§2.2 of the Melnikov reference](https://arxiv.org/pdf/1710.01849). The perturbation vanishes on a boundary collar, so one can extend the exterior unperturbed and restrict back at the unchanged invariant collar. For example, continue each outer one-well action Hamiltonian smoothly as a function of the action to a larger disk and make it constant near that disk's rim, capping each disk by a second disk. This gives a compact boundaryless base with polynomial tangential growth, keeping the original equations near $M_0$. Extend the perturbation by zero outside an outer collar in these coordinates, using it here only in a neighborhood of $M_0$ where the original cutoff already vanishes on the collar. Continue the local stable and unstable sheets by the actual modified flow. The resulting invariant manifold $M_\epsilon$ is a smooth graph over $M_0$, symplectic by openness. In these statements smoothness to any preassigned finite order suffices and holds by domination for small enough coupling. Its time-one dynamics preserves finite symplectic volume.

## 2. A simple zero of the splitting

Use $z=(q_A,p_A,q_C,p_C)$ for outer coordinates. The central positive homoclinic has
$$
 Q(t)=\sqrt 2\,\operatorname{sech}t,\qquad p_B(t)=Q'(t).
$$
Near its turning point use coordinates $(\tau,h_B)$ on the central plane, where the separatrix point at time $\tau$ is $(Q(\tau),Q'(\tau))$. These coordinates exist since the flow is nonzero there and $dh_B\ne0$. Take the returning unstable and incoming stable sheets as graphs of $h_B$ over $(z,\tau)$. This is possible by finite-time continuation from the local sheets and their unperturbed graph property. Work near $h_A=h_C=e_*$ so the cutoff is identically one on the orbits involved by energy conservation.

The unstable height minus the stable height is $\epsilon J+O(\epsilon^2)$ in $C^1$ on a small compact chart, with
$$
 \begin{aligned}
 J(z,\tau)&=\int_{\mathbb R} Q'(t+\tau)
 (q_A(t)+q_C(t)-2Q(t+\tau))\,dt\\
 &=-\int_{\mathbb R}Q(t+\tau)(p_A(t)+p_C(t))\,dt .
 \end{aligned}
$$
Here the outer motions are free, starting at $z$. To verify this, on each half orbit subtract the $h_B$ of the asymptotic orbit on $M_\epsilon$ with matching time origin. The difference vanishes at the corresponding infinity. Integrate $\dot h_B=\epsilon p_B(q_A+q_C-2q_B)$ from the past to zero on the unstable sheet and with reversed sign from zero to the future on the stable one. The two base heights at zero are $1/4+O(\epsilon^2)$ since the saddle is critical. After division by $\epsilon$ the subtracted integrands converge with an integrable majorant by uniform exponential approach on the fibers. This gives the stated coefficient. The $C^1$ remainder follows by Taylor expansion of the smooth finite-chart sheet heights in $\epsilon$.

Choose a phase convention with outer turning point at angle zero. At small amplitude $a>0$ take identical well energies $e_*$ with phases $\phi=\pi/4$ and $-\phi$. In this convention
$$
 q(t)=1+a\cos(\omega t+\phi)+O(a^2),\qquad
 p(t)=-a\omega\sin(\omega t+\phi)+O(a^2),\qquad \omega\to\sqrt2 .
$$
Here $a$ can be the turning displacement. The estimates are uniform by smooth dependence over one period and using the true frequency. The sum of momenta is odd by reversibility, so $J(z,0)=0$ exactly. Put $F(\omega)=\int Q(t)\cos(\omega t)\,dt=\sqrt2\pi/\cosh(\pi\omega/2)>0$, by shifting the integration contour by $i\pi$ around the single pole. Then
$$
 \partial_\tau J(z,0)=-2a\omega^2 F(\omega)\cos\phi+O(a^2)\ne0 .
$$
Fix such an amplitude before sending $\epsilon$ to zero. The implicit function theorem on the divided height difference gives a transverse channel $\tau=\tau_\epsilon(z)$, smooth through $\epsilon=0$. Both asymptotic projections onto $M_\epsilon$ are local diffeomorphisms on this channel, since at zero coupling both are the identity on the outer chart. This checks the wave-map condition in addition to transversality.

## 3. Opposite kicks and exact shadowing

Let $\sigma_\epsilon$ map the past base point to the future one, using the outer coordinates of $M_\epsilon$ at time zero. On a fixed smaller neighborhood this map is $\mathrm{id}+O(\epsilon)$. Its leading change in outer energy is
$$
 h_A(\sigma_\epsilon z)-h_A(z)
 =2\epsilon\int_{\mathbb R}p_A(t)Q(t+\tau_0(z))\,dt+O(\epsilon^2),
$$
and likewise for $C$. Indeed along the excursion subtract the corresponding base derivatives of $\dot h_A=2\epsilon p_A(q_B-q_A)$ separately on the two half lines. The two integrals of the differences add to the future minus past base energy. At zero coupling the $q_A$ terms cancel and the central base coordinate vanishes. The same convergence and finite-chart smoothness as above justify the expansion. Replacing the chart variable on the channel by its past projection leaves the first coefficient unchanged.

For $I(e)=(2\pi)^{-1}\oint p\,dq$ in the right well, $I'(e)=1/\omega(e)$. At the chosen point the two action increments divided by $\epsilon$ therefore tend respectively to
$$
 -2aF(\omega)\sin\phi+O(a^2),\qquad
 +2aF(\omega)\sin\phi+O(a^2).
$$
On a fixed smaller ball the first step decreases $I_A$ and increases $I_C$ by at least $c\epsilon$ each. All coordinate displacements are at most $C\epsilon$. Starting centrally, iterate this **same** scattering map $\lfloor c_1/\epsilon\rfloor$ times with $c_1$ small enough to stay in the ball. Both accumulated changes are bounded below in magnitude by a positive constant independent of coupling.

Apply [Theorem 3.1 in the arXiv version](https://arxiv.org/pdf/1405.0866#page=9) to the time-one map. The local scattering map is a diffeomorphism, the channel is transverse, and almost every point in the interior of the compact invariant manifold is recurrent by finite invariant volume. Thus a true orbit visits arbitrarily small neighborhoods of these finitely many points in order. Choose the tolerance small compared with the two net changes and the energy margin. One may even take it $o(\epsilon)$ for each finite chain of visits. The entire orbit has energy in the range where the modifying cutoff is inactive. This last argument uses only energy conservation and one close visit. The shadowing conclusion itself concerns the visits, without control of every intermediate point.

## 4. Finite-energy data on the line

The exact periodic solution is bounded by cell energy. To realize its finite itinerary to any additional tolerance on the infinite chain, keep its initial data on $[-R,R]$ and set $(q,p)=(1,0)$ elsewhere. These data have energy $O(R)$, with nonnegative local and spring terms. The solution is global in $(q-1,p)\in\ell^2\times\ell^2$ by local Lipschitz continuity, energy conservation bounding $\|p\|_2$ and time integration bounding $\|q-1\|_2$ on finite intervals. Conservation follows by differentiating the convergent energy functional there.

On both trajectories $|q|\le C(1+R^{1/4})$, so the Lipschitz constant in the weighted supremum norm with weights $e^{-|j|}$ is at most $C(1+\sqrt R)$, including bounded nearest shifts. The initial difference is $O(e^{-R})$ in this norm. Gronwall gives convergence on any fixed finite time interval as $R\to\infty$. For each coupling take the interval to include the last visit, then choose $R$. This keeps the action drift on the two specified sites. No uniform initial total energy as $\epsilon\downarrow0$ is claimed.

[Finite checks](check.py) · [Output](check_output.txt) · [Research record](log.md). The checks use exact one-site Jacobi functions and numerical quadrature. The existence of a shadowing orbit is inferred analytically.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
