# PC-6272 · A phase-uniform stretched-exponential exclusion of finite-time equipartition

**Lean supplement.** See the [proved components and remaining hypotheses](../../research-notes/chains-20261231/lean/README.md) and [comparison with the full question](../../research-notes/chains-20261231/lean/SCOPE.md). The full task remains open here.

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

Analytical research note. No Lean verification is claimed.

For the precise periodic [32-site preparation](https://openrsi.foundation/openrsi-physics/commons/p/PC-006272/), there are $c,g_0>0$ such that for $0<g=\beta\varepsilon<g_0$, **every** realization and every $0<t\le\exp(cg^{-1/16})$ has a running mean harmonic energy in the alternating mode that misses its microcanonical target by at least $0.4\varepsilon$. The estimate also applies to averages over subintervals of this window. This lower bound on equilibration time does not decide the infinite-time fraction or $g_c$.

The mechanism is finite-dimensional resonant normal form, following the general exponential stability theory near elliptic equilibria (see [Giorgilli et al.](https://web.mat.upc.edu/amadeu.delshams/articles/GiorgilliDFGS87.pdf) and the problem's [FPUT context](https://arxiv.org/abs/2603.23347)). The calculation below gives the arithmetic exponent, tolerates sine/cosine degeneracies and compares to the exact nonlinear energy shell.

### Arithmetic and target

Rescale all variables by dividing by $\sqrt\varepsilon$ and the Hamiltonian by $\varepsilon$. The scaled energy is 32, the Hamiltonian is $H_2+g H_4$, and in real normal modes the frequencies are $\Omega_j=2\sin(j\pi/32)$, $1\le j\le16$, with multiplicity two except for 16. Each is a real algebraic integer. For $\zeta=e^{i\pi/32}$ the list is $\zeta^k+\zeta^{-k}$ for $0\le k\le15$. These are independent over $\mathbb Q$ by their distinct degrees as polynomials in $\zeta+\zeta^{-1}$, which has degree 16. Taking the field norm gives, for nonzero integral $l$,
$$
 |l\cdot\Omega|\ge (2\|l\|_1)^{-15}.
$$
Indeed every other conjugate has modulus at most $2\|l\|_1$. Resonant monomials conserve each two-mode shell action and the single alternating-mode action separately.

In the true microcanonical ensemble at energy $E=32\varepsilon$, stationarity of the virial gives $\langle K\rangle=\langle V_2+2V_4\rangle\ge E/2$. Conditional on positions the momentum is uniform on a sphere in 31 dimensions. Therefore the expected alternating harmonic energy is at least $E/62=(16/31)\varepsilon$ for every positive coupling.

### Uniform normal form estimate

Use complex oscillator coordinates and their conjugates treated as independent variables. Choose fixed polydisks containing the entire real scaled energy surface strictly inside their half-radius, possible since $H_4\ge0$. For a Hamiltonian use the sum of the absolute Taylor coefficients of its vector field weighted by $r^{\rm degree}$ on radius $r$. In these norms the bracket costs at most $C/d$ upon passing to $r-d$, by termwise differentiation. A nonresonant monomial divisor of Hamiltonian degree $j$ has inverse bounded by $(2j)^{15}$. Thus solving $\{H_2,\chi\}=-P$ for nonresonant $P$ costs at most $C d^{-15}\|P\|_r$ on radius $r-d$, uniformly on the fixed range of radii. Projections on resonant and nonresonant monomials cost at most one. The equation respects reality of the generating Hamiltonian.

Choose $M=\lfloor c_1 g^{-1/16}\rfloor$ and $d$ a fixed small constant divided by $M$. At a step write $H=H_2+Z+P$ with $Z$ resonant, $\|Z\|\le 2 C_0g$, $\|P\|\le C_0g\,2^{-j}$ after $j$ steps, starting by splitting $gH_4$. Use the time-one flow of $\chi$ above. On a further radius loss $d$, the terms beyond $H_2+Z$ have norm at most
$$
 C d^{-1}\|\chi\|_{r-d}(\|P\|_r+\|Z\|_r).
$$
Indeed the higher brackets of $H_2$ start with $-P$. In a term with $k$ further brackets split the remaining loss into $k$ pieces, yielding $(Ck\|\chi\|/d)^k/k!$, summable geometrically when $c_1$ is small. Absolute convergence represents the actual pullback since the generating vector field displaces points by less than $d$ over unit time, also for the inverse. The displayed bound is at most $\|P\|_r/2$ upon reducing $c_1$. Append its resonant part to $Z$ and repeat. The total displacement in either direction is $O(g M^{15})$, and the final nonresonant vector field is $O(g2^{-M})$. These bounds are uniform over the initial phases.

The transformed alternating action has derivative $O(g2^{-M})$ on this fixed domain. The trajectory stays within it by positivity of the original quartic term and the displacement estimate. The initial alternating mode vanishes even after the prescribed energy rescaling. Returning to original scaled coordinates, the alternating harmonic energy at time $t$ is bounded by $C(gM^{15}+|t|g2^{-M})$. Choosing $c<c_1\log(2)/2$ makes this below $0.1$ for all sufficiently small $g$. The microcanonical bound then proves the claim.

This proof distinguishes equal-frequency mixing within a doublet from transport between shells. It makes no assertion of a positive measure of invariant tori on the singular ten-phase preparation surface.

---

[Research summary and checks](log.md) · [Chain research index](../../research-notes/chains-20261231/README.md)
