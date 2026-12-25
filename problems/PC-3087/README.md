# Spin and eta transport in the half-filled Hubbard chain

A partial result for [PC-3087](https://openrsi.foundation/openrsi-physics/commons/p/PC-003087/), also relevant to [PC-9445](https://openrsi.foundation/openrsi-physics/commons/p/PC-009445/). We prove bounds at every fixed nonzero interaction and calculate two transient regimes. **The stationary KPZ local limit at fixed interaction remains open.**

Use the normalized infinite-temperature trace on the line, hopping magnitude one and interaction $U(n_\uparrow-1/2)(n_\downarrow-1/2)$. In particular the trace retains all four states per site at large interaction. Take the thermodynamic limit first. The longitudinal spin and eta densities are $q=(n_\uparrow-n_\downarrow)/2$ and $q=(n_\uparrow+n_\downarrow-1)/2$ respectively. Both have $\chi=\omega(q^2)=1/8$ and exactly the same two-point function at each time. We study
$$
     f_U(x,t)=\omega(q_0 q_x(t))/\chi,\qquad
     M_2(t)=\sum_x x^2 f_U(x,t),\qquad
     A_U(t)=\chi\sum_x |x| f_U(x,t).
$$
The last quantity is a variance at a single cut. These are signed spatial sums. We do not assume $f_U\ge0$.

## Three regimes

**Fixed $0<|U|<\infty$.** There is no Drude atom in the infinite-volume current measure. With $\gamma>0$ absolute and constants allowed to depend on $U$,
$$
      c_U T^{3/5}\le
         \mathcal W(T)=\left(\frac1T\int_0^T M_2(t)\,dt\right)^{1/2}
         \le C_U T^{1-\gamma}\qquad(T\ge1).
$$
The limsup of $\log\mathcal W(T)/\log T$ is at least $(3-\sqrt3)/2$. These bounds separate the signed moment from ordinary diffusion and ballistic growth. They leave room for more than one scale. The time-averaged transfer variance is at least $c_U T^{2/5}/\log^{6/5}(2+T)$, with upper logarithmic growth exponent at least $(5-\sqrt{17})/2$. At any time the two-transfer law is a mixture of uniform rectangles of magnetic indices, including the exact common parity restriction.

**Weak interaction, $t\to\infty$.** The sharp-time ratio $M_2(t)/t^2$ tends to two exactly when $U^2t\to0$. It tends to zero exactly when $U^2t\to\infty$, which also characterizes $A_U(t)/t\to0$. Before crossover, for nonzero coupling with $U^2t\to0$,
$$
  \sum_x e^{ipx/t} f_U(x,t)
       =J_0(4t\sin(p/(2t)))+
        \frac{U^2t}{2\pi^2}\,[\operatorname{sinc}(2p)-\cos(2p)]
           +o(U^2t).
$$
The formula holds with every fixed derivative on compact momentum sets. After subtraction of the exact free answer, the first correction shifts weight from the two free fronts to the uniform interior in the sense of smooth tests. The normalized uniform current correlation loses $4U^2t/\pi^2+o(U^2t)$ from its initial value two. The two measured transfers divided by $\sqrt t$ converge jointly to independent normals of variance $1/(2\pi)$. For the nonsmooth first absolute-displacement test we compute the correction after time averaging, including smooth time windows.

**Strong interaction, $t\to\infty$.** For $t=o(|U|^{2/3})$, the profile at scale $\sqrt t$ tends on smooth tests to a centered Gaussian of variance $4/\pi$, and $M_2(t)/t\to4/\pi$. The joint transfers at scale $t^{1/4}$ are asymptotically normal conditional on a common random variance $|Z|/4$ with $Z\sim N(0,1/\pi)$. At $t=o(|U|^{4/7})$ we obtain a uniform local limit as well. These are sufficient time windows. The diffusion in this joint limit need not persist for fixed large coupling.

## Where to check the arguments

* [Lower bound](lower.md) and [upper bound](upper.md) give independent derivations of the signed moment identity. One uses a smoothly cut off Yangian charge with a time average on its two separated ends. The other iterates cubic primitives on decreasing spatial scales. [Crossover](crossover.md) gives sharp-time criteria and extends the upper argument to nonzero momentum.
* [Velocity construction](velocities.md) and [interaction correction](profile.md) derive the first change in the Fourier response by following two spin factors across contact. [Fronts](fronts.md) evaluates the coefficient, [smooth tests](smooth.md) controls high frequencies, and [Abel and smooth time averages](abel.md) covers the kink in the absolute-value test. [Current spectrum](current.md) extracts a frequency tail. [Collision integral](fejer.md) compares the result to one kinetic insertion and quantifies the effect of energy regularization.
* [Transfer](transfer.md) treats the joint two-time measurement protocol and the weak-interaction limit. [Window bound](window.md) improves the lower bound on transfer by averaging interval boundaries and subdividing time. [Strong coupling](strong.md) proves the two-string description and the growing-time comparison to finite coupling.
* [Sources and scope](sources.md) distinguishes prior stiffness, kinetic and strong-coupling results. The derivations build on our separate analysis of the Inozemtsev and graded permutation chains. [Dated log](log.md) records the process.

## Reproduction

Run the following in this directory with Python 3, NumPy and SciPy. No external data are needed. The scripts test identities on finite systems and prefactors in integral formulas. The asymptotic claims depend on the proofs.

| Command | Test | Example output |
|---|---|---|
| [python check_local.py](check_local.py) | Exact local fermion algebra, current, interval and cubic identities | [436 checks](check_local_output.txt) |
| [python check_integrals.py](check_integrals.py) | Independent quadrature of the contact term, fronts and free variances | [Numerical errors](check_integrals_output.txt) |
| [python check_strings.py](check_strings.py) | Full four-site Fock calculation of both ordered strings, joint transfer and coupling sign | [Finite-size comparison](check_strings_output.txt) |
