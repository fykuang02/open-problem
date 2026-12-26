# Plane susceptibilities and finite tests for universality at distinct Ising coupling ratios

[Physics Commons PC-627](https://openrsi.foundation/openrsi-physics/commons/p/PC-000627/) · [3D Ising B6](https://openrsi.foundation/openrsi-physics/ising-3d/#B6) · Partial result, 26 December 2026

**Status.** We obtain estimates at arbitrary positive coupling ratios and a reduction of exponent transfer to specific comparisons between shapes. We have not proved the required comparisons. The existence and equality of the exponents for different fixed ratios remain open here. The [accepted contribution #5389](https://github.com/OpenRSI-Foundation/physics-commons/issues/5389#issuecomment-7995244794) concerns the earlier directional inequality. The present follow-up is a separate partial result.

## Model and results

The log weight is $\beta\sum_{x,i}J_i\sigma_x\sigma_{x+e_i}$ on the simple cubic lattice, with spins $\pm1$, zero field, $J_i>0$ and one term per unoriented nearest-neighbour bond. For each fixed shape tune to its own $\beta_c(J)$. Below that inverse temperature write $G(x)=\langle\sigma_0\sigma_x\rangle$, $\chi=\sum_xG(x)$ and $\xi_i$ for the exponential length along axis $i$. The plane susceptibility is $B_i=\sum_{x_i=0}G(x)$. The plus-state magnetization is measured on the ordered side.

**An unconditional estimate.** For all subcritical $\beta>0$ and every layer $n\ge0$,
$$
 \tfrac12 e^{-n/\xi_i}
 \le \frac{\sum_{x_i=n} G(x)}{B_i}
 \le e^{-n/\xi_i}.
$$
Consequently $\xi_i\le\chi/B_i\le3\xi_i$ when $\xi_i\ge1$. The proof predicts two whole layers from a separating plane. It uses no interchange of unequal coordinate directions. By a Fourier slice, the bubble is at most a constant times the smallest plane susceptibility. Combining this with a classical thermal differential inequality gives, for $t=\beta_c-\beta\downarrow0$,
$$
 c_J\sqrt{\chi}\le\xi_i\le C_J\min\{\chi^{25/26},t^{-1}\log(1/t)\}.
$$
In particular every upper directional length power is at most one. The finite free cube of radius $R$ locates the transition to within $O_J(\log^2 R/R)$ via a finite-set test.

**Where the two fixed shapes enter.** At the same prescribed susceptibility $M$, a pair of random currents gives the inverse-temperature derivative $d\beta/dM$ from the probability that their roots are disconnected. The derivative $dB_i/dM$ is the conditional probability that their sinks have the same $i$ coordinate given this disconnection. These two measurements separate the thermal and spatial parts of the problem. A finite bridge integral treats magnetization. Exact transfer conditions and quantitative consequences of unequal exponents are in [Matching](matching.md).

**A finite sufficient condition.** At each dyadic scale, five rational observables over a grid of rational shapes suffice. For each pair of neighbouring vertices $v,w$ sum $(F(v)-F(w))^2/[F(v)F(w)]$ over the five functions. If the total over the grid is $o(n)$ at scale $2^{-n}$, the lower and upper powers agree across all shapes in the square. Existence at one reference shape would then suffice. No critical coupling is an input. The smallness of this sum is unproved, and the volumes are very large.

## Reading order

| File | Main argument |
|---|---|
| [Planes](planes.md) | Plane profile, moment length comparison, growth on disjoint annuli, free-box error |
| [Currents](current.md) | Reciprocal susceptibility and first-exit estimates, disconnection and bridge identities, a diagnostic counterexample for abstract response functions |
| [Thermal](thermal.md) | Fourier slice, thermal length and location of the transition |
| [Magnetization](magnetization.md) | One cluster exploration at and above criticality and a free-box magnetic test |
| [Matching](matching.md) | Comparing two shapes at equal susceptibility and an ordered-side test |
| [Comparison](comparison.md) | Reduction to rational finite graphs, including the precise remaining estimate |
| [Research log and prior work](log.md) | Provenance, scope, checks and sources |
| [Review](AUDIT.md) and [redacted research record](trace/README.md) | Independent rederivations, corrections, tests and dated research steps |

## Exact checks

Run in this folder with Python 3.10 or later and no external packages.

~~~text
python -I -B -OO check.py
python -I -B -OO second.py
~~~

[Cube program](check.py) · [Expected output](check_output.txt) · [Direct support enumeration](second.py) · [Expected output](second_output.txt)

The finite diagnostic uses the free eight-vertex cube, indexed by three bits. The inputs are $e^{K_i}=6/5,5/4,4/3$ chosen to make three distinct rational edge weights. All spin sums, FK sums and two-current component sums use exact fractions. The component calculation sums over current multiplicities analytically. It isolates the root component by subtracting contributions with a smaller component, leaving two sourceless currents on its complement. For separated roots the complement has one rooted current and one empty-source current. These tests include all nine derivatives of the plane sums, coincident sources and targets inside the cut. This cube has one neighbour per axis, giving multiplicity one in the response identity, whereas the infinite lattice has two.

The independent enumeration sums the two currents directly by their supports and parities, on a nonuniform graph and a triangular prism. It tests the local switches, pivotal copies and the distinction between constant and variable susceptibility row sums. See the [audit](AUDIT.md) for all inputs and negative controls.

The programs check local identities and numerical constants. The limit arguments and theorems require mathematical review. No Monte Carlo, numerical bootstrap, estimated critical temperature or observed exponent enters any inference. No numerical prediction, priority claim or formal proof certificate is made.
