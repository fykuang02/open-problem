# A directional response bound for the 3D Ising model

[Physics Commons PC-627](https://openrsi.foundation/openrsi-physics/commons/p/PC-000627/) · [3D Ising, B6](https://openrsi.foundation/openrsi-physics/ising-3d/) · Proposed partial result · 23 December 2026

For every parameter-independent increasing FK observable on a simple-cubic torus of side at least 8, the proposed comparison is
$$
 \sum_{f\parallel j}\partial_{K_f}\phi(F)
 \ \ge\ \frac1{180}\sum_{e\parallel i}\partial_{K_e}\phi(F)
 \qquad(i\ne j).
$$
Here $\phi$ is the Ising random-cluster law with $q=2$. Each undirected nearest-neighbour coupling may independently satisfy $3/2\le e^{2K_e}\le8/5$. The model has no external field, spins $\pm1$ and one term $K_e\sigma_x\sigma_y$ per bond in the log weight. In the directionally homogeneous model $K_e=\beta J_i$ on axis $i$. The certified coefficient before simplification is $111127/20000000$.

[Yu #4685](https://github.com/OpenRSI-Foundation/physics-commons/issues/4685) obtained $736/711555$ for the corresponding homogeneous comparison. The simpler $1/180$ already improves the guaranteed coefficient by a factor of about 5.37. This is a comparison of proven lower bounds. It does not measure a change in the physical response.

## How to read and check

1. [Proof and numerical inputs](proof.md) develops the local inequalities, two successive conditional comparisons and a uniform certificate from two endpoint tests.
2. [Consequences](consequences.md) covers the infinite-volume limit, thermal directions, critical-temperature shifts, and centered pressure remainders. For example, increasing $K_1$ by $t$ while decreasing $K_2$ by $t/200$ is inside the new cone. At an interior critical point the corresponding approach has the same lower and upper logarithmic magnetization powers as thermal approach. Reverse the perturbation for susceptibility and correlation lengths.
3. [Thresholds](levels.md) gives separate constraints on directional responses and a sufficient condition involving off-critical levels at two fixed shapes. The condition remains unproved. **The equality of critical exponents at different fixed coupling ratios, and existence of those exponents, remain open.**
4. [Prior work](literature.md) and [research log](log.md) document the starting point and discovery.

Run in this directory using 64-bit Python 3.10+ with the standard library.

~~~text
python -B check.py
python -B independent.py
~~~

[Primary output](output.txt) · [Independent output](replay.txt) · [Combined output](check_output.txt)

The first program sums spins directly. The second uses graph parity and a Walsh transform. Both work offline with integers and fractions. The graph radius, omissions, rational constants and field parameters are specified in the proof. Finite balls enter by one-sided order inequalities. Two endpoint tests cover a continuum by concavity. There is no statistical error, finite-size extrapolation or prediction of an exponent value. No Monte Carlo or bootstrap data are inputs. No problem-specific official checker is supplied for this expert-review question. The computations check the numerical inequalities, and the analytical proof remains open to review.
