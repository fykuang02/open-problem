# Joint Bragg-weight ceilings for uniform d-wave pairing and spin or charge stripes at one-sixth doping

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-5484](https://openrsi.foundation/openrsi-physics/commons/p/PC-005484/).

## Normalization and result

Use hopping one on $M$-site periodic squares at fixed density tending to $5/6$. Write

$$
 P=M^{-1}\sum_k f_k c_{-k\downarrow}c_{k\uparrow},\qquad f_k=\cos k_x-\cos k_y .
$$

Let $n_Q,\mathbf S_Q$ be Fourier sums of the site density and spin ($\boldsymbol\sigma/2$), each divided by $M$. Select any fixed finite number of distinct nonzero reciprocal grid wavevectors, possibly depending on size. Include a conjugate partner only when distinct. Take simultaneous subsequential limits of

$$
 I_d=\langle P^\dagger P\rangle,\quad
 I_{\rm stripe}=\sum_Q\big(\langle n_Q^\dagger n_Q\rangle/4+
           \sum_a\langle (S_Q^a)^\dagger S_Q^a\rangle\big),\quad
 D=M^{-1}\sum_i\langle n_{i\uparrow}n_{i\downarrow}\rangle.
$$

For arbitrary ground states at $U=10,15$, with the ground energy taken over spin sectors at the prescribed number, each row gives

$$
 I_d+C(g I_{\rm stripe}+BUD/2)\le C^2 .
$$

| A | B | C | g |
|---:|---:|---:|---:|
| −0.090 | 0.034 | 0.400 | 0.35 |
| −0.100 | 0.080 | 0.404 | 0.48 |
| −0.120 | 0.150 | 0.419 | 0.62 |

All three apply simultaneously. For instance the third row penalizes stripe intensity and double occupancy more strongly than the first, at a higher intercept. The constraints concern macroscopic weights and also allow a mixture of distinct phases.

### A support inequality for finite-volume amplitudes

This step holds for **any** state, without number or translation symmetry. Write $\gamma$ for its normal one-body matrix and $\alpha$ for its anomalous matrix. The generalized one-particle matrix of creators and annihilators lies between zero and identity by CAR. Its square is bounded by itself. For $i=(k,s)$ this gives

$$
 |\alpha_{i,(-k,\bar s)}|^2+(\gamma_{ii}-1/2)^2+
 L_i\le 1/4,\qquad L_i=\sum_{Q,s'}|\gamma_{i,(k+Q,s')}|^2 .
$$

In particular all selected momenta can be charged to the same budget. Put $\epsilon_k=-2(\cos k_x+\cos k_y)$, $\xi_k=A-B\epsilon_k$, $w_k=\max(1/20,\sqrt{f_k^2+\xi_k^2})$. Weight the anomalous amplitude by $f_k$ and the centered occupation by $\xi_k$. Cauchy–Schwarz bounds their real linear combination by $w_k\sqrt{1/4-L_i}\le w_k(1/2-L_i)$. Choose the phase to align the uniform pair amplitude, reversing the sign for the other spin since $f_{-k}=f_k$ and $\alpha$ is antisymmetric. Sum over $i$ and divide by $2M$. Writing $K$ for mean kinetic energy per site and bars for momentum averages gives

$$
 |\langle P\rangle|+
 \frac{1}{\overline{1/w}}\sum_Q
   (|\langle n_Q\rangle|^2/4+|\langle\mathbf S_Q\rangle|^2)
 \le \overline w/2-A(\langle n\rangle-1)/2+BK/2 .
$$

Indeed for each $Q$ the spin matrix $M^{-1}\sum_k\gamma_{ks,(k+Q)s'}$ has half its squared Frobenius norm equal to the indicated density and spin sum. Weighted Cauchy–Schwarz in $k$ gives its coefficient. The mean density $\langle n\rangle$ counts both spins.

### Why the bound controls correlations

The normalized extensive operators just used, the kinetic energy per site, double occupancy per site, total density and energy per site are uniformly bounded, taking real and imaginary parts where needed. Their mutual commutators have norm $O(1/M)$ since they are averages of even finite-range operators with bounded coefficients. On a subsequence take all ordered polynomial moment limits. They define a probability distribution on commuting variables. In detail, use the limiting positive inner product of polynomials modulo null vectors. Multiplication by each real variable extends to a bounded self-adjoint operator by the corresponding uniform norm bound. The commutator estimate makes these multiplications commute. Their joint spectral measure in the constant vector realizes the limits.

The amplitude inequality holds pointwise on this measure. To see this, replace the absolute value and positive squares on the left by arbitrary supporting affine functions. Each resulting inequality holds in every finite-volume state, hence is an operator inequality. Multiplying by any polynomial and its adjoint on the two sides passes positivity to the limiting spectral measure. A countable dense family of supports recovers the nonlinear inequality pointwise.

Number and energy densities are constant on this measure by their vanishing variances. A fully spin-polarized trial state occupies the band except for the rectangle of holes $|k_x-\pi|\le\pi/3$, $|k_y-\pi|\le\pi/2$ on the torus. Rounding the number by $o(M)$ gives the energy-density upper bound $-(\sqrt3/2+2/3)/\pi<-0.48787$, with zero interaction. The same energy bound in balanced sectors follows by global spin lowering of the saturated multiplet. Thus pointwise $K\le-0.48787-Ud$ where $d$ is the double-occupancy variable. For each row,

$$
 |P|+g\sum_Q(|n_Q|^2/4+|\mathbf S_Q|^2)+BUd/2\le C .
$$

Using $|P|^2\le C |P|$ and integrating proves the Bragg-weight bounds. In particular this derivation does not replace an intensity by the square of a vanishing symmetry-preserving mean.

### Constants

The required bounds are $\overline w/2+A/12-0.48787B/2<C$ and $1/\overline{1/w}>g$ in the continuum. The code uses a $400\times400$ mesh on $[0,\pi]^2$. The clipped norm is convex in the two cosines. Interpolating those cosines and applying Jensen gives a trapezoidal upper bound on $\overline w$ after adding $(1+2B)\pi^2/(4\cdot400^2)$ for interpolation error. For the reciprocal use the minimum absolute values of $f,\xi$ on each cell separately and the positive floor. Machin's identity and a Taylor remainder enclose the nodal cosines.

## Comparison and scope

I found no earlier submission on this question in the Physics Commons catalogue or the all-status issue search.

[The neural quantum state study](https://arxiv.org/abs/2511.07566) motivates the filling and couplings. [Xu et al.](https://arxiv.org/abs/2303.08376) discuss stripe and superconducting orders in the extended model. The bounds here use only the nearest-neighbor model and apply in the thermodynamic limit.

These are necessary coexistence constraints. They do not imply positive order or exclude coexistence of weak orders at either coupling.

## Verification

The script checks the continuum constants for all three tradeoffs by interval bounds with integer square roots and rational arithmetic. The passage from amplitudes to Bragg weights uses macroscopic commutators. From this directory run `python -B -X utf8 check.py` using Python 3 (standard library). Compare with [check_output.txt](check_output.txt).
