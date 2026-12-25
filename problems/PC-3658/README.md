# PC-3658 · A dynamical scaling limit for the mass-operator sector

## Result and qualification

Here is a family of entangling dual-unitary circuits on a one-dimensional chain, with a controlled limit of **every ordered finite product** of a pair of mutually adjoint local fields at fixed, pairwise non-null-separated spacetime points. The answers are the Wightman functions of the chiral mass bilinears of the massless Thirring model in Coleman's coupling convention, including their noninteger scaling dimension and timelike phases. This is a sector result. The same data admit a compact free boson description. They do not identify a unique full field theory, its charged fermions, or a CFT without a Gaussian representation. The lattice scattering is diagonal and exactly integrable. I leave the stronger interpretation requiring an interacting CFT distinguishable from a Gaussian theory open.

The motivation is the continuum question in the [space-time duality review](https://arxiv.org/abs/2505.11489). In comparison with [#3246](https://github.com/OpenRSI-Foundation/physics-commons/issues/3246), the derivation uses finite-particle wavefunctions, collision phases and a Toeplitz theorem. No conformal correlations are inputs. The initial state is specially prepared and depends on the scattering. An independent quench below isolates an exponent due solely to the gate.

## 1. Gate, state and scattering

Take the layer time equal to the site spacing $a$. In one copy each site has two spin bits $A,B$, with $n=0,1$, $q=n-\rho$, $Q=(q_A,q_B)^T$, and $J_{12}=1=-J_{21}$ with zero diagonal. Use the same gate on every active bond,

$$
|l,r\rangle\longmapsto e^{-i\theta Q_l^T JQ_r}|r,l\rangle .
$$

Both the time and space flattenings are monomial unitaries. The mixed finite difference of the phase for changing left A and right B is $-\theta$, so for $0<|\theta|<\pi$ it entangles product inputs. In particular it is not a swap with single-site dressings. A moving spin coherence picks up a string on all counterpropagating carriers it crosses. The same carriers enter our scaling observables. Use two copies per site, total dimension 16. The two scattering angles will differ.

Even sites start moving right, odd sites left. At a given slice define a phase $D$ by

$$
D=\exp\left[\frac{i\theta}{2}\sum_{i<j,\ i-j\ {\rm odd}} Q_i^T JQ_j\right].
$$

This can first be used on a finite list of labelled wires. Between slices, all parities flip and only crossing pairs reverse their order. Thus the gate product on these wires is $D_{\rm out} T D_{\rm in}^\dagger$, where $T$ transports free labels. The relation holds also when the list consists of a finite subset of trajectories, counting just their mutual crossings. For finite-time local observables include all trajectories in their backward cones. Crossings farther away cancel. This prescription avoids a choice of phase at infinity.

Before applying $D$, each of the four parity and species chains independently has the following spin state. Divide it into consecutive rings of $M$ sites, randomizing the offset uniformly. Each ring has $N$ occupied sites and positive normalized wavefunction

$$
\psi(X)= M^{-N/2}\prod_{i<j\in X}|z_i-z_j|,
\qquad z_j=e^{2\pi i j/M},\qquad \rho=N/M .
$$

Normalization follows from orthogonality of the first $N$ Fourier modes and Cauchy–Binet. These are the hard-core boson ring ground states with the usual filled-sea amplitudes. Use products between rings before averaging. The physical reference is dressed by $D$ for each copy. In a local matrix element, changes of particle number must sum to zero in each parity and species (in fact in each ring). All phases involving exterior sites then cancel once both ends of the support are included. This defines a positive infinite-chain state by limits of finite restrictions. One-site translation preserves the dressing and exchanges identically distributed parity chains. Even-layer evolution preserves the state as well, since in the undressed frame it just shifts those chains.

At even layers measure on sites $2j,2j+1$

$$
O^+_j=\sigma^+_{2j,A}\sigma^+_{2j+1,B},\qquad O^-_j=(O^+_j)^\dagger.
$$

Write $A,B$ also for the sums of centered charges of the two active chains and $A_{<j},B_{<j}$ for their left sums. In the free frame,

$$
D^\dagger O^+_j D=O^+_j \exp i\theta[-A_{<j}+B_{<j}+(A-B)/2+\rho-1/2].
$$

Indeed the directed pair sum has sign kernel $+1$ for $B_l$ with $l\ge j$ and $-1$ otherwise. Raising both bits gives the two linear differences plus a unit cross term before multiplication by $-\theta/2$. The initial raised A site has $q=-\rho$. The total-charge difference commutes with every joint flip and cancels along with the constant in neutral products. The free transport shifts the two prefix endpoints independently to $j-t/2$ and $j+t/2$ for $t$ layers. One may use the same finite list of wires throughout this derivation and then enlarge it. Neutrality makes the two outer prefix tails immaterial. Consequently one copy reduces to two independent strings

$$
V_j^s(\eta)=\sigma_j^s\exp(i s\eta\sum_{l<j}q_l),
\qquad s=\pm1,\qquad \eta_R=-\theta,\quad \eta_L=\theta.
$$

## 2. One-chain arbitrary ordered products

Use $m=2k$ insertions in operator product order with balanced signs $s_i$ at distinct positions $j_i$ on a single ring, measured from its cut. Set $\phi_i=2\pi j_i/M$, $w_i=e^{i\phi_i}$, $y=\eta/\pi$, $b_i=s_i y/2$ and $\alpha=(1+y^2)/2$. For fixed distinct angular positions, take $M$ large first at fixed $N$, then $N$ large. With $G$ the Barnes function and $C_y=G(3/2+y/2)G(3/2-y/2)$, the leading answer is

$$
\left[M^{-1/2} N^{(1-y^2)/4} C_y\right]^m
\prod_{i<j}|w_i-w_j|^{\alpha s_i s_j}
\exp\left[\frac{i\eta}{2}\sum_{i<j}s_i s_j\,{\rm sgn}(\phi_i-\phi_j)\right]\,(1+o(1)).
\tag{1}
$$

Here and below unbalanced products vanish. To prove (1), the bra and ket share $N-k$ common particle sites. Multiplying their Vandermondes and summing over this common set gives exactly

$$
M^{-k} e^{iP}\prod_{i<j:s_i=s_j}|w_i-w_j|
\det[f_{r-l}]_{0\le r,l<N-k},
$$

where $f_h$ is the discrete Fourier coefficient of

$$
f(\phi)=\prod_i |e^{i\phi}-w_i|
\exp\big(i\eta\sum_i s_i {\bf1}_{\phi<\phi_i}\big).
$$

The symbol vanishes on the excluded sites. The endpoint and centering phase is

$$
P=-N\sum_i b_i\phi_i+
\eta\sum_{i,l:\phi_l<\phi_i} s_i(1+s_l\,{\rm sgn}(l-i))/2.
$$

In fact the occupancy at endpoint $l$ seen by factor $i$ is its final occupancy when $l>i$ and its initial one otherwise. This fixes the operator-order phase without analytic continuation.

At fixed $N$ the Fourier coefficients approach the integrals by Riemann sums. For the resulting continuous-circle determinant apply [Deift, Its and Krasovsky, Theorem 1.1 and Remark 1.2](https://arxiv.org/pdf/0905.0443), the leading Fisher–Hartwig formula. All root parameters are $1/2$, the jumps have parameters $b_i$, and the constant logarithm is $i\sum b_i\phi_i$. Indeed the jump factors are $\exp[i b_i((\phi-\phi_i)\bmod 2\pi-\pi)]$ and $\sum b_i=0$. The spread of the $b_i$ is $|y|<1$ and the exceptional negative integers are avoided. Rotate away an endpoint at angle zero if needed, keeping the same linear order.

The determinant gives the $N$ and Barnes powers shown in (1). Its chord power $2b_i b_j-1/2$ combines with the equal-sign factor to give $\alpha s_i s_j$. In spatial order the extra phase of the theorem is

$$
\frac12\sum_{\phi_i<\phi_j}(\phi_j-\phi_i-\pi)(b_j-b_i).
$$

Its angle-dependent term is $k\sum b_i\phi_i$, canceling the residual from the constant logarithm and centering. Its $-\pi$ term cancels the order-independent occupancy contribution, by $\sum b_i=0$. What remains is exactly the sign phase in (1).

## 3. Infinite line and a single sequence

At stage $h$ use physical ring length $L=h$ and round measured space and time to multiples of $1/h$ (in either direction consistently). Choose $M$ a multiple of $h^2$ and $a=L/(2M)$. These rounded points lie on even sites and even layers. This specifies the sampling of operators, including the origin of the two-site cell. Multiply each string by

$$
Z_y=(2\pi/L)^{\alpha/2} M^{1/2}N^{-(1-y^2)/4}/C_y .
$$

Take $N=N_h\ge h$ so large that the continuous determinant asymptotic error is below $1/h$ in relative magnitude of the complex error for all balanced lists of length at most $h$ on this angular grid, for every cut order and both signs of each angle. Then take $M=M_h\ge h^2 N_h$ sufficiently large that the discrete-to-continuous relative error is also below $1/h$ for the same finite list. A common rotation preserving linear order leaves the discrete expression invariant by translating all sites, since the total sign and total centered charge vanish. Thus microscopic random cut offsets add no patterns to check. This diagonal choice is an existence prescription with no claimed optimal convergence rate. It needs no Fisher–Hartwig theorem for merging jumps.

For any fixed finite configuration with distinct chiral coordinates the chance of a random ring cut in its hull is $O(1/L)$. If a cut separates insertions, they must be balanced on each occupied ring, and the prefix from an entire earlier ring contributes zero total centered charge after all factors there have acted. More precisely, prefixes can interleave with the earlier ring's flips, giving at most a scalar phase of modulus one because the number at each stage is definite. Absolute values factor over balanced subsets. After renormalization each subset is bounded by (1), since the rescaled chord distances converge to nonzero finite distances. Thus cut contributions vanish even after renormalization. On the uncut event (1) becomes the same formula with chord replaced by physical distance and no prefactor. This argument applies independently to all four active chains.

## 4. Matching the timelike phases

In the two copies put $y_d=\theta_d/\pi$ with

$$
(1-y_1)^2+(1-y_2)^2=4,\qquad -1<y_d<1.
$$

For example use $1-\sqrt{3/2}$ and $1-\sqrt{5/2}$. Define the physical field as the product of the two joint flips of the same sign, times $Z_{y_1}^2 Z_{y_2}^2$. Its dimension is

$$
\Delta=\sum_d(1+y_d^2)/2=2+\sum_d y_d=1.1941162985\ldots
$$

for the displayed example, varying continuously on the indicated arc. For $u_i=x_i-t_i$, $v_i=x_i+t_i$ the limiting ordered correlator is

$$
{\bf1}_{\sum s_i=0}
\prod_{i<j}\left[(u_i-u_j+i0)^{\Delta s_i s_j}
(v_i-v_j-i0)^{\Delta s_i s_j}\right].
$$

Indeed the magnitude follows from (1), and the phase per pair is $\tfrac12\sum_d\theta_d\,s_i s_j({\rm sgn}\,v_{ij}-{\rm sgn}\,u_{ij})$. The sphere condition makes it the principal-power phase modulo $2\pi$. Without the condition, matching the spacelike powers alone would generally give the wrong Wightman functions. For a timelike future two-point function the phase is $e^{-i\pi\Delta}$.

These are the neutral vertex correlations of $:\exp(\pm i\sqrt{4\pi\Delta}\,\varphi):$ with kinetic term $(\partial\varphi)^2/2$, equivalently the chiral mass sector at Thirring coupling $g=\pi(\Delta^{-1}-1)$ by [Coleman's correspondence](https://doi.org/10.1103/PhysRevD.11.2088). See also [Klassen and Melzer](https://arxiv.org/abs/hep-th/9206114) for why matching common operators leaves global distinctions. Higher correlations are fixed here, including the non-Wick four-point function. The identification is restricted to these fields and separated-point boundary values. The many other microscopic operators, positivity of the entire continuum energy spectrum and convergence as distributions at collisions have not been established.

## 5. A separate diagnostic of interaction

With the *same gate*, instead start A spins independently in the X-positive state and B spins in independent half-filled XX seas on the two parity chains. No phase dressing is used. Along a right trajectory the expectation of the raising operator is initially $1/2$ and, after $t$ crossings, is $1/2$ times the counting characteristic function of $t$ consecutive B occupations with angle $\theta$ (up to a deterministic phase). Wick's rule makes this the Toeplitz determinant of a step from 1 to $e^{i\theta}$ on the occupied semicircle. The same theorem, with roots zero and jumps $\pm\theta/(2\pi)$, gives nonzero leading magnitude proportional to $t^{-\theta^2/(2\pi^2)}$. Thus changing the gate alone changes an exponent with identical reference data. This quench is a diagnostic separate from the CFT limit.

## Checks

Run `python -I -B check.py` and `python -I -B rings.py` with NumPy and mpmath. The first checks the two unitarities, crossing and dressing phases at half filling, and the independent half-filled two-point test using [Ivanov and Abanov, Eq. (6)](https://arxiv.org/pdf/1309.4867). The second compares the exact discrete ring determinant with explicit particle sums for 24 orders and tests the four-point asymptotic in (1). The tests do not replace the diagonal-limit argument.
