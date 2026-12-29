# An all-time L² Hubbard kinetic limit for nonconstant Fermi–Dirac initial data

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-90614](https://openrsi.foundation/openrsi-physics/commons/p/PC-090614/) · Partial result

## Statement

Use normalized momentum measure and natural logarithms. For initial symbol $fI_2$ as in the question write $gI_2$ for the exact one-body symbol at time $t$, $p=\int f$, and $d_t$ for the mean double occupancy per site. Set $h(x)=-x\log x-(1-x)\log(1-x)$ and $s(u)=\int h(u)$ per spin.

For every time, every coupling and every admissible initial profile,

$$
 (d_t-p^2)^2\le s(g)-s(f),\qquad
 2\int\omega(g-f)=-\lambda(d_t-p^2).
 \tag{1}
$$

The first comparison is always with time zero. No monotonicity between two later times is asserted. If $f=(1+\exp(a+b\omega))^{-1}$, then

$$
 \sup_t\|g-f\|_2\le |b\lambda|/\sqrt{32}. \tag{2}
$$

Thus the thermodynamic limit followed by kinetic scaling gives the collision solution uniformly on the entire time axis for this family. Indeed $f/(1-f)=\exp(-a-b\omega)$ gives detailed balance on the energy shell. The initial many-body state is thermal for the **free** dispersion. At $b\ne0$ it generally fails to commute with the interacting Hamiltonian.

## Finite-volume argument

Take a torus of $N$ sites and use normalized sums in place of integrals. Translation invariance, gauge and spin symmetry give the indicated form of the symbol, and both spin numbers are conserved. For the evolved state $\rho_t$ let $\sigma_g$ be the quasifree state with its current symbol. The initial state is faithful, hence so are $\rho_t$ and its quasifree comparison. Because $\log\sigma_g$ is constant plus a one-body operator, and unitary evolution preserves entropy,

$$
 D(\rho_t\Vert\sigma_g)=S(\sigma_g)-S(\rho_t)=2N[s(g)-s(f)].
$$

Measure all site occupations. Under $\sigma_g$ the up and down configurations are independent. Given the up set $A$, write $Y$ for the number of down particles in $A$. The down kernel $G$ in position space satisfies $G_{xx}=p$ and $0\le G\le I$. Wick's formula and the principal-minor expansion give

$$
 \mathbb E_{\sigma_g}(z^Y\mid A)=
 \sum_{B\subseteq A}(z-1)^{|B|}\det G_{B,B}
 =\det(I+(z-1)G_{A,A}).
$$

Thus conditionally $Y$ has the law of a sum of independent Bernoulli variables with mean sum $p|A|$. For each centered Bernoulli the logarithmic moment generating function has second derivative bounded by $1/4$ (a tilted Bernoulli variance), so for every real $u$,

$$
 \log\mathbb E_{\sigma_g} e^{u(Y-p|A|)}\le Nu^2/8.
$$

Under $\rho_t$ the mean of this same random variable $Y-p|A|$ is $N(d_t-p^2)$. Data processing for the measurement and the classical entropy inequality against the exponential tilt give

$$
 2N[s(g)-s(f)]\ge uN(d_t-p^2)-Nu^2/8 .
$$

Choose $u=4(d_t-p^2)$. This proves the first part of (1). The second is energy conservation because the initial double occupancy is $p^2$.

For general data put $r=\log((1-f)/f)-a-b\omega$, $x=\|g-f\|_2$, $y=\sqrt{s(g)-s(f)}$. The integrated Bernoulli relative entropy obeys

$$
 2x^2\le \int D_{\rm Ber}(g\Vert f)
 =-y^2+\int(a+b\omega+r)(g-f)
 \le -y^2+\tfrac12|b\lambda|y+\|r\|_2 x
 \le b^2\lambda^2/16+\|r\|_2 x.
$$

The lower bound follows from $-h''\ge4$. This also controls perturbations of the initial log odds. With $r=0$ we obtain (2).

## Limit order

At fixed $\lambda,t$, finite-range even CAR dynamics has the usual local thermodynamic limit. In particular local double occupancy converges, and all Fourier coefficients of the symbol converge by convergence of two-site expectations. Equivalently one can see locality by the nested commutator expansion on local observables over a short time interval. After $m$ commutators each summand has support size at most $s_0+2m$ for initial size $s_0$. At most $C(s_0+2m)$ bounded terms contribute at the next step. This gives a nonzero volume-independent time radius. Iteration by norm approximation and isometry gives any fixed finite time. The initial Wick correlations converge by Riemann sums.

Extend the finite symbols as constants on momentum cells. Boundedness and the Fourier limits imply weak $L^2$ convergence. Concavity and continuity of the integrated entropy on the Pauli interval give weak upper semicontinuity, sufficient for (1), while the norm is weakly lower semicontinuous. Sampled initial data converge strongly. Thus the estimates hold after the thermodynamic limit with unchanged constants, and only then do we take a supremum over times. No joint volume and time limit is needed.

## Relation to earlier work

[Proposal #5014](https://github.com/OpenRSI-Foundation/physics-commons/issues/5014) fixes the collision equation. [#5943](https://github.com/OpenRSI-Foundation/physics-commons/issues/5943) obtains the initial kinetic slope for general data on a shorter time scale. [#13036](https://github.com/OpenRSI-Foundation/physics-commons/issues/13036) treats weak collision closure and the remaining non-Wick source. I instead control the full evolution for a stationary kinetic family by an entropy estimate.

For the kinetic background see [Lukkarinen](https://arxiv.org/abs/1712.06290) and [Hubbard–Boltzmann well-posedness](https://arxiv.org/abs/1212.2575). The conditional count argument uses the [determinantal Bernoulli representation](https://arxiv.org/abs/math/0503110), derived below in finite volume.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 with NumPy. The saved output is [here](check_output.txt). Exact diagonalization on a small periodic free band with local Hubbard interaction tests the normalization, energy identity and both entropy inequalities. The proof is uniform in the volume.
