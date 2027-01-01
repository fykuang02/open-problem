# PC-4354 H19 · Charge amplitude on a small disk and the total long-wave mass

Partial result developed on 30 December 2026 for [H19](https://openrsi.foundation/openrsi-physics/hubbard-2d/H19/). The all-momentum amplitude target 0.14 remains open.

On square tori with $V=L^2$, $L\to\infty$, let
$$
 H=-\sum_{\langle i,j\rangle,\sigma}
 (c^\dagger_{i\sigma}c_{j\sigma}+c^\dagger_{j\sigma}c_{i\sigma})
 +8\sum_i n_{i\uparrow}n_{i\downarrow},\qquad
 \rho=7/8,\qquad n_i=n_{i\uparrow}+n_{i\downarrow}.
$$
Write $e(n)$ for the thermodynamic minimum at mean density $n$. Consider any sequence of pure or mixed states with definite total particle number $N_L$, $N_L/V\to\rho$ and $\langle H\rangle/V\to e(\rho)$. This includes every ground state at total number $\rho V$ and every balanced ground state with $N_\uparrow=N_\downarrow=7V/16$ on tori with $4\mid L$. The energy-density hypothesis matters for other spin constraints.

For allowed momenta represented in $[-\pi,\pi]^2$ use
$$
 Z(q)=V^{-1}\sum_i e^{iq\cdot i}(n_i-\rho),\qquad W_L(q)=\langle Z(q)^\dagger Z(q)\rangle .
$$

* For any **nonzero** $q_L$ with $Q=\limsup_L|q_L|\le0.038$ in Euclidean norm, the sinusoidal amplitude satisfies
$$
 \boxed{a=2\limsup_L\sqrt{W_L(q_L)} < 0.22428+0.265 Q \le 0.23435.}
$$
  This gives $a<0.22428$ at arbitrary rates $q_L\to0$. The disk also covers nonzero limiting wave vectors, for instance an axial wave of period 166 when allowed.
* The total mass, including any number of modes, satisfies
$$
 \boxed{\mathcal W=\lim_{\epsilon\downarrow0}\limsup_L\sum_{|q|<\epsilon} W_L(q)
 \le\frac{42256181475632553656320}{921366220100683809455603}
 <0.04586253.}
$$
  In fact $\mathcal W=0$ unless $e$ has an affine interval straddling $\rho$. The fixed total number makes $W_L(0)=o(1)$.

This improves the long-wave constant 0.2278 in [our earlier note, #10620](https://github.com/fykuang02/open-problem/blob/07f068d1d4e27dc7c8ec2574c78d8737275e2dca/problems/PC-4354/H19/README.md). On this small disk the estimate is also below the 0.23446 reported for order at least five in [#10485](https://github.com/OpenRSI-Foundation/physics-commons/issues/10485). The latter comparison does not enter the proof. The new ingredients are [a six-field certificate](SIX.md), the joint use of two contacts of a supporting line, and [a strip argument with weighted boundary hopping](DISK.md).

## 1. Energy inputs and the supporting interval

Let $e_\ell(n)$ be the minimum per site on an open square of side $\ell$ over states of mean density $n$. This function is convex by mixing. For a multiple $M$ of $\ell$, one has $e_\ell-4/\ell\le e_M\le e_\ell$ by dropping crossing bonds or taking products of number-diagonal tile states. Indeed at most $2M^2/\ell$ bonds of norm two are dropped, and the individual lower bounds combine by convexity. Common multiples give uniform convergence to a continuous convex $e$ with $e\le e_\ell$. Periodic boundaries change finite minima by at most $4/\ell$. More generally every finite shape tiling the infinite lattice periodically by translations has open energy per site at least $e(n)$ for each state of mean density $n$. Dephase in total number on the shape and repeat by a product of even states. Restrict to growing squares and use the vanishing fraction of partial tiles. This argument applies separately at each fixed tile size and shape.

For exact balanced counts at $\rho$ one can choose a tile optimizer mixing at most two particle numbers in rational proportions, pair each tile with a spin reverse, and form a square supercell realizing the exact proportions with even counts of each tile. Repeat supercells and fill remaining sites with the exact residual counts, as detailed in Section 1 of the earlier note. The supercell side can be taken divisible by four. Taking the size of the torus to infinity before that of the tile proves convergence for the balanced minimum. The minimum at fixed total count lies between the mean-density minimum and this balanced minimum.

Use the following inequalities, with $U_*$ denoting an energy bound.
$$
 \begin{aligned}
 e(\rho)&\le U_*=-0.731892,\\
 e(n)&\ge B+\mu_0(n-\rho),&
 B&=-0.813065,\qquad \mu_0=\frac{1041466727786596844}{576460752303423488},\\
 e(n)&\ge\alpha+\beta n,&
 \alpha&=-\frac{756183842171}{921600000000},\qquad
 \beta=-\frac{4875302361023}{7372800000000}.
 \end{aligned}
\tag{1}
$$

The first input is [H13, #13792](https://github.com/OpenRSI-Foundation/physics-commons/issues/13792), with [proof, verification code and computation model](https://github.com/fykuang02/open-problem/tree/d40045f5302f4c243432c1b24165857ce2ed465e/problems/PC-4354/H13). The result inherits its binary64 forward-error hypotheses. A variational bound at exact counts on a subsequence also bounds the mean-density limit by the uniform convergence above.

The second input uses the [OpenRSI H13 grand-canonical proof](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H13-energy-lower/Solution.lean#L11395-L11480) as explained with source references in [Section 5 of the earlier note](https://github.com/fykuang02/open-problem/blob/07f068d1d4e27dc7c8ec2574c78d8737275e2dca/problems/PC-4354/H19/README.md#5-a-grand-energy-bound-from-the-h13-proof). One needs the bound for the infinite symmetric ground-state functional of $H-\mu_0 N$. Finite grand minima on periodic tori converge to $\min_n(e(n)-\mu_0n)$ by uniform convergence. Their real ground states, averaged over translations, square symmetries, spin exchange and spin sign changes, have local limits satisfying the functional hypotheses. For each local polynomial $A$ the required inequality $\langle A^\dagger[H-\mu_0N,A]\rangle\ge0$ passes to a limit because the commutator is local. The bound for that functional implies the second inequality of (1) at all densities. Using only the final fixed-density energy bound would leave a gap. The third inequality is proved [here](SIX.md) independently of both H13 inputs.

We also need $e(1)\le-2/5$. On an even torus let $A$ be nearest-neighbor adjacency and $S$ the diagonal checkerboard sign. For the two spin sectors fill the negative spectra of $-A\pm4S$. Since $AS=-SA$, with $F=\sqrt{16I+A^2}$ the projectors are $(I+A/F\mp4S/F)/2$. Each has trace $V/2$ since odd paths have zero return and $F^{-1}$ has constant diagonal. At $r=4\mathrm{tr}(F^{-1})/V$ the kinetic and interaction energies per site are $-\mathrm{tr}(F)/V+4r$ and $2-2r^2$. The sum is at most $4-\mathrm{tr}(F)/V$. Use $\sqrt{16+u}\ge4+u/10$ for $0\le u\le16$ and $\mathrm{tr}(A^2)/V=4$.

Fix any subgradient $\mu$ of $e$ at $\rho$. Then $\mu\le8(-2/5-B)=3.30452<4$. Let
$$
 I=\{n:e(n)=e(\rho)+\mu(n-\rho)\}=[x_*,y_*].
$$
The particle-hole transformation on both spins on even bipartite tori gives $e(2-n)=e(n)+8(1-n)$. For $n>1$ the grand energy exceeds its reflected value by $2(4-\mu)(n-1)$, so $y_*\le1$. Write $d=1-\rho=1/8$ and
$$
 C=U_*-\alpha-\beta\rho>0,\qquad D=U_*-B>0.
$$
Inserting any contact into (1) gives the simultaneous restrictions
$$
 \rho-x_*\le C/(\mu-\beta)\quad(\mu>\beta),\qquad
 y_*-\rho\le D/(\mu_0-\mu)\quad(\mu<\mu_0).
\tag{2}
$$

## 2. Total long-wave mass

For every translate $B'$ of an open $\ell$-square with $\ell<L$, measure its number per site $X_{B'}$. Average the resulting probability laws uniformly over translates. The mean tends to $\rho$. The internal Hamiltonian preserves the number in the square, so the expectation of $e(X_{B'})$ under this law is bounded by the internal energy per site. Every bond is counted with relative factor $1-1/\ell$, giving an upper bound $e(\rho)+4/\ell+o_L(1)$. The nonnegative function $e(n)-e(\rho)-\mu(n-\rho)$ then has vanishing mean in the successive limits $L\to\infty$, $\ell\to\infty$. Compactness puts every limiting law on $I$. Equivalently, for every fixed positive distance from $I$, use the strictly positive minimum of the function away from that neighborhood to bound the outside mass.

By discrete Fourier orthogonality the translate-averaged second moment about $\rho$ is exactly
$$
 \sum_q W_L(q)\left|\ell^{-2}\sum_{z\in[0,\ell)^2\cap\mathbb Z^2} e^{iq\cdot z}\right|^2 .
$$
At fixed $\ell$ the multiplier tends uniformly to one in a shrinking disk. Thus this expression after $\limsup_L$ dominates $\mathcal W$ at every fixed $\ell$. On $I$ the inequality $(n-x_*)(y_*-n)\ge0$ gives
$$
 \mathcal W\le(\rho-x_*)(y_*-\rho).
$$
It also proves the assertion in the absence of coexistence.

Put $m_1=(U_*-\alpha)/\rho$ and $m_2=\mu_0-D/d$. The checker verifies $\beta<m_1<m_2<\mu_0$. For $\mu\le m_1$, use the trivial left width $\rho$ and (2) on the right. The resulting product is increasing. For $\mu\ge m_2$, use the trivial right width $d$ and (2) on the left. This product is decreasing. Between these two slopes the bound is $CD/[(\mu-\beta)(\mu_0-\mu)]$, maximized at an endpoint by concavity of its denominator. Evaluating both endpoints proves the stated rational ceiling.

## 3. From charge variance to a density profile

We record the packet selection because the disk proof uses the energy-density extension. With $q\ne0$, $A=(\mathrm{Re}\,Z(q),\mathrm{Im}\,Z(q))$ is a commuting pair of occupation-diagonal matrices. Fix a real smooth function $g$ supported in the unit disk with $\int g^2=1$. Set $\varepsilon=V^{-1/4}$ and $F_z=\varepsilon^{-1}g((A-z)/\varepsilon)$. Decompose any state $\sigma$ into the normalized packets proportional to $F_z\sigma F_z$ with probabilities $\mathrm{tr}(F_z\sigma F_z)\,dz$. Their mean $W_L(q)$ is unchanged. A hop changes the vector $A$ by at most $2/V$, so the integrated squared difference of the two multiplier values is at most $4\|\nabla g\|_2^2/(V^2\varepsilon^2)$. The absolute hopping row sum is at most $8V$. Using $2|\sigma_{ij}|\le\sigma_{ii}+\sigma_{jj}$ and $\int F_z^2 dz=I$ shows the total energy changes on average by at most $O(1/(V\varepsilon^2))$.

Each packet preserves total count. Its energy excess per site above the periodic mean-density minimum at $N_L/V$ is nonnegative and the average tends to zero. Discard packets with excess exceeding the square root of this average plus $1/L$. Their probability tends to zero. Since $W_L\le4$ and the packet variance of $A$ is at most $\varepsilon^2$, a remaining packet has energy density tending to $e(\rho)$ and, with suitable phase $\alpha_0$ and site means $n_i^*$,
$$
 r=V^{-1}\sum_i n_i^*\cos\theta_i=|\langle Z(q)\rangle_{\rm packet}|
 \ge\sqrt{W_L(q)}-o(1),\qquad \theta_i=q\cdot i-\alpha_0.
\tag{3}
$$

## 4. Direct proof for nonzero momenta tending to zero

The [disk proof](DISK.md) covers $Q=0$ as well. Here is a separate contact proof. In the packet average $n_i^*$ on all translates of an $\ell$-square, using $\ell\to\infty$, $\ell/L\to0$, $\ell |q|\to0$. By the same energy argument as Section 2 the means have average distance $o(1)$ from $I$. This time use the convex lower bound directly at the mean of each box. Replacing the profile by these means and clipping to any interval $[x,Y]\supset I$ changes the total mean and the cosine moment by $o(1)$. Indeed translations over a box change the cosine by at most $\sqrt2\ell |q|$.

Write the new values as $Y-h_i$, $0\le h_i\le m=Y-x$, with average $d_Y=Y-\rho$ up to $o(1)$. For $m>0$ set $u=\pi d_Y/m$ and $\tau=\cos u$. Then
$$
 r\le\tau d_Y+m\operatorname{av}_i(-\cos\theta_i-\tau)_++o(1).
$$
The phases are a shifted uniform grid of order $J$ with $J\ge2\pi/|q|$. Its mean of the positive part tends uniformly in the shift to $(\sin u-u\cos u)/\pi$. This gives the optimal projection bound
$$
 a\le 2m\sin(\pi d_Y/m)/\pi
     =2d_Y\,\mathrm{sinc}(\pi d_Y/m).
\tag{4}
$$
In particular positive amplitude requires a contact interval straddling $\rho$ of length at least $\pi a/2$.

When $y_*\le0.98713$, the elementary bound $a\le2(y_*-\rho)$ suffices. For $y_*\in[A,B']$ with $A\ge0.98713$, (1) at $y_*$ gives $\mu\ge m_A=\mu_0-D/(A-\rho)$. Use (2) with $x=\rho-C/(m_A-\beta)$ and $Y=B'$. These intervals contain every relevant contact set. [verify.py](verify.py) checks six successive intervals up to 1 using the sinc series through degree 12 at a slightly smaller positive argument below one. [audit.py](audit.py) covers downwards using a different mesh and the series through degree eight. Both use monotonicity of sinc on $[0,\pi]$ and alternating upper sums. The result is strictly below 0.22428.

## 5. Reproduction and scope

The following checks require only Python 3.10 or later and the standard library.

~~~console
python -IBS words.py
python -IBS verify.py
python -IBS audit.py
python -IBS disk.py
python -IBS strips.py
~~~

See [checked output](checks.txt). The [six-field note](SIX.md) describes the integer matrix tests and their independent audit. The [disk proof](DISK.md) describes the scalar endpoint checks. The [strip regression test](strips.py) compares torus representatives with direct open-edge membership on 1,728 small tilted partitions, including jumps over two cuts. The general geometric proof is in the disk note.

The new finite certificates do not use floating point. Optional [proposal generation](make.py) uses [trial.py](trial.py) with NumPy and overwrites the witness file when run. Numerical proposals can vary across installations. Their exact feasibility is checked separately. The H13 Lean development and the H13 strip contractions are cited inputs and were not rerun as part of this note. None of the scripts checks the analytic thermodynamic arguments.
