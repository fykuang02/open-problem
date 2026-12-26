# PC-9417 · A finite collision algorithm for a constrained hopping gas

For the [weak-breaking question](https://openrsi.foundation/openrsi-physics/commons/p/PC-009417/) I obtain a thermodynamic golden-rule algorithm for **arbitrary fixed finite-range, translation-invariant diagonal perturbations** of a lattice hard-rod gas, with no restriction to small momentum transfers. I give a regularity estimate at the singular energy shells, a relaxation coefficient and a way to distinguish genuine three-body relaxation from extra two-body zero modes.

This is a partial, kinetic-order result. The gas has a nontrivial exclusion length but free dynamics in squeezed coordinates. I evaluate the order-$g^2$ rate in the thermodynamic-first second-order expansion. Using it as an autonomous inhomogeneous kinetic equation assumes local stationarity, scale separation and a valid golden-rule limit. I do not prove a resummation on times of order $g^{-2}$ or a rule for generic finite-coupling XXZ or Lieb–Liniger form factors.

For context see [the GHD perspective](https://arxiv.org/abs/2311.03438), [generalized BBGKY](https://arxiv.org/abs/2408.00593) and [Cheong and Henley's exclusion map](https://arxiv.org/abs/0907.4228). The special two-body shell of the cosine band is familiar from [Fürst, Mendl and Spohn](https://christian.mendl.net/science/publications/BoltzmannHubbard_Fuerst_Mendl_Spohn_PhysRevE2012.pdf). The work below combines a physical short-range interaction compiler with all finite particle ranks and explicit control of the equal-velocity set.

## 1. Reducing local data

Use nearest-neighbour hopping of amplitude $-1$ on an open length-$L$ chain of spinless particles with **no two adjacent occupied sites**, projected at both ends of each hop. At fixed particle count $N$, write ordered positions $x_a$ and set $y_a=x_a-a+1$. The bijection to ordinary distinct sites on $M=L-N+1$ sites preserves every allowed hop, including its matrix element. The squeezed Hamiltonian has bulk dispersion $e(k)=-2\cos k$. Work at density $0<\rho=N/L<1/2$ in the limit. Write $[dk]=dk/(2\pi)$ on the momentum circle and use a smooth quasifree squeezed macrostate $n(k)$ bounded away from zero and one, with mean $\rho/(1-\rho)$. Charges with symbol $h$ have bulk density $(1-\rho)\int[dk]\, hn$ per physical site. Trigonometric-polynomial symbols give local bulk charges: a fixed-range squeezed hop only probes a bounded number of ordered particles and their gaps. Boundary terms are discarded after taking the bulk limit at fixed observation time. One can use a periodic Fourier grid **after** this reduction: at fixed time the free propagator has a factorial spatial tail by the hopping expansion, so a vanishing fraction of sites see the ends. Smooth occupations have summable correlations. The homogeneous quasifree description uses the thermodynamic filling rather than a fluctuating macroscopic rod length.

Expand a diagonal perturbation of range $R$ in occupied-site monomials and anchor each nonconstant monomial at its leftmost occupied site. Starting there, consecutive positive squeezed gaps $d$ become physical gaps $d+1$. Inspecting the next $R$ squeezed positions thus decides every monomial. Expand this finite truth table into squeezed occupation monomials by inclusion-exclusion. The procedure reverses as well, with range at most twice the squeezed range. For example
$$
 \sum_j m_j m_{j+2}\quad\longleftrightarrow\quad
 \sum_i (N_i N_{i+3}+N_i N_{i+2}N_{i+4}),
$$
where $m,N$ on the two sides denote squeezed and physical occupations respectively. The second term occurs precisely when one particle lies between the two in squeezed space.

## 2. Vertices and rate

For each squeezed term $a_X\prod_{x\in X} m_x$ summed over translates, $|X|=b$, form the bare vertex
$$
 V_b(q;p)=\sum_{|X|=b}a_X
  \overline{\det(e^{iq_i x})_{i,x\in X}}\,
             \det(e^{ip_i x})_{i,x\in X}.
$$
Use increasing order of offsets in both determinants. In a box the matrix element on a changed set of $b$ particles is this expression times $M^{1-b}$ and a momentum Kronecker delta, up to the common fermionic ordering sign. For $s$ changed particles use the **coherent** vertex
$$
 A_s(q;p)=\sum_{b\ge s}\frac1{(b-s)!}
   \int\prod_{j=1}^{b-s}([dk_j]n(k_j))\,V_b((q,k);(p,k)).
$$
Indeed expand the Slater matrix elements over the occupied common spectators. The factorial removes spectator reorderings. For fixed external occupations the normalized spectator sum converges in mean square to this integral: repeated indices cost $O(1/M)$, and disjoint lists have zero covariance under the quasifree occupation law, while overlapping lists are an $O(1/M)$ fraction. The estimates are uniform since the determinants have fixed order. A fixed-number version with the same typical local filling follows for canonical independent occupations conditioned at their mean: any fixed set of modes has the same limiting occupation probabilities uniformly, by Fourier inversion of the remaining Bernoulli sum (outside a neighbourhood of zero use the product bound $e^{-cM\sin^2(t/2)}$, inside use the uniform third-order Taylor remainder). One-body changes vanish by momentum conservation.

Put $\Delta h=\sum(h(q_i)-h(p_i))$, likewise $\Delta e,\Delta k$, and $F_{pq}=\prod_i n(p_i)(1-n(q_i))$. In a homogeneous fluid cell the collision rate per physical length is
$$
 I_h=(1-\rho)g^2\sum_{s\ge2}\frac{\pi}{(s!)^2}
 \int\prod_i[dp_i][dq_i]\ (2\pi\delta_{2\pi}(\Delta k))\,
 \delta(\Delta e)\, |A_s|^2\Delta h (F_{pq}-F_{qp}). \tag{1}
$$
Here $\delta_{2\pi}$ is a periodic sum of unit Dirac masses. The sum stops at the largest monomial degree. For a direct derivation at fixed time $t$, transition probabilities divided by $t$ replace $2\pi\delta(E)$ by $t\,\operatorname{sinc}^2(tE/2)$ with $\operatorname{sinc} u=\sin(u)/u$. This is the second-order coefficient from the interaction picture for an initially diagonal ensemble. Powers of $M$ cancel after the momentum delta and division by length. Unordered incoming and outgoing lists contribute $(s!)^{-2}$ and pairing the reversed transitions gives the factor $1/2$. Thus the finite-time coefficient tends first to a continuous integral, with the energy delta replaced by a normalized approximate identity. Charge and energy conservation are immediate in the final integral.

## 3. An integrable prescription at vanishing velocities of the constraint

For smooth $h$, let $D$ be the largest pairwise difference in velocities $2\sin k$ among all $2s$ legs. The integral on the region $D<\eta$ is $O(\sqrt\eta)$ in absolute value, **uniformly** in the normalized nonnegative energy approximate identity. This estimate uses the signed forward-minus-backward expression before taking absolute values.

To prove it, partition by a pair attaining the maximum and eliminate one of that pair by momentum conservation. Vary the other at fixed remaining $2s-2$ angles. The derivative of $\Delta e$ has absolute value $D$ on this piece, and the equation for the varying angle is a sinusoid plus a constant. It has at most two inverse branches except for a constant sinusoid, which has derivative zero and cannot be selected on $D>0$. The zero set $D=0$ has zero original volume. It suffices to bound the numerator by $C D$:

* Each momentum is in a union of two arcs of length $O(\sqrt D)$, by the inverse sine bound near its extrema. If two incoming momenta occupy the same arc, antisymmetry gives $|A_s|^2=O(D)$. The outgoing case is identical. This always suffices for $s\ge3$.
* Otherwise $s=2$ with one incoming and one outgoing in each arc. Then both $\Delta h$ and $F_{pq}-F_{qp}$ are $O(\sqrt D)$ by smoothness.

After the change of variable the energy integral costs at most a constant. At least two remaining independent angles have velocities within $\eta$ of each other, an event of volume $O(\sqrt\eta)$. Summing over the finitely many pairs proves the estimate. To take the limit off the small set, use a smooth cutoff and a partition of unity on nonzero derivative charts. The energy density is continuous there. Sending the cutoff to zero proves existence and gives a controlled quadrature prescription: integrate the two roots with the velocity Jacobian on each chart. The constants can be bounded by the sup norms and first derivatives of the finite data. An estimate for the two separate positive rates need not follow.

## 4. A rate and the fate of the zero modes

With two legs set $p_1=p,p_2=P-p,q_1=q,q_2=P-q$. The energy difference factors as $-4\cos(P/2)[\cos(q-P/2)-\cos(p-P/2)]$. Exchange roots contribute zero and the remaining root $P=\pi$ has derivative magnitude $2|\sin q-\sin p|$. Section 3 controls their crossings. Write $\bar p=\pi-p$. For the range-two squeezed example $|A_2|=4|\sin(2p)\sin(2q)|$ on this shell.

At constant filling $\nu$, perturb $n=\nu+\epsilon\nu(1-\nu)h$ with $h=\cos 2k$. Define the initial decay rate as minus the linear change of $I_h$ divided by the linear excess charge. The occupation difference contributes $-\epsilon\nu^2(1-\nu)^2\Delta h$. Using $\int[dk]h^2=1/2$ gives
$$
 \Gamma_h/g^2=\frac{\nu(1-\nu)}8\int[dp][dq]\,
 \frac{16\sin^2(2p)\sin^2(2q)\,[2\cos(2q)-2\cos(2p)]^2}
 {|\sin p-\sin q|}
 \simeq 1.934610375\,\nu(1-\nu).
$$
The coefficient is exactly $6946816/(363825\pi^2)$. To see this put $x=\sin p$, $y=\sin q$ and define
$$
 M_{ij}=\int_{-1}^1 dx\,x^i\sqrt{1-x^2}\int_{-1}^x dy\,y^j\sqrt{1-y^2}.
$$
Splitting at $y=x$ gives $1024(M_{52}+M_{43}-M_{34}-M_{25})/\pi^2$. For odd $i+j$, $M_{ij}+M_{ji}=0$. With $u=1-x^2$ the inner odd moments can be integrated directly, giving
$$
 M_{43}-M_{25}=\int_{-1}^1
 [x^4(-u^2/3+u^3/5)-x^2(-u^2/3+2u^3/5-u^4/7)]\,dx
 =3392/363825 .
$$
This controls the initial slope only. The linearized two-body quadratic form vanishes on every smooth $h$ for which $h(p)+h(\bar p)$ is constant. Conversely vanishing forces that relation, since the vertex is nonzero almost everywhere on the remaining shell.

Now include a nonzero multiple of the consecutive squeezed triple $m_jm_{j+1}m_{j+2}$, physically $N_i N_{i+2}N_{i+4}$. Its three-leg amplitude is a product of Vandermonde determinants nonzero at distinct incoming and distinct outgoing triples. Each linearized contribution to $-I_h$ is nonnegative up to its common linear perturbation factor, being proportional to an integral of $(\Delta h)^2$. A zero mode must have equal charge sums along every regular resonant triple locally, by continuity on the shell. At an arbitrary distinct incoming triple $x,y,z$ with nonconstant velocities, vary the outgoing triple along the energy and momentum curve through the incoming one. Removing exact coincidences of individual legs does not affect this conclusion at generic distinct velocities: the tangent has three nonzero components. Differentiation requires the vector of values of $h'$ to lie in the span of $(1,1,1)$ and $(v(x),v(y),v(z))$. Fix two distinct velocities and vary the third. Continuity gives $h'=a+bv$ globally, and periodicity forces $a=0$. Only number and energy survive. This last argument can use arbitrary test functions modulo their constant component, avoiding a change of the physical density.

Run `python -B -I -X utf8 check.py` for the exclusion map, finite determinant vertices, the coefficient and a three-leg resonance. See [output](check_output.txt).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
