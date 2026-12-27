# PC-4354 H19 · Long-wavelength charge bounds at U/t = 8

**Partial result for [H19](https://openrsi.foundation/openrsi-physics/hubbard-2d/H19/)** · Feng-Yuan Kuang, Huazhong University of Science and Technology.

For nonzero torus momenta tending to zero the limiting sinusoidal amplitude is below **0.2278**. For comparison, [#10485](https://github.com/OpenRSI-Foundation/physics-commons/issues/10485) reports a general bound of 0.23446 for modes of order at least five in its [proof](https://github.com/wwwbxy123/physics-commons-solutions/blob/44d100182c536de03935a934a8840cd61bbde49a/pc-4354-h19/PROOF.md). The order diverges in our limit. The comparison uses the reported value only. The separate fixed-disk estimates below are weaker than that general bound on their common domain.

The [OpenRSI H19 theorem](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/tree/a1992a2d6795ab26172d34e8d69c8484cf523824/H19-charge-ceiling) bounds the limiting weight of every nonzero momentum in the balanced sector by $0.01787569$, equivalently $\sqrt W\le0.1337$. Its [working notes](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H19-charge-ceiling/NOTES.md) report $0.13368$ for wave vectors of order at least five and discuss the numerical benefit of a pseudospin double commutator at long wavelengths. We give explicit estimates on a disk and a stronger one as the wave vector tends to zero. The [separate submission on the checkerboard mode](https://github.com/OpenRSI-Foundation/physics-commons/issues/7971) concerns $(\pi,\pi)$, outside this disk.

## Statement

In units $t=1$, on the periodic $L$ by $L$ square lattice, with $4\mid L$, let $V=L^2$ and consider
$$
H=-\sum_{\langle i,j\rangle,\sigma}
(c^\dagger_{i\sigma}c_{j\sigma}+c^\dagger_{j\sigma}c_{i\sigma})
+8\sum_i n_{i\uparrow}n_{i\downarrow}.
$$
Set $\rho=7/8$ and define
$$
Z(q)=V^{-1}\sum_x e^{iq\cdot x}n_x,\qquad W_L(q)=\langle Z(q)^\dagger Z(q)\rangle.
$$
Here $n_x=n_{x\uparrow}+n_{x\downarrow}$ and $q\ne0$ is an allowed torus momentum with representatives in $[-\pi,\pi]^2$, so each component is an integer multiple of $2\pi/L$. The following bounds hold in every ground state at total number $\rho V$, and also in every ground state constrained to $N_\uparrow=N_\downarrow=7V/16$. They hold for all sequences of eligible wave vectors and states as $L$ tends to infinity.

1. If $\limsup |q|\le3/8$ in Euclidean norm, then $\limsup\sqrt{W_L(q)}<0.133621$. This includes axial waves $(2\pi/p,0)$ for $p\ge17$ and diagonal waves $(2\pi/p,2\pi/p)$ for $p\ge24$ and their square symmetries whenever allowed.
2. If $q\to0$, then $a=2\limsup\sqrt{W_L(q)}<0.2278$. This includes arbitrary rates of convergence to zero, even one period per torus. The factor two corresponds to the generic sinusoidal amplitude. For a mode of order greater than two the density profile $\rho+a\cos(q\cdot x-\alpha)$ has Fourier modulus $a/2$.

These results leave the all-momentum amplitude target $0.14$ open. Neither bound establishes a nonzero order parameter or rules out phase separation.

### Energetic inputs

The [OpenRSI H13 lower theorem](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/tree/a1992a2d6795ab26172d34e8d69c8484cf523824/H13-energy-lower) gives the balanced-sector asymptotic lower bound $-0.813065$. We also use two upper bounds from [PC-4354 #6760](https://github.com/OpenRSI-Foundation/physics-commons/issues/6760), specifically the [integer strip and Slater trial estimates](https://github.com/fykuang02/PC-4354-H3/blob/cacf53deb57140c08235827fbe683ae19c617edd/submission/wang/TRIAL.md). Every trial used on a sequence of tori at a given density also bounds the limiting mean-density minimum from above, by the uniform convergence shown in Section 1. The trial upper bounds are $-0.858591473$ at density $3/4$ and $-0.465$ at density one. The strip input is needed for the long-wavelength limit. The proof of the second estimate uses an additional intermediate inequality in the H13 lower proof as detailed in Section 5. These three estimates are inputs here. No field-dependent or charge conclusion from H3 or H19 is assumed.

## 1. Energy densities and a common supporting field

Let $e_\ell(x)$ be the minimum open-square energy per site on a square of side $\ell$ over density matrices of **mean** total density $x\in[0,2]$. It is a continuous convex polygonal function, the lower convex hull of the finite canonical minima. If $M$ is a multiple of $\ell$, then
$$
e_\ell(x)-4/\ell\le e_M(x)\le e_\ell(x).
$$
For the upper bound, use a product of number-diagonal optimizing tile states so intertile hops have zero mean. For the lower bound, discard at most $2M^2/\ell$ intertile bonds, each of norm at most two. The internal expectations are bounded below by the individual tile minima at their mean densities, and convexity gives the result. The CAR algebra of a tile is the full finite matrix algebra, so restrictions of arbitrary states define ordinary density matrices there. Grouping occupation modes by tile changes the basis by a real signed permutation. Common multiples give uniform convergence to a continuous convex function $e(x)$ with $e_\ell(x)-4/\ell\le e(x)\le e_\ell(x)$. Periodic instead of open boundaries change these estimates by at most $4/\ell$ per site.

At density $\rho$ the exact balanced ground energies and the exact total-number ground energies both converge per site to $e(\rho)$. To see the upper bound, fix $\ell$. An optimizer at mean $\rho$ can use at most two integer counts with rational proportions and a minimizing vector of definite spin counts at each. Pair each tile with a spin-reversed copy and choose a square array of tiles large enough that the multiplicities are the prescribed even integers. Its side $L_0$ can be taken divisible by four. Each such supercell has the exact balanced counts and internal mean energy per site $e_\ell(\rho)$. Repeat whole supercells on the $L$ torus and fill the leftover $O(L_0 L)$ sites by an occupation vector of the remaining exact counts. The leftover area is divisible by 16. Intertile hoppings have zero expectation, so the error per site vanishes at fixed $\ell$. Then let $\ell\to\infty$. The lower bound follows from the unconstrained mean-density minimum. Real and complex minima agree since the sector Hamiltonians are real symmetric.

Choose any subgradient $\mu$ of $e$ at $\rho$, so
$$
e(x)\ge e(\rho)+\mu(x-\rho).
$$
The three energetic inputs now imply
$$
8(0.858591473-0.813065)\le\mu\le8(0.813065-0.465),
\qquad
0.364211784\le\mu\le2.78452 .
\tag{3}
$$
Write $d=1-\rho=1/8$ and $\Delta=4-\mu\ge D=1.21548$. For any state on the torus, including number superpositions, the expectation of $H-\mu N$ per site is at least $e(\rho)-\mu\rho-4/L$. Thus any sequence of exact-count states of energy per site converging to $e(\rho)$ is minimizing in this variational sense.

## 2. Selecting a charge phase with vanishing energy-density cost

It suffices to consider pure ground states $\psi$ since $W_L$ is affine in the state. Write $A=(\operatorname{Re}Z,\operatorname{Im}Z)$, a pair of commuting diagonal matrices. Choose a real smooth function $g$ supported on the unit disk in $\mathbb R^2$ with $\int g^2=1$. Set $\epsilon=V^{-1/4}$ and $F_z=\epsilon^{-1}g((A-z)/\epsilon)$. Then $\int F_z^2\,dz=1$ and $F_z$ preserves both spin counts. For each hopping-related pair of configurations $a,b$, the change in $A$ has norm at most $2/V$. Hence
$$
\int (F_z(a)-F_z(b))^2\,dz
\le 4\|\nabla g\|_2^2/(V^2\epsilon^2).
$$
Using $\int F_z(a)F_z(b)=1-\frac12\int(F_z(a)-F_z(b))^2$ and the absolute off-diagonal row-sum bound $8V$ gives
$$
0\le\int \langle F_z\psi,(H-E)F_z\psi\rangle\,dz
=O(1/(V\epsilon^2)).
$$
Here $E$ is the ground energy in the indicated sector. The row bound follows by counting oriented bonds and spins. To apply it to the quadratic form use $2|\psi_a\psi_b|\le|\psi_a|^2+|\psi_b|^2$.

With weights $\|F_z\psi\|^2 dz$ the normalized packets have mean charge weight $W_L(q)$, since $F_z$ commutes with $A$. The packets with energy excess above one have total probability $o(1)$ and charge weights bounded by four. Some remaining packet $\phi$ therefore has charge weight at least $W_L(q)-o(1)$. Its vector variance $\langle |A|^2\rangle_\phi-|\langle A\rangle_\phi|^2$ is at most $\epsilon^2$ by support. Choose $\alpha$ so that, writing $\theta_i=q\cdot i-\alpha$ and $n_i^*=\langle n_i\rangle_\phi$,
$$
r=V^{-1}\sum_i \cos\theta_i\,n_i^*=|\langle Z\rangle_\phi|
\ge\sqrt{W_L(q)}-o(1).
\tag{4}
$$
We use only the exact number and the asymptotic minimizing property of this packet.

## 3. Pseudospin rotation and the weighted kinetic cost

Let $\eta_i^+=(-1)^{i_1+i_2}c^\dagger_{i\uparrow}c^\dagger_{i\downarrow}$ and $\eta_i^-=(\eta_i^+)^\dagger$. For bounded real $f_i$, apply
$$
Y=\prod_i\exp\big[\tfrac12 u f_i(\eta_i^+-\eta_i^-)\big].
$$
The factors commute. With $t_i=u f_i/2$ the transformed annihilators $Y^\dagger c_{i\sigma}Y$ equal $\cos t_i\,c_{i\sigma}$ plus $(-1)^{i_1+i_2}\sin t_i$ times $c^\dagger_{i\downarrow}$ for up or $-c^\dagger_{i\uparrow}$ for down. Number-changing terms have zero mean in $\phi$. Neighboring staggered signs are opposite and CAR reordering reverses the sign of the two-creator substitution in a hopping bilinear. Thus each spin-summed hopping expectation $C_{ij}=\langle\sum_\sigma(c^\dagger_{i\sigma}c_{j\sigma}+\mathrm{h.c.})\rangle_\phi$ is multiplied by $\cos(t_i-t_j)$. The onsite part of $H-\mu N$ equals
$$
4(n_i-1)^2+\Delta(n_i-1)-\mu.
$$
The square is invariant and the expectation of $n_i-1$ is multiplied by $\cos(uf_i)$.

By Section 1 the change in grand energy per site is bounded below by $-o(1)$ at each fixed $u$. Expanding the cosines, dividing by $u^2/2$ and taking the volume limit before $u\to0$ therefore gives
$$
\liminf\frac1V\left[
\Delta\sum_i(1-n_i^*) f_i^2+
\frac14\sum_{\langle i,j\rangle} C_{ij}(f_i-f_j)^2\right]\ge0 .
\tag{5}
$$
The Taylor remainder after division is $O(u^2)$ uniformly for bounded $f_i$.

Use $f_i=\sqrt2\cos(\theta_i/2)$ with phases lifted on representatives $0\le i_1,i_2<L$. The possible sign mismatch on wrap edges changes the following calculation by $O(L)/V$. Since $q\ne0$, the spatial mean of $\cos\theta_i$ is zero, so the first term per site is $\Delta(d-r)$. Along direction $j$,
$$
(f_i-f_{i+\hat e_j})^2=4\sin^2(q_j/4)b_i,\quad
b_i=1-\cos(\theta_i+q_j/2)
$$
away from wrap edges.

In direction $j$ write $z_j=\sin^2(q_j/4)$ and $\lambda_i=\sqrt2\sin(\theta_i/2)$. Off the wrap edges we have
$$
1-\cos(\theta_i+q_j/2)=\lambda_i\lambda_{i+\hat e_j}+2z_j .
$$
On the wrap edges the error after division by $V$ is $O(1/L)$ by boundedness. Let $A$ now denote the one-particle adjacency matrix with both neighbors in direction $j$, $\Lambda=\mathrm{diag}(\lambda_i)$ and $G_\sigma$ the one-particle density matrix of the selected packet in spin $\sigma$, so $0\le G_\sigma\le I$. The weighted bond sum divided by $V$ is
$$
V^{-1}\sum_\sigma\mathrm{Tr}\,G_\sigma
(\Lambda A\Lambda+2z_j A)+O(1/L).
$$
Set $\gamma=3\pi/8$, $s=2\cos\gamma$, $C=4\sin\gamma/\pi$ and $P=(A-sI)_+$. Apply $A\le sI+P$ to both terms, using congruence by $\Lambda$ in the first. The scalar part contributes $s[(1+2z_j)\rho-r]$ since $\lambda_i^2=1-\cos\theta_i$. On the positive part replace $G_\sigma$ by $I$. Translation invariance makes $P_{ii}$ constant, and the mean of $\lambda_i^2$ is one. The positive part therefore contributes at most
$$
2(1+2z_j) P_{ii}
=(1+2z_j)(C-2s\gamma/\pi)+o(1)
$$
by the Riemann sum for $(2\cos k-s)_+$. Combining terms gives the upper bound $(1+2z_j)(C+s/8)-sr+o(1)$. With $d=1/8$, $Z_0=\sum_j z_j$, $\Delta\ge D=1.21548$, (5) now yields
$$
\sqrt{W_L(q)}\le d+
\frac{CZ_0+2(C+s/8)\sum_j z_j^2}{D+sZ_0}+o(1).
$$
Indeed, before replacing $\Delta$ by $D$ the coefficient of $r-d$ on the left is $\Delta+sZ_0$ and the numerator on the right is nonnegative. Use $\sum z_j^2\le Z_0^2$, $Z_0\le |q|^2/16$ and monotonicity of $(aZ_0+bZ_0^2)/(D+sZ_0)$ for positive coefficients. The rational estimate at $|q|=3/8$ in the script proves the first assertion.

## 4. Coarse graining for nonzero momenta tending to zero

Assume now that $q\to0$. The contact set $S=\arg\min_x(e(x)-\mu x)$ is a closed interval containing $\rho$. It is contained in $[0,1]$. In fact the bipartite particle-hole transformation on both spins maps $x$ to $2-x$ and gives $e(2-x)=e(x)+8(1-x)$. For $x>1$ the grand energy $e(x)-\mu x$ exceeds its reflected value by $2\Delta(x-1)>0$.

Now tile all but a vanishing fraction of the torus by disjoint open squares of side $\ell\to\infty$ with $\ell/L\to0$ and $\ell |q|\to0$. For example take the integer part of $\min(\sqrt L,|q|^{-1/2})$. Let $x_B$ be the mean density of $\phi$ on each full square $B$. Dropping crossing bonds and leftover terms costs $o(V)$ in norm. The energy lower bound on each square and the mean density of the full state imply
$$
0\le\frac{\ell^2}{V}\sum_B
[e(x_B)-e(\rho)-\mu(x_B-\rho)]\to0 .
$$
By continuity, the nonnegative gap has a strictly positive minimum at every fixed positive distance from $S$ on the compact domain where such points exist. Hence the mean distance of $x_B$ from $S$ tends to zero. Let $[x,Y]$ be any interval in $[0,1]$ containing $S$ with $x<\rho<Y$. The cosine varies by $o(1)$ within each box, so replace $n_i^*$ in (4) by the box mean clipped to $[x,Y]$ and take arbitrary values in $[x,Y]$ on leftover sites. This changes the mean and (4) by $o(1)$. Write the replacement as $Y-h_i$ with $0\le h_i\le m=Y-x$ and $V^{-1}\sum_i h_i=d_Y+o(1)$, where $d_Y=Y-\rho$.

Since the cosine has mean zero, $r\le d_Y+o(1)$. A sharper estimate follows by setting $\beta=\pi d_Y/m$ and $\tau=\cos\beta$ and bounding the positive part pointwise.
$$
r\le \tau d_Y+\frac{m}{V}\sum_i(-\cos\theta_i-\tau)_++o(1).
$$
The phases form a uniform grid up to translation with size equal to the order of $q$ on the torus. This order tends to infinity since a nonzero momentum of order $J$ has norm at least $2\pi/J$. The average converges uniformly in the shift to $(\sin\beta-\beta\tau)/\pi$ by continuity. Cancellation of the $\tau$ terms and (4) give
$$
a\le2d_Y\,\mathrm{sinc}(\pi d_Y/m),\qquad
\mathrm{sinc}(u)=\sin(u)/u .
$$

## 5. A grand-energy bound from the H13 proof

The thermodynamic minimum of energy per site at arbitrary mean density $x$ obeys the affine bound
$$
e(x)\ge B+\mu_0(x-\rho),\qquad
B=-162613/200000,\quad
\mu_0=1041466727786596844/576460752303423488 .
\tag{A}
$$
This requires the intermediate grand-canonical argument of the OpenRSI H13 lower proof. Its final fixed-density theorem by itself would be insufficient. Here is the precise dependency.

1. The [source definition of StG](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H13-energy-lower/Solution.lean#L69-L85) describes symmetric infinite-volume ground-state functionals at chemical potential $\mu_0$. The [body of v2_main](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H13-energy-lower/Solution.lean#L11395-L11480) supplies the functional inequality required by [energy_of_functional](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H13-energy-lower/Solution.lean#L1518-L1529). Specifically, line 11401 introduces the arbitrary functional and line 11480 closes the bound using a positive $L$. The [instantiation](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H13-energy-lower/Solution.lean#L23764-L23768) has $\kappa=0$ and $(2M-\kappa)/(2L)=\mu_0$. Thus for every such functional $\omega$ the energy density of $H-\mu_0 N$ is at least $B-\mu_0\rho$.
2. To apply this to $e$, minimize $H-\mu_0 N$ on periodic tori with $4\mid L$ over the full Fock space. Uniform convergence of the finite mean-density minima in Section 1 implies convergence of these minima per site to $\min_x(e(x)-\mu_0 x)$. Choose real minimizing eigenvectors and average states over the finite group generated by translations, square symmetries, spin interchange and the independent spin sign changes. These symmetries preserve the Hamiltonian. In particular a signed spin interchange or a rotation composed with a sign on the down mode also preserves it, as needed in StG. Take a subsequence of all finite word expectations by countability and boundedness. The limits satisfy CAR, adjoint, positivity, the required symmetries and the bound on words. For every fixed local polynomial $Q$, the finite expectation of $Q^\dagger[H-\mu_0 N,Q]$ is nonnegative in each minimizing vector because the ground energy is the lowest eigenvalue on the full space. The commutator is local since the terms of the Hamiltonian are even. This inequality thus passes to the limit, giving the StG ground-state condition. Equivalently, one can use the [compactness lemma](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H13-energy-lower/Solution.lean#L1138-L1154) and the same symmetrization as in energy_of_functional. By the symmetries the limiting grand energy per site is $-8\omega(\mathrm{hopWord})+8\omega(\mathrm{dblWord})-2\mu_0\omega(\mathrm{numWord})$, so step 1 proves (A).

## 6. A density bound using two projected annihilation operators

At fixed density $x$ average a periodic minimizing state over spin interchange and translations. Write $p=x/2$ and let $D_p=\mathrm{diag}(1-p,p)$. For spin up introduce
$$
u_{i0}=(1-n_{i\downarrow})c_{i\uparrow},\qquad
u_{i1}=n_{i\downarrow}c_{i\uparrow}.
$$
With unitary Fourier convention let $M_{ab}(k)=\langle u_{ka}^\dagger u_{kb}\rangle$. The anticommutators vanish at distinct sites and at unequal projection indices. At each site on the diagonal they are the two projectors on the down-spin occupancy. Consequently $0\le M(k)\le D_p$ by positivity of both orderings. The averages of $M_{00}+M_{11}$, $M_{11}$ and $M_{01}$ over momenta equal $p$, the double occupancy and zero, respectively. Since $u_{i0}+u_{i1}=c_{i\uparrow}$ and both spins have equal kinetic energy, for real parameters $\ell,b$ we get
$$
e(x)\ge \ell p+\frac1{\pi^2}\int_0^\pi\!\int_0^\pi
 F_p(\cos u,\cos v)\,du\,dv ,
$$
where
$$
t=-4(c_1+c_2),\quad
K=\begin{pmatrix}t-\ell&t+b\\t+b&t+8-\ell\end{pmatrix},
\quad F_p(c_1,c_2)=\min_{0\le M\le D_p}\mathrm{Tr}(KM).
$$
Indeed before minimizing pointwise, the formula with a finite momentum sum is an identity. Continuity and evenness give the stated integral in the limit. For $0<p<1$ the minimum is the sum of the negative eigenvalues of $D_p^{1/2}KD_p^{1/2}$, by writing $M=D_p^{1/2}P D_p^{1/2}$ with $0\le P\le I$.

The integral has a simple rigorous lower sum. In the cosine variables $F_p$ is jointly concave as a minimum of affine functions. It is decreasing in each variable and 4-Lipschitz in each, since $0\le(1,1)M(1,1)^T\le1$. On each angular cell of side $h=\pi/256$ the linear interpolant differs from cosine by at most $h^2/8$ in each variable. The resulting error for $F_p$ is at most $h^2$. Concavity then bounds the interpolated argument's value below by the bilinear interpolant of the four corner values. After integration this gives the tensor trapezoidal sum minus $h^2$. At grid nodes it is safe to replace cosines by upper bounds from the degree-16 Taylor polynomial at a smaller rational angle, and the square root in the smaller eigenvalue by an integer upper bound after scaling. The script uses the following parameters and verifies the indicated rational lower bounds for the energy.

| $x$ | $\ell$ | $b$ | Lower bound for $e(x)$ |
|---|---|---|---|
| $0.46$ | $-2.58$ | $4.24$ | $-1.152$ |
| $0.47$ | $-2.47$ | $4.16$ | $-1.1614$ |

## 7. Restricting the contact set

Write $S=\arg\min_x(e(x)-\mu x)$ for the supporting field of Section 1 and $y=\max S$. As in Section 4, $y\le1$ and the packet's box densities have mean distance to $S$ tending to zero when $q\to0$. Put $t_0=3/4$ and $T=-0.858591473$, the trial upper bound at $t_0$ given above. Since $y\in S$, (A) gives
$$
\mu\ge \frac{B-T+\mu_0(y-\rho)}{y-t_0}.
$$
The right side is increasing in $y$ because $\mu_0(\rho-t_0)>B-T$. If $y>0.988$ the script checks with $x=0.46$ that $e(x)-T+(t_0-x)\mu>0$. For $y>0.999$ it checks this with $x=0.47$ as well. In either case $e(x)-\mu x>e(t_0)-\mu t_0$. Convexity excludes every point $\le x$ from $S$ since $x<t_0$.

If $y\le0.988$, the nonnegative hole density relative to $0.988$ after clipping the box means gives $a\le2(0.988-\rho)=0.226$. Otherwise use $[x,Y]=[0.46,0.999]$ when $y\le0.999$ and $[0.47,1]$ when $y>0.999$. Applying the cosine estimate at the end of Section 4 with $m=Y-x$ and hole density $d_Y=Y-\rho$ yields
$$
a\le 2d_Y\,\mathrm{sinc}(\pi d_Y/m)<0.2278
$$
in each case. Nonzero torus momenta tending to zero have order tending to infinity, exactly the equidistribution hypothesis needed there.

## 8. Verification and scope

Run `python -I -B -S check_all.py` with Python 3.10 or newer. Compare [the complete output](check_output.txt) with [the original arithmetic check](check_extension.txt) for the first part. The [main checker](verify_extension.py) uses Machin's identity, alternating arctangent bounds and a Taylor enclosure for sinc. The [independent audit](AUDIT.md) uses inscribed chords and a different momentum grid. [Harmonic tests](HARMONICS.md) give an additional conditional bound when modes two through eight have small total weight.

The scripts verify finite calculations. The limiting arguments, the H13 grand-energy input and the H3 trial construction require the proofs cited above. The H13 source was inspected without rebuilding Lean. The half-filled trial was cross-checked and the stored strip comparison was checked without repeating the full strip tensor contraction. See the [work log](log.md) and [selected research excerpts](trace/session.jsonl).

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
