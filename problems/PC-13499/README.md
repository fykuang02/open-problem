# A spin bound below the one-valley runaway scale, conditional even on a readout of all positions

The [one-valley problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013499/) asks what happens after a perturbative triplet amplitude diverges. See [Punnoose and Finkel'stein](https://arxiv.org/abs/cond-mat/0105471), the [scaling review](https://arxiv.org/abs/2303.00655) and the [magnetic scenario of Nayak and Yang](https://arxiv.org/abs/cond-mat/0302503). Here is a constraint at every **positive** temperature in a continuum realization, independent of the accuracy of the flow equations.

The absence of conventional spontaneous continuous symmetry breaking in two dimensions has a long history. I use the Bogoliubov approach, related to [Loss, Pedrocchi and Leggett on lattice spins coupled to itinerant electrons](https://arxiv.org/pdf/1107.1223). See also [Koma and Tasaki on lattice electron correlations](https://arxiv.org/pdf/cond-mat/9709068). I study the electrons themselves and bound a different diagnostic. One can first measure all positions, choose the **sign or phase separately for each pair** based on that measurement and the disorder, and then average. Even this optimized long-distance spin signal tends to zero. There is no lattice occupancy cap. For the zero-field uniform susceptibility a second argument improves the logarithmic power.

## Model and conclusions

Use units with $\hbar=k_B=1$, mean spacing one. Put $N=L^2$ spin-$1/2$ fermions in a square of integer side $L$ with Dirichlet walls and the full canonical spin space. Use
$$
 H=T+U+\sum_i V(x_i)-\sum_i b(x_i)s_i^z,\qquad T=\sum_i -\Delta_i/(2m).
$$
Here $U$ is planar jellium with repulsion $g/r$, $g\ge0$, including uniform background at density one and its self-energy, excluding point self-energies. The scalar potential may be any bounded quenched disorder, $\|V\|_\infty\le V_0$, and $\|b\|_\infty\le h\le1$. There is one valley and no spin-orbit term. All estimates are for the equilibrium Gibbs state at inverse temperature $\beta\ge\beta_0>0$. Constants depend on $\beta_0,m,g,V_0$, not on system size, the particular potential, $\beta$ or the weak field.

Let $X=(x_1,\ldots,x_N)$ be the position measurement with spin unread. Given $X$, let
$$
 c_{ij}(X)=\langle u_i u_j^\dagger\mid X\rangle,\qquad
 u=s^z-i s^y,\qquad [s^x,u]=u .
$$
These conditional expectations use the positive spin density matrix on the spatial diagonal of the thermal state. Equivalently mix the spinor outer products of the Gibbs eigenfunctions at $X$ and normalize by the position density. Labels in a position readout are arbitrary and the kernel is equivariant under permutations.

For $R_0\le R\le L/8$, $2mhR^2\le1$,
$$
 \mathbb E_X\frac1{N^2}\sum_{i,j}|c_{ij}(X)|
 \le C\left[\sqrt{\frac{\beta}{\log R}}+\frac{R^2}{L^2}\right]. \tag{1}
$$
In particular the same bound holds for the mean square of $N^{-1}\sum_i f_i(X)s_i^z$ for **any** real permutation-covariant weights $|f_i|\le1$. Indeed the product of the corresponding sums of $u$ and $u^\dagger$ gives the sum of the two squares, plus a term linear in $s^x$ whose expectation vanishes by a global half-turn about $z$. This applies to disorder-adapted signs. Take $L\to\infty$ first and $R$ proportional to $h^{-1/2}$ as the field is removed. A ferromagnet selected by arbitrarily weak uniform field at fixed $T_{\rm phys}=1/\beta>0$ is excluded. At zero field, rotational invariance holds also conditional on $X$ and $c_{ij}=2\langle s_i^z s_j^z\mid X\rangle$. Thus (1) also controls the mean square of an overlap of two independent spin readouts at the same positions, since $|c_{ij}|\le1$.

For $b=0$, the uniform susceptibility per electron satisfies
$$
 \chi_L=\frac{\beta}{N}\langle (S^z)^2\rangle\le
 \frac{C\beta(1+\beta)N}{\log L},\qquad S^z=\sum_i s_i^z,\quad L\ge 2. \tag{2}
$$
This excludes a volume term at fixed positive temperature. It allows a divergent subextensive susceptibility. In particular it does not establish a finite Pauli response.

## 1. Crowding and thermal tails

For the spin-independent potential energy one has $U\ge-CN$. Replace $1/r$ by $v(r)=(1+r^2)^{-1/2}$. The full signed energy with this kernel is nonnegative by its positive Gaussian mixture (Laplace representation in $r^2$). Removing point self-energies costs $N/2$ in units of $g$. The remainder kernel is nonnegative and integrable over the plane, so the point–background term costs at most $N\int_{\mathbb R^2}(1/|x|-v(|x|))\,dx$. Hence $H\ge T-CN$.

There is also a trial energy at most $CN$: use one translated smooth compactly supported orbital inside each unit square, with disjoint supports, and take a Slater determinant. The direct energy of two distinct neutral cells a distance $r\ge4$ apart is $O(r^{-3})$ by subtracting the kernel in each coordinate and bounding its mixed derivative. The sum converges. Short-range and same-cell terms are finite and there is no exchange between disjoint cells.

Consequently $Z_\beta\ge e^{-C\beta N}$ and $Z_{\beta/2}\le e^{C'\beta N}$, the latter by eigenvalue comparison with $T-CN$ and the free fermion partition bound $(2\operatorname{Tr}_{1,\rm spatial} e^{\beta\Delta/(4m)})^N/N!\le (C_{\beta_0} L^2)^N/N!$. It follows that for sufficiently large constant $K$,
$$
 \langle (H+CN+N){\bf1}_{H>KN}\rangle\le C_1 e^{-cN}. \tag{3}
$$
Factor a Boltzmann weight at $\beta/2$ and bound the remaining polynomial times exponential on this tail. In particular $\langle T\rangle=O(N)$.

Let $n_a$ count particles in unit square $a$ and $D=\sum_a n_a^2$. As quadratic forms,
$$
 D\le C(T+N).
$$
Indeed split the kinetic form into unit boxes with Neumann boundaries. At fixed assignments to boxes, antisymmetry within a box fills its Neumann levels with spin multiplicity two. The number of levels through energy $E$ is at most $C_m(1+E)$ by counting nonnegative lattice points. Thus the local energy is at least $c_m n_a^2-C_m n_a$. Integrate the restrictions over the assignments. This argument bounds the crowding **operator**, which will also be used between total spin operators.

## 2. A bounded pair test

Take $q\in(2\pi/L)\mathbb Z^2$ and $Z_q=\sum_j e^{iqx_j}s_j^x$, with dots implicit. The spin commutator and kinetic form give
$$
 \langle[Z_q^\dagger,[H,Z_q]]\rangle
 =\frac{N|q|^2}{4m}+\left\langle\sum_i b(x_i)s_i^z\right\rangle
 \le\frac N{4m}(|q|^2+2mh).
$$
The scalar potentials commute. Multiplication by the Fourier characters preserves the Dirichlet form domain. For any bounded physical observable $A$,
$$
 |\langle[Z_q,A]\rangle|^2
 \le \tfrac{\beta}{2}\langle[Z_q^\dagger,[H,Z_q]]\rangle
 \langle A^\dagger A+AA^\dagger\rangle . \tag{4}
$$
This follows by spectral Cauchy–Schwarz with Gibbs weights $p_j$, using $(p_j-p_k)^2/(p_j+p_k)\le(\beta/2)(p_j-p_k)(E_k-E_j)$. Thus $A$ itself need not be differentiable.

Use
$$
 A_q=N^{-2}\sum_{i,j} e^{-iqx_i} f_{ij}(X)u_i u_j^\dagger ,
$$
where $f_{ij}$ vanishes for torus distance less than $R$ and otherwise equals $\bar c_{ij}/|c_{ij}|$ (zero when undefined). The auxiliary periodic distance only makes the set of far pairs smaller. This multiplication operator is permutation invariant on the physical Hilbert space. The real part of the commutator expectation is exactly
$$
 G_q=\mathbb E_X N^{-2}\sum_{\rm far}|c_{ij}|(1-\cos(q(x_i-x_j))).
$$
There is no cancellation between different signs or position patterns.

The following estimate controls the sum of test costs:
$$
 \sum_q e^{-|q|^2}\langle A_q^\dagger A_q+A_q A_q^\dagger\rangle
 \le C L^2\langle D\rangle/N^2\le C. \tag{5}
$$
At each position tuple write $A_q=N^{-1}\sum_i e^{-iqx_i} B_i$, with $\|B_i\|\le1$. The periodic Gaussian Fourier sum is $L^2/(4\pi)$ times the sum of $e^{-|x+Lz|^2/4}$ over integer images $z$. The absolute kernel sum over all particle pairs is bounded by $CL^2D$, by grouping into boxes and using $2n_a n_b\le n_a^2+n_b^2$ against the summable Gaussian envelope. The identical argument works for the adjoints. The use of a torus in this kernel does not impose periodic particle dynamics.

Set $\mu^2=2mh$ and $w_q=\int_1^{R^2} e^{-t|q|^2}dt$. Then $(|q|^2+\mu^2)w_q\le 2e^{-|q|^2}$ and $\sum w_q\le C L^2\log R$. For every far pair,
$$
 \sum_q w_q(1-\cos(q(x_i-x_j)))\ge c L^2\log R .
$$
For the latter assertion use the Gaussian image formula at time $t$. The kernel at the origin is at least $L^2/(4\pi t)$, while at distance at least $R$ its ratio to this lower bound is at most $C e^{-R^2/(8t)}$ for $t\le R^2$ (sum the remaining Gaussian using $L\ge8R$). Integrate only up to $c_0R^2$ with sufficiently small fixed $c_0$. The discarded difference is nonnegative. Now (4)–(5) imply $\sum w_q G_q^2\le C\beta N$. Weighted Cauchy–Schwarz for $\sum w_qG_q$ proves the first term of (1), since $L^2=N$. The number of near pairs is at most $CR^2D$ by the same box count, giving the second term.

## 3. Improved control of the conserved uniform mode

Let $b=0$, $U_q=\sum_i e^{iqx_i}u_i$ and $M_q=\langle U_{-q} U_{-q}^\dagger\rangle/N^2$. Write $M=M_0$. Now use $A_q=U_{-q} U_0^\dagger/N^2$ in (4), so $\langle[Z_q,A_q]\rangle=M-M_q$. With $v_q=e^{-|q|^2}$ one has
$$
 \sum_q v_q M_q\le C,\qquad
 \sum_q v_q\langle A_q^\dagger A_q+A_q A_q^\dagger\rangle\le C(M+N^{-2}). \tag{6}
$$
The first estimate is the Gaussian box bound. For the second, the same kernel inequality $\sum_q v_q U_{-q}^\dagger U_{-q}\le CL^2 D$ holds as a form. Insert it between $U_0$ and $U_0^\dagger$. By the crowding estimate, the numerator is bounded by
$$
 CL^2\langle U_0 (H+C'N) U_0^\dagger\rangle
 \le CL^2(N^3 M+N^2 e^{-cN})
$$
by conservation of $U_0$, its norm bound $N$, and (3). Divide by $N^4$. For the reverse order commute the total spin through the Fourier mode. The error operator is a Fourier sum of $2s^x$ up to sign, so its summed squared norm in expectation after normalization costs at most $C L^2\langle D\rangle/N^4$. Use the same estimate on the main term, since the two total-spin orderings have equal expectation by rotational invariance.

Finally sum (4) against $v_q/|q|^2$ for $q\ne0$. The right side is at most $C\beta N(M+N^{-2})$. By counting Fourier annuli the sum of weights is at least $cL^2\log L$ for large $L$. Also $|q|^{-2}\le L^2/(4\pi^2)$. Dropping $M_q^2$ on the left and using (6) yields
$$
 cN M^2\log L-CNM\le C\beta N(M+N^{-2}).
$$
If $M<N^{-2}$ there is nothing to prove. Otherwise division by $NM$ gives (2) since $M=2\langle(S^z)^2\rangle/N^2$.

## What remains

Neither weak scattering nor the perturbative triplet flow entered the proof. The bounds constrain a proposed uniform or spatially patterned magnetic state at a positive runaway temperature in this model. They do not rule out finite magnetic droplets, long relaxation times, algebraic correlations, a zero-temperature transition or localized moments. The susceptibility bound is not uniform down to zero temperature. Transport, the resistance below the runaway, multivalley effects and the dynamics of real interfaces remain open.

## Research record

[PC-13499](https://openrsi.foundation/openrsi-physics/commons/p/PC-013499/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. A four-spin auxiliary system tests the two commutator identities, the thermal inequality and the rotation factor. Four Fourier grids check the heat-kernel normalization. These are algebraic tests, not a jellium simulation.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
