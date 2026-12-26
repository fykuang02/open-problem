# PC-4411 · A weak-coupling obstruction from tangent three-pair excitations

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-004411/) · [Benedikter, Lill and Naidu, discussion on p. 6](https://arxiv.org/pdf/2511.03654#page=6) · [Dressing conventions, (2.8)–(2.16)](https://arxiv.org/pdf/2511.03654#page=8)

**Result and quantifiers.** The proposed shell comparison fails if its constant and onset are uniform over potentials under a common Fourier envelope, even for a fixed single-shell shape with varying positive strength. It already fails for the leading dressed occupation coefficients at zero coupling. I do **not** settle the question for an individual fixed nonzero potential as $k_F\to\infty$.

Use $R=k_F=5^j$, $p=(R,1,1)$ and $\mathcal A=\{q:|p|\le|q|<|p|+1\}$. Write $\langle n\rangle_{\mathcal A}$ for the arithmetic average. Take
$$
 \widehat V_t(\ell)=(2\pi)^3 R t\,{\bf1}_{|\ell|=1}
 \qquad(\ell\ne0).
$$
The zero mode is immaterial. With $t=R^{-20}$, these potentials satisfy a common radial nonincreasing bound of the required form. For all large $j$ the actual dressed ground state obeys
$$
 n_{\rm res}(p)\ge c j^2 t^4,\qquad
 \langle n_{\rm res}\rangle_{\mathcal A}\le C t^4.
 \tag{1}
$$
Here $R<|p|\le R+1$. The same inequalities hold for the coefficients of $t^4$ with the factor $t^4$ removed. This is a relative obstruction. The occupations themselves are tiny in this regime.

## 1. The dressed perturbation

Let $F$ be the filled ball and $a$ range over the three **positive** coordinate unit vectors. Write the Hamiltonian in the particle-hole representation, subtracting the free sea energy, as $H_0+tW$. In physical variables $W=\sum_a(\rho_a\rho_{-a}-N)$ where $\rho_a$ shifts one particle by $a$ and sums over particles, by the Fourier expansion. Use the particle-hole swap of the question and denote the free sea by $\Omega$. We stay in the sector with equal particle and hole counts. An excitation with particles $P$ and holes $H$ has energy $\sum_{x\in P}|x|^2-\sum_{y\in H}|y|^2$ and momentum $\sum_P x-\sum_H y$. For a signed unit vector $l$, let
$$
 C_l^\dagger=\sum_{x\in L_l} b_x(l)^\dagger,\qquad b_x(l)^\dagger=a_x^\dagger a_{x-l}^\dagger,\qquad
 \rho_l=C_l^\dagger+C_{-l}+T_l.
$$
Here $T_l$ shifts a particle by $l$ within $F^c$ or shifts a hole by $-l$ within $F$ with a minus sign, by the anticommutation relations. It preserves the number of pairs. Put
$$
 |a;r,s\rangle=b_r(a)^\dagger b_{-s}(-a)^\dagger\Omega,\quad
 d_r=|r|^2-|r-a|^2=2r\cdot a-1,\quad
 A_{rs}=(d_r+d_s)^{-1}\qquad(r,s\in L_a).
$$
The notation $d,A$ is local to each direction. Thus $d_r\ge1$ and $|a;r,s\rangle$ is either zero or has gap $d_r+d_s$.

Normalize the undressed eigenvector by its vacuum coefficient one and denote its particle-hole transform by $\Psi(t)$. Put $W_0=\langle\Omega,W\Omega\rangle$ and $Q=I-|\Omega\rangle\langle\Omega|$. The first two coefficients are
$$
 \Psi(t)=\Omega-t\eta+t^2 H_0^{-1}Q(W-W_0)\eta+O_R(t^3),\qquad
 \eta=\sum_{a,r,s} A_{rs}|a;r,s\rangle .
 \tag{2}
$$
Indeed the nonconstant part of $W\Omega$ comes precisely from $C_a^\dagger C_{-a}^\dagger$. A zero-momentum single pair is impossible. Comparing powers in the eigenvalue equation gives (2).

Let $J$ denote the all-ones matrix on a lens. For the dressing of the question $2P=tJ$ in the matrix formula. Put $D=\operatorname{diag}(d_r/2)$. Then $B=e^{-2K}$ solves $BDB=D+tJ$. Expanding to second order gives
$$
 K_{rs}=-t A_{rs}+t^2 A_{rs}(JA+AJ)_{rs}+O_R(t^3).
 \tag{3}
$$
In fact $DA+AD=J/2$ and the second coefficient $K_2$ solves $DK_2+K_2D=(JA+AJ)/2$. The two signed directions give equal terms in $S$, cancelling its prefactor $1/2$. Thus $S=tS_1+t^2S_2+\cdots$ has $S_1\Omega=\eta$ and $S_2\Omega=-\sum_{a,r,s}(K_2)_{rs}|a;r,s\rangle$. Consequently
$$
 Q e^{S(t)}\Psi(t)=t^2\xi+O_R(t^3),\qquad
 \xi=H_0^{-1}Q(W-W_0)\eta+Q(S_2-\tfrac12 S_1^2)\Omega .
 \tag{4}
$$

## 2. A global bound on the coefficient

We show $\|\xi\|^2\le C R^2$. Arithmetic degeneracies at small lens energies require some care. With $N(U)=\#\{r\in L_a:d_r\le U\}$, for $1\le U\le 4R$ we have
$$
 N(U)\le C(U^2+R),\qquad N(U)\le C_\epsilon U^2 R^\epsilon.
 \tag{5}
$$
For a fixed transverse lattice point $x$ with $|x|\le R$, there is exactly one crossing, at axial coordinate $1+\lfloor\sqrt{R^2-|x|^2}\rfloor$. The low-energy transverse points lie in $R^2-CU^2\le |x|^2\le R^2$. Surrounding by unit squares proves the first bound. For the second, each nonzero squared radius $m$ has at most $4\tau(m)$ representations as a sum of two squares by Gaussian integer factorization. Use $\tau(m)\le C_\epsilon m^{\epsilon/2}$, obtained by bounding the prime-power factors $k+1$ by $p^{k\epsilon/2}$ except at finitely many small primes where a constant suffices. Include radius zero separately.

Define $B_s=\sum_{r\in L_a}(d_s+d_r)^{-2}$. Then
$$
 \sum_s B_s^2\le C R^2,\qquad \sum_{r,s} A_{rs}^2\le C R^2 .
 \tag{6}
$$
For $d_s\le\sqrt R$, dyadic summation with the second bound in (5) gives $B_s\le C_\epsilon R^\epsilon\log(2R)$. There are $O(R)$ such $s$ by the first bound, so take $\epsilon=1/8$. For $d_s>\sqrt R$, the first bound gives $B_s\le C(1+\log(4R/d_s))$ by grouping all $d_r\le d_s$ together and doubling above $d_s$. Summing the squares on dyadic ranges descending from $4R$ gives a convergent geometric sum times $R^2$. The second assertion follows by Cauchy–Schwarz and $|L_a|=O(R^2)$.

We separate (4) by the number of pairs.

**Four pairs.** These contributions cancel exactly. Creation monomials with even degree commute. For two double creations of energies $u,v$ the symmetrized coefficient from (2) is $(u^{-1}+v^{-1})/(2(u+v))=1/(2uv)$, cancelled by $-S_1^2/2$. Products with repeated orbitals are zero.

**Two pairs.** On the two-pair sector the pair-preserving part of $W-W_0$ is
$$
 \sum_a\big(C_a^\dagger C_a+C_{-a}^\dagger C_{-a}-D_{-a}+T_a T_{-a}\big),
 \qquad D_l=\sum_{r\in L_l}(a_r^\dagger a_r+a_{r-l}^\dagger a_{r-l}).
$$
Indeed $[C_l,C_l^\dagger]=|L_l|-D_l$ and $W_0=\sum_a(|L_{-a}|-N)$. The terms $D_l,T_l$ have norm at most four here by particle counting and second quantization of partial shifts. Since each determinant in $\eta$ has bounded multiplicity (at most two particle-hole matchings), (6) gives $\|\eta\|\le CR$. These bounded terms therefore cost $O(R)$ in norm after $H_0^{-1}$.

For a nonzero $|a;r,s\rangle$, the only unit-transfer annihilations are the two displayed pairs. In fact the axial coordinates of the particles are $m+1,-n-1$ and those of their holes $m,-n$, with $m,n\ge0$. A crossed transfer can be unit only if $m=n=0$ with identical transverse coordinates, forcing repeated holes. Each actual annihilation leaves the other pair with positive sign since pair creations commute. Hence re-creation and the factor $H_0^{-1}$ give the coefficient $A_{rs}(JA+AJ)_{rs}$ except for omissions of zero input kets. This cancels (3) on applying (4). For a fixed surviving pair there is at most one omitted partner: particles of opposite axial signs cannot coincide and a shared hole fixes the partner. Each omission costs at most $A_{rs}/2$ since every input denominator is at least two. Thus the uncancelled vector has norm $O(R)$ by (6).

**Three pairs.** These come entirely from
$$
 H_0^{-1}\sum_a(C_a^\dagger T_{-a}+C_{-a}^\dagger T_a)\eta.
 \tag{7}
$$
In writing this expression we used $[T_a,C_{-a}^\dagger]=0$: the commutator would create a single pair of zero transfer. An elementary history shifts one excitation of an initial double pair and inserts one new pair. Each final determinant has a bounded number of histories. Choose the newly inserted particle and hole, choose the shifted excitation among the remaining four, undo its shift and match the original two pairs. All direction choices are finite. Thus it suffices to bound the sum of squared history coefficients. If the untouched initial pair has energy $d_s$, its partner originally $d_r$ and the inserted pair $d_q$, the final energy is at least $d_s+d_q$ since the surviving shifted pair still straddles the sea. Signed unit lenses have identical lists of energies. Up to a constant the sum is at most
$$
 \sum_{s,r,q}(d_s+d_r)^{-2}(d_s+d_q)^{-2}=\sum_s B_s^2 .
$$
Equation (6) finishes the bound. There is no single-pair term by zero total momentum.

## 3. Coherent tangent paths at one momentum

Let $e_y,e_z$ be the second and third coordinate directions. Choose the three holes and particles
$$
 \begin{aligned}
 h_0&=(R,0,0), &p&=h_0+e_y+e_z,\\
 h_1&=(u,0,v), &q_1&=h_1-e_y,\\
 h_2&=(w,b,0), &q_2&=h_2-e_z,
 \end{aligned}
 \qquad u^2+v^2=w^2+b^2=R^2,\quad |v|,|b|\ge3 .
$$
The gap is four. Each hole is separated by at least three from the others. In (7) two matched final pairs must have unit transfer, and the third transfer is a sum of two unit vectors. The only possible unit transfers here are $q_1-h_1$ and $q_2-h_2$. Thus the shifted pair must be $(p,h_0)$ and its two positive steps are $e_y,e_z$ in either order. A final hole shift would require an initial hole at $h_0+e_y$ or $h_0+e_z$, both outside. The two particle shifts are allowed. Each history starts with gap two and ends with gap four. Both have the same sign in a common ordering: commuting the even pair creators has no sign, and the particle-shift commutator replaces the particle creator with coefficient $+1$. Therefore the absolute coefficient is $2/(2\cdot4)=1/4$.

There are $4(2j+1)$ representations of $5^{2j}$ as a sum of two squares, from the two conjugate Gaussian primes above five and the four units. Excluding $|v|<3$ or $|b|<3$ removes at most ten possibilities per circle. The remaining choices give distinct determinants by the holes. In particular
$$
 \|a_p\xi\|\ge c j.
 \tag{8}
$$
In contrast $\sum_{q\in\mathcal A}\|a_q\xi\|^2\le3\|\xi\|^2\le CR^2$. There are at least $cR^2$ shell points: above each two-dimensional lattice point of radius at most $R/2$, the positive vertical interval cut out by the unit-thick shell has length at least one. This proves the coefficient comparison.

## 4. Uniform remainder at the stated strengths

Here are explicit scale estimates to pass from the derivatives to actual ground states. In the fixed physical number sector $\|W\|\le 3(N^2+N)=O(R^6)$. The free sea is simple with gap one. On $|t|\le cR^{-6}$, a Neumann series on the energy circle of radius $1/2$ gives a rank-one analytic Riesz projection uniformly close to the vacuum projection for $c$ small. Applying it to $\Omega$ and dividing by the vacuum coefficient produces a bounded analytic $\Psi(t)$, representing the unique ground state for real $t$ there.

For the same disk write $B=I+Y$ in the matrix equation above. The inverse of $Y\mapsto DY+YD$ has operator norm at most one by the integral $\int_0^\infty e^{-sD}(\cdot)e^{-sD}\,ds$. Applying it to $tJ-YDY$ is a contraction on the ball of radius $2|L_a||t|$ since $\|D\|=O(R)$ and $|L_a|=O(R^2)$. This yields the analytic solution near the identity (positive for real $t$, hence the prescribed one), and $\|K\|\le C R^2|t|$. The sum defining $S$ has $O(R^4)$ terms with monomials of norm at most one. Thus $\|S(t)\|\le C R^6 |t|$ and the dressed vector is uniformly bounded and analytic. Cauchy's estimate bounds the norm of the remainder in (4) by $C R^{18}|t|^3$ on half the disk.

For $t=R^{-20}$ this is at most $C t^2 R^{-2}$. Every annihilator has norm one and kills $\Omega$, so (8) persists with a reduced constant. The averaged squared error is at most $C t^4 R^{-4}$. Finally the temporary normalization changes the occupations by a common bounded factor bounded away from zero, since $S$ is skew-adjoint for real $t$ and $\Psi$ has vacuum coefficient one and bounded norm. This proves (1).

The proof leaves a substantial scale gap to fixed $\widehat V$, which would require $t$ of order $R^{-1}$ for this shape. A divergent ratio at the first nonzero Taylor order alone cannot decide that regime.

[Slater-basis checks](check.py) · [Output](check_output.txt) · [Research record](log.md). Run `python -B -I -X utf8 check.py` with the standard library.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
