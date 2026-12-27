# H11 · Historical baseline at −0.812800

This independent derivation provides background to the [stronger result](README.md). The H3 energies are used only here. For the unweighted seam calculation see Section 3 below.


## Statement and inputs

Use the Hamiltonian $H=-\sum_{\langle xy\rangle,\sigma}(c^\dagger_{x\sigma}c_{y\sigma}+c^\dagger_{y\sigma}c_{x\sigma})+8\sum_x n_{x\uparrow}n_{x\downarrow}$ on the **open** 8 by 8 square at $N_\uparrow=N_\downarrow=28$. Its lowest energy $E$ satisfies

$$
\boxed{E/64>-0.812800.}
$$

Write $e(r)$ for the thermodynamic energy per site at **electron** density $r$. We use three external inequalities

$$
e(7/8)\ge -A,\quad A=0.813065,\qquad e(3/4)<-0.858591473,\qquad e(1)<-0.465.
$$

The first is the [OpenRSI H13 Lean result](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/tree/a1992a2d6795ab26172d34e8d69c8484cf523824/H13-energy-lower). The other two are from the [trial state appendix](../H3/submission/wang/TRIAL.md) of [#6760](https://github.com/OpenRSI-Foundation/physics-commons/issues/6760), including its use of Jiewen Wang's tensor data. The argument below needs no other numerical many-body estimates. As in [#5660](https://github.com/OpenRSI-Foundation/physics-commons/issues/5660), tiling with fixed-count open clusters gives $e(7/8)\le E/64$. The goal here is to improve on this direct consequence of H13.

For completeness, take $e$ to be the lower convex envelope of all open rectangular fixed-count trial energies per site versus total density. All open-region inequalities used below then follow by definition for rectangles. This envelope agrees with the thermodynamic energy at the interior rational densities used here. To see this, any finite convex combination at rational mean density can use at most two counts on possibly different rectangles with rational weights, by minimizing over the finite list. Tile equal large squares by identical copies of each type, pair with spin-flipped copies and arrange the squares in the specified proportions in a larger square array. Its side can always be made a multiple of four. More explicitly, choose the number of squares on a side divisible by twice the denominators. Each rectangle can have fixed spin counts since the Hamiltonian preserves them. Products have zero intertile hopping expectation. This gives balanced trials on arbitrarily large compatible tori. Conversely, removing periodic seams costs $O(L)$ in norm on an $L$ by $L$ torus. For general large sizes at the same admissible balanced counts, repeat a fixed balanced array and fill the leftover $O(L)$ sites at the remaining counts. These observations justify use of the H13 balanced lower bound for the envelope and use of the two trial upper bounds. In particular, the argument includes arbitrary spin counts on the interior rectangle below.

At $\rho=7/8$ choose any supporting slope $\mu$. The three inequalities give

$$
 0.3642<8(0.858591473-A)\le\mu\le8(A-0.465)<2.785 .
$$

Use $\ell(r)=-A+\mu(r-\rho)$ as an affine minorant. We do not identify $\mu$ with the chemical potential of a finite cluster.

## 1. A constraint on the edge of one box

Average a ground-state density matrix over the square symmetries, spin interchange and complex conjugation. The resulting real state $\omega$ is still supported at $E$ in the same sector. Let $P_{ij}=\omega(c^\dagger_{i\uparrow}c_{j\uparrow})$ on one complete outer column of eight sites. This real matrix is the same for both spins and all four edges in compatible orderings. Put

$$
 p_i=P_{ii},\quad D_i=\omega(n_{i\uparrow}n_{i\downarrow}),\quad
 S=\operatorname{Tr}(P-P^2),\quad
 u=8\sum_i(p_i^2-D_i),\quad v=\sum_i\omega(c^\dagger_{i\uparrow}c_{y(i)\uparrow}),
$$

where $y(i)$ is one step inward perpendicular to the column. By CAR, $0\le P\le I$. The quantity $v$ is real.

Cut off the left and right outer columns. The middle 6 by 8 rectangle contributes at least its affine minorant, also for a mixture of counts. The hopping along a single column with mean electron number $m=2\sum_i p_i$ contributes at least $-1.533m-0.694$. In fact the path adjacency has one eigenvalue above $1.533$, and its largest eigenvalue is below $1.880$. For either spin each orbital can be occupied at most once. The rational inertia checks are in [verify.py](verify.py).

After adding the on-site terms of the column and its eight bonds into the middle rectangle, the contribution above its affine minorant is at least

$$
 8A+7\mu-0.694+\sum_i [8p_i^2-2(1.533+\mu)p_i]-(u+4v)
 \ \ge\ 8A+7\mu-0.694-(1.533+\mu)^2-(u+4v).
$$

The scalar part on the right exceeds $4.76$ by concavity and the two endpoint checks. Adding both columns gives $E+64A\ge 2(4.76-u-4v)$. Under the contrary assumption $E/64\le-0.812800$ this implies

$$
 u+4v>4.74. \tag{1}
$$

## 2. A joint bound on the two edge expectations

For spin up write $c_i=c_{i\uparrow}$, $b_i=\sum_jP_{ij}c_j$ on the edge and $d_i=c_i-b_i$. Then

$$
 \omega(b_i b_i^\dagger)+\omega(d_i^\dagger d_i)=(P-P^2)_{ii}.
$$

This follows by expanding the two terms as $(P^2-P^3)_{ii}$ and $(P-2P^2+P^3)_{ii}$. Take $Z_i=24(n_{i\downarrow}-p_i)c_i-9c_{y(i)\uparrow}$. Since $y(i)$ lies off the edge, $\omega(\{b_i^\dagger,Z_i\})=0$. Also $\omega(\{Z_i^\dagger,Z_i\})=576p_i(1-p_i)+81\le225$. The opposite-spin occupation commutes with each spin-up operator. Thus

$$
 \left|\omega(c_i^\dagger Z_i)\right|
 =\left|-\omega(Z_i b_i^\dagger)+\omega(d_i^\dagger Z_i)\right|
 \le15\sqrt{(P-P^2)_{ii}}
$$

by Cauchy–Schwarz on the two terms together. Sum over the eight sites and use (1) to obtain

$$
 3u+9v\le\sqrt{1800S},\qquad
 u+v\le\sqrt{1800S}-2(4.74).
 \tag{2}
$$

The first inequality uses $-\sum_i\omega(c_i^\dagger Z_i)=3u+9v$.

## 3. Variational improvement by restoring the missing bonds

Form an **open** array of 10 by 10 independent boxes in state $\Omega=\omega^{\otimes100}$, with the fermionic modes ordered by box. This is well-defined for even density matrices of fixed count. Let $H_0$ sum the box Hamiltonians. The remaining hopping is $W=\sum_b W_b$, with $B=180$ seams, each of eight bonds including both spins with the negative sign of $H$. The array has $V=6400$ sites.

We need the identities

$$
 \Omega(W^2)=4BS,\qquad
 \Omega(W(H_0-100E)W)=4B(u+v),\qquad
 \Omega(W)=\Omega(W^3)=0.
 \tag{3}
$$

Odd powers vanish by changing the sign of fermions in every other box on the bipartite array. Distinct seams, opposite transfer directions and different spins lead to distinct vectors of box spin counts, preserved by $H_0$. Hence the quadratic terms add over these choices.

For one seam diagonalize the common edge matrix at both ends with the same real orthogonal change of modes. Write $a_j$ for the resulting annihilators in a single box and $p'_j$ for their occupations. Each directed spin transfer has hopping operator up to sign $\sum_j a_{j,\mathrm{dest}}^\dagger a_{j,\mathrm{src}}$. Its squared norm averaged in the product state is $\sum_j p'_j(1-p'_j)=S$. The fermionic factors from reordering cancel between a transfer and its adjoint. Equivalently one can order the two boxes first, where the interbox parity sign is common for a prescribed direction and fixed box counts.

For its energy moment put $A_j^+=\omega(a_j(H-E)a_j^\dagger)$ and $A_j^-=\omega(a_j^\dagger(H-E)a_j)$. Only the two affected boxes contribute. In each term the other box gives the diagonal occupation or vacancy matrix, so the moment is

$$
 \sum_j[p'_j A_j^++(1-p'_j)A_j^-]
 =\sum_j\left[p'_j\omega(\{[a_j,H],a_j^\dagger\})-\omega(a_j^\dagger[a_j,H])\right].
$$

This identity uses support of $\omega$ at $E$ on both sides. In site coordinates $[c_i,H]=-\sum_{k\sim i}c_k+8n_{i\downarrow}c_i$. The first sum on the right is the trace of $P$ times the edge matrix $-A_{\rm path}+8\operatorname{diag}(p_i)$. The second sum equals $-\operatorname{Tr}(P A_{\rm path})-v+8\sum_iD_i$. Subtraction gives $u+v$. Both spins and both directions supply the factor four in (3).

Use the density matrix proportional to $(37-W)\Omega(37-W)$, here writing $\Omega$ also for its matrix. It preserves the exact total spin counts. Since $\Omega$ is supported at $100E$ for $H_0$, (3) gives the trial energy per site

$$
 \frac E{64}-\frac{B[8\cdot37 S-4(u+v)]}{V(37^2+4BS)} .
$$

Under the contrary assumption the subtracted term exceeds $t_0=0.000265$ by (2). Indeed, writing $y=\sqrt S$, it suffices to prove

$$
 (8\cdot37-4Vt_0)y^2-4\sqrt{1800}\,y+
 8(4.74)-Vt_0\,37^2/B>0 .
$$

The leading coefficient is positive and the discriminant is negative, as checked exactly below. The trial would have energy per site strictly less than $-A$ at density $7/8$. Tiling, or the rectangular definition of $e$, contradicts H13. This proves the candidate bound.

## Checks and limitations

Run `python -I -B -S verify.py` in this directory. The script checks the finite rational implications, including the path inertia and final discriminant. The CAR argument, the external H13 result and the trial-state inequalities remain mathematical inputs. No claim of a full numerical reproduction or a new global record is made.
