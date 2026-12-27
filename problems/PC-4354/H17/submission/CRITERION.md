# H17 · Model and thermodynamic limit

## 1. Counts and endpoint

Use hopping units and the centered Hamiltonian
$$
 H^c=\frac{U}{2}\sum_x(n_x-1)^2-
 \sum_{\langle xy\rangle,\sigma}(c^\dagger_{x\sigma}c_{y\sigma}
 +c^\dagger_{y\sigma}c_{x\sigma})
$$
on the periodic square lattice of even side $L\ge4$, $V=L^2$, with zero flux. Fix finite $U\ge0$. Write $Q_A=\sum_{x\in A}(1-n_x)$ and $h=Q_\Lambda$ for the net deficit. The spin is unrestricted. On this sector centering adds $Uh/2$ to the ordinary energy, hence it preserves both excitation energies and affine intervals as a function of density.

Use $E_L(h)$ for the centered minimum and $K=H^c-E_L(h)$ in this sector. Let $e(d)$ be the limiting energy per site at $h/V\to d$, $-1\le d\le1$. Define
$$
 m=e'_+(0),\qquad g(d)=e(d)-e(0)-md,\qquad
 d_*=\max\{d\in[0,1]:g(d)=0\}.
 \tag{1}
$$
The energy is convex and even, $m\ge0$, and $g$ vanishes on exactly $[0,d_*]$ in the positive half of the domain. We use **thermodynamic phase coexistence from half filling** to mean $d_*>0$. This definition concerns the energy and does not specify the shape, location or number of domains in exact ground states.

## 2. Thermodynamic facts and finite errors

We give the details needed to compare a growing subregion with a thermodynamic tangent. Write $E_A(q)$ for the centered energy minimum on an open region $A$ at **deficit** $q$. This sign is the reverse of the excess particle convention in [EXCESS.md](EXCESS.md). Across $b$ cut bonds the operator norm error is at most $2b$. A product of fixed-count regional states gives zero hopping expectation across the cuts. All products can be taken in a fixed ordering of the fermionic modes by region, since the regional Hamiltonians are even.

For an open square of side $l$, form the lower convex envelope $e_l$ of all $(q/l^2,E_{[l]^2}(q)/l^2)$. These functions are uniformly bounded and $4+U/2$ Lipschitz. Indeed at the endpoints their value is $U/2$. At deficit density $x$ the interaction costs at least $U|x|/2$ per site. The kinetic part is at least $-4(1-|x|)$ per site by the one-electron hopping norm and particle-hole symmetry. The two affine lower bounds through the endpoints therefore persist under convexification and bound the extreme slopes.

Tile a large square of side $L$ by $\lfloor L/l\rfloor^2$ such small squares, leaving at most $2lL$ sites. For $L\ge2l$ and either open or periodic outer boundary,
$$
 E_L(h)/V=e_l(h/V)+O_U(1/l+l/L)
 \tag{2}
$$
uniformly in counts. For the lower bound cut the small squares apart and isolate the leftover sites, at $O(V/l+lL)$ cut bonds. Apply the envelope in each square in every count block, Jensen's inequality and the uniform Lipschitz bound to absorb the leftovers. For the upper bound assign the leftovers a total deficit nearest their area times $h/V$, and use occupation vectors there. The remaining count lies in range by rounding between feasible integer endpoints. At its mean density realize the envelope by two counts in the small squares. Round their multiplicities, using at most one square with an intermediate integer count to make the total exact. Its extra cost is $O_U(l^2)$. Use products, and absorb the leftover fraction as above.

Taking $L$ large at fixed $l$ along counts approaching any $d$ bounds the limsup minus the liminf by $O_U(1/l)$. Letting $l$ grow proves existence, $\|e-e_l\|_\infty=O_U(1/l)$, convexity and continuity. Taking $l=\lfloor\sqrt L\rfloor$ in (2) gives uniform convergence also for the actual canonical open-square energies. Particle-hole conjugation gives evenness. The following bounds will be useful.

* Every open rectangle obeys $E_A(q)\ge |A|e(q/|A|)$, by tiling arbitrarily large compatible even tori with identical fixed-count copies. Use the same argument for a disjoint partition of a region into rectangles after deleting their mutual bonds, allowing $2$ per deleted bond for a lower bound.
* For any induced region $A$, $E_A(q)\ge E_A(0)$ at all $U\ge0$, by the spin-reflection argument below. The stronger [induced-region estimate (1)](EXCESS.md) gives $E_A(q)\ge E_A(0)+\gamma |q|$ for $U\ge18$, where $\gamma=\sqrt{U^2/4-4U-8}\ge1$. Thus $m\ge0$ in general and $m\ge\gamma$ for $U\ge18$. In addition
$$
 V e(h/V)-4L\le E_L(h),\qquad E_L(0)\le V e(0)+8L .
 \tag{3}
$$
The first follows by deleting the $2L$ seam bonds. For the second, tile a larger compatible torus by open $L$-squares. Its energy per site is at least $E_{[L]^2}(0)/V-4/L$ at half filling, since in each square every count costs at least the half-filled minimum. Take the thermodynamic limit and restore the seam bonds on the original square.

### Why half filling minimizes the centered energy on any induced region

Here is the matrix argument using the spin-reflection method of [E. H. Lieb, *Two theorems on the Hubbard model*](https://doi.org/10.1103/PhysRevLett.62.1201). Transform only the down-spin electrons by staggered particle-hole conjugation. The bipartite real hopping is unchanged and the onsite term becomes $U/4-U X_\uparrow X_\downarrow$ with $X_\sigma=n_\sigma-1/2$. Half filling in the original variables is equality of the transformed spin counts.

Take a normalized wavefunction with transformed counts $p,q$, using ordered real occupation bases and coefficient matrix $W$ with $\operatorname{Tr}W^\dagger W=1$. Put $A_1=\sqrt{WW^\dagger}$ and $A_2=\sqrt{W^\dagger W}$. They are normalized coefficient matrices for counts $(p,p)$ and $(q,q)$. The expectation of the two kinetic operators in $W$ is the average of their sums in $A_1,A_2$, since both single-species hopping matrices are real symmetric. For the real diagonal centered number matrices $X_p,X_q$ at each site,
$$
 \operatorname{Tr}(W^\dagger X_p W X_q)
 \le \tfrac12\operatorname{Tr}(A_1 X_p A_1 X_p)
    +\tfrac12\operatorname{Tr}(A_2 X_q A_2 X_q).
$$
In the singular value expansion $W=\sum_i s_i u_i v_i^\dagger$, apply $2\operatorname{Re}(a\overline b)\le |a|^2+|b|^2$ with $a=u_i^\dagger X_pu_j$, $b=v_i^\dagger X_qv_j$, weighted by $s_i s_j$. Multiplication by $-U$ gives the energy lower bound by the mean of the two balanced energies. Undo the transformation and minimize over the initial spin counts. Neither connectivity nor uniqueness is required.
