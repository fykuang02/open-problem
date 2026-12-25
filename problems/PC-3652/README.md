# Near a dressed swap a pair mode beats the single-site spectral radius

I give a negative region for the open-set question [PC-3652](https://openrsi.foundation/openrsi-physics/commons/p/PC-003652/). Consider
$$
 U_\theta=S (V\otimes A)e^{i\theta Z\otimes Z},
$$
with $S$ swap and $V,A$ one-qubit unitaries. This is dual-unitary: the phased swap is unitary also under space-time reshuffling and one-site factors preserve this. Use the direction retaining the $V$ wires. Suppose the Bloch rotation of $V$ has angle different from zero and $\pi$, and axis not parallel to $Z$. Then for **every** $A$, at some finite width independent of sufficiently small nonzero $\theta$, the quotient spectral radius exceeds the entire single-site radius. For fixed $V$, the required width is bounded independently of $A$. Interchanging the two local factors gives the other direction. Thus for generic fixed local rotations both directions fail near zero interaction. This leaves open existence at other couplings.

The channel is the diagonal strip of [Kos, Bertini and Prosen, Eqs. (16)–(18), (88)](https://arxiv.org/abs/2006.07304). Compare [the review, Sec. IV E](https://arxiv.org/abs/2505.11489) and the [structural stability analysis](https://arxiv.org/abs/2402.19096) of a different transfer problem.

## Reading across the strip

Follow the two crossing wires through every swap. Each retained wire meets the same auxiliary qubit once. With normalized trace at both ends of that wire the map on operators is
$$
 M_w(X)=\tfrac12\operatorname{tr}_a
      [G_w\cdots G_1 (X\otimes I_a)G_1^\dagger\cdots G_w^\dagger],
 \qquad G_j=(V_j\otimes A_a)e^{i\theta Z_j Z_a}.
$$
Indeed the incoming folded identity supplies $I_a/\sqrt2$ and the outgoing one contracts by $\operatorname{tr}_a/\sqrt2$. Reversing site order conjugates by reflection and using the adjoint conjugates the spectrum. One can also place arbitrary local factors before the interaction: cyclically move the retained input rotations to the output by similarity and combine the auxiliary rotations between consecutive sites. The two outer auxiliary rotations disappear.

The single-site spaces are invariant: before reaching the inserted operator each input is identity, and after interacting with the insertion the auxiliary algebra is in the rotated span of $I,Z$. To see why later sites cannot leave extra strings after tracing, write each later phase as a controlled unitary in its site basis. On matrix elements diagonal on that site it conjugates the auxiliary operator, preserving trace separately for either control value. Iterating backwards eliminates all later sites. Equivalently the auxiliary partial trace of a last collision on an identity site is the unchanged earlier trace tensored with identity there. The channel is a Hilbert–Schmidt contraction by unitary dilation and orthogonal projection.

## The dissipative splitting

Use normalized Hilbert–Schmidt inner product. Put $R=\operatorname{Ad}_V$, $D_j=[Z_j,\cdot]$ and $Z^{(j)}=A^{-(j-1)} Z A^{j-1}$. Removing the output rotations and passing to the interaction picture on the auxiliary gives, for each fixed $w$,
$$
 M_w=R^{\otimes w}(I-\theta^2 K+O_w(|\theta|^3)),\quad
 K=\tfrac12\sum_{i,j=1}^w c_{ij}D_iD_j,\qquad
 c_{ij}=\tfrac12\operatorname{tr}(Z^{(i)}Z^{(j)}).
$$
The linear term traces to zero. For two distinct sites the nested commutator traces to $c_{ij}D_iD_j$ since both trace orders agree. Diagonal terms have Taylor weight one half. This proves the expansion, and the Gram form gives $K\ge0$. The quotient can be represented by compression orthogonal to identity and all single-site operators. Both displayed leading terms preserve this subspace since the commutators preserve a traceless letter or kill it.

For each unperturbed phase $\zeta$, with eigenspace projection $P_\zeta$ on the space considered, the eigenvalue cluster has moduli
$$
 1-\theta^2\kappa+o(\theta^2),\qquad
 \kappa\in\operatorname{spec}(P_\zeta K P_\zeta|_{\operatorname{ran}P_\zeta})
$$
with multiplicities. Indeed normality of the zeroth order matrix confines the eigenvalues to $O(\theta^2)$ neighborhoods. Eliminate the complementary phases there by a Schur complement with bounded inverse. The off-block correction costs $O(\theta^4)$. Scaling the spectral parameter as $\zeta(1-\theta^2 x)$ yields the characteristic polynomial of the compression in the limit up to a nonzero factor. Root continuity, or counting on disjoint small circles, gives the claim even with degeneracies.

At width one on the traceless space $K$ has eigenvalues $2,2,0$ on $X,Y,Z$. For a rotation axis with $Z$ component $u$, the three distinct rotation eigenvectors have costs $2(1-u^2),1+u^2,1+u^2$. Put $b=\min(2(1-u^2),1+u^2)>0$. The entire one-site radius is $1-b\theta^2+o(\theta^2)$.

## A recurrent pair

Choose an integer $Q$ with $16\pi^2/(3Q^2)<b$. Some $1\le r\le Q$ makes the angle of the auxiliary Bloch rotation raised to power $r$ within $2\pi/Q$ of zero modulo $2\pi$, by the pigeonhole principle. Thus $1-c_{1,r+1}\le2\pi^2/Q^2$. At width $r+1$ the operator
$$
 H=X_1X_{r+1}+Y_1Y_{r+1}+Z_1Z_{r+1}
$$
belongs to the quotient and is fixed by every common rotation. Its squared norm is 3, $D_1H=-D_{r+1}H$, and $\|D_1H\|^2=8$. Its cost in the phase-one compression is therefore
$$
 \frac{\langle H,KH\rangle}{3}=\frac83(1-c_{1,r+1})< b .
$$
By the minimum principle some quotient eigenvalue has smaller leading decay than all single-site modes. Taking the maximum over the finitely many candidate widths also shows uniformity in $A$ for fixed $V$: the Taylor remainders are uniform on the compact rotation group and the finitely many unperturbed phase sets are fixed. The strict violation at a fixed nonzero coupling persists on an open neighborhood by finite-dimensional spectral continuity. This argument uses a second-order splitting at fixed width, with no exchange of the small-angle and infinite-width limits.

Run `python -I -B -X utf8 check.py` with NumPy. The [script](check.py) contracts the strip directly and checks the quotient splitting. See [output](output.txt).
