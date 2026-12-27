# H17 · An energy criterion from one measurement of local charge

These analytic results use no droplet or phase separation theorem. Sections 1 and 2 restate the setting and thermodynamic inputs of [the earlier submission](../submission/CRITERION.md). Sections 3–5 prove the local barrier, the spectral estimate and the converse.

## 1. Statement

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

**Exclusion above the endpoint.** Fix $0<\alpha\le\beta<\infty$ and $d_*<d\le1$. There are constants $\kappa,\xi>0$ such that along **any** sequence $h\to\infty$, $h/V\to0$, for every lattice square $A$ with $\alpha h\le |A|\le\beta h$ and for all sufficiently large sizes,
$$
 \boxed{\quad
 \left\|{\bf1}_{\{Q_A\ge d|A|\}}\,
 {\bf1}_{[0,\kappa h]}(K)\right\|^2
 \le 4\exp(-\xi h^{3/2}) .\quad}
 \tag{2}
$$
Squares have sides parallel to the axes and may wrap around the torus. The constants depend on $U,\alpha,\beta,d$. There is no upper bound on $L$ for one specified square. For a scan of $M$ candidate squares, multiply the right side by $M$.

**Converse and criterion.** For any $0<r\le1$, the following are equivalent.

1. $e$ is affine on $[0,r]$.
2. For some sequence $h\to\infty$, $h/V\to0$, some squares of area comparable to $h$ and normalized states in spectral windows $0\le K\le o(h)$, the probability that the measured density $Q_A/|A|$ is at least $r-o(1)$ is at least $\exp[-o(h^{3/2})]$.

In fact in the forward implication the probability can tend to one, for any sequence with the additional property $L=o(h)$. In the reverse implication a union over $\exp[o(h^{3/2})]$ squares is allowed. A positive probability in an exact ground state suffices if its logarithm is $-o(h^{3/2})$. The criterion uses **diverging** $h$ and boxes of diverging area. Binding of finitely many holes does not supply the hypothesis.

For clarity, in item 2 the window is $[0,a_h]$ with $a_h/h\to0$, the density threshold is $r-\epsilon_h$ with $\epsilon_h\to0$, and the probability bound is $e^{-b_h}$ with $b_h/h^{3/2}\to0$. All three sequences can be chosen nonnegative. The states must be spectrally supported in that window. The [companion result at fixed positive density](FIXED.md) identifies the energy threshold for a prescribed contrast.

The limit order for the conclusion is fixed $U$, then $V\to\infty$ at each fixed $0<d\le r$. A dilute sequence serves as a test for this entire interval. There is no large-$U$ limit in the criterion.

## 2. Thermodynamic facts and finite errors

We give the details needed to compare a growing subregion with a thermodynamic tangent. Write $E_A(q)$ for the centered energy minimum on an open region $A$ at **deficit** $q$. This sign is the reverse of the excess particle convention in [EXCESS.md](EXCESS.md). Across $b$ cut bonds the operator norm error is at most $2b$. A product of fixed-count regional states gives zero hopping expectation across the cuts. All products can be taken in a fixed ordering of the fermionic modes by region, since the regional Hamiltonians are even.

For an open square of side $l$, form the lower convex envelope $e_l$ of all $(q/l^2,E_{[l]^2}(q)/l^2)$. These functions are uniformly bounded and $4+U/2$ Lipschitz. Indeed at the endpoints their value is $U/2$. At deficit density $x$ the interaction costs at least $U|x|/2$ per site. The kinetic part is at least $-4(1-|x|)$ per site by the one-electron hopping norm and particle-hole symmetry. The two affine lower bounds through the endpoints therefore persist under convexification and bound the extreme slopes.

Tile a large square of side $L$ by $\lfloor L/l\rfloor^2$ such small squares, leaving at most $2lL$ sites. For $L\ge2l$ and either open or periodic outer boundary,
$$
 E_L(h)/V=e_l(h/V)+O_U(1/l+l/L)
 \tag{3}
$$
uniformly in counts. For the lower bound cut the small squares apart and isolate the leftover sites, at $O(V/l+lL)$ cut bonds. Apply the envelope in each square in every count block, Jensen's inequality and the uniform Lipschitz bound to absorb the leftovers. For the upper bound assign the leftovers a total deficit nearest their area times $h/V$, and use occupation vectors there. The remaining count lies in range by rounding between feasible integer endpoints. At its mean density realize the envelope by two counts in the small squares. Round their multiplicities, using at most one square with an intermediate integer count to make the total exact. Its extra cost is $O_U(l^2)$. Use products, and absorb the leftover fraction as above.

Taking $L$ large at fixed $l$ along counts approaching any $d$ bounds the limsup minus the liminf by $O_U(1/l)$. Letting $l$ grow proves existence, $\|e-e_l\|_\infty=O_U(1/l)$, convexity and continuity. Taking $l=\lfloor\sqrt L\rfloor$ in (3) gives uniform convergence also for the actual canonical open-square energies. Particle-hole conjugation gives evenness. The following bounds will be useful.

* Every open rectangle obeys $E_A(q)\ge |A|e(q/|A|)$, by tiling arbitrarily large compatible even tori with identical fixed-count copies. Use the same argument for a disjoint partition of a region into rectangles after deleting their mutual bonds, allowing $2$ per deleted bond for a lower bound.
* For any induced region $A$, $E_A(q)\ge E_A(0)$ at all $U\ge0$, by the spin-reflection argument below. The stronger [induced-region estimate (1)](EXCESS.md) gives $E_A(q)\ge E_A(0)+\gamma |q|$ for $U\ge18$, where $\gamma=\sqrt{U^2/4-4U-8}\ge1$. Thus $m\ge0$ in general and $m\ge\gamma$ for $U\ge18$. In addition
$$
 V e(h/V)-4L\le E_L(h),\qquad E_L(0)\le V e(0)+8L .
 \tag{4}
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

## 3. A local energy barrier without comparison to the total volume

Fix $d>d_*$. First take $d_0=(d+d_*)/2$ and $\Delta=g(d_0)>0$. Consider **all** vectors supported on $Q_A\ge d_0|A|$. We prove
$$
 \langle K\rangle_v\ge \tau h\|v\|^2,\qquad
 \tau=\alpha\Delta/2>0 ,
 \tag{5}
$$
where expectations on unnormalized vectors are quadratic forms. Take a square $B\supset A$ of side $\lceil\sqrt{Ch}\rceil$ for a sufficiently large **fixed** $C>\max(4,\beta)$, and let $R=\Lambda\setminus B$. This fits for large sizes. Cut first the outer edges of $B$, at cost $O_C(\sqrt h)$. The cut form and the support restriction are block diagonal in $q=Q_B$. We compare each block to the same $E_L(h)$.

For every $q$, inside $B$ split off $A$ and divide $B\setminus A$ into at most four rectangles, again at cost $O_C(\sqrt h)$. On each rectangle use the affine minorant $e(0)+\sigma m x$ with $\sigma=\operatorname{sign}(q)$, choosing $+1$ at zero. On $A$ one gains at least $\Delta$ per site beyond this minorant, since $g$ is nondecreasing on $[0,1]$ and $m\ge0$. This argument is diagonal in the regional counts after the cuts. The original quadratic form is bounded below on this block, up to the indicated cut costs, by
$$
 E_R(h-q)+|B|e(0)+m|q|+\alpha h\Delta .
$$
For $|q|\le2h$ a fixed-count product trial gives $E_L(h)\le E_R(h-q)+E_B(q)$. By evenness and $g(x)=o(x)$ as $x\downarrow0$, choose $C$ so that $0\le g(x)\le\alpha\Delta x/8$ for $0\le x\le2/C$. Then by the uniform convergence in (3),
$$
 E_B(q)\le |B|e(0)+m|q|+\alpha h\Delta/4+o_C(h).
$$
The complement cancels exactly in this comparison.

For $|q|>2h$, use $E_R(h-q)\ge E_R(0)$ by spin reflection and $m|q|\ge mh$. Use the product trial $E_L(h)\le E_R(0)+E_B(h)$ instead. The preceding estimate of $E_B(q)$ applies at $q=h$. Thus the same barrier holds, even if $m=0$.

Absorbing all cut errors and summing the orthogonal blocks gives (5). This cancellation is important when $L$ is much larger than $h$.

## 4. Exponential amplification and the exponent $3/2$

Put $\omega=(d-d_0)/4>0$, $t_0=d_0+2\omega$. Use a smoothed count
$$
 v(x)=\min(1,\operatorname{dist}_1(x,A^c)/(\eta\sqrt h)),\qquad
 S=|A|^{-1}\sum_x v(x)(1-n_x),\qquad f=(S-t_0)_+ .
$$
Choose a small constant $\eta>0$ with $4\eta/\sqrt\alpha<\omega/2$. The discarded boundary strip has at most $4\sqrt{|A|}(\eta\sqrt h+1)$ sites. Since $|1-n_x|\le1$, for sufficiently large $h$ the pointwise difference $\bigl|S-Q_A/|A|\bigr|$ is at most $\omega$. Consequently $f>0$ implies the support condition in (5), and $Q_A\ge d|A|$ implies $f\ge\omega$. Each hop changes $f$ by at most $1/(\alpha\eta h^{3/2})$. At any configuration at most $8|A|$ directed hops can change it, since only bonds meeting $A$ matter.

Set
$$
 b_0=\min(1,\tau/(128\beta)),\quad s=\alpha\eta\sqrt{b_0}\ h^{3/2},
 \qquad G=e^{sf},\quad F=G-1,\quad P={\bf1}_{[0,\tau h/2]}(K).
$$
Choose a unit $\phi$ in the range of $P$ maximizing $M=\|F\phi\|=\|FP\|$. Then $PF^2P\phi=M^2\phi$ and $K$ commutes with $P$. In particular
$\operatorname{Re}\langle F^2\phi,K\phi\rangle\le(\tau h/2)M^2$.
On each allowed hop $X\sim Y$ the power series for $\cosh$ on $[-1,1]$ gives
$$
 |F_X-F_Y|^2=2G_XG_Y(\cosh(s(f_X-f_Y))-1)\le 2b_0 G_X G_Y .
$$
The double commutator identity and (5) imply
$$
\begin{aligned}
 \tau h M^2
 &\le \langle F\phi,KF\phi\rangle\\
 &=\operatorname{Re}\langle F^2\phi,K\phi\rangle+
       \tfrac12\langle\phi,[F,[K,F]]\phi\rangle\\
 &\le (\tau h/2) M^2 +8\beta h b_0\|G\phi\|^2\\
 &\le (\tau h/2)M^2 + (\tau h/8)(1+M^2).
\end{aligned}
$$
Indeed the double commutator entry is $-K_{XY}(F_X-F_Y)^2$, each hopping modulus is one, and the ordered hopping sum on the affected bonds is bounded by its maximum row count times the squared norm by the arithmetic mean. This gives $M^2\le1/3$ and $\|GP\|<2$. Restrict to $f\ge\omega$ to obtain (2) with
$$
 \kappa=\tau/2,\qquad \xi=2\omega\alpha\eta\sqrt{b_0}.
$$
No eigenstate assumption is made on an arbitrary vector of the spectral subspace. Replacing spectral support by a bound only on the mean excess energy would not justify this tail.

For a specified square there is also a weaker estimate requiring only a mean energy bound. Define $\theta=(\pi/2)\min(1,f/\omega)$, $F_1=\sin\theta$, $F_2=\cos\theta$. Then $F_1^2+F_2^2=1$, $F_1=1$ on $Q_A\ge d|A|$ and $F_1$ is supported in (5). On an edge the sum of squared differences of the two cutoffs is at most $(\pi/(2\omega\alpha\eta h^{3/2}))^2$ by the chord bound on the unit circle. For any normalized $\psi$, summing the two double commutators yields
$$
 \tau h\Pr_\psi(Q_A\ge d|A|)
 \le\sum_{i=1}^2\langle F_i\psi,KF_i\psi\rangle
 \le\langle K\rangle_\psi+
 4\beta\left(\frac{\pi}{2\omega\alpha\eta}\right)^2h^{-2}.
$$
Thus a probability bounded away from zero on one predetermined square in a sequence of mean excess $o(h)$ also forces $d\le d_*$. This last bound need not survive a scan over many squares.

## 5. Sharpness of the density endpoint

If $r>d_*$, apply (2) at any fixed $d\in(d_*,r)$ and use a union bound. This precludes the probability in item 2 of the criterion.

Conversely suppose $0<r\le d_*$. Let $h/V\to0$ with $L=o(h)$ and $h\to\infty$, for instance $h=\lceil L^{9/5}\rceil$. Put all $h$ net holes in a square $A$ of side $\lceil\sqrt{h/r}\rceil$, and use a product of the two regional minimizing vectors, with $R=\Lambda\setminus A$ exactly half filled. Its count measurement in $A$ gives $Q_A=h$ with certainty. We have
$$
 E_A(h)=|A|e(0)+mh+o(h)
$$
by (3), since $h/|A|\to r$ from below. The cut minima at total deficit zero occur at regional deficit zero by the all-$U$ spin-reflection comparison in Section 2. Thus, writing $b_A$ for the number of boundary bonds,
$$
 E_R(0)+E_A(0)\le E_L(0)+2b_A,\qquad
 E_A(0)\ge |A|e(0).
$$
By (4) this trial has energy at most $Ve(0)+mh+o(h)$, while $E_L(h)\ge Ve(0)+mh-4L$. Its mean excess $a_h$ is therefore $o(h)$. Projection onto $K\le\sqrt{h(a_h+1)}=o(h)$ discards squared norm at most $a_h/\sqrt{h(a_h+1)}=o(1)$. After normalization the probability of $Q_A=h$ tends to one. This proves the converse. The vectors so constructed are low-energy trials. Exact ground states may have different spatial statistics.
