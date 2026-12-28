# A common bound for a subextensive family of pair modes

## 1. Statement

Use the [model and normalization](README.md). Initially take periodic rectangles with both lengths tending to infinity. Neither spin symmetry nor translation symmetry of the state is required. Put $p=7/16$, assume mean density $2p$ and limiting upper energy per site at most $E_*$. Write
$$
 C_{ij}=\langle\Delta_i^\dagger\Delta_j\rangle,\qquad
 \lambda_1\ge\lambda_2\ge\cdots\ge0
$$
for the raw pair matrix and its eigenvalues. For **any** $r=r_V=o(V)$, every $h>0$ and real $b$ we prove
$$
 2\limsup\sqrt{\frac1V\sum_{j=1}^r\lambda_j}
 \le \frac{E_*-8p^2-(1-2p)b+\overline w}{h},
 \tag{1}
$$
where the overline is normalized integration over $[-\pi,\pi]^2$ and
$$
 x=\cos k_1,\quad y=\cos k_2,\quad
 \epsilon=-2(x+y)+\tfrac45xy,\quad d=(x-y)/\sqrt2,\quad
 w=\sqrt{(\epsilon+b)^2+16p(1-p)+h^2d^2}.
$$
For $E_*=-0.66260$, $h=82/25$, $b=351/500$ the right side is strictly below **0.41128**. The same bound holds with the sum divided by $V$ replaced by the sum of $r$ distinct Fourier weights $P_L(q)$. The limsup is taken **after** summing at each size.

We use the projected pair operator itself in a third fermionic field. Its anticommutator errors depend on the rank. No selection of a symmetry-broken state is needed.

## 2. Operator fields

Let $P$ be any rank $r$ orthogonal projection on the site space, possibly complex and dependent on the state. Put
$$
 F_i=\sum_jP_{ij}\Delta_j,\qquad
 S=\frac1V\sum_i\langle F_i^\dagger F_i\rangle
 =\frac1V\sum_i\langle\Delta_i^\dagger F_i\rangle.
$$
This equals $\operatorname{Tr}(P C^{\mathsf T})/V$. Maximizing gives the sum in (1), by diagonalizing $C^{\mathsf T}$. The projection onto functions $V^{-1/2}e^{iq\cdot i}$ gives the stated Fourier convention. Also $S\le\operatorname{Tr}C/V\le 2$ by the triangle inequality.

Use $s_\uparrow=1$, $s_\downarrow=-1$ and define the fields
$$
 c_i=c_{i\sigma},\quad R_i=(n_{i\bar\sigma}-p)c_i,\quad
 v_i=s_\sigma c_{i\bar\sigma}^\dagger F_i .
$$
Use the unitary Fourier transform with factor $e^{-ik\cdot i}$. Let $[\cdot]$ denote the average over momenta and both spins. For actual energy per site $E$ and mean double occupancy $D$,
$$
 [\langle c_k^\dagger c_k\rangle]=p,\qquad
 [\epsilon\langle c_k^\dagger c_k\rangle]=(E-8D)/2,\qquad
 [\langle c_k^\dagger R_k\rangle]=D-p^2.
$$
Moreover
$$
 [d\langle c_k^\dagger v_k\rangle]=-S. \tag{2}
$$
Indeed the real-space multiplier of $d$ has coefficient $\eta_e/(2\sqrt2)$ on each neighbor. Summing $s_\sigma c_{i+e,\sigma}^\dagger c_{i\bar\sigma}^\dagger$ with this coefficient and the spin average gives $-\Delta_i^\dagger$ by the CAR.

Write $D_{AB}(k)=\langle\{A_k^\dagger,B_k\}\rangle$. The first two fields anticommute between distinct sites in this expression. At equal sites the three entries for $cc,cR,RR$ are the expectations of $1,n_{i\bar\sigma}-p,(n_{i\bar\sigma}-p)^2$. After spin averaging they are $1,0,p(1-p)$ at every $k$.

## 3. Errors from the projected field

For fixed spin let $\mathbb A$ denote the normalized momentum sum. The following estimates hold uniformly for bounded multipliers $f(k)$, with implicit constants proportional to $\|f\|_\infty$.

For $A=c$ or $R$,
$$
 \{A_i^\dagger,v_j\}
 =s_\sigma\{A_i^\dagger,c_{j\bar\sigma}^\dagger\} F_j
 -s_\sigma c_{j\bar\sigma}^\dagger[A_i^\dagger,F_j].
$$
The first term is supported on the diagonal and vanishes for $A=c$. For $A=R$ it gives a $k$-independent contribution $\tau_\sigma$ of modulus at most $2\sqrt S$, by Cauchy–Schwarz. The commutator in the second term contains at most five coefficients $P_{j\ell}$ for $\ell=i$ or a neighbor of $i$, since other pairs are even and disjoint. Thus the sum over $i,j$ of squared norms of the second terms is $O(\sum_{j\ell}|P_{j\ell}|^2)=O(r)$. Unitary Fourier transformation of the expectation matrix preserves its Frobenius norm. Summing the Fourier diagonal against $f$ gives
$$
 \mathbb A f D_{cv}=O(\sqrt{r/V}),\qquad
 \mathbb A f D_{Rv}=\tau_\sigma\mathbb A f+O(\sqrt{r/V}). \tag{3}
$$

For the remaining entry we show
$$
 \mathbb A f D_{vv}=S\,\mathbb A f+O(r/V). \tag{4}
$$
In this calculation write $a_i=c_{i\bar\sigma}$ and use $c_\alpha$ with Greek indices for the full collection of spin orbitals. Each $F_j$ is even and contains only annihilators. Hence
$$
 \{v_i^\dagger,v_j\}=\delta_{ij} F_i^\dagger F_j
  +a_j^\dagger [F_j,F_i^\dagger] a_i .
$$
Write $F_i=\tfrac12\sum_{\alpha\beta}g_{i,\alpha\beta}c_\beta c_\alpha$ with $g_i$ antisymmetric, and $G_{ij}=\tfrac12\sum_{\alpha\beta}\overline{g_{i,\alpha\beta}}g_{j,\alpha\beta}$. The squared vacuum norm of the adjoint of $\sum z_i\Delta_i$ equals $\sum_{\langle i,j\rangle}|z_i+z_j|^2/16\le\|z\|_2^2/2$, by orthogonality of different bond singlets. Thus $\operatorname{Tr}G\le r/2$. For $T_{i\alpha}=\sum_\beta g_{i,\alpha\beta} c_\beta$, the CAR give
$$
 [F_j,F_i^\dagger]=G_{ij}I-\sum_\alpha T_{i\alpha}^\dagger T_{j\alpha}.
$$
Indeed commuting a pair of annihilators past a pair of creators leaves the double contraction and four single contractions, which combine by antisymmetry. The expectation of the second term in the anticommutator is consequently the matrix
$$
 G_{ij}\langle a_j^\dagger a_i\rangle
 -\delta_{ij}\sum_\alpha\langle T_{i\alpha}^\dagger T_{i\alpha}\rangle
 +\sum_\alpha\langle T_{i\alpha}^\dagger a_i a_j^\dagger T_{j\alpha}\rangle .
$$
Here one interchanges two creators and two annihilators, then uses $a_j^\dagger a_i=\delta_{ij}-a_i a_j^\dagger$. The three matrices before their respective signs are positive semidefinite by the Schur product theorem, diagonal positivity and Gram positivity. Their traces are at most $\operatorname{Tr}G,2\operatorname{Tr}G,2\operatorname{Tr}G$, respectively, since a linear fermionic annihilator has norm bounded by its coefficient norm. The error matrix thus has trace norm at most $5r/2$. Testing against the Fourier multiplier and dividing by $V$ proves (4).

## 4. The energy inequality

For fixed real $\alpha\ge0$ take
$$
 Z_k=(\epsilon+b)c_k+4R_k+\alpha d\, v_k.
$$
For every spin and momentum, positivity of both orderings gives
$$
 2\operatorname{Re}\langle c_k^\dagger Z_k\rangle
 -\operatorname{Re}D_{cZ}
 \ \ge\ -\frac{w}2-\frac{D_{ZZ}}{2w}.
$$
Indeed add $\langle(wc_k+Z_k)^\dagger(wc_k+Z_k)\rangle$ and $\langle(wc_k-Z_k)(wc_k-Z_k)^\dagger\rangle$ and divide by $2w$. The averaged left side equals
$$
 E-(1-2p)b-8p^2-2\alpha S+o(1)
$$
by (2) and (3). The averaged right side equals
$$
 -[w]-\tfrac12(\alpha^2S-h^2)[d^2/w]+o(1).
$$
To see this, expand $D_{ZZ}$. The first two fields give $(\epsilon+b)^2+16p(1-p)$ after spin averaging. Apply (4) with $d^2/w$ and (3) with $(\epsilon+b)d/w$ and $d/w$. The only possibly nonvanishing extra term is proportional to $\tau_\sigma\mathbb A(d/w)$. It tends to zero since the limiting integral is odd under coordinate interchange and $|\tau_\sigma|$ is uniformly bounded. The positive lower bound for $w$ makes all these tests bounded. In particular, a rectangular momentum grid need not have fourfold symmetry.

Take maximizing projections and pass to a subsequence on which $S$ tends to its limsup $s^2$. If $s>0$ use the fixed number $\alpha=h/s$. The correction involving $\alpha^2 S-h^2$ disappears. This proves (1). If $s=0$, choose $\alpha=0$ and keep the favorable sign of the correction. The same argument works if the mean density only tends to $2p$ since the linear and quadratic onsite identities then have uniform $o(1)$ perturbations.

## 5. Verification of the constant

On $[-1,1]^2$, $w$ is convex in either cosine separately as the norm of a vector affine in that cosine. Its coordinate Lipschitz constants are bounded by $\sqrt{(14/5)^2+h^2/2}<4$ at $h=82/25$. On $[0,\pi]^2$, replace each cosine by its linear interpolant on $n=1024$ equal angular intervals. The error in $w$ is at most $8(\pi/n)^2/8<10/n^2$. Separate convexity bounds the interpolated value from above by the bilinear combination of endpoint values. Its normalized integral is the tensor trapezoidal sum, with one-dimensional weights $1,2,\ldots,2,1$ divided by $2n$.

[verify_collective.py](verify_collective.py) encloses the cosines in units of $10^{-13}$ by the half-angle identity with outward integer square roots and reflection, starting from $1,0,-1$. With verified widths at most 512 units, using the lower endpoints incurs at most 4096 units in $w$. For scaled cosine values $X,Y$ with scale $m=10^{13}$ the script computes an upper square root for $(500m^2 w)^2$ by integer arithmetic. The result including both error allowances is
$$
 \overline w\le 3.630569794,\qquad
 \frac{-0.66260-49/32-351/4000+\overline w}{82/25}<0.41128 .
$$
The checker includes the alternative energy input $-0.658714$ for comparison.

## 6. Windows, cylinders and normal subtractions

For any weights $W_{ij}$ consider the raw mean $V^{-1}\sum_{ij} W_{ij} C_{ij}$. If $\|W\|_{\rm op}\le1$ and $\|W\|_F^2=o(V)$, its absolute limiting upper value is at most the square of half the right side of (1). Indeed retain the singular values of $W$ above any fixed $\delta>0$. Their number is $o(V)$. The retained contribution is bounded by the corresponding top eigenvalue sum divided by $V$, by the trace singular-value inequality. Equivalently, apply Cauchy–Schwarz in the positive form of $C$ to the two orthonormal singular vector families and then use the maximal projection bound. The discarded contribution is at most $\delta\,\operatorname{Tr}(C)/V\le2\delta$. Send $\delta$ to zero.

For exact particle number the normal disconnected matrix is the compression of the antisymmetric two-body product of the normal one-body matrix to the bond-singlet coefficient vectors defining $\Delta_i$. Indeed its entries are the two normal contractions with relative minus sign. The one-body matrix is a positive contraction by the CAR. Diagonalization gives eigenvalues in $[0,1]$ on its exterior square. By the vacuum coefficient bound in Section 3 the normal matrix has operator norm at most $1/2$ and Frobenius norm at most $\sqrt V/2$. Its contribution is $o(1)$ by Frobenius Cauchy–Schwarz. This applies also to one-body matrices averaged over translations. When only spin-diagonal contractions are subtracted as in #9270, first take the direct sum of the two diagonal spin blocks. This operation preserves the positive contraction property. Connected and raw means obey the same limiting bound.

For any set of $m$ distinct torus displacements, averaging over those displacements and all initial sites uses a mean of $m$ shift matrices, with operator norm at most one and squared Frobenius norm $V/m$. The result applies whenever $m\to\infty$, including the long-distance annulus in H15, directional windows and their phase-modulated versions. More generally, averaging over $M$ ordered pairs with $M/V\to\infty$ and maximum row or column count at most $cM/V$ costs a factor $c$ in the bound by the row and column sum estimate.

Changing periodic seams to open edges, or twisting only seam hoppings by bounded phases, changes the energy by $o(V)$ for rectangles with both sides diverging. The pair operators change only at $o(V)$ sites if the convention is changed there. For every projection, the change in $\sqrt S$ is $o(1)$ by the triangle inequality for the state norm of the vector of operators, divided by $\sqrt V$. Thus (1) holds on cylinders in the two-dimensional limit. The same argument applies to the two special Fourier amplitudes in [NAMBU.md](NAMBU.md), since changing a seam also changes the standard deviation by $o(V)$. For open-edge definitions the normal coefficient bound is unchanged when missing bonds are omitted. These statements do not apply to a limit with a bounded circumference.
