# Three-site quasi-quantum positivity changes the easy-plane energy exponent

Partial result for [PC-13097](https://openrsi.foundation/openrsi-physics/commons/p/PC-013097/). Feng-Yuan Kuang (Huazhong University of Science and Technology), with AI assistance.

## Statement

Take the open qubit chain with Pauli matrices $X,Y,Z$, swap $S_i$ on $i,i+1$, and
$$
 H_n(t)=\sum_{i=1}^{n-1}\left(P_i+tZ_i Z_{i+1}\right),\qquad
 P_i=\tfrac12(1-S_i)=\tfrac14(I-X_iX_{i+1}-Y_iY_{i+1}-Z_iZ_{i+1}).
$$
These are nearest-neighbor terms. Use **locality three for the state**, including positivity on disconnected triples and nonnegative full tetrahedral outcome weights. Let $E_3(n,t)$ be the minimum, and $E_{\rm phys}(n,t)$ the ordinary quantum minimum. Align the coordinate axes with the axes through opposing edge midpoints of the measurement tetrahedron. The following are two-sided orders as $t\downarrow0$, with positive constants:
$$
 -\lim_{n\to\infty}E_3(n,t)/n\asymp t^{4/3},\qquad
 -\lim_{n\to\infty}E_{\rm phys}(n,t)/n\asymp t^{3/2}.
 \tag{1}
$$
In particular, restricting the variational problem to genuine quantum states incurs a strictly extensive error at small fixed $t$. The same one-parameter family obstructs hierarchies of **growing** interval size. For every $m\ge k\ge3$, consistent length-$m$ windows with all within-window quasi-quantum constraints can underestimate the true locality-$k$ minimum by at least $c m^{-4}L_H$ for suitable rational $t\asymp m^{-3}$, even on chains of length only a constant times $m$ or larger. This also holds if every window is required to be a physical density, and a single classical law extending all window measurement distributions is required. Physical windows need not be a relaxation in general. Our example remains below the true minimum even under that extra restriction.

**Relation to other work.** The state constraints are those of [Arad and Santha](https://arxiv.org/abs/2410.13549). [Qian, #9346](https://github.com/OpenRSI-Foundation/physics-commons/issues/9346) proved the two-site forest result, an extensive obstruction with pure W targets at the interaction length, and a short-block algorithm. I use the [swap and classical variance idea](https://github.com/QingyunQian/OpenProblemHunter/blob/011b9d0dc0dfe13bcb3dafa8d8b22083f1fc1b86/problems/PC-013097/proof.md). Here the matching trial for three-site positivity, energy separation and the obstruction for arbitrarily large windows are the main points. The physical comparison is the familiar XXZ model (staggering gives anisotropy $4t-1$ in the antiferromagnetic convention, plus a constant). Compare [the Bethe-ansatz treatment](https://arxiv.org/pdf/cond-mat/0702080#page=19). I give elementary bounds to make the distinction in the positivity requirements explicit. No general classification of the promised complexity or hardness conclusion follows.

## 1. A finite-block lower estimate

Denote the four effects by $F_\alpha=(I+r_\alpha\cdot\sigma)/4$. Their duals $D_\alpha=(I+3r_\alpha\cdot\sigma)/2$ have unit trace and $\operatorname{tr}(D_\alpha F_{\gamma})=\mathbf 1_{\alpha=\gamma}$. A classical law on outcomes therefore specifies a unique Hermitian trace-one operator by taking the average of $\bigotimes_i D_{\alpha_i}$. Marginalization commutes with reconstruction. Write $C_{ij}=\langle Z_i Z_j\rangle$ for distinct sites and $g_i=\langle P_i\rangle$. The real variables $z_i=3r_{\alpha_i,Z}$ under the classical law obey $\mathbb E z_i z_j=C_{ij}$ for $i\ne j$ and $|z_i|\le3$.

Consider a block of length $l\ge3$, with $G$ the sum of $g_i$ on its bonds. Keeping a third site $j$ fixed, the adjacent swap on $i,i+1$ changes $C_{ij}$ to $C_{i+1,j}$ by at most $4\sqrt{g_i}$ whenever the three sites are distinct. Indeed the two vectors before and after the swap on a purification of their positive triple have distance $2\sqrt{g_i}$. By moving the two endpoints in order, any distinct pair can be carried to any specified bond without collision and with each step used at most twice. Cauchy-Schwarz gives an error of at most $8\sqrt{lG}$. Positivity of $\mathbb E(\sum z_i)^2$ implies an average pair correlation at least $-9/(l-1)$. Thus the internal energy is bounded below by
$$
 G-9t-8tl\sqrt{lG}\ \ge\ -9t-16t^2 l^3 .
$$
Choose $l=\lceil t^{-1/3}\rceil$ for $0<t\le1/27$. Tile by blocks of this length and one possible shorter tail (use the global law on the tail). The same inequality holds for lengths two or one using the trivial lower bound there. Each omitted bond costs at worst $-t$. This gives, also for every locality $k\ge3$,
$$
 E_k(n,t)\ge -138 n t^{4/3}-138t.
 \tag{2}
$$
The limits in (1) exist. Restricting to two adjoining subchains or taking a product of their feasible states bounds the error in additivity by $1+t$, since the missing bond has that norm bound. This applies for lengths at least three. Tiling by blocks with a terminal piece of bounded length gives equality of the upper and lower limiting densities as block length increases.

## 2. A stationary law attaining the three-site order

Choose axes so each tetrahedron coordinate has absolute value $1/\sqrt3$. This sets the anisotropy direction in this construction. The lower bound (2) and the growing-window example below work for any direction. Define
$$
 b=t^{1/3}/200,\quad R=1/(100b),\quad q=32b^2,\quad
 f_r=e^{-r^2/R^2}.
$$
Generate auxiliary vectors $B_i$ with the following independent planar and vertical parts.

* Pick a global signed axis $e$ uniformly in $\{+X,-X,+Y,-Y\}$, a uniform angle $\phi$, and a centered real normal $\omega$ with variance $2/R^2$, independently. The planar vector is $e(\sqrt{1-q}+\sqrt{2(b+q)}\cos(\omega i+\phi))$.
* Put the vertical component equal to $\operatorname{sign}(G_i)/3$, where the centered Gaussians have unit variance and covariance $-\sin((9\pi/2)b f_{|i-j|})$ at distinct sites. These matrices are positive definite by strict diagonal dominance. The absolute off-diagonal row sum is at most $(9\pi/2)b\sqrt\pi R<1$ by the integral bound on the Gaussian sum.

Conditionally on these vectors sample outcomes independently with probabilities $(1+r_\alpha\cdot B_i)/4$. The vectors need not be Bloch vectors of states. These are valid probabilities since $\sqrt{1-q}+\sqrt{2(b+q)}+1/3<\sqrt3$ for $b\le1/200$. Conditional reconstruction gives $(I+B_i\cdot\sigma)/2$. All odd full moments through order three vanish by global sign symmetry, and the only nonzero distinct-site two-point components at separation $r$ are
$$
 z_{ij}:=\langle Z_iZ_j\rangle=-b f_r,\qquad
 2\langle X_iX_j\rangle=2\langle Y_iY_j\rangle
 =1-q+(b+q)f_r .
 \tag{3}
$$
The Gaussian sign identity follows by measuring the angular sectors of two standard independent normals projected on axes making angle $\arccos(\operatorname{Cov}(G_i,G_j))$. Their sign product has expectation $2\arcsin(\operatorname{Cov}(G_i,G_j))/\pi$. The planar factor uses the characteristic function of $\omega$.

**Every triple is positive.** For any three sites let $F_{ij}=f_{|i-j|}$, including the diagonal. It is positive semidefinite by the same characteristic function. Let $u$ be the three-vector of ones and $s=F_{12}+F_{13}+F_{23}$. In the $Z$ basis the reconstructed triple density times eight has the two scalar sectors with all spins identical of value $1-bs$. The one-flipped and two-flipped sectors have identical matrices, indexed by the exceptional spin. Their diagonal entries are $1-z_{ij}-z_{ik}+z_{jk}$ at $i$ with the other sites $j,k$. Off-diagonal entries are $1-q+(b+q)F_{ij}$. The full three-by-three block is
$$
 [1-q-b(2+s)]uu^\top + b(Fu u^\top + uu^\top F)+qF .
$$
This is positive because completing the square in $F$ costs at most $(b^2/q)u^\top F u\le 9/32$ times $uu^\top$, below $1-q-b(2+s)$. This verification has no minimum separation requirement other than distinctness of the sites. Tracing gives positivity on smaller sets.

Now $\langle P_i\rangle=q(1-f_1)/4\le8b^2/R^2\le tb/100$, while $f_1\ge e^{-1/4}$. Thus each bond contributes at most $-tb/2$, proving the matching upper bound. The classical law, including its probabilities on strings longer than three, was specified directly. A positive triple test alone would not suffice.

## 3. The physical exponent without solving the XXZ chain

Work on a large periodic ring in a translation-averaged state, with $g=\langle P_i\rangle$ and $C_j=\langle Z_0Z_j\rangle$. Opening the ring changes optimal total energies by at most $1+t$. For a sum $M_m=\sum_{j=1}^m Z_j$ and $B_m=\langle M_m^2\rangle$,
$$
 B_m=m+2\sum_{r=1}^{m-1}(m-r)C_r,\qquad
 |C_m-C_1|=|\langle M_{m-1}(Z_m-Z_{m+1})\rangle|
 \le4\sqrt{g B_{m-1}} .
 \tag{4}
$$
Indeed use the swap on $m,m+1$ in the expectation of $M_{m-1} Z_m$. The two differences have vector bounds $2\sqrt g$ and the other factors have norm $\sqrt{B_{m-1}}$ acting on either purification, since the sum commutes with the swap. This estimate can use a growing set of spectator spins in a genuine state.

It suffices to consider $C_1\le0$. For $A=\max_{1\le j\le l}|C_j-C_1|$ equation (4) gives $A\le4\sqrt{g(l+l^2 A)}$, hence $A\le 8\sqrt{gl}+16gl^2$. Since $B_l\ge0$, one has $C_1\ge -1/(l-1)-A$. Take $l=\lfloor t^{-1/2}/8\rfloor$ for sufficiently small $t$ and rings larger than $l+1$. Now $16t l^2\le1/4$ and completing a square gives
$$
 g+tC_1\ge -t/(l-1)-C t^2 l\ge -C' t^{3/2}.
$$

For the opposite bound tile by length-$l$ blocks, now with $l=\lceil 10 t^{-1/2}\rceil$. In the $X$ basis use the product over blocks of normalized versions of the following vectors with $\lambda=1/2$
$$
 |\varnothing\rangle-\lambda\sum_{1\le i<j\le l} a_i a_j |i,j\rangle,\qquad
 a_i=\sqrt{2/(l+1)}\sin(\pi i/(l+1)).
$$
The empty set means all plus and the indices indicate minus spins. The squared normalization factor is $D=1+\lambda^2\sum_{i<j}a_i^2 a_j^2\le3/2$. Internal swap cost on bond $i$ is at most $\lambda^2(a_i-a_{i+1})^2/(2D)$ by summing over the position of the other minus spin. The endpoint densities are diagonal in this basis by parity, with minus probabilities at most $\lambda^2 a_i^2/D$. Hence boundary swap costs at most $\lambda^2(a_l^2+a_1^2)/(2D)$ per joined pair of blocks. Including zero endpoints the sum of squared differences is $2(1-\cos(\pi/(l+1)))$, so total swap cost per block is at most $\pi^2/(2(l+1)^2)$.

The $Z_i Z_{i+1}$ expectation on an internal bond is
$$
 \frac{2a_i a_{i+1}}{D}\left(-\lambda+\lambda^2\sum_{j\ne i,i+1} a_j^2\right).
$$
The parentheses are at most $-1/4$. As $\sum a_i a_{i+1}=\cos(\pi/(l+1))$ over internal bonds and the boundary $ZZ$ term has zero expectation, the energy per block is at most $-ct$ for all small $t$. This proves (1).

## 4. A growing-window obstruction

Take any integer $m\ge k\ge3$. On each length-$m$ window put the reduction of the permutation-symmetric Dicke state with exactly $M/2$ down spins on $M=2\lceil m/2\rceil$ sites. All overlaps agree. The measured marginal laws extend to one classical law on the open chain: begin with the first window, then sample the next symbol conditional on the preceding $m-1$ under its target window, using arbitrary rules at zero probabilities. The global reconstruction is Hermitian of trace one, with every window exactly the chosen density by duality. Hence it passes positivity on every subset contained in any window. It need not pass the disconnected tests spanning more than a window.

Each bond has zero $P_i$ and $ZZ$ expectation $-1/(M-1)$ by zero total $Z$. The relaxation therefore gives at most $-(n-1)t/m$. By (2), choose
$$
 t=(1000m)^{-3},\qquad n\ge1000m.
$$
Then $E_k(n,t)\ge-0.276\,n t/m$, whereas the window objective is at most $-0.99\,n t/m$. With $L_H\le(n-1)(1+t)$ this proves the stated lower bound on relative error. In particular, choosing logarithmic window length cannot certify arbitrary inverse-polynomial relative accuracy by this relaxation, even with the joint outcome law supplied by the classical extension. The result leaves open methods retaining nonlocal positivity constraints.

## Reproduction

Run **python -B -I -X utf8 check.py** using the standard library. The [output](check_output.txt) checks finite Gaussian covariance row sums, triple matrices, the variational block and the window inequalities. The tests illustrate the analytic proof. See the [work log](log.md).
