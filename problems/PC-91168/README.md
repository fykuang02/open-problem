# PC-91168 · From a triplet to a singlet on the ferromagnetic ring

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091168/) · [Proposal #10307](https://github.com/OpenRSI-Foundation/physics-commons/issues/10307) · [Work log](log.md) · [Checks](check.py) · [Output](check_output.txt)

## Result

Write $P_j=1/4-\mathbf S_j\cdot\mathbf S_{j+1}$ for the bond singlet projection, $H=\sum_j P_j$, and $E_s$ for the lowest energy of **total** spin $s$. For even $L\to\infty$ I obtain

$$
 -C L^{-13/6}\ \le\ E_1-E_0
 \ \le\ (8\pi^2+o(1)) L^{-3}.                                      \tag{1}
$$

The left side is the contribution here. The right side is taken from [Zhang and Cui, §§10–11](https://github.com/DelicateNorman/ferromagnetic-ring-order/blob/9dea370788675a20923bc86a5a16dfb33c418483/proof.md), whose direct lower comparison gives $-O(L^{-4/3})$. This is a partial result on [Heson, Starr and Thornton, Conjecture 2.1](https://arxiv.org/abs/2307.12773). It neither proves strict positivity nor extends the table of certified finite rings. See also [the short-cycle study](https://arxiv.org/abs/1107.1266) and [the Bloch-wall picture](https://arxiv.org/abs/cond-mat/0005397).

We test three contractions of a lowest triplet. Two use first harmonics, the third their vector product. The third prevents the test from losing a polarization normal to the spin plane. A square completion identifies the small singlet component of each bond with the discrete derivative of the first harmonic in mean square. This cancels the leading contribution to the energy of the contractions.

## 1. Inputs and notation

Put $\theta=2\pi/L$, $\delta=L^{-1/3}$ and $\rho=\sqrt\delta$. Write $\psi$ for any unit vector in a fixed lowest triplet copy. For $M=L^{-1}\sum_j e^{i\theta j}\mathbf S_j$ set $c_1=\sum_a\|M^a\psi\|^2$. The inputs from §§3–8 of the [proposal proof](https://github.com/DelicateNorman/ferromagnetic-ring-order/blob/9dea370788675a20923bc86a5a16dfb33c418483/proof.md) are

$$
 LE_1=\pi^2/2+O(\delta),\qquad c_1=1/8+O(\delta).                    \tag{2}
$$

In particular these are triplet estimates. The upper estimate in §8 with two auxiliary spins gives $LE_1\le\pi^2/2+O(L^{-1/2})$. In §§4–5 the zero mode is $2/L^2$. Averaging the spin correlations by the random-walk kernel at times $L^{4/3},L^{5/3}$ gives the lower bound $LE_1\ge 2\pi^2(1/4-2/L^2)+6\pi^2 M_{\rm tail}-O(\delta)$, with $M_{\rm tail}$ the nonnegative heat-weighted tail excluding $0,\pm1$ at the shorter time. The shorter-time sum is $1/4+O(\delta^2)$ and hence (2) follows. No translation eigenvalue is needed. We use the cited arguments as mathematical inputs independently of the finite-size certificates.

Define Hermitian vector operators
$$
 X=\frac4L\sum_j\cos(\theta j)\mathbf S_j,\quad
 Y=\frac4L\sum_j\sin(\theta j)\mathbf S_j,\quad
 U_j=\tfrac12(X\cos(\theta j)+Y\sin(\theta j)),\quad
 b_j=L(U_j-U_{j+1}).
$$
Thus $U$ is the orthogonal first-harmonic projection of the site array. The entries of $X,Y,U_j,b_j$ are uniformly bounded. Commutators between two such entries, or between one entry and a single spin, have norm $O(1/L)$ by the site commutation relations. A test vector is a bounded-degree polynomial in $X,Y$ with uniformly bounded coefficients applied to any member of the triplet as above. Finite sums with a bounded number of terms are allowed. Estimates are uniform with these bounds fixed.

For sites at distance $d$, the transposition $\tau$ satisfies
$$
 \frac1L\sum_j\|(\tau_{j,j+d}-I)\psi\|^2
 \le 4d^2 E_1/L .
$$
Indeed $I-\tau=2P$ for the corresponding pair and the path inequality of §3 of the proposal bounds that pair projection by $d$ times the sum along the path. The same root-mean-square estimate $O(d/L)$ holds on tests since swapping coefficients of $X,Y$ changes them in norm by $O(d/L^2)$. In particular $\|[P_j,F]\|=O(L^{-2})$ for any test polynomial $F$.

## 2. The first harmonics give a frame

Write $\mathrm{av}$ for the average over $j$, and set $\ell=\lfloor\sqrt L\rfloor$, $A_j=\ell^{-1}\sum_{s=0}^{\ell-1}\mathbf S_{j+s}$. The total spin bound on a block gives
$$
 A_j^2\le 1/4+1/(2\ell).
$$
On $\psi$ the averaged expectation is at least $1/4-O(\ell^2/L^2)$ by the pair estimate. Here a vector square sums over components. Thus $\mathrm{av}\|(A_j^2-1/4)\psi\|^2=O(\ell^{-1}+\ell^2/L^2)$ by bounding the square of the positive deficit from the upper bound by a constant times the deficit.

Projection gives $\mathrm{av}\langle U_j^2\rangle=2c_1$, where brackets denote expectation in $\psi$. Replacing $A_j$ by $\mathbf S_j$ in $\mathrm{av}\langle A_j\cdot U_j\rangle$ costs $O(\ell/L)$ by shifting the index on $U$. The replaced value is $2c_1$. Consequently
$$
 \mathrm{av}\|(A_j-U_j)\psi\|^2=O(\delta).
$$
This extends to tests by commuting through their bounded factors. Componentwise $A_j^a$ commutes with $U_j^a$, so also $\mathrm{av}\|(U_j^2-1/4)\psi\|^2=O(\delta)$. Taking the constant, cosine and sine coefficients at harmonics zero and two gives
$$
 \|(X^2-1)\psi\|+\|(Y^2-1)\psi\|+\|(X\cdot Y)\psi\|=O(\rho).          \tag{3}
$$
The same bounds hold on tests. Write $Z=X\times Y$ in that order. Since entries commute up to $O(L^{-1})$, (3) gives
$$
 \left\|\left(\sum_{V=X,Y,Z} V^{a\dagger} V^b-\delta_{ab}I\right)\psi\right\|
       = O(\rho).                                                    \tag{4}
$$
For clarity, the commuting polynomial identity for $zz^T$ with $z=x\times y$ is
$(x^2y^2-(x\cdot y)^2)I-y^2xx^T-x^2yy^T+(x\cdot y)(xy^T+yx^T)$.
Reordering its fixed number of factors costs $O(L^{-1})$.

## 3. Replacing a pair in averaged matrix elements

For tests $\phi,\eta$, components $a,b$ and any uniformly bounded scalar weights $w_j$,
$$
 \mathrm{av}\,w_j\langle\phi,S_j^a S_{j+1}^b\eta\rangle
   = \mathrm{av}\,w_j\langle\phi,A_j^a A_j^b\eta\rangle+O(L^{-1/2}).   \tag{5}
$$
For fixed distinct offsets in the block choose a permutation carrying $(j,j+1)$ to that ordered pair using at most two transpositions within the block. Its difference from identity on either test has mean norm $O(\ell/L)$ by the preceding estimate and telescoping unitaries. Conjugate both sides of the matrix element and average over offset pairs. Equal offsets cost $O(1/\ell)$. The one-site version holds as well. Indices on tests may occur through factors $b_j,U_j$ since these expand in a fixed number of bounded scalar coefficients times fixed polynomials. The transposition acts on the states, leaving the scalar weights untouched.

Put $D_j=\mathbf S_j-\mathbf S_{j+1}$, $T_j=\mathbf S_j+\mathbf S_{j+1}$. The two-spin identities are
$$
 \begin{aligned}
 P_jD_j^a+D_j^aP_j&=D_j^a,\\
 D_j^aP_j D_j^b
 &=\delta_{ab}(1/2-P_j)
  - S_j^a S_{j+1}^b-S_j^b S_{j+1}^a
   +\tfrac i2\sum_c\epsilon_{abc} T_j^c .
 \end{aligned}                                                       \tag{6}
$$
Indeed $D$ changes swap parity and $P D^a D^b P=\delta_{ab}P$. Expand $D^aD^b$ using the spin-half product. In the sense of (5) we can therefore replace $D_j^aP_jD_j^b$ by
$$
 \delta_{ab}/2-A_j^aA_j^b-A_j^bA_j^a
       +i\sum_c\epsilon_{abc}A_j^c
$$
with error $O(L^{-1/2})$, since the bond projection on tests has mean norm $O(1/L)$. Replacing $A$ further by $U$ costs $O(\rho)$ in matrix elements. We initially keep $A$ for a sharper one-sided estimate.

## 4. A square with a small residual

Let $R_j=L P_j-P_jD_j\cdot b_j$ and $B=\mathrm{av}\langle b_j^2\rangle$. First-harmonic projection commutes with the discrete difference, so
$$
 L\,\mathrm{av}\, D_j\cdot b_j=\mathrm{av}\, b_j^2,\quad
 B=2L^2|1-e^{i\theta}|^2c_1=\pi^2+O(\delta).
$$
The first identity is operator-valued, with the indicated ordering. In the cross term of $\mathrm{av}\|R_j\psi\|^2$ we use $\{P,D\}=D$. Moving $b_j^a$ past $P_j$ costs $O(L^{-2})$, and it commutes with $D_j^a$. Thus
$$
 2L\,\mathrm{Re}\,\mathrm{av}\langle\psi,P_jD_j\cdot b_j\psi\rangle
   = B+O(L^{-1}).
$$
For the last square use (5)–(6) with $b_j^a$ on the left and $b_j^b$ on the right. The antisymmetric term cancels up to $O(1/L)$ by commuting the $b$ factors together. The two quadratic terms sum to $-2\,\mathrm{av}\|(A_j\cdot b_j)\psi\|^2$ up to $O(1/\ell)$ since $\|[A_j^a,A_j^b]\|=O(1/\ell)$. In particular
$$
 \mathrm{av}\|P_jD_j\cdot b_j\psi\|^2\le B/2+O(L^{-1/2}).
$$
Combining the terms gives
$$
 \mathrm{av}\|R_j\psi\|^2\le LE_1-B/2+O(L^{-1/2})=O(\delta).         \tag{7}
$$
For a test polynomial $F$, $\|[R_j,F]\|=O(1/L)$ by the coefficient and commutator bounds in §1. Hence (7) holds with any test vector in place of $\psi$. The rate uses the sign of the block square. Simply replacing $A$ by $U$ before this step would lose precision.

## 5. Canceling the leading commutator

Let $V^a=L^{-1}\sum_j f_j S_j^a$ be a component of $X$ or $Y$, and $g_j=L(f_j-f_{j+1})$. By (6),
$$
 L^2[H,V^a]=\sum_j g_j(D_j^a/2-D_j^aP_j).
$$
Test this between $\phi,\eta$ as in §3. The first sum is exactly $\mathrm{av}\,g_j b_j^a/2$ by projection. In the second use $L P_j\eta=P_jD_j\cdot b_j\eta+R_j\eta$. The averaged residual costs $O(\rho)$ by (7). Applying (5)–(6), now with $A$ replaced by $U$, cancels the first sum. Up to $O(\rho)$ the remaining matrix element is that of
$$
 \mathrm{av}\, g_j\sum_b\left[
   U_j^a U_j^b+U_j^b U_j^a-i\sum_c\epsilon_{abc} U_j^c
 \right] b_j^b .
$$
The quadratic terms cost $O(\rho)$: commute to $2U_j^a(U_j\cdot b_j)$ and apply (3). In detail, replacing $X^2,Y^2$ by one and $X\cdot Y,Y\cdot X$ by zero in $U_j\cdot b_j$ gives $L(1-\cos\theta)/4=O(1/L)$. The antisymmetric term averages to zero exactly. Each of $g,U,b$ changes sign under $j\mapsto j+L/2$. We conclude
$$
 |\langle\phi,[H,V^a]\eta\rangle|\le C L^{-2}\rho .                  \tag{8}
$$
This is a matrix-element estimate. The product rule extends it to $Z$ because the extra factors can be absorbed into tests on either side. No commutation of a test through the scaled commutator is required.

## 6. Singlet test

Choose an orthonormal Cartesian basis $\psi_a$ of the triplet copy transforming by the real vector representation. Each
$$
 \chi_V=\sum_a V^a\psi_a,\qquad V=X,Y,Z,
$$
is invariant under simultaneous spin rotations since $V$ is a vector operator. The cross product transforms covariantly with the given order of its factors. By (4), $\sum_V\|\chi_V\|^2=3+O(\rho)$. On the other hand (8) gives
$$
 \sum_V\langle\chi_V,(H-E_1)\chi_V\rangle
 =\sum_{V,a,b}\langle V^a\psi_a,[H,V^b]\psi_b\rangle
 =O(L^{-2}\rho).
$$
Bounding the left side below by $(E_0-E_1)\sum_V\|\chi_V\|^2$ proves (1). There is no assumption about which momentum minimizes the triplet.

## Verification and limits

Run `python -B -I -X utf8 check.py` with Python 3 in this directory. The standard-library checks cover (6) in exact arithmetic, the frame polynomial and the discrete normalizations and cancellations on finite rings. They do not certify the asymptotic inequalities. No official checker is supplied. The estimate still allows negative splittings on a scale larger than $L^{-3}$, and (7) alone supplies no sign for the residual contribution.
