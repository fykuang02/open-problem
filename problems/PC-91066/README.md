# PC-91066 · Existence of the long-chain no-slip to RPY efficiency ratio

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091066/) · [Proposal #9150](https://github.com/OpenRSI-Foundation/physics-commons/issues/9150) · [Record](log.md) · [Test](check.py) · [Output](check_output.txt)

**Proposed partial result.** The ratio has a finite limit. I express it as a quotient of two half-line form norms. I have no rigorous comparison of those norms, so strict inequality and the requested enclosure remain open.

The starting points are the force-coordinate reduction, the RPY predictor theorem and the Stokes Gram representation in [Zhang and Cui's fixed note, §§3–13](https://github.com/DelicateNorman/long-sphere-swimmer/blob/360d3d900b11b1f57db3227845614bd01ae0a958/proof.tex), abbreviated ZC. I give the transfer to exact Stokes mobility below. The idea is to impose no slip by adding a Hilbert space of **zero-resultant** loads at each site. Only the scalar force-force block is long range. This permits differentiation before eliminating the extra loads.

## 1. Inputs and notation

Use axial unit vector $e$, radius $a=1/12$, $\alpha=3a/2$ and unit spacing. Denote the RPY matrix by $A_n$ and exact mobility by $B_n$. For either mobility $M$ at the reference array put $u=M^{-1}\mathbf1$, $D(M)=\mathbf1^Tu$. For zero-sum forces $p,q$ set

$$
 L(p,q)=u^T M'[Mp]q,\qquad K(p,q)=(L(p,q)-L(q,p))/2 .
$$

Then $\eta_n=\|K\|/D(M)$ in the force norm $\|p\|_M^2=p^TMp$. This is ZC §3 with the derivative factor included. Indeed choosing the common displacement so the stroke is $Mp(t)$ with zero force sum gives averaged second-order speed $\langle L(p,\dot p)\rangle/D(M)$ and power $\langle\|\dot p\|_M^2\rangle$. The symmetric part averages out. Subtract the mean of $p$ and apply Wirtinger and Cauchy–Schwarz, attaining equality with a first harmonic from a maximizing pair. See also [Felderhof](https://arxiv.org/abs/1504.05794) and [Wang](https://arxiv.org/abs/1909.12952).

Here are the specific RPY inputs from ZC §§4–9. Write $r_j=\alpha(1/j-1/(216j^3))$ for $j>0$, $r_0=1$. The Toeplitz matrix $A_n=(r_{|i-j|})$ has lower bound $3I/4$ and symbol bounded by $C(1+|\log|\theta||)$ on $0<|\theta|\le\pi$. The predictors

$$
 b^{(n-1)}=A_{n-1}^{-1}(r_1,\ldots,r_{n-1})^T
$$

are nonnegative, of sum below one, and after zero extension converge in $\ell^1$ to $\beta$ of sum one. These are the convex-ratio and prediction lemmas of ZC, equations (2)–(3). Put

$$
 s_{n-1}=1-\sum_{j=1}^{n-1}r_j b^{(n-1)}_j\to s_\infty>0,
 \qquad v_i=1-\sum_{j<i}\beta_j\quad(i\ge1).
$$

Then for $U_n=(A_n^{-1}\mathbf1)_1$,

$$
 U_n\sim(2\alpha s_\infty\log n)^{-1/2},\qquad
 (A_n^{-1}\mathbf1)_i/U_n=v_i+v_{n+1-i}+o(1)
 \tag{1}
$$

uniformly. In particular $v\in c_0$. For orientation, (1) comes from eliminating each end by its predictor, subtracting the two recursions, and taking increments of $D(A_n)\sim n/(2\alpha\log n)$. These increments are $s_{n-1}U_n^2$ and nonincreasing. I use the cited RPY estimates as lemmas. No positivity assumption about the exact towing forces will be used.

## 2. Lifting the rigidity constraints

Use the axisymmetric subspace of the divergence-free homogeneous energy space on $\mathbb R^3$ with $L^6$ fields, norm squared $\int|\nabla v|^2/(6\pi a)$. Rotations about the line leave the data invariant, so uniqueness or averaging permits this restriction. At the origin let $\mathcal H$ be the orthogonal complement of the closed subspace of fields constant throughout the ball. Any such constant is axial. Write $J_i$ for isometric translation of $\mathcal H$ to center $z_i e$. Let $W_i$ represent axial surface averaging on sphere $i$, as given explicitly by the isolated translating-sphere field in ZC §10. With $W p=\sum W_i p_i$, $J h=\sum J_i h_i$, form the block Gram matrix

$$
 \mathcal M_n=\begin{pmatrix}A_n&D_n^*\\D_n&G_n\end{pmatrix},
 \qquad A_n=W^*W,\quad D_n=J^*W,\quad G_n=J^*J .
$$

Here $D_n$ is a coupling block, distinct from the scalar drag $D(M)$. The RPY identity $W^*W=A_n$ follows from the isolated field and the biharmonic sphere mean formula of ZC §11. The no-slip subspace is $\ker J^*$. Projection onto this subspace therefore gives the exact mobility

$$
 B_n=A_n-E_n,\qquad E_n=D_n^*G_n^{-1}D_n,
 \qquad Z_n p=(p,-G_n^{-1}D_n p).
 \tag{2}
$$

In particular $\mathcal M_n Z_n p=(B_n p,0)$. The same identities hold near the reference configuration. We justify the bounds and inversion next.

### Local extension and coercivity

A divergence-free field on the ball of radius $1/3$ about a center can be reproduced modulo a constant on the radius-$a$ ball by a divergence-free field supported in the larger ball, with energy norm at most $C$ times the local gradient norm. Subtract the mean on the larger ball, multiply by a radial cutoff equal to one near the smaller ball, and correct its divergence on the intervening annulus. The divergence there has zero integral by compact support on the larger ball and vanishes on the smaller one. Use the bounded divergence right inverse from mean-zero $L^2$ to $H^1_0$ on this fixed annulus (Bogovskii's lemma, e.g. [Lemma 2.4](https://arxiv.org/pdf/2504.17136#page=7)), and Poincaré. Averaging the correction over axial rotations preserves the estimate for axisymmetric data.

Apply this at site $i$ to $J_i h_i$. Summing the local reproductions gives a test of squared norm $\le C\sum\|h_i\|^2$ by disjoint supports. Its pairing with $Jh$ equals $\sum\|h_i\|^2$ since the difference from each $J_i h_i$ is constant on its own ball. Therefore $G_n\ge c I$. Similarly $B_n\ge c I$ by testing the exact work functional against local divergence-free extensions taking the prescribed values $p_i e$ on the balls. These extensions use a cutoff and the same annulus correction without subtracting the constant and cost at most $C\sum p_i^2$ in squared norm.

### Uniform spatial bounds including derivatives

For $h\in\mathcal H$ the energy pairing with a divergence-free test $\phi$ is bounded by $C\|h\|\|\nabla\phi\|_{L^2(B_{1/3})}$ by the local extension. This also holds without axisymmetry of $\phi$ by rotation averaging. Consequently the pairing has a representation $\int S_h:\nabla\phi$ with $S_h$ supported in the radius-$1/3$ ball, $\|S_h\|_2\le C\|h\|$, by Riesz on the closure of the restricted gradients. Use the canonical representative there and translate it at every site. In particular no monopole term occurs.

Off that support the field is the contraction of this stress with the first derivative of the free Stokes tensor, up to the fixed normalization. To see this, the weak equation on solenoidal tests determines its Fourier transform away from zero by applying the transverse projection $I-\xi\xi^T/|\xi|^2$ and dividing by $|\xi|^2$ to the source $-\operatorname{div} S_h$, times $6\pi a$. The resulting field has square-integrable gradient by Plancherel and an $L^6$ representative by Sobolev, so the polynomial ambiguity vanishes. The inverse kernel before differentiating is proportional to $I/|x|+xx^T/|x|^3$, as follows from the Laplace and biharmonic fundamental solutions. Differentiating under this compactly supported integral away from the ball bounds every spatial derivative of order $k$ by $C_k\|h\||x|^{-2-k}$ at distances at least $1/2$.

Pairing at another site with a surface average or with a second compact stress thus yields for $i\ne j$, $\partial$ denoting differentiation in the signed separation,

$$
 \|\partial^k (D_n)_{ij}\|\le C_k |i-j|^{-2-k},\qquad
 \|\partial^k (G_n)_{ij}\|\le C_k |i-j|^{-3-k}.
 \tag{3}
$$

The double-stress formula uses second derivatives of the free tensor on separated supports. These estimates are uniform for all configurations in a small fixed neighborhood of unit spacing and imply operator-norm differentiability of the blocks at each finite $n$. The diagonal blocks are constant. Since the derivatives of the eliminated coordinates pair with a zero auxiliary component, (2) gives

$$
 u^TB_n'[x]q=(Z_nu)^T\mathcal M_n'[x](Z_n q).
 \tag{4}
$$

Inner products on the Hilbert entries are understood. This identity includes the derivative of the moving rigidity constraint.

## 3. Inverses and the end force

Call a matrix summably dominated if the sequence of supremum block norms on its diagonals belongs to $\ell^1(\mathbb Z)$. I use the operator-valued Wiener lemma for this algebra ([§5 here](https://arxiv.org/pdf/2407.16416#page=23)). It is inverse closed on $\ell^2$ for a fixed Hilbert fiber. One proof conjugates by diagonal modulations and applies the Banach-algebra Wiener lemma to the resulting absolutely convergent operator Fourier series. A half-line follows by adjoining an identity on its complement. Such inverses act also on bounded sequences, since all row products converge absolutely. The real spaces may be complexified.

By (3) and coercivity the $G_n^{-1}$ have a **common** summable diagonal majorant. Apply the lemma once to the direct sum of all $G_n$ on disjoint consecutive intervals on the integer line, with the identity elsewhere. The full and half-line versions of $G$ are likewise invertible. Viewed from an end, or from any site receding from both ends, the inverse blocks converge locally in operator norm to the corresponding half-line or whole-line entries. Indeed approximate the reciprocal uniformly by a polynomial on the common spectral interval, then truncate the original matrix in distance using (3). For a fixed polynomial in the band truncation local convergence is exact eventually. Thus $D_n,E_n,G_n^{-1}D_n$ have summable majorants and the same local convergence property.

For $C_n=A_n^{-1}$ we require a little more care. Write $h=(1,-b^{(n-1)})$ indexed from zero and $\tilde h=(0,h_{n-1},\ldots,h_1)$. Let $T(h)$ be the lower triangular Toeplitz matrix with first column $h$. Then

$$
 s_{n-1} C_n=T(h)T(h)^*-T(\tilde h)T(\tilde h)^* .
 \tag{5}
$$

For example, compare the trailing and leading $(n-1)$-blocks of $C_n$ by eliminating the left and right sites in turn. Their difference is the difference of the two outer products of the predictor and its reversal divided by $s_{n-1}$. Iteration on diagonals with first column $h/s_{n-1}$ gives (5).

The rows of $C_n$ have uniformly bounded absolute sums, with tails at distances above $m$ tending uniformly to zero as $m\to\infty$. Indeed each product on the right has diagonals bounded by the autocorrelation of the absolute generating coefficients. The sum of its distant diagonals is bounded by $2\|h\|_1\sum_{j\ge m}|h_j|$ for the first product, with the same bound for the second by reversal of the noninitial coefficients. Use the $\ell^1$ convergence in §1. Near a fixed left end the reversed term vanishes locally, and the first product tends to the half-line triangular product generated by $(1,-\beta)$. Deep in the interior the first product tends to the full autocorrelation and the reversed term again vanishes by the growing right clearance. The reflected end has the reflected limit. Each limiting matrix $C$ is summably dominated, even though a single majorant for the whole finite family is not needed.

Consider

$$
 H_n=I-C_n E_n,\qquad H_n^{-1}=I+B_n^{-1}E_n .
$$

Its inverse is uniformly bounded on $\ell^2$ by (2)–(3) and coercivity. In every local limit the corresponding $H=I-CE$ is invertible on $\ell^2$. Indeed, the lower norm bounds for $H_n$ and its adjoint pass to finite vectors, since local convergence with uniformly summable row and column tails gives convergence on these vectors in $\ell^2$. Apply density to both bounds to get closed range and surjectivity. By the Wiener lemma each limiting $H$ is also invertible on $\ell^\infty$ and preserves $c_0$ in both directions.

In fact $\sup_n\|H_n^{-1}\|_{\infty\to\infty}<\infty$. Otherwise take vectors of sup norm one with $H_n p_n\to0$ uniformly and recenter at a maximizing site. Extract a bounded pointwise limit along a subsequence. The view is either a half-line at finite distance from one end or the whole line. The uniform row tails allow passage to the limit in every equation, giving a nonzero bounded null vector of an invertible limiting matrix, impossible.

Let $H_+$ denote the left half-line limit and $w=H_+^{-1}v\in c_0$. The exact towing force satisfies

$$
 (B_n^{-1}\mathbf1)_i/U_n=w_i+w_{n+1-i}+o(1)
 \tag{6}
$$

uniformly. Indeed its normalized equation is $H_n p_n=A_n^{-1}\mathbf1/U_n$. Use the just-proved bound and the same recentering argument. At the left the unique bounded solution is $w$, at the right its reflection by symmetry, and in the bulk it is zero by (1). The exact drag satisfies $D(B_n)\sim n/(2\alpha\log n)$ by ZC §13. Alternatively $\|A_n^{-1}\mathbf1\|_2=O(\sqrt n/\log n)$ by the harmonic row sums, the same holds for $B_n^{-1}\mathbf1$ by bounded $H_n^{-1}$, and the drag difference is their pairing through $E_n$.

## 4. The limiting form and its norm

Complete the finitely supported scalar sequences on the half-line in the $A$ form norm and use the ordinary $\ell^2$ norm for the auxiliary sequences. On their direct sum use the full Gram norm of $\mathcal M$. This is an equivalent Hilbert norm. Indeed square completion gives the bounded coercive auxiliary term and the Schur form $B=A-D^*G^{-1}D$. On finite scalar vectors $B\ge cI$ by the finite estimates and local convergence of the correction. Thus $\langle p,Ap\rangle\le C\langle p,Bp\rangle$ since the correction is bounded. The same estimates hold uniformly in finite arrays. Write $Zp=(p,-G^{-1}Dp)$ and use the norm $\|p\|_B=\|Zp\|_{\mathcal M}$.

For $x_i=(\mathcal M Zp)_{i,\mathrm{scalar}}$ interpreted by coordinate pairings, put

$$
 L_+(p,q)=\langle Zw,\mathcal M'[x]Zq\rangle,\qquad
 K_+=(L_+-L_+^T)/2.
$$

Here $Zw$ denotes the bounded sequence given by the formula for $Z$ on $c_0$, without any energy membership requirement. The derivative entries are separation derivatives times $x_i-x_j$. This series converges absolutely. In fact for finite or half-line sequences

$$
 \|(x_{j+k}-x_j)_j\|_2\le C\sqrt{1+\log(1+|k|)}\,\|p\|_B .
$$

Restrict to pairs with both indices present. For the scalar Toeplitz part, extend by zero, use the Fourier symbol bound of §1 and $|1-e^{ik\theta}|\le\min(2,|k\theta|)$ as in ZC §8. For the remaining part use boundedness on $\ell^2$. Apply Cauchy–Schwarz to the difference sequence and the shifted $Zq$, then sum the bound in $k$ against $C|k|^{-2}$ by (3) and the RPY derivative. This bounds $L_+$ by $C\|Zw\|_\infty\|p\|_B\|q\|_B$. In particular truncating the left sequence to finitely many sites costs an error tending to zero, since $Zw\in c_0$. Truncating the separation also costs uniformly little. The resulting forms are finite rank because their velocity differences and pairings with fixed auxiliary vectors are scalar linear functionals. The limiting form is compact.

Let $K_n$ use the unnormalized exact towing force as in §1. I claim

$$
 \|K_n\|/U_n\longrightarrow \|K_+\|.
 \tag{7}
$$

For the upper bound choose maximizing unit pairs and lift them by $Z_n$. After taking a subsequence their zero extensions converge weakly in the full half-line Hilbert space viewed from the left, and likewise after reflection viewed from the right. The finite full Gram norm is the restriction of this same space's norm, since the uneliminated blocks are translation invariant. Reflection acts by reversing indices and a fixed isometry in the auxiliary fiber. Explicitly apply spatial reflection reversing the axis to vector fields and multiply the velocity by minus one so an axial force retains its scalar sign. This conjugates the Gram matrices at reflected configurations and reverses the sign of their derivatives under index reversal of the displacement vector.

For each of the two lifted sequences the squared norms of its left and right limits sum to at most one. Test against a finite vector at either end and use that the two embedded tests become orthogonal in the limit by spatial decay of every Gram entry. The squared norm bound follows by taking the supremum over such test pairs. Each weak limit is of the form $Zp$, because the pairings with all pure auxiliary finite tests are zero before passage to the limit. The left scalar velocities converge coordinatewise by the Gram pairing, as do the right ones in the reflected view.

The normalized lifted towing sequence $Z_n B_n^{-1}\mathbf1/U_n$ converges strongly at each end coordinate, with uniformly small interior, by (6) and the summable majorants and local convergence from §3. The two truncations just described therefore pass the forms to a difference of the left and right limiting forms on those weak limits. Cauchy–Schwarz over the two ends and the squared norm bounds give the upper bound $\|K_+\|$.

Conversely finite zero-sum scalar vectors are dense in the half-line energy space. Cancel a fixed sum by spreading it uniformly over $m$ extra sites at squared cost $O(\log m/m)$ in $A$, hence also in $B$. For a fixed such pair embedded on the left, norms converge by (2) and local convergence, and the right contribution vanishes since their lifts have vanishing entries there and the derivative can be truncated in separation. The same truncations give convergence to the left form. Taking the supremum proves (7).

Finally, for the pair model use the same definitions with no auxiliary coordinates and $w=v$, giving a half-line skew form $K_+^{\rm RPY}$ of positive norm by ZC §§8–9. The two models share the leading drag and the same normalization $U_n$. Thus

$$
 \lim_{n\to\infty}\frac{\eta_n(B_n)}{\eta_n(A_n)}
 =\frac{\|K_+\|}{\|K_+^{\rm RPY}\|}\in[0,\infty).
$$

This is an existence result. The two half-line operators still have to be compared with a certified tolerance to settle the rest of the question.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
