# A momentum-dependent transfer of the H3 stationarity certificates

## 1. A translated tower with flux

Take the Hamiltonian, fixed total numbers and thermodynamic limit of [the H3 density note](../h3next/PROOF.md), at $r=7/8$. Throughout $H$ has nearest-neighbor hopping one and repulsion eight. Let $V=L^2$. The four displacements in the normalized singlet $\Delta_x$ have signs $\eta_{\pm e_1}=1$ and $\eta_{\pm e_2}=-1$. Write
$$
 D_q=V^{-1}\sum_x e^{-iq\cdot x}\Delta_x,\qquad
 A=2\limsup_L\sqrt{\langle D_{q_L}^\dagger D_{q_L}\rangle}.
$$
Pass to a subsequence realizing $A$, with $q_L$ in $[-\pi,\pi]^2$ converging to $q$. Set $a_L=q_L/2,\ a=q/2$. We can assume $A>0$. For local sums use
$$
 T_j=\sum_{x,s}(c^\dagger_{x+e_j,s}c_{xs}+c^\dagger_{xs}c_{x+e_j,s}),
 \qquad
 J_j=\sum_{x,s}(c^\dagger_{x+e_j,s}c_{xs}-c^\dagger_{xs}c_{x+e_j,s}).
$$
Only their commutators with local operators or their expectations per site will be used. Put
$$
 H(a)= 8\sum_x n_{x\uparrow}n_{x\downarrow}
       +\sum_j (-\cos(a_j) T_j+i\sin(a_j) J_j).
$$

Use the normalized tower $D_{q_L}^k\psi$ of [§2 of the H3 density proof](../h3next/PROOF.md), purifying a mixed state when necessary. The phase factors have modulus one. The norm, commutator and Jensen estimates there are uniform in $q_L$. Distinct tower levels have distinct charges. Their superposition has limiting energy density $e(r)$ and density $r$, with mean $\langle D_{q_L}\rangle$ tending to at least $A/2$ after increasing the tower height. Limits are taken first in the volume at each fixed height, then in the height.

Before translation averaging, express the original annihilator at $x$ as $e^{ia_L\cdot x}$ times a new annihilator, a unitary change using representatives in the square. In the new variables the energy is $H(a_L)$ up to seam terms of norm $O(L)$, and the pair observable is the site average of
$$
 D^a_x=\frac{1}{4\sqrt2}\sum_{u=\pm e_1,\pm e_2}\eta_u e^{ia\cdot u}
       (c_{x\uparrow}c_{x+u,\downarrow}-c_{x\downarrow}c_{x+u,\uparrow})
$$
with $a_L$ in place of $a$, up to $O(1/L)$ in norm. This includes odd winding numbers. Averaging and taking local limits gives a translation-invariant even state $\psi$ with $\psi(n_0)=r$, $\psi(h(a))=e(r)$ and $\mathrm{Re}\,\psi(D^a_0)\ge A/2$. Here $h(b)$ denotes a one-site energy density of $H(b)$.

Every translation-invariant state of density $s$ satisfies $\omega(h(b))\ge e(s)$ for any $b$. On open boxes the twist is an exact unitary change of variables preserving number. Apply convexity sector by sector and drop the surface term as in [the density proof](../h3next/PROOF.md). Thus $\psi$ minimizes the grand energy for $H(a)-\mu N$ for each $\mu\in\partial e(r)$. In particular it is stationary for local operators by the local-unitary argument of [Wang, #7079, §1](https://github.com/wjw12/hubbard-2d-certificates/blob/d2e8216be7214436e6b59752c5c8da72d0a76362/H03-pair-order-ceiling/proof.md). That argument averages widely separated conjugates of a local even observable over lattice translations and differentiates the minimum. It works with complex bond coefficients. Odd expectations vanish. We may average $\psi$ over spin rotations at this stage.

The function $b\mapsto\psi(h(b))$ has a minimum at $a$. It is a sum of two first harmonics and a constant. Each harmonic has amplitude at most two since the hopping along one oriented axis has two spin species, with one bond of norm one per site per species at any phase. Therefore
$$
 \psi(h(0))\le e(r)+2\sum_j(1-\cos a_j).
\tag{1}
$$
Also, by translating the reversed bond, the pair expectation in direction $j$ contains only $\cos a_j$. Each $\left|\psi(c_{0\uparrow}c_{u\downarrow})\right|\le 1/2$, because the product maps between orthogonal initial and final occupation spaces. It follows that
$$
 A\le 2\operatorname{Re}\psi(\Delta_0)+\frac{1}{\sqrt2}\sum_j(1-\cos a_j).
\tag{2}
$$

## 2. Separate the stationarity terms

Fix any supporting $\mu$. Symmetrize $\psi$ further by the square group with the compensating charge rotation $c\mapsto i c$ on interchanges of axes, and by complex conjugation, as in #7079. Denote the result by $\phi$. Its untwisted energy is $\psi(h(0))$ and its nearest-neighbor pair expectation $F$ satisfies $\sqrt2 F=\operatorname{Re}\psi(\Delta_0)$. The source inequalities are valid even if $F$ is negative.

We use just the **seven rows** of #7079. Their 19 files contain only plane-wave positivity blocks and stationarity multipliers. The [pinned data and arithmetic assumptions](../h3next/SOURCES.md) apply. No ground-state property of the symmetrized state for the untwisted Hamiltonian is presumed. For each file form the local polynomial $B=\sum_M l_M M$ from the stationarity multipliers. For an interval $[u,v]$, let $B_0,B_m,B_1$ be from the left, middle and right files and $p=(\mu-u)/(v-u)$. The middle polynomial is neutral. Denote quadratic Bernstein interpolation in $p$ by $\mathcal B_p$. With
$$
 B_*=(1-p)B_0+p B_1+2p(1-p)B_m,\qquad K=H(0)-\mu N,
$$
the verified operator reductions in #7079 give
$$
 \lambda F\le \psi(h(0))-\mathcal B_p(c)-\phi([K,B_*]).
\tag{3}
$$
Indeed, the middle reduction subtracts the average endpoint commutators with the two chemical coefficients interchanged and its own neutral commutator. Combining the reductions with Bernstein weights gives the term shown. The prescribed density makes all density offsets zero. The positivity and residual estimates in that source require only the listed symmetries.

For a real source polynomial $B$, average $(B-B^\dagger)/2$ over the compensated square action and the two spin maps consisting of the identity and $c_\uparrow\mapsto c_\downarrow,\ c_\downarrow\mapsto-c_\uparrow$. Write this average as $\bar B$. The skew part takes the real part of the commutator expectation, and $\psi$ already has full spin symmetry. Since $K$ is invariant under these transformations,
$$
 \phi([K,B])=\psi([K,\bar B])
          =\psi([H(0)-H(a),\bar B]).
$$
In the second equality the unsymmetrized spatial state is used, so that its twisted stationarity applies. If the bounds for this file are
$$
 |\psi([J_1,\bar B])|\le j,\qquad |\psi([T_1,\bar B])|\le t,
$$
the same costs work in the second direction by square covariance of $\bar B$ and the state-independent norm estimates below. Complex conjugation is already accounted for by the skew part. Thus use $j\sum_i|\sin a_i|+t\sum_i(1-\cos a_i)$ for the absolute error of this file. Let
$$
 j_*=(1-p)j_0+p j_1+2p(1-p)j_m,\quad
 t_*=(1-p)t_0+p t_1+2p(1-p)t_m.
$$
By the Euclidean triangle bound $\sum_i|\sin a_i|\le |q|/\sqrt2$ and $\sum_i(1-\cos a_i)\le |q|^2/8$. Equations (1)–(3) prove, for any trial energy upper bound $u_z\ge e(z)$,
$$
 A\le\frac{2\sqrt2}{\lambda}
       \left[u_z-\mu(z-r)-\mathcal B_p(c)+
              \frac{|q|}{\sqrt2}j_*+\frac{|q|^2}{8}(2+t_*)\right]
        +\frac{\sqrt2}{16}|q|^2 .
\tag{4}
$$
The use of a trial at density $z$ follows from $e(r)+\mu(z-r)\le u_z$. All coefficients multiplying $|q|$ and its square are nonnegative, so (4) holds with $Q=\limsup_L |q_L|$ throughout.

## 3. Integer bounds for the two commutators

Here we justify [costs.py](costs.py). Write $\gamma_0=c+c^\dagger$ and $\gamma_1=-i(c-c^\dagger)$ for each orbital, with $\gamma_k^*=\gamma_k$ and $\{\gamma_k,\gamma_j\}=2\delta_{kj}$. Products over ordered subsets are denoted by $\gamma_S$. They are unitary. Work modulo translations **only inside a translation-invariant expectation**. Every monomial may be translated separately there, and this procedure commutes with applying a translation-invariant derivation. We do not use a bound on the operator norm of a spatial sum independent of its volume.

### Expansion and covariance

Input multipliers have denominator $2^{\mathrm{bits}}$. The code checks that each word has degree at most six and has equal up and down charges $m$. The signed spin flip and each axis interchange thus contribute $(-1)^m$ apiece, as follows directly by counting down-spin letters and the total charge $2m$. Expand $c=(\gamma_0+i\gamma_1)/2$ and its adjoint, reorder with the Clifford relations, then project onto the skew part. In even grade $d$ the adjoint sign of the product is $(-1)^{d/2}$, so we keep just the imaginary coefficients for $d=4$ and real coefficients for $d=2,6$. The imaginary scalar vanishes because the original polynomial has real coefficients in the creation and annihilation basis. The denominator for the average is $2^{\mathrm{bits}}\cdot64\cdot16$ from the expansion and the 16 images.

The Majorana label $128x+4y+2s+b$ uses spin $s$ and species $b$, each in $\{0,1\}$. Input coordinates lie in $[-6,6]^2$. A hop in the first direction leaves the transverse span at most 12. Translation to any occupied site therefore still allows unambiguous decoding by rounding the first coordinate, then reading the transverse coordinate and label.

For $e=e_1$ direct commutation gives
$$
 [J_1,\gamma_{x,b}]=\gamma_{x+e,b}-\gamma_{x-e,b},\qquad
 [T_1,\gamma_{x,b}]=i(2b-1)(\gamma_{x+e,1-b}+\gamma_{x-e,1-b}).
$$
Spin indices are suppressed. Both coefficient matrices are skew under transposition. Replacing a letter by another already present in the word cancels with the reverse replacement, so only equal-grade terms remain. The archived $t$ cost is the sum of absolute coefficients for the even hopping commutator. For the current the computation checks that only grades four and six survive. In each grade we can drop one overall complex phase.

### Anchoring the current

Consider one resulting homogeneous real form $X=\sum_{|S|=d}c_S\gamma_S$, collected modulo translations. In each word bring each of its $d$ letters in turn to the front, including the permutation sign, and translate that letter to site zero. Grouping by its spin and species $h$ gives four polynomials $Y_h$ in the other $d-1$ letters. Thus
$$
 d\,\psi(X)=\sum_h\psi(\gamma_{0,h}Y_h),\qquad
 |\psi(X)|\le d^{-1}\sum_h\|Y_h\|.
$$
Two identical ordered tails at fixed $h$ would reconstruct the same translated word with the same distinguished letter. Distinct letters of a finite set cannot be related by a nonzero translation preserving that set. The code checks uniqueness at the selected anchor.

All four norms coincide. Averaging makes the polynomial invariant under the signed spin flip, whose square acts trivially on even words. Equality of spin charges gives invariance under $(c_\uparrow,c_\downarrow)\mapsto(i c_\uparrow,-i c_\downarrow)$. Both maps commute with the current and act by signed permutations transitive on the four labels. Bringing a chosen letter to the front is equivariant under these maps up to its sign. Likewise, under reflections of either coordinate the current polynomial maps to itself up to a sign. Reflection about the origin fixes the selected anchor, so the norm of a derivative of $Y_h$ at one site can be used for all independent coordinate sign changes of that site. This justifies the quadrant multiplicities in `cubic`. The state itself need not be reflection invariant.

### Bounds on the anchored forms

For an ordered subset $I$, define $\partial_I Y$ by retaining the terms containing $I$, moving those letters in their internal order to the front with signs, and deleting them. For homogeneous real $Y$ of degree $k$, put $n=\sum_S c_S^2$. For $k=3,5$ respectively the following identities hold:
$$
\begin{aligned}
 Y^\dagger Y &= \sum_i(\partial_iY)^\dagger\partial_iY-2n\,1,\\
 Y^\dagger Y &= \sum_i(\partial_iY)^\dagger\partial_iY
 -2\sum_{|I|=3}(\partial_IY)^\dagger\partial_IY+16n\,1 .
\end{aligned}
$$
Indeed each ordered pair of words with intersection size $l$ enters the sum of size-$a$ derivatives with multiplier $\binom la$, since the common front product cancels against its adjoint. For even $l$ the two orders cancel by anticommutation and reality. For $l=1$ in the cubic case and $l=1,3$ in the quintic case the indicated multiplier is one. On the diagonal the multipliers are $3$ and $5-2\binom53=-15$, giving the displayed corrections.

For the cubic, take the sum of squared norm bounds on its quadratic derivatives, subtract $2n$, and take an upper square root. For the quintic, discard the negative sum of positive operators, bound each quartic derivative $Z$ by $\tfrac14\sum_i\|\partial_i Z\|$ using $4Z=\sum_i\gamma_i\partial_i Z$, and apply the cubic formula to the resulting pair derivatives. In the code, the pair and quadruple tables store $\sum_{S\supseteq I} c_S^2$. These give the cubic squared coefficients and the quadratic row squared lengths, respectively. The sign in a repeated derivative is immaterial for the norm.

For a two-form with antisymmetric coefficient matrix $M$, the bound $\tfrac12\sum_i\sqrt{\sum_j M_{ij}^2}$ follows by the same expansion and the norm of a real linear combination of Majoranas. One may also extract a simple two-form with coefficients $u_i v_j-u_j v_i$ for $i<j$. Its norm equals the Euclidean length of those coefficients by orthogonalizing $u,v$ and using the Clifford relations. Add this norm bound to a bound on the exact remainder. The choices of integer vectors affect only sharpness. All square roots and positive divisions in norm upper bounds round upwards. In each grade the smaller of the sum of absolute coefficients and the anchor estimate $4\|Y_0\|/d$ is valid. This proves the $j$ bound after summing both grades.

## 4. Scalar verification

At $r$ the [supporting-field argument](../h3next/PROOF.md) confines $\mu$ to $[0.444897672,2.662735024]$. Use the three upper bounds at $3/4,7/8,1$ given in [the input list](../h3next/SOURCES.md). Split the field window at all row endpoints and crossings of trial lines. There are eleven pieces. On each piece select one valid row and a trial minimizing the affine energy term at its midpoint. In (4) the current cost has Bernstein coefficients $(j_0,j_m+(j_0+j_1)/2,j_1)$, and likewise for the even hopping cost. The row's right side is quadratic in the field.

Restrict the quadratic by evaluating its symmetric polarization at both repeated endpoints and the mixed endpoint pair. Bound $\sqrt2$ separately in each resulting coefficient, respecting the sign of its multiplier. Ordered coefficient bounds imply a pointwise bound by nonnegativity of the Bernstein basis. For controls $u,v,w$ the exact maximum equals $\max(u,w)$ unless $v>\max(u,w)$, in which case it equals $u+(v-u)^2/(2v-u-w)$. The checker uses rational arithmetic for every comparison.

For each claimed radius the row on each field piece is selected subject to the strict zero-radius inequality with constant $0.218818897$. The same row covers the two radius endpoints. Monotonicity gives the disk bounds, and convexity of (4) in the radius gives the linear bound by the chord on $[0,0.04]$. The finite number of pieces gives uniform strict slack.
