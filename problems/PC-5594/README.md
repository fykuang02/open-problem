# A single driven qubit can fail the GKSL test at fourth order

Partial follow-up for [PC-5594](https://openrsi.foundation/openrsi-physics/commons/p/PC-005594/). [Qian, #6582](https://github.com/OpenRSI-Foundation/physics-commons/issues/6582) has already answered the universal question negatively with a five-level, two-jump example violating even positivity at third order. The issue addressed here is the qubit case suggested on the problem card. In this dimension third-order failure is impossible, while fourth order suffices, even with **one jump and a monochromatic drive**. The resulting semigroup can be positive while failing complete positivity.

Let $\epsilon=1/\omega$, $\theta=\omega t$. All results use both exact gauges of the question. In the Pauli convention of Section 1 the following statements hold.

* For any fixed smooth driven qubit in the problem, the smallest eigenvalue of the effective Kossakowski matrix is at least $-O(\epsilon^4)$.
* Take the sole jump $J=aX+i bY$ and $H(\theta)=-h\cos(\theta)X/2$, with $a,b,h>0$. The effective generator fails to be GKSL for all sufficiently large $\omega$ **if and only if**
$$
 b>a,\qquad h^2<64 b^2(b^2-a^2).
 \tag{1}
$$
In the rest of this family the generator is GKSL at all sufficiently large frequencies, including at equality. For $(a,b,h)=(1,2,1)$ the lowest eigenvalue is $-(767/40)\epsilon^4+O(\epsilon^6)$. The parameters stay fixed while frequency increases.
* Even in (1), the effective generator generates a positive trace-preserving semigroup at sufficiently high frequencies. The negative direction requires the complete-positivity test.

## 1. Normalizations and the exact gauge

Write $\sigma=(X,Y,Z)$ for the usual Pauli matrices. For jump vectors $\ell$ with jumps $\ell\cdot\sigma$ the dissipative matrix is $C=\sum\ell\ell^\dagger$, with dissipator
$$
 \sum C_{jk}\left(\sigma_j\rho\sigma_k-\tfrac12\{\sigma_k\sigma_j,\rho\}\right).
$$
Identity parts of jumps can be moved into a Hamiltonian term when decomposing a superoperator. This convention does not change which Hamiltonian is used for the initial rotation. On Bloch vectors the affine generator $\dot r=A r+c$ is represented by a four-by-four matrix with blocks $A,c$ in its top row and a zero bottom row. Its canonical dissipative matrix is
$$
 C(M)=(A+A^T-\operatorname{tr}(A)I+i[c]_\times)/4,\qquad [c]_\times v=c\times v .
 \tag{2}
$$
Pauli multiplication verifies the formula. The real skew part of $A$ generates Hamiltonian motion. The GKSL criterion is $C(M)\succeq0$.

After removing the closed-system periodic micromotion, let the generator be $L(\theta)=D_0+\epsilon L_1+\epsilon^2 L_2+\cdots$. Use $\langle\cdot\rangle$ for the phase average. Its only oscillation is conjugation of the fixed dissipator by the unitary rotation. Thus $D_0$ is constant, $L_1-\langle L_1\rangle$ is the first-order action of a zero-mean infinitesimal rotation, and $\langle L_1\rangle$ is Hamiltonian.

For clarity, ordinary analytic perturbation is justified here. In phase time the propagator obeys $U'=\epsilon L U$ and is analytic in $\epsilon$ by the simplex series. At one period its principal log divided by $2\pi\epsilon$ has a removable singularity and gives the stroboscopic generator. The corresponding periodic part $P_0$ tends to the identity. Solve $\langle\log(P_0 e^B)\rangle=0$ for a constant $B$ by the analytic implicit-function theorem, since the derivative in $B$ at the origin is the identity. This conjugates the generator by $e^{-B}$. Apply the procedure first on the unitary group for the closed Hamiltonian problem and then on the group of invertible trace- and Hermiticity-preserving maps, allowing nonpositive maps. This gives analytic gauges and analytic remainders in finite dimension. The constant conjugations and logarithms stay in the stated groups and their Lie algebras by local uniqueness.

For $S=\log P$ in the second gauge, $P'=\epsilon(LP-PK)$ gives
$$
 S'=\epsilon\left(L-K-\tfrac12[S,L+K]
 +\tfrac1{12}[S,[S,L-K]]+\cdots\right),\qquad \langle S\rangle=0.
$$
This follows by differentiating the exponential and inverting its series. The order-zero generator is constant, so $S=O(\epsilon^2)$. Let $\partial^{-1}$ mean the zero-mean periodic primitive, acting on centered inputs. Through degree four the needed coefficients are
$$
\begin{aligned}
 S_2&=\partial^{-1}(L_1-\langle L_1\rangle),\\
 S_3&=\partial^{-1}(L_2-\langle L_2\rangle-[S_2,D_0]),\\
 K&=\langle L\rangle-\tfrac{\epsilon^3}2\langle[S_2,L_1]\rangle
 -\tfrac{\epsilon^4}2\langle[S_3,L_1]+[S_2,L_2]\rangle+O(\epsilon^5).
\end{aligned}\tag{3}
$$
Only nonconstant parts contribute to the averaged commutators.

## 2. Why no cubic qubit example exists

Fix the span $E$ over $\mathbb C$ of the traceless jump vectors. The rotated jumps are $\ell+\epsilon u(\theta)\times\ell+O(\epsilon^2)$ for a real zero-mean vector $u$ independent of the jump. Form
$$
 B=\operatorname{span}\{u(\theta)\times\ell:\ell\in E,\ \theta\in[0,2\pi]\},\qquad
 W=(E+B)^\perp .
$$
By (3), $C(K)$ has no linear term. On $E^\perp$ the quadratic form at degree two is the sum of the averaged squared projections onto the tangent vectors, strictly positive off its kernel $W$. On $W$ the compression of $C(\langle L\rangle)$ starts at degree four, by the squared jump formula.

We show the cubic commutator of (3) also vanishes upon compression to $W$. Assume $W\ne0$. Hamiltonian pieces can be ignored in this calculation. Two Hamiltonian pieces commute to a Hamiltonian. Commuting a Hamiltonian with a first-order dissipative tangent gives a rotation derivative of its matrix $C_1$, thus a commutator with a skew rotation. Since $C_1 W=0$, its compression is zero. This includes oscillating coherent terms induced by traces of jumps.

If $\dim E=0$ there is no dissipative part. For $\dim E=2$ all rotations $[u]_\times$ must preserve $E$. Two independent axes would generate all three infinitesimal rotations, which have no common complex invariant plane. Indeed the orthogonal line would then be invariant too, impossible since the three commutators would act as zero on that line and hence all three rotations would annihilate it. Thus the dissipative tangents are proportional, making their brackets zero.

For $\dim E=1$ absorb the combined weights into one jump. By a phase and a real spatial rotation write $\ell=(a,ib,0)$ with $a>0$ and $b\ge0$ (orthogonalize its real and imaginary parts by the phase). If $b=0$ the tangents span at most one direction when $W\ne0$, because the vectors $u\times\ell$ all lie in $E^\perp$. For $b>0$, if $a=b$ the axial rotation around $z$ changes only the phase of $\ell$. If $a\ne b$ and there are two independent axes, then
$$
 \det(\ell,u\times\ell,v\times\ell)=(\ell\cdot\ell)\det(\ell,u,v)=0
$$
with the bilinear dot product. Therefore the axes span the $xy$ plane, since their real plane must contain both real and imaginary parts of $\ell$. In every case requiring a bracket of independent tangents it now suffices to use the $x,y$ rotations. The unrotated affine data are
$$
 A=\operatorname{diag}(-2b^2,-2a^2,-2(a^2+b^2)),\qquad c=4ab\,e_z.
$$
The two derivatives have real symmetric linear parts supported on $yz,zy$ and $xz,zx$ respectively, with offsets parallel to $y$ and $x$ respectively. Their commutator has skew linear part and zero offset. Its dissipative matrix is zero. This proves the assertion about the cubic term by bilinearity.

Eliminating the strictly positive $E$ block by a Schur complement changes the remaining matrix only at order four, since the cross block is $O(\epsilon^2)$. On $E^\perp\ominus W$ the leading block is positive of order two and its coupling to $W$ is $O(\epsilon^3)$. A second elimination hence costs $O(\epsilon^4)$. Both elimination factors stay bounded. This proves the universal lower bound, including when one or both eliminating blocks are empty.

## 3. Waveform criterion

More generally take $H=-f'(\theta)X/2$ for a real smooth nonconstant zero-mean $f$, and $a,b>0$. Its closed propagator has trivial one-period evolution and its exact zero-mean-log micromotion is $\exp(i\epsilon f X/2)$. The transformed generator is therefore
$$
 L=e^{\epsilon f F}D e^{-\epsilon f F},\qquad
 F=\operatorname{diag}([e_x]_\times,0),
$$
where $D$ has the affine data above. Put $V=[F,D]$, $T=[F,V]$, $g=\partial^{-1}f$. From (3) the cubic term beyond the average is zero, and the quartic difference is
$$
 K-\langle L\rangle=\epsilon^4\left(
 \tfrac12\langle g^2\rangle[V,[V,D]]
 -\tfrac12\langle gf^2\rangle[V,T]\right)+O(\epsilon^5).
 \tag{4}
$$
For example $S_2=gV$ and $S_3=\partial^{-1}(f^2-\langle f^2\rangle)T/2-(\partial^{-1}g)[V,D]$. Integration by parts gives (4).

Write $n=(b,-ia,0)$ and $d=a^2+b^2$. The orthogonal directions $\ell,e_z,n$ start at orders zero, two and four. Specifically,
$$
 n^\dagger C([V,T])n=0,\qquad
 n^\dagger C([V,[V,D]])n=8a^2 b^4(a^2-b^2).
$$
To check the sign directly, $V$ has entries $A_{yz}=A_{zy}=2b^2$ and $c_y=-4ab$. The double commutator has diagonal $(0,16b^6,-16b^6)$ and offset $-16ab^3(a^2-2b^2)e_z$.

For the averaged part use the exact jump $(a,ib\cos(\epsilon f),ib\sin(\epsilon f))$. In coordinates $n/\sqrt d,e_z$, projections onto this jump give, up to a common conjugation convention for taking the inner product, $ab\epsilon^2 f^2/(2\sqrt d)+O(\epsilon^4)$ and $ib\epsilon f+O(\epsilon^3)$. The $\ell/\sqrt d$ projection is $\sqrt d+O(\epsilon^2)$. Eliminating it centers $f^2$ in the first projection. Eliminating $e_z$ then regresses that centered quantity on $f$. Combining with (4) gives
$$
\begin{aligned}
 \lambda_{\min} C(K)&=\frac{a^2 b^2}{4d}\epsilon^4
 \left(R_f+16b^2(a^2-b^2)\langle g^2\rangle\right)+O(\epsilon^5),\\
 R_f&=\langle f^4\rangle-\langle f^2\rangle^2
 -\frac{\langle f^3\rangle^2}{\langle f^2\rangle}.
\end{aligned}\tag{5}
$$
Indeed the second eigenvalue is $b^2\langle f^2\rangle\epsilon^2+O(\epsilon^3)$ and the largest tends to $d$. The determinant divided by their product agrees with the final Schur complement through fourth order. Quartic corrections to the off-diagonal entries in (4) enter this calculation only at higher order. A smooth nonconstant waveform has $R_f>0$ since $f^2$ cannot be affine in $f$ over its range.

For $f=h\sin\theta$ we have $R_f=h^4/8$ and $\langle g^2\rangle=h^2/2$. The evenness of $K$ under $\epsilon\mapsto-\epsilon$ follows by reversing $\theta$ in the gauge equation, since $L(-\theta;-\epsilon)=L(\theta;\epsilon)$. This establishes the stated example and all strict cases in (1).

## 4. Equality for the monochromatic drive

Here is a finite rational certificate for the borderline sign. The $x$ coordinate decouples, and a phase shift by $\pi$ conjugates the generator by a half turn around $z$. By uniqueness of the gauge, $K$ commutes with this half turn. Consequently its linear part is diagonal and its offset is along $z$. Let $\Delta$ be the determinant of the $xy$ block of $C(K)$. On $h^2=64b^2(b^2-a^2)$ with $0<a<b$, the first nonzero term is
$$
 [\epsilon^6]\Delta
 =b^{16}\frac{256}{3}\,x(1-x)^2(6x^2-65x+131)>0,\qquad x=a^2/b^2 .
 \tag{6}
$$
The parenthesis decreases to 72 on $[0,1]$. The other eigenvalues are already positive at lower orders, so equality gives GKSL at sufficiently large frequencies.

The following specifies an exact interpolation proof of (6). Expand $P,K,L$ directly in $\eta=-i\epsilon$ and Laurent modes $z=e^{i\theta}$. The rotation argument becomes $\eta h(z-z^{-1})/2$. Start at $P_0=I$. For $r=0,\ldots,6$ compute
$$
 B_r=\sum_{j=0}^r L_j P_{r-j}-\sum_{j=0}^{r-1}P_{r-j}K_j,\qquad K_r=[z^0]B_r.
$$
For nonzero mode $m$ the coefficient of $P_{r+1}$ is $[z^m]B_r/m$. Its constant term is the sum over all ordered compositions $j_1+\cdots+j_s=r+1$ of positive integers, $s\ge2$, of
$$
 \frac{(-1)^s}s [z^0]P_{j_1}\cdots P_{j_s}.
$$
These are the differential equation and the mean-log condition. Convert back by multiplying order $2r$ by $(-1)^r$.

The coefficient of order $r$ in $K$ is weighted homogeneous of degree $r+1$ in $a^2,b^2,ab,h$, each given weight one. This follows by the recurrence, with $P_r$ of degree $r$. The determinant is invariant under $h\mapsto-h$ by phase translation and under $b\mapsto-b$ by conjugation with $X$. Changing both $a,b$ signs does nothing to the dissipator. Thus at degree six in $\epsilon$ the determinant coefficient is homogeneous of degree eight in $a^2,b^2,h^2$. Substitution and division by $b^{16}$ leave a polynomial of degree at most eight in $x$. The [exact checker](check.py) interpolates it at nine distinct points $a=j^2-1$, $b=j^2+1$, $h=16jb$ for $2\le j\le10$, and verifies equality with (6) in rational arithmetic.

## 5. Positivity without complete positivity

For a pair of orthogonal pure states $\psi,\varphi$ the outward transition rate is $w^\dagger C(K)w$ with $w_j=\langle\psi|\sigma_j|\varphi\rangle$. Such a vector is nonzero and satisfies $w\cdot w=0$, since all such pairs are obtained by rotating the standard pair. On the compact set where $\ell^\dagger w=0$, the second-order rate from the rotated jump is $b^2\langle f^2\rangle|w_z|^2$. It is strictly positive for $a\ne b$, as $w_z=0$ would give $w\parallel n$ and $n\cdot n=b^2-a^2\ne0$. By continuity the second-order coefficient remains strictly positive on a fixed neighborhood of the zero set, and off that neighborhood the leading rate is bounded away from zero. Thus the rates are uniformly positive at sufficiently small positive $\epsilon$. The exact affine flow points strictly into the Bloch ball on its boundary. This proves semigroup positivity throughout (1).

## Relation to prior work and reproduction

[Schnell, Denisov and Eckardt](https://arxiv.org/abs/2107.10054) studied rotating-frame recovery of Lindblad structure in a two-level model. [Mizuta, Takasan and Kawakami](https://arxiv.org/abs/2008.13104) and [Ikeda, Chinzei and Sato](https://arxiv.org/abs/2107.07911) discuss obstructions in high-frequency expansions. The branch issue is also studied by [Dinc et al.](https://arxiv.org/abs/2409.17072). [Qian's exact counterexample](https://github.com/QingyunQian/OpenProblemHunter/tree/3049b2fe683f020211df680533a0d1f6ce5e1d2e/problems/PC-005594-result) motivates the distinction between cubic and quartic orders. Here the obstruction is in the exact generator after both prescribed gauges, as established by analyticity and the sign of the leading term. This does not exclude a GKSL generator in some other gauge or branch.

Run `python -B -I -X utf8 check.py` in this directory with Python 3.14 and the standard library. In addition to proving the boundary identity it independently checks the fourth-order determinant for 27 choices. See [saved output](check_output.txt) and [research record](log.md).
