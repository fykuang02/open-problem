# The trajectory and a corrected window

We use the normalized Itô equation in [PC-90471](https://openrsi.foundation/openrsi-physics/commons/p/PC-090471/). We take a half-filled occupation vector as initial state, including the alternating one in the question. All arguments up to the final bounds are in finite volume.

## F1. A real orthogonal frame

On the even cycle, rephase site $j$ by $i^j$. The hopping matrix $h$ is now imaginary with entries of modulus $J$ on bonds, including a possible sign twist at the seam. Write $F=-ih$, real skew-symmetric. Site occupations are unchanged and this basis change preserves the entropy. The trajectory remains a real Slater determinant, up to an irrelevant overall phase. Indeed the noise vector field at each site is $\sqrt\gamma D_j\psi$. Its derivative in its own direction is $\gamma D_j^2\psi$ plus a scalar multiple of $\psi$. Because $n_j^2=n_j$ the Stratonovich drift and noise are all actions of number-conserving one-body operators plus scalars. Such fields are tangent to the cone of decomposable wedges away from zero, by exterior powers of single-particle flows. The normalized section is compact, the coefficients are smooth there and the equation preserves the norm. This proves invariance.

Let $E_j=e_je_j^T$ be a site projection, $P$ the occupied-space projection and $Q=I-P$. The equation for a quadratic expectation has Hamiltonian drift, the double commutator dissipator and symmetrized covariance noise. In detail for a one-body matrix $B$, the lifted observable has mean ${\rm Tr}(BP)$. Wick contraction gives its centered product with the lifted $E_j$ in that order as ${\rm Tr}(P B Q E_j)$, and in reverse order as ${\rm Tr}(P E_j Q B)$. One-body commutators lift to commutators. Thus
$$
 dP=[F,P]\,dt+\gamma\sum_j(E_jPE_j-\tfrac12\{E_j,P\})\,dt
      +\sqrt\gamma\sum_j(QE_jP+PE_jQ)\,dW_j .
$$

Put $L=2N$. Take orthonormal occupied and empty frames $U,V$, with $N$ columns each. For a site $j$ write
$$
 u=U^Te_j,\quad v=V^Te_j,\quad a=uu^T,\quad b=vu^T,\quad d=vv^T,\quad \rho=u^Tu,\quad v^Tv=1-\rho.
$$
Symbols in a sum over sites refer to the current site. Use the frame equation
$$
\begin{aligned}
 dU&=F U\,dt+\gamma\sum_j(Vba-\tfrac12 U b^Tb)\,dt
                      +\sqrt\gamma\sum_j Vb\,dW_j,\\
 dV&=F V\,dt+\gamma\sum_j(-Ua b^T-\tfrac12 V bb^T)\,dt
                      -\sqrt\gamma\sum_j U b^T\,dW_j .
\end{aligned} \tag{1}
$$
In the full moving frame each noise matrix is skew with lower-left block $b$, and the symmetric part of the site drift is half the square of that noise matrix, with the factors of $\gamma$ included. Thus the Itô orthogonality constraints have zero diffusion and drift. Equivalently the Stratonovich fields are tangent to the compact orthogonal group. In the equation for $UU^T$ the site drift divided by $\gamma$ in this basis has blocks
$$
 \begin{pmatrix}
 -b^Tb & a b^T\\ ba & bb^T
 \end{pmatrix}.
$$
The diagonal blocks agree with those of $E_j P E_j-\{E_j,P\}/2$ since $b^Tb=(1-\rho)a$ and $bb^T=\rho d$. The lower-left block differs by $b/2$ and the upper-right by its transpose, so the total drift agrees after summing since $\sum_j b_j=V^TU=0$. Noise also agrees, so uniqueness gives $P=UU^T$.

## F2. Cancellation of the first gradient

Use the current correction of [Qian and Yu, Section 4](https://github.com/QingyunQian/OpenProblemHunter/blob/610963dbb28ee43cac2f3c23165feba5c4c56074/problems/PC-090471-monitored-fermions/proof.md), localized as in [Titov, Section 3](https://github.com/DTitovAI/physics-commons-research/blob/7d4680a01c0878e8107f5ec1f7d69f772cc8a64a/pc-90471-marked-returns/proof.md). For a real diagonal window $f$ set
$$
 X=f+i[h,f]/\gamma,\qquad M=U^TXV,\qquad
 B_0=i[h,X]-\gamma X_{\rm off}=-[h,[h,f]]/\gamma
$$
where $X_{\rm off}=X-f$. Both $X$ and $B_0$ are real symmetric. The window method below controls the singular values of $M$, including those well below one.

At each site set $t_j=X_{\rm off}e_j$, $x=U^Tt_j$, $y=V^Tt_j$. Then $u^Tx+v^Ty=0$. In particular
$$
 R_j=U^T[E_j,X]V=uy^T-xv^T,\qquad
 \sum_j R_j=0,\qquad \tfrac12\sum_j(uy^T+xv^T)=U^T X_{\rm off}V .
$$
Using (1) yields
$$
\begin{aligned}
 dM &= U^TB_0V\,dt+\gamma\sum_j(D+T)\,dt
                         +\sqrt\gamma\sum_j(Z+R_j)\,dW_j,\\
 Z&=Md-aM,\qquad D=-\tfrac12(a^2M+Md^2)-b^TM^Tb^T,\\
 T&=(\tfrac12+\rho)uy^T+(\tfrac12-\rho)xv^T .
\end{aligned}\tag{2}
$$
The matrix $D$ here is unrelated to a centered occupation operator. To check this, let $Y=V^TXV$ and $W=U^TXU$. The noise coefficient stripped of $\sqrt\gamma$ is $b^TY-Wb^T=Z+R_j$. The corresponding drift stripped of $\gamma$ and omitting the Hamiltonian part is
$$
 ab^TY-Wab^T-\tfrac12(b^Tb M+Mbb^T)-b^TM^Tb^T
 =D+\rho R_j+\tfrac12 Z.
$$
Sum over sites, using $\sum_j Z=0$, and absorb $-\gamma X_{\rm off}$ in $B_0$ to obtain (2).

## F3. Size estimates

Call $f$ a window of scale $n$ if it is supported on a cyclic interval of length at most $c n$ and satisfies
$$
 \|f\|_\infty\le c,\quad
 \|\nabla f\|_\infty\le c/n,\quad
 \|\nabla^2 f\|_\infty\le c/n^2,
$$
where $\nabla$ is a forward difference and $c$ is fixed. Then the row and column support of $X$ lies in a set of size $O(n)$. At fixed $J/\gamma$,
$$
 \|X\|_{\rm op}\le C,\quad
 \sum_j\|t_j\|^2=\|X_{\rm off}\|_{\rm HS}^2\le C/n,\quad
 \|B_0\|_1\le C\gamma/n . \tag{3}
$$
Here $\|\cdot\|_1$ denotes trace norm. For the last bound use
$$
 [h,[h,f]]_{ij}=\sum_q h_{iq}h_{qj}(f_i+f_j-2f_q).
$$
Off the diagonal each two-step path gives a second difference, including both possible midpoints when $L=4$. On the diagonal the two neighbors have equal product $J^2$ so the sum again gives a second difference. Bound the trace norm by the sum of absolute entries over $O(n)$ terms.
