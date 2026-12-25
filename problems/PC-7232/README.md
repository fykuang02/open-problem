# Exchange detects the residual homotopy obstruction in two dimensions

For [PC-7232](https://openrsi.foundation/openrsi-physics/commons/p/PC-007232/) I obtain an affirmative answer for the stated zigzag equivalence. After coarsening, the isometry class of the finite group with its homogeneous quadratic spin is complete, including at even fusion order. The extra obstruction after matching mutual statistics is a skew matrix on excitation generators modulo differences with adjoints. Its remaining diagonal is exactly what the exchange measures.

I use [Shirley et al.](https://arxiv.org/pdf/2610.40596), in particular Remark 2.26, Definitions 2.29–2.31, Section 4, Corollary F.10 and Appendix I. I take as given the pointlike reduction and finiteness in the question. The proof is at the level of complexes. It does not assume that a general complex is a Pauli code or infer equivalence from a gapped interface.

## 1. A natural exchange

Fix the orientation and coarsen so that translations act trivially on $A=H_{-1}$. It suffices throughout to use the cofinal family of square sublattices of the original translations. Denote their two positive generators at the current scale by $t,s$, and put $x=t-1$, $y=s-1$. Let $P=-\lambda_0$, using the commutator sign in the source. Write
$$
 [U,V]=\operatorname{ct}(U^\dagger P V)
$$
with transpose and inversion of translations in the dagger. The constant coefficient pairing is skew and alternating. Everything below uses finite Laurent sums. For $a\in A$ choose a cycle $e$ representing it and movers $U,V$ with boundaries $xe,ye$. Form the three outgoing arms
$$
 E=\sum_{j=0}^{l-1}t^j U,\qquad N=\sum_{j=0}^{l-1}s^j V,\qquad
 W=-\sum_{j=1}^l t^{-j}U .
$$
Use the stabilized value
$$
 q(a)=[E,N]+[N,W]+[W,E]. \tag{1}
$$
This is the cyclic commutator sum of the three-arm exchange, with the sign fixed below by polarization. Reversing exchange orientation reverses signs. Only a bounded region near the junction contributes to each cross-arm pairing for fixed movers, so the value stabilizes.

Here are the independence checks.

* Two choices for a mover with fixed boundary differ by a boundary by $H_0=0$. Changing one arm therefore inserts $d_1 C$ along its route, a sum of translates of a fixed bounded element. Its change in (1) pairs $C$ against the boundary of the difference of the other arms by the chain-map law. The common origin cancels. Both remaining endpoints are remote from the changed route for large $l$. Change arms successively, allowing the two horizontal movers to be changed separately in this argument.
* For a change of representative by $d_0 Y$, use the corresponding changes $xY,yY$ of the movers. Each arm gains $-Y$ and a copy of $Y$ at its far endpoint. The endpoint terms do not intersect the other arms, the common terms cancel by skew symmetry and $[Y,Y]=0$.
* A change by antisymmetric homotopy changes $P$ by $H d_0-d_0^\dagger H^\dagger$ for some $H$, absorbing an overall sign into $H$. In the cyclic sum each arm then pairs against the difference of the other two boundaries. Again only their remote endpoints remain.

Pullback along a quasi-isomorphism preserves (1) by applying the chain map to the cycle and movers. This proves naturality along the entire zigzag, since intermediate complexes have the same homology. For further square coarsening take concatenated movers. Their long arms are just longer versions of the old ones, and coefficient projection to the sublattice preserves the constant coefficient. Any two finite-index restrictions or a zigzag over a common sublattice can be compared after further restriction to a common square sublattice by the successive coarsening property. Thus (1) is an invariant at the required scale, with the original spatial orientation fixed.

Choosing sums of cycles and movers shows that $q(ka)=k^2 q(a)$ and that its polarization is biadditive. In particular $q$ takes values in $\mathbb Q/\mathbb Z$ even for coefficients in $\mathbb R/\mathbb Z$.

## 2. Reduction to one free resolution

Write $A=\bigoplus_i\mathbb Z/n_i$. Use the shifted Koszul resolution $F$ with one block per summand. Its maps in degrees $0,1,2$ are
$$
 d_i=(x,y,n_i),\qquad
 C_i=\begin{pmatrix}-y&-n_i&0\\x&0&-n_i\\0&x&y\end{pmatrix},
 \qquad v_i=(n_i,-y,x)^T .
$$
Here $i$ labels summands, and the complete maps are denoted $d,C,v$. This resolves $A$ in degree $-1$ since $x,y,n_i$ is a regular sequence in $R$. For any tame representative with this identified homology there is a quasi-isomorphism from $F$ inducing the identification. Lift the degree $-1$ generators to cycles, their relations to movers and the higher relations to fillings successively, using freeness and vanishing homology in the higher degrees. This also works for targets over $R/nR$. Pulling back the braiding gives an equivalent representative by the defining quasi-isometry. The tame dual preserves these quasi-isomorphisms as in Corollary F.10 of the source.

Put $\mathcal M=(\mathbb R/\mathbb Z)[t^{\pm1},s^{\pm1}]$. All matrices of forms have entries in this **module**, and all products with them below use integral Laurent coefficients on the other factors. In particular no product of two circle-valued coefficients is used. We will repeatedly use that $x,y$ is regular on $\mathcal M$ in the module sense. Multiplication by $t-1$ is injective by finite support, the quotient is evaluation at $t=1$, and $s-1$ is injective on that quotient. The order of the two variables can be reversed. The same properties hold after conjugation. In particular a row $r$ with $r C_i=0$ is a multiple of $d_i$. From $-yr_1+xr_2=0$ first get $r_1=xh,r_2=yh$, then $xr_3=n_i xh$ gives $r_3=n_i h$.

In the source's matrix conventions $P=-P^\dagger$ and
$$
 P C=-d^\dagger\lambda_1,\qquad \lambda_{-1}=\lambda_1^\dagger .
$$
The remaining components vanish by degree. Thus $P$ determines the map uniquely since multiplication by $d^\dagger$ is injective on columns. Conversely a skew $P$ with alternating constant pairing and $C^\dagger P C=0$ gives a braiding. Indeed the row observation and its adjoint give the factorization $PC=d^\dagger L$, and $Lv=0$ follows from injectivity. Set $\lambda_1=-L$, $\lambda_{-1}=-L^\dagger$.

The dual complex has homology only at $-1$ with one group $(\mathbb R/\mathbb Z)[n_i]$ per block. To see this, the dual Koszul cochain complex for $x,y$ has only its top cohomology, the circle under evaluation at $(1,1)$. Adjoining $n_i$ takes the kernel and cokernel of multiplication by $n_i$ there. This multiplication is surjective. The surviving kernel is obtained by evaluating the first component of a row annihilating $v_i$. Explicitly, if that evaluation is zero then the first component is $-yk_1+xk_2$. Subtract $(k_1,k_2,0)C_i$. The remaining row $(0,l_2,l_3)$ obeys $yl_2=xl_3$, so equals $(0,0,k_3)C_i$. Constants killed by $n_i$ are represented by $(c,0,0)$. Conjugating the description gives the dual column convention.

For a block with $P_{ij} C_j=d_i^\dagger L_{ij}$ define
$$
 m_{ij}=-L_{ij,1}(1,1)=(P_{ij})_{12}(1,1). \tag{2}
$$
The last equality follows from the first row and first column of the factorization by setting $s=1$, canceling $x$, then taking $t=1$. In the dual column convention the induced map on homology has entries $m_{ji}$. These quantities are killed by $n_j$ from the row cycle condition. The third row of the first-column equation, evaluated at $(1,1)$, shows they are also killed by $n_i$.

## 3. Zero mutual pairing and the two-torsion remainder

The central calculation does not require $2$ to be invertible. First consider a single rectangular block with $m_{ij}=0$. The preceding row calculation gives $L_{ij}=k C_j$ since $L_{ij}v_j=0$. Then $(P_{ij}-d_i^\dagger k) C_j=0$, so
$$
 P_{ij}=h d_j+d_i^\dagger k. \tag{3}
$$
Conversely such terms have zero augmentation in entry 12. For an off-diagonal block, adjoining its negative adjoint turns (3) into a permitted homotopy $H d-d^\dagger H^\dagger$ on the pair of blocks, by taking $H_{ij}=h$ and $H_{ji}=-k^\dagger$. Such a degree-zero formula is realized by an actual antisymmetric homotopy with the two opposite components $H,-H^\dagger$ and other components zero. The chain equations determine the resulting higher braiding components uniquely.

Suppose now all $m_{ij}=0$. Assemble (3) to give $P=H d+d^\dagger K$. Subtract the allowed homotopy with matrix $H$. The remainder $d^\dagger T$, $T=K+H^\dagger$, is skew. Thus $d^\dagger T=-T^\dagger d$. Multiplying on the right by $C$ gives $TC=0$, so $T=R_0 d$ for a matrix $R_0$ with entries in $\mathcal M$. Hence
$$
 P\ \sim\ d^\dagger R_0 d,\qquad R_0=-R_0^\dagger. \tag{4}
$$
To infer skew symmetry of $R_0$ cancel $d^\dagger$ on the left and $d$ on the right using injectivity of multiplication by $x$ or its conjugate.

The contribution of (4) to (1) on generator $i$ is $3\operatorname{ct}(R_0)_{ii}=\operatorname{ct}(R_0)_{ii}$. Indeed all three boundary differences have identical origin and widely separated endpoints, and the constant diagonal is killed by two. If these entries vanish, write $R_0=B-B^\dagger$ by taking one coefficient from each pair related by transpose and inversion, setting its partner in $B$ to zero. The only fixed coefficients are the constant diagonal entries, which have just vanished. Then (4) is the allowed homotopy with matrix $d^\dagger B$. This proves that matching the mutual entries and the exchange values on the generators is sufficient. It also exhibits the precise place where discarding the antisymmetry condition on homotopies would lose exchange information.

## 4. Polarization and realizations

For completeness the mutual entries in (2) really are the polarization of (1). For distinct summands $i,j$ take the rectangular block
$$
 P_{ij}=m\begin{pmatrix}
 0&t^{-1}&0\\ -s^{-1}&0&0\\0&0&0
 \end{pmatrix},\qquad P_{ji}=-P_{ij}^\dagger ,
$$
with $m=m_{ij}$ killed by both orders. This is a valid cross term. Multiplying by the first column of $C_j$ gives $-d_i^\dagger m$, and the remaining columns give zero. The reverse block satisfies the same cycle condition by taking adjoints of $C_i^\dagger P_{ij} C_j=0$. Both mutual entries are $m$. Subtract this pair from any pair of off-diagonal blocks. By (3) and its paired homotopy the difference is removable, so the two mutual entries were necessarily equal. On the sum of the two generators the upper-right mover entry of the combined matrix is $m(t^{-1}+s)$ and the lower-left is $-m(t+s^{-1})$. In (1) the only contribution is $m$ from $[N,W]$. This computes the polarization on distinct generators. The same calculation on two copies of a single cyclic block pulled back by addition gives $2q(a_i)=m_{ii}$ as well. This pullback need not be a quasi-isomorphism. It is simply the bilinear expansion on the direct sum, and the copied off-diagonal blocks obey the same equations.

Every homogeneous quadratic form is realized, as also constructed in Section 4 C of the source. One explicit check in the above conventions uses the cross terms just given and the following diagonal block for $h=q(a_i)$,
$$
 P_{ii}=h\begin{pmatrix}
 t-t^{-1}&p&0\\
 -\bar p&s-s^{-1}&0\\
 0&0&0
 \end{pmatrix},\qquad p=1-t^{-1}+s+t^{-1}s.
$$
Here $2n_i h=n_i^2 h=0$. The first column of $P_{ii} C_i$ is $-2t h\,d_i^\dagger$. Multiplication of either of the other columns by $C_i^\dagger$ gives zero because the terms are proportional to $2n_i h$ or $n_i^2 h$ after using the first-column identity and skew symmetry. Thus $C_i^\dagger P_{ii} C_i=0$. The constant diagonal vanishes, and the three terms in (1) give $h,-h,h$ respectively. Nondegeneracy is exactly nonsingularity of the polar pairing by the dual calculation.

Finally, identify the finite groups by any proposed spin isometry and lift both complexes from the **same** resolution with those identifications. Their difference has zero mutual entries by polarization and zero generator exchange by (1). Section 3 removes it by an antisymmetric homotopy. The two resolution maps and this homotopy give the requested zigzag. Necessity follows from Section 1. The argument makes no claim about lifting that zigzag to a physical finite-depth circuit.

## Reproduction

Run **python -I -B -X utf8 check.py** with the standard library. It uses exact Laurent arithmetic for sample cyclic orders, checking the Koszul relations, the exchange sign, the residual two-torsion term and a homotopy. The arbitrary-order argument is algebraic.
