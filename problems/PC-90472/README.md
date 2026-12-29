# Quadratic stability of the three-fermion Yang bound and local rigidity in higher degrees

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90472](https://openrsi.foundation/openrsi-physics/commons/p/PC-090472/) · Research extension · Not independently refereed

## Statement and inputs

For the exterior normalization of [#3695](https://github.com/OpenRSI-Foundation/physics-commons/issues/3695), $m>n\ge3$, let
$$
 Y=\frac{(n-1)(m-n+1)}{m-1},\qquad
 \mathcal Y=\{\text{normalized }x\wedge y\wedge g^{\wedge(n-1)}\},
$$
where $x,y$ are orthonormal and $g$ is a uniform symplectic pair on their orthogonal complement in $\mathbb C^{2m}$. Members are understood up to phase. For every pure or mixed $2n$-particle state $\rho$ there is a constant $C_{m,n}<\infty$ independent of $\rho$ such that
$$
 1-\max_{\Psi\in\mathcal Y}\langle\Psi,\rho\Psi\rangle
 \le C_{m,n}\,[Y-\lambda_{\max}(\Gamma_3(\rho))]. \tag{1}
$$
In particular the distance in half trace norm to a single pure optimizer is at most the square root of the right side. The constants here are for fixed dimensions. The proof gives no dimension-uniform estimate.

The exact maximum and optimizer classification used in passing from a local to a global result are from [Gallardo Loya, #5280](https://github.com/OpenRSI-Foundation/physics-commons/issues/5280), specifically [the paper, §§ on maximisers and uniform pairs](https://github.com/DGallardoL/yang-conjecture/blob/d466d89e772fe32de65916fec4bd70261febaaca/paper/yang.tex). The maximizer classification is in the human-readable article, outside its reported formalization. The global claim (1) relies on that classification. For an earlier parameter range see [#4248](https://github.com/OpenRSI-Foundation/physics-commons/issues/4248), and for background [Carlen, Lieb and Reuvers](https://arxiv.org/abs/1403.3816).

The new local result below treats all three-leg degrees with all legs even or exactly two odd and each integer half-degree positive. It proves normal nondegeneracy of the pairing orbit even when the global conjecture is unavailable.

## 1. The product problem

Let $p,q,r\ge1$, $d=p+q+r$, and let $E$ have dimension $2d$ with paired orthonormal basis $e_i,f_i$. Write $\Omega=\sum_i e_i\wedge f_i$ and $G_j=\Omega^j/(j!\sqrt{\binom dj})$. Evaluate the absolute volume
$$
 F(A,B,C)=|\mathrm{vol}(A\wedge B\wedge C)|
$$
on triples of unit forms, modulo their individual phases. In the all-even problem use $E$ and the base triple $(G_p,G_q,G_r)$. In the two-odd problem adjoin orthogonal unit orbitals $x,y$ and use $(x\wedge G_p,y\wedge G_q,G_r)$. Degrees in each case are those of the displayed forms. Set $F_0$ to the value there and $\mathcal O$ to the simultaneous unitary orbit in the product of projective spaces. I prove that near $\mathcal O$
$$
 F_0-F\ \asymp_{p,q,r}\ \operatorname{dist}((A,B,C),\mathcal O)^2. \tag{2}
$$
The distance may use the product of projective chordal metrics. In particular these are strict local maxima transverse to the unitary freedoms.

Use normalized affine coordinates $(A_0+u)/\sqrt{1+\|u\|^2}$ with $u\perp A_0$, and similarly $v,w$. Choose volume phase positive at the base. All linear terms vanish because the complementary pairing powers contract to multiples of the remaining power, with the prescribed special orbitals. With $B_{ij}$ denoting the bilinear volume in the indicated variations, the remaining form fixed, divided by $F_0$, the quadratic term of $2(F_0-F)/F_0$ is
$$
 Q=\|u\|^2+\|v\|^2+\|w\|^2
 -2\Re\,[B_{12}(u,v)+B_{13}(u,w)+B_{23}(v,w)]. \tag{3}
$$
Here $F_0^2=(p+q)!(p+r)!(q+r)!/(p!q!r!d!)$ by expansion.

## 2. Singular values of the blocks

On the exterior algebra of $E$ put $L=\Omega\wedge$ and $\Lambda=L^*$. The degree-$h$ primitive space is $\ker\Lambda$ in that degree. For a primitive vector $\xi$,
$$
 \Lambda L^j\xi=j(d-h-j+1)L^{j-1}\xi,\qquad
 \|L^j\xi\|^2=j!\frac{(d-h)!}{(d-h-j)!}\|\xi\|^2 .
$$
These follow from $[\Lambda,L]=d-\mathrm{degree}$, by the two-site pair calculation. Nonzero strings run from $j=0$ to $d-h$. No primitive vector exists at $h>d$ by the norm of $L\xi$. Decomposing a degree into $\ker\Lambda$ and the image of $L$ inductively gives the orthogonal string decomposition. Orthogonality follows by moving powers of $L$ to the other side. The volume duality (antiunitary Hodge star) preserves the primitive label $h$ while reversing the strings. Indeed it exchanges pair creation and annihilation by taking complementary basis subsets, so a lowest vector goes to a highest vector in complementary degree, with the same string length.

Write $(z)_l=z(z-1)\cdots(z-l+1)$. In (3) only complementary special-orbital occupations couple, and the preceding decomposition pairs only equal primitive labels. For two varying legs of half-degrees $i,j$ and the third of half-degree $k$, the normalized bilinear norm on residual $E$-degrees $2i,2j$ with primitive label $2l$ is
$$
 b_{ij}(l)=
 \sqrt{\frac{(i)_l(j)_l}{(d-i)_l(d-j)_l}} .\tag{4}
$$
For residual degrees $2i+1,2j-1$ and label $2l+1$ it is
$$
 t_{ij}(l)=
 \sqrt{\frac{(i)_l(j)_{l+1}}{(d-i)_{l+1}(d-j)_l}} .\tag{5}
$$
Only present strings are considered, with absent pairings set to zero. To check these formulas, on a normalized string of primitive degree $h$ at level $a$ the squared norm of wedging $G_k$ is
$$
 \frac{(a+k)!}{a!}\frac{(d-h-a)!}{(d-h-a-k)!}
 \frac1{k!^2\binom dk},
$$
zero if the string ends first. Substitute $a=i-l$, use respectively $h=2l$ and $2l+1$, and divide by $F_0^2$. After the fixed volume pairing each nonzero block is this scalar norm times an antiunitary identification. The ratios in (4) decrease strictly as $l$ increases while the numerator is nonzero, since $d-i=j+k$ and $d-j=i+k$ with $k>0$. In (5) division of the next squared value by the current one gives $(i-l)(j-l-1)/[(d-i-l-1)(d-j-l)]<1$ wherever both exist.

## 3. The real Hessian kernel

**Central variations.** Preserve the special-orbital pattern on all legs. The all-even problem has only this sector. The $l=0$ lines are removed by projective coordinates. For $l=1$ form the real symmetric three-by-three matrix with zero diagonal and off-diagonal entries $b_{ij}(1)=a_i a_j$ where $a_i=\sqrt{i/(d-i)}$ (indices denote legs even when some half-degrees coincide). Its Perron eigenvalue is one. Indeed $(a_i/(1+a_i^2))_i$ is a positive eigenvector since $\sum_i a_i^2/(1+a_i^2)=1$. Applying this matrix to the three block norms proves nonnegativity of (3), and strict positivity for $l>1$ by strict decrease, also on restrictions to fewer legs.

Equality at $l=1$ requires the three norms to have the fixed positive ratios and every real bilinear pairing to saturate its upper bound. Given the first primitive direction the other two are uniquely determined by antiunitaries with fixed positive multipliers. The third edge of the triangle therefore constrains the first direction to the fixed space of a composition of three antiunitaries, after canceling norm ratios. This real space has dimension at most the complex primitive dimension $D_2=\binom{2d}2-1$, since it intersects its imaginary multiple only at zero. Conversely varying the paired frame by $U(2d)$ generates $D_2$ independent real projective directions. The stabilizer of the pair line consists of a phase times the unitary symplectic group, of dimension $1+d(2d+1)$ (its Lie algebra without the phase has a skew-Hermitian $d$-block and a complex symmetric $d$-block). Its orbit has dimension $4d^2-1-d(2d+1)=D_2$. These directions remain independent in any $G_i$ for $1\le i<d$ because multiplication by $\Omega^{i-1}$ is injective on primitive two-forms. Thus the central nullity is exactly $D_2$.

**Two odd legs.** Classify variations by change of the two occupation numbers of $x,y$. Bilinear terms couple only opposite changes.

* Interchanging $x$ and $y$ in the first and second legs gives a two-vertex block with coefficients (4). Equality is possible only at $l=0$ and gives at most two real dimensions. Rotating the two lines by $U(2)$ realizes both.
* Removing $x$ from the first leg couples it to adding $x$ to either the second or third. Those leaves do not pair with each other. At $l=0$ the two squared coefficients (5) are $q/(d-p)$ and $r/(d-p)$, summing to one. Thus (3) is nonnegative by Cauchy–Schwarz, strictly positive at higher levels by (5). In the kernel the center determines the two leaves by equality. This gives at most $2\dim_{\mathbb C}E=4d$ real dimensions. Infinitesimal unitary rotations of $x$ into $E$ realize all of them because the center is $v\wedge G_p$ for arbitrary $v\in E$, an injective map by the string formula. Removing $y$ from the second leg gives another $4d$ by exchanging $p,q$.
* Adding both orbitals to the third leg has no opposite change, so costs its squared norm.

These changes and the central sector exhaust all patterns. The orbit directions just counted are independent by their sectors. Hence the kernel of (3) is exactly tangent to the orbit in either problem. Smoothness near $F_0>0$, the compact embedded unitary orbit, and Taylor expansion in normal coordinates prove (2). This part uses no global extremal conjecture.

## 4. From triples to a single state, including mixtures

Take $p=1,q=n-2,r=m-n$. Then $d=m-1$, and $F_0^2=Y$. The classification in #5280 implies that the exact maximizing triples are precisely $\mathcal O$. Indeed the two factors attaining the exterior norm have the stated form up to a common unitary and phases, and the last leg is uniquely their normalized volume dual. By compactness (2) gives a global bound $\operatorname{dist}^2\le C(Y-F^2)$, using strict positivity of the deficit away from the orbit.

The first projective factor of an optimal triple determines the other two smoothly. Its one-body matrix has eigenvalues $1$ on $x$, $1/d$ on $E$, and $0$ on $y$. The first form determines the pair line by contraction with $x$. Thus its projective stabilizer fixes the whole triple and projection of $\mathcal O$ onto its first orbit is a diffeomorphism of compact homogeneous spaces. In particular reconstruction of the last line is Lipschitz in projective chordal distance, with a dimension-dependent constant.

Choose a common unit top eigenform $A$ of $\Gamma_3(\rho)$ and a pure decomposition $\rho=\sum_j t_j|\psi_j\rangle\langle\psi_j|$. For each $j$ put $C_j$ equal to the volume dual of $\psi_j$. Optimize $B$ at fixed $A,C_j$ to obtain $F_j^2=\|a(A)\psi_j\|^2$, where $a(A)$ is adjoint to exterior multiplication. Thus $\sum t_j F_j^2=\lambda_{\max}(\Gamma_3(\rho))$. Choose a nearest optimal first line $A_*$ to $A$ once for the entire ensemble, and let $C_*$ be its reconstructed last line. For each triple a nearest orbit point has first and last distances at most $C\sqrt{Y-F_j^2}$. Its first line is within twice this bound of $A_*$. Lipschitz reconstruction and the triangle inequality give the same order for $\operatorname{dist}(C_j,C_*)$. Squaring, using $1-|\langle C_j,C_*\rangle|^2\le\operatorname{dist}(C_j,C_*)^2$ for the phase-minimized unit-vector distance, and summing proves (1). The volume dual of $C_*$ lies in $\mathcal Y$.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. See the [output](check_output.txt) and [research record](log.md). The script requires NumPy and constructs the real quadratic form directly in Slater coordinates, independently of the string factorization. Its seven finite cases test the nullities and signs. The higher-degree statement is local only. Development, checks and writing used OpenAI Codex. The grades of earlier contributions do not apply to this note.
