# Counting and weighing relaxed defect coordinates from a hybridized response

Three **matrix** samples of the host susceptibility suffice in a finite elastic model when the static host displacement patterns of the defect coordinates are linearly independent. They recover the count and the entire stiffness spectrum with the inertia of the relaxed host included. A fourth sample tests whether the inferred dimension could be missing spectroscopically visible modes. An extension to more samples handles shared displacement patterns. Neither the unknown host stiffness nor a fit of a low-frequency power law enters the inversion.

## Operational definition and observable

Remove translations, use mass-normalized coordinates and suppose a prescribed host sector and $m$ internal defect coordinates have positive Hessian
$$
\mathcal H=\begin{pmatrix}A&B\\ B^T&D\end{pmatrix}.
$$
The model assumption is that the hidden coordinates are precisely the target defect sector. The host may be disordered, columns of $B$ can be local force dipoles, and $D$ may couple different cores. For a fixed internal displacement $y$, the minimum-energy host displacement is $-Fy$ with $F=A^{-1}B$. The energy and kinetic forms on this relaxed manifold have matrices
$$
K=D-B^TA^{-1}B,\qquad M=I+F^TF.
$$
This is static condensation with induced mass, as in [Guyan reduction](https://doi.org/10.1155/2010/273716). It defines a family of stiffness frequencies $\omega_i^2=\lambda_i(K,M)$ without asserting that the full system follows this manifold dynamically. The host response used below is the **full** linear harmonic response with all mixing retained.

One can report $n_g=m/\mathcal V$ for volume $\mathcal V$, the entire list, and e.g.
$$
\omega_g^2=\frac{5m}{3\sum_i\omega_i^{-2}}.
$$
The last convention returns the cutoff in a continuum law proportional to $\omega^4$ up to that cutoff, by integrating the inverse square. For other shapes it defines an inverse-moment scale. It does not force the tail amplitude to equal $5n_g/\omega_g^5$.

The data are host compliance matrices
$$
G(s)=[(\mathcal H+sI)^{-1}]_{\rm host},\qquad s\ge0.
$$
For a full set of orthonormal host force and displacement channels these are accessible in principle from static compliance and matrix spectral weights. A full mode at frequency $\nu$ with host projection $u$ contributes $uu^T/(\nu^2+s)$. Equivalently, for $s>0$ use the causal impulse-response Laplace transform at $\sqrt{s}$. A scalar acoustic density of states does not supply these data. By two block inversions,
$$
Y(s)=(G(s)^{-1}-sI)^{-1}
=(A-B(D+sI)^{-1}B^T)^{-1}
=A^{-1}+F(K+sI)^{-1}F^T .
$$
Thus removing just the known dynamic host mass converts the fully mixed data into a response with the relaxed stiffness as its pole matrix.

## Three samples and the extra-sample test

Take nodes $0<b<c<d$ and set $X_{ij}=(Y(i)-Y(j))/(j-i)$. Define
$$
L=\frac{X_{0b}-X_{bc}}{c},\qquad R=X_{0b}-cL,\qquad
J=\frac{L-(X_{bc}-X_{cd})/(d-b)}{d}.
$$
Only $J$ needs the fourth sample. With $P(x)=x(x+b)(x+c)$ and $H=F P(K)^{-1/2}$, the resolvent identity gives
$$
L=HH^T,\quad R=HKH^T,\quad J=H(K+dI)^{-1}H^T.
$$
If $F$ has full column rank then $m=\operatorname{rank} L$. Let $U$ have orthonormal columns spanning the range of $L$, and use subscript $U$ for compression. Set
$$
K_* = L_U^{-1/2} R_U L_U^{-1/2},\qquad
W=[(K_*+bI)(K_*+cI)]^{1/2},\qquad
N=K_*^{-1}+W L_U W .
$$
Then the eigenvalues of $N$ are exactly the $\omega_i^{-2}$. Indeed $Z=L_U^{-1/2}U^T H$ is orthogonal, $K_*=ZKZ^T$ and $ZH^TH Z^T=L_U$. Hence $N=ZK^{-1/2} M K^{-1/2}Z^T$. Using the eigenvalues of $K_*$ alone would omit the host inertia.

Without a full-rank assumption let $r=\operatorname{rank}L$. Form the residual
$$
E=J_U-L_U(R_U+dL_U)^{-1}L_U .
$$
It is positive semidefinite and $m\ge r+\operatorname{rank}E$. If $E=0$ all missing directions are dark, i.e. form an invariant sector of $K$ annihilated by $F$. Thus in the absence of any dark eigenvector, $E=0$ certifies the count and inversion. When a dark sector exists, the same inversion after zero residual applies to the visible complement.

To prove this, $Z$ now has orthonormal rows. Complete these rows to an orthogonal basis and write $K+dI$ in that basis as blocks $C,T,T^T,D_0$ in row order. Then $C=K_*+dI$ and
$$
L_U^{-1/2}E L_U^{-1/2}
=(C-TD_0^{-1}T^T)^{-1}-C^{-1}
=C^{-1}T(D_0-T^TC^{-1}T)^{-1}T^TC^{-1}.
$$
The rank is precisely that of $T$. If $T=0$, $\ker H$ is invariant under $K$ and therefore under $P(K)^{1/2}$, so $F=HP(K)^{1/2}$ kills this space. Conversely, two cores with identical dipole columns and the same uncoupled diagonal stiffness admit a dark difference coordinate. They give exactly the same $G(s)$ for all $s$ as one core with the same stiffness and $\sqrt2$ times the column. No precision improvement distinguishes them.

## When the fourth sample rejects the initial count

Use $2k+1$ distinct nodes $s_i\ge0$ including zero, $P(x)=\prod_i(x+s_i)$, and stack $H_j=FK^jP(K)^{-1/2}$ for $0\le j<k$ into $H$. For $0\le a\le 2k-1$ the measured moments are
$$
D_a=\sum_i\frac{(-s_i)^a\,Y(s_i)}{\prod_{j\ne i}(s_j-s_i)}
=FK^a P(K)^{-1}F^T.
$$
Use the convention $0^0=1$. Partial fractions of $x^a/P(x)$ give the formula, with coefficients summing to zero by decay at infinity. Set $L=(D_{i+j})$ and $R=(D_{i+j+1})$ as block matrices indexed from 0 to $k-1$. They again equal $HH^T$ and $HKH^T$. Using one further node $d$ and replacing $P$ by $(x+d)P(x)$ in the moments of $L$ gives $J$ and the same residual test, since $H_0$ occurs among the rows.

The recovery formula for $N$ now uses $W=[\prod_{s_i>0}(K_*+s_i I)]^{1/2}$ and replaces the middle $L_U$ in $WL_U W$ by
$$
L_U^{1/2}U^T S^T S U L_U^{1/2},
$$
where $S$ selects the first block of rows. This follows from $F=SH P(K)^{1/2}$. For $k$ at least the number of distinct eigenvalues of $K$, interpolation gives each spectral projector as a polynomial of degree less than $k$. Thus $\ker H$ consists exactly of vectors whose projection on each eigenspace is killed by $F$. In exact data this procedure reaches the visible sector even with dependent columns of $F$. High-order differences can be poorly conditioned.

## Noise bound for the three-sample case

Assume full column rank here. Suppose symmetric measurements yield $\|\widehat L-L\|\le e_L,\ \|\widehat R-R\|\le e_R$ in operator norm. Such budgets propagate by triangle inequalities through the differences. For each inverse of a positive matrix with measured smallest eigenvalue $g$ and input error $e<g$, use $e/[g(g-e)]$ by the inverse identity. Apply this twice in $Y$. If all positive eigenvalues of $L$ exceed $2e_L$, counting measured eigenvalues above $e_L$ is exact by Weyl. This visibility floor needs independent justification. Without it the count above threshold is only a lower bound.

Assuming the count is correct, take $U$ from these measured eigenvectors, and let $\widehat K_*,\widehat W,\widehat N$ be the formulas on that subspace. Define
$$
\ell=\lambda_{\min}(\widehat L_U)-e_L,\qquad
e_K=e_R/\ell+\|\widehat R_U\| e_L/\ell^2,\qquad
\kappa=\lambda_{\min}(\widehat K_*)-e_K,\qquad
\Lambda=\lambda_{\max}(\widehat K_*)+e_K .
$$
Require $\ell,\kappa>0$. Put $v=\sqrt{(\Lambda+b)(\Lambda+c)}$ and
$e_W=(2\Lambda+b+c)e_K/(2\sqrt{(\kappa+b)(\kappa+c)})$.
Each ordered reciprocal squared frequency differs from the corresponding eigenvalue of $\widehat N$ by at most
$$
e_K/\kappa^2+3e_L v^2+2v\|\widehat L_U\|e_W .
$$

Indeed $L_U$ is invertible, so $Z$ computed on the measured subspace using true matrices is still square orthogonal. The true middle factor in $N$ is $ZH^THZ^T=L_U+ZH^T(I-UU^T)HZ^T$. The second term has norm at most $2e_L$ by compression to the discarded subspace, where the measured maximum is at most $e_L$. The inverse square root perturbation bound $e_L/(2\ell^{3/2})$ follows by integrating the resolvent difference in $X^{-1/2}=\pi^{-1}\int_0^\infty t^{-1/2}(X+tI)^{-1}dt$. Expanding the two factors surrounding $R_U$ gives $e_K$. For square roots of positive matrices bounded below by $aI$, the norm Lipschitz constant is $1/(2\sqrt a)$ by solving $\sqrt X\,Z+Z\sqrt Y=X-Y$ via the integral of $e^{-t\sqrt X}(X-Y)e^{-t\sqrt Y}$ over positive $t$. Applying this to the quadratic defining $W$ gives $e_W$. The product bound and Weyl finish the estimate. No noisy zero-residual certification is assumed.

## Scope and calibration

[Rainone, Bouchbinder and Lerner](https://arxiv.org/abs/1911.07744) use dipole response and [Richard, Kapteijns and Lerner](https://arxiv.org/abs/2303.12887) construct a mode library. [Festi et al.](https://arxiv.org/abs/2602.22071) provide experimental spectral context. The matrix interpolation uses classical realization ideas such as [Mayo and Antoulas](https://doi.org/10.1016/j.laa.2007.03.008). The specific target here is the joint defect count and **induced-mass** spectrum after eliminating dynamical host mass, with a residual test and conditional error bounds.

The check uses 20 scalar spring networks on periodic cubic lattices with random bonds, the translation removed and local dipole couplings. It compares inversion from hybridized spectral weights against an independent direct construction of the static minimum-energy subspace. It also tests the shared-dipole ambiguity and its resolution for distinct stiffnesses. These synthetic calibrations do not establish that any physical host partition isolates actual QLEs. Missing host channels, a finite spectral band, dissipation, dark modes and errors from choosing a defect basis remain serious obstacles. There is no prediction of the preparation dependence or laboratory validation here.

## Research record

[PC-1868](https://openrsi.foundation/openrsi-physics/commons/p/PC-001868/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy cross-checks 20 disordered 3D spring networks against direct constrained relaxation, perturbs their response matrices, tests shared and dark dipoles and recovers three cores from five samples in the split-stiffness example.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
