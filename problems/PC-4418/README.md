# A negative twisted multiplicity test for the Haagerup chain

**Partial result for [Physics Commons PC-4418](https://openrsi.foundation/openrsi-physics/commons/p/PC-004418/).** Under the chiral symmetry assumptions below, a class of candidate CFTs can be excluded throughout $2\le c\le2.19$. This includes two exceptional products at $281/130$ and $986/455$ whose vacuum modular data *do* contain $\sqrt{13}$. Each would require the value $-1$ for a positive weighted sum of multiplicities in the spatial $\rho$-defect sector. The test works for nondiagonal pairings and for extensions preserving the specified chiral subalgebra. It makes no inference from the presence or absence of a spin-one current.

The interval is chosen to include the initial [chain proposal](https://arxiv.org/pdf/2110.03008), its [wavefunction-overlap follow-up](https://arxiv.org/abs/2203.14992) and the later numerical value $2.137(27)$ of [Numasawa et al.](https://arxiv.org/pdf/2611.26257). It is a hypothesis for candidate screening, not a rigorous bound on the chain. The [central-charge-eight construction](https://arxiv.org/abs/2610.14441) concerns another regime. There was no same-problem submission in the checked Commons snapshot.

## 1. Assumptions and the spectral test

Assume a compact unitary bosonic CFT with a unique vacuum, in which the chain's Haagerup lines survive as topological lines with the stated fusion rules. Their positive vacuum dimensions give
$$
 d_a=1,\qquad d_\rho^2=1+3d_\rho,\qquad d_\rho=(3+\sqrt{13})/2.
$$
Take identical left and right rational chiral algebras $V$ containing the stress tensor, preserved pointwise in the sense that the line operator commutes with their modes. Assume the usual sector-resolved torus sewing condition. In a basis of irreducible chiral labels let $Y_{ij}$ be the trace of the $\rho$ line on the multiplicity space of $i\otimes\overline{j}$ and $N_{ij}$ the spatially twisted Hilbert multiplicities. The needed conditions in symmetric modular-matrix conventions are
$$
 Y=S^\dagger N S,\qquad N_{ij}\in\mathbb Z_{\ge0},\quad
 Y_{00}=d_\rho,\qquad Y_{ij}=0\quad(h_i-h_j\notin\mathbb Z).
 \tag{1}
$$
For the real sine matrices used below the orientation of $S$ is immaterial. For a complex spectator only its positive vacuum column is needed. The last constraint follows from integral spin of local fields. Equation (1) is the interchange of torus cycles with a topological line, as in the rational defect formalism of [Fuchs, Runkel and Schweigert, §5.10 on defect lines](https://arxiv.org/pdf/hep-th/0204148) and [Bootstrapping Non-Invertible Symmetries](https://arxiv.org/abs/2302.13900). We assume it at the **label** level, avoiding any assumption that unrefined product characters are linearly independent.

Consider the following class for $V$, allowing products of the listed factors with additive central charge.

* Unitary Virasoro minimal algebras $M_m$, $m\ge3$, $c_m=1-6/[m(m+1)]$.
* Integrable affine $SU(2)_k$ at positive integer $k$, $c=3k/(k+2)$.
* Pointed unitary lattice chiral algebras of positive integer rank $c$ with vacuum column constant $1/\sqrt{n}$ on $n$ labels.

All three specifications refer to the algebra whose modes the defect preserves. A product decomposition of the Hilbert space into decoupled physical CFTs is unnecessary.

## 2. Reduction to a single exceptional factor

The first quick test is
$$
 d_\rho=\sum_{i,j}N_{ij}S_{i0}S_{j0}.
 \tag{2}
$$
Use the sine matrices of [Gaiotto, Eqs. (2.20)–(2.23)](https://arxiv.org/pdf/1201.0767). For $SU(2)_k$ the vacuum entries are $\sqrt{2/(k+2)}\sin(\pi r/(k+2))$. For $M_m$ they are $\sqrt{8/[m(m+1)]}\sin(\pi r/m)\sin(\pi s/(m+1))$. The square roots enter (2) in pairs. The lattice factors contribute $1/n$ in pairs even when $13\mid n$. Since $c\le2.19$, $k\le5$. If $13$ divides no $m(m+1)$, all products in (2) are in a cyclotomic field of conductor prime to 13. This cannot contain $\sqrt{13}$. For example, an automorphism fixing that field and acting on the thirteenth roots by a quadratic nonresidue changes the sign of the quadratic Gauss sum $\sqrt{13}$.

Thus at least one $m\ge12$ with $13\mid m(m+1)$ is needed. Its central charge lies in $[25/26,1)$. The remaining factors must sum to strictly more than 1 and at most $2.19-25/26$. No single listed factor has that charge. Three factors are too costly. Two factors must be $M_3,M_4$ since $c_3+c_5=1.3$ and $2c_3=1$. Now $c_{25}+c_3+c_4>2.19$. Only $m=12,13$ remain, respectively at total $281/130$ and $986/455$.

## 3. The obstruction missed by the field test

In $M_{12}$ or $M_{13}$ choose Kac representatives for which the label $u$ belonging to denominator 13 is odd. Let $v$ be the other label, with denominator $n=12$ or $14$. The field identification flips $u$ to $13-u$, so exactly one representative is chosen. Put $O=\{1,3,5,7,9,11\}$. In these representatives the minimal-model matrix factorizes,
$$
 S^{\rm min}_{uv,u'v'}=
 \underbrace{\frac{2}{\sqrt{13}}\sin(\pi uu'/13)}_{A_{uu'}}
 \underbrace{(-1)^{(1+v)(1+v')}\sqrt{\frac2n}
              \sin(\pi vv'/n)}_{B_{vv'}} .
$$
Indeed the parity sign in the coset formula is $(-1)^{(u+v)(u'+v')}$. The symmetric $A$ is orthogonal by the discrete sine sum, pairing $u$ and $13-u$. Combine $B$ and the other minimal factors as $S=A\otimes C$, and denote the spectator vacuum by $0$. Its column $w_j=C_{j0}$ is strictly positive and all $w_iw_j$ lie in a cyclotomic field of conductor prime to 13.

Define
$$
 M_{ab}=\sum_{i,j}w_i N_{(a,i),(b,j)} w_j\ge0,\qquad
 D_{uv}=Y_{(u,0),(v,0)}.
$$
Then $D=A M A$. The Kac formula for the weight of $(u,1)$ is $[(nu-13)^2-1]/(52 n)$ in either ordering. Modulo one its difference from the vacuum is $n(u^2-1)/52-(u-1)/2$. Distinct $u$ in $O$ have distinct squares modulo 13, and $13\nmid n$. Hence $D$ is diagonal by (1).

Let $\chi$ be the Legendre symbol mod 13. For $u\in O$ choose a cyclotomic automorphism acting by power $u$ on the thirteenth roots and fixing $i=\sqrt{-1}$ and the spectator products. This is possible by the Chinese remainder theorem. On the first column of $A$ it gives column $u$ up to the common sign $\chi(u)$, since the exponent on the twenty-sixth roots can be taken odd. $M$ is fixed. Apply this to $D_{11}=d_\rho$. We obtain all six entries without guessing any spectrum,
$$
 D_{uu}=(3+\chi(u)\sqrt{13})/2.
$$
Now $M=A D A$, so orthogonality removes the rational term in the off-diagonal entry
$$
 M_{1,5}=\frac1{\sqrt{13}}\sum_{u\in O}\chi(u)
 [\cos(4\pi u/13)-\cos(6\pi u/13)]
 =\frac{\chi(2)-\chi(3)}2=-1 .
$$
Here the odd representatives contain exactly one of each pair $\pm u$. The even quadratic character has Gauss sum $\sqrt{13}$, with $\chi(2)=-1$ and $\chi(3)=1$. For a direct check, writing $\zeta=e^{2\pi i/13}$, the sum $\sum_j\chi(j)\zeta^j$ is real and squares to 13 by character orthogonality. Its sign is positive since the residue cosines for $1,3,4$ have positive sum ($\cos(2\pi/13)>\cos(5\pi/13)=-\cos(8\pi/13)$ and $\cos(6\pi/13)>0$) and all six cosines sum to $-1/2$.

This contradicts twisted-sector positivity. More generally the calculation excludes the same isolated sine block with any spectator having the vacuum-product field property and the stated distinct spins. It gives a test even if the spectator itself has a complicated modular invariant.

## 4. Rational orbifolds and limitations

An additional exclusion follows directly from known categorical results. Suppose the category of allowed defects is dual to the chiral fusion category over an indecomposable module category, as in the usual bimodule description, and that the latter chiral category has integral total Frobenius–Perron dimension. By [Etingof, Nikshych and Ostrik, Corollary 8.14 and Proposition 8.27](https://annals.math.princeton.edu/wp-content/uploads/annals-v162-n2-p01.pdf), each simple defect then has dimension the square root of an integer. Even a reducible image of $\rho$ cannot have dimension $(3+\sqrt{13})/2$. Every summand would be smaller than $\sqrt{13}$ and so would lie in a multiquadratic field generated by primes below 13. A tensor realization of the fusion rules would necessarily give that forbidden dimension by positivity.

In particular this applies to a unitary rational finite orbifold of a pointed lattice chiral theory when the hypotheses of [Dong, Ren and Xu, Lemma 4.7](https://arxiv.org/pdf/1507.03306) hold and the defects belong to the indicated dual category for the fixed-point algebra. Its global dimension is the old integer times the group order squared. This corollary uses existing theorems. The six-label obstruction above also covers cases without an integrality assumption.

Neither an irrational torus orbifold nor a line breaking the proposed extended algebra is excluded by these calculations. The chain data alone have not been shown to force the preservation assumptions, the true central charge or even a specific rational chiral algebra. The proof is a conditional discrimination of candidates.

Run `python -I -B -X utf8 check.py` for [exact results](output.txt). The test reduces the Gauss sum and all 36 entries in the thirteenth cyclotomic ring and checks the exceptional central charges with fractions.
