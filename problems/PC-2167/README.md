# A polar normalization of Yangian spinon fields on the ring

**Partial result for [Physics Commons PC-2167](https://openrsi.foundation/openrsi-physics/commons/p/PC-002167/).** The choice of spin-multiplicity frames in [Qian and Yu, #3576, final section](https://raw.githubusercontent.com/QingyunQian/OpenProblemHunter/5a86ff8a307f063bf6512b21c0129f66073cd91f/problems/PC-002167-semion-operators/proof.md) can be eliminated by solving a one-dimensional kernel problem with the lattice rapidity. The resulting isometry is independent of which end of the ordered spinon list starts the coproduct. For two occupied orbitals we also compute the exact correction to the Hilbert metric. It can be exponentially ill-conditioned.

This is an intrinsic prescription **given** the rapidity, ordered orbitals and polar normalization. It yields nonlocal fields and spin-resolved charges. It still amounts to constructing a full basis if all fields are evaluated. Neither efficient locality in the sense of [Strong and Talstra](https://arxiv.org/abs/cond-mat/9704001) nor uniqueness among all conceivable spinon algebras is claimed. The dynamical motivation appears in [Bulchandani and Ha](https://arxiv.org/abs/2407.08727) and [Bulchandani and Essler](https://arxiv.org/abs/2609.03018).

## 1. Two finite systems of linear equations

Use the tiling of #3576. A motif consists of nonoverlapping dimers starting at positions $m\in\mu$ in $1,\dots,L$. The intervening single runs, including both ends, have lengths $s_0,\ldots,s_M$ with $M=|\mu|$. In the tensor product $W_\mu=\bigotimes_j {\rm Sym}^{s_j}\mathbb C^2$ let $T_j$ be the ordinary spin $s_j/2$ and $T=\sum T_j$. Set
$$
 c_j=2j+\sum_{a<j}s_a+s_j/2-L/2,\qquad
 A_\pm=\sum c_jT_j\ \pm i\sum_{j<k}T_j\times T_k .
$$
Thus $c_j$ is the mean of $n-(L+1)/2$ over the run, and its value on empty runs is irrelevant. On the ring take the usual spin-half matrices, total spin $S$ and
$$
 K=\sum_{i<j}\cot[\pi(i-j)/L]\, S_i\times S_j .
$$
Solve for a rectangular matrix $F_\pm$ by the three components of each equation
$$
 S F_\pm=F_\pm T,\qquad K F_\pm=F_\pm A_\pm .
 \tag{1}
$$
Choose the image of the all-up vector to have norm one and its first nonzero spin-string entry positive real, with a fixed site ordering. The empty ring uses the identity.

Here is the precise fixed-length input and normalization. [Jiang, Lamers and Miao, §§2.2–2.4, 3–4 and Appendix C](https://arxiv.org/pdf/2606.20168) give the complete, multiplicity-one irreducible Yangian modules, with Drinfeld roots $n-(L+1)/2$ at uncovered slots, effective spins on their consecutive strings, and energies relative to the ferromagnet $-J\pi^2\sum_{m\in\mu}m(L-m)/L^2$ after converting the exchange convention by $P_{ij}=2S_i\cdot S_j+1/2$. We use that fixed-length representation theorem. The following details relate its conventions to (1).

* In the rational monodromy take factors $x+1/2-c_j+\boldsymbol\sigma\cdot T_j$. These obey RTT with $R(x)=x+P$ by the spin commutators. The ratio of highest diagonal eigenvalues telescopes to $\prod_{n\ {\rm single}}(x+1-u_n)/(x-u_n)$ with $u_n=n-(L+1)/2$. The highest irreducible subquotient already has dimension $\prod(s_j+1)$ by Eq. (2.18) of that paper. Thus the product is irreducible in either order. In the vector part of the normalized expansion $I+x^{-1}M_1+x^{-2}M_2+\cdots$, subtract the scalar part of $M_1$ times its vector part from the vector part of $M_2$, then add half the vector part of $M_1$. This combination ignores scalar prefactors. Pauli multiplication gives $A_\pm$, and the first vector is $T$.
* For clarity, expand the frozen (3.10) with factors $x+d_i+\boldsymbol\sigma\cdot S_i$. Before adding the last half-spin shift the extracted vector is $-\sum d_iS_i+i\sum_{i<j}S_i\times S_j$. By (3.4)–(3.5), on the fermionic lift the contribution to $\sum d_iS_i$ of $i<j$ is
$$
 (S_i-S_j)\left[\frac12+\frac{z_j}{z_i-z_j}(1+P_{ij})\right].
$$
Indeed the constant in $d_i$ is the number of sites to its right minus the number to its left, divided by two. Use $z_j/(z_i-z_j)=(-1-i\cot[\pi(i-j)/L])/2$, $(S_i-S_j)P_{ij}=-2i S_i\times S_j$ and the zero row sums of the cotangents. In the sum of Dunkl terms the pair contribution becomes $-i\cot[\pi(i-j)/L]\,(S_i-S_j)/2+(i-\cot[\pi(i-j)/L])S_i\times S_j$. The first term sums to zero. The result for the extracted vector before the shift is $K$. The spectral origins in (3.10) and the Drinfeld ratio can differ by a common shift. Match origins by requiring the extracted vector to vanish on the fully symmetric multiplet, as does $K$ and the empty-motif $A_\pm$. This removes any multiple of $S$ from the comparison. Equivalently use $x+1/2$ in (3.10) when using the displayed auxiliary factors. Ring reflection implements the opposite rapidity sign if the opposite coordinate orientation is chosen. The energy is unchanged under reversal of the motif. Our convention labels modules directly by (1).

The two vectors of generators generate the Yangian action up to the scalar center, as in §2.3 of the same reference. Thus the kernel in (1) has complex dimension one by irreducibility and inequivalence. Each nonzero solution is injective and has the indicated motif energy. Distinct images are orthogonal because the lattice generators are Hermitian and a projection between inequivalent modules intertwines. This argument needs no Hamiltonian eigensolver and makes no choices within repeated ordinary spin multiplets.

## 2. Reversal and metric

The images for the two signs coincide. In their common image let
$$
 G=F_+^\dagger F_+,\qquad U_\mu=F_+G^{-1/2}.
$$
Since $A_-^a=(A_+^a)^\dagger$ and $K^a$ is Hermitian, $F_-^\dagger F_+$ commutes with the full plus action. It equals the identity by Schur's lemma and the matched highest vector (the top weight line is simple). Consequently $F_-=F_+G^{-1}$ and
$$
 F_-(F_-^\dagger F_-)^{-1/2}=U_\mu,\qquad
 U_\mu^\dagger K U_\mu=G^{1/2} A_+ G^{-1/2}.
$$
$G$ commutes with ordinary spin. The isometry is also uniquely characterized as the spin intertwiner into this module for which $U_\mu^\dagger F_+$ is positive definite. Indeed squaring that matrix gives $G$. This fixes all multiplicities, even for three or more runs. It does not make the original ordered coproduct Hermitian.

For just two nonempty runs, write $p,q$ for their spins and $d=c_2-c_1$ in relabeled order. Then $d\ge p+q+2$. Let $g_J$ be $G$ on spin $J$. We get
$$
 g_{p+q}=1,\qquad
 g_{J-1}/g_J=(d-J)/(d+J),\quad |p-q|<J\le p+q .
$$
Indeed $[T^2,T_1]=2iT_1\times T_2$. Between $J$ and $J-1$ the plus matrix element is $(-d-J)$ times that of $T_1$, the minus element $(-d+J)$ times it. The latter spin vector connects neighboring sectors by the spin-one selection rule. No neighboring link can vanish, since a missing link would give a proper common invariant subspace of $T$ and $T_1$, hence of both separate spins. Now use $GA_+=A_-G$. Two equal runs of length $r$ separated by a single dimer have
$$
 \operatorname{cond}_2(F_+)^2=\frac{(2r+2)!}{(r+2)!(r+1)!}.
$$
This grows exponentially by the central binomial estimate. Even these simple motifs exclude the uncorrected unitary intertwiner.

## 3. The fields

Use the insertion law of #3576 with these isometries. For slot $k$ in the resulting interval, put zero on any old motif in which insertion after $k-1$ sites splits a dimer. In every legal run $j$ (including a zero run) define
$$
 B^\dagger_{k\sigma}U_\mu |n\rangle
  =\sqrt{(n_{j\sigma}+1)/(s_j+1)}\, U_{\mu'}|n+e_{j\sigma}\rangle ,
$$
where $\mu'$ has the extra single, and $n$ lists symmetric spin counts. Annihilation is the Hilbert adjoint. This is symmetrization with one spinor, hence spin covariant. A final single determines its unique predecessor for fixed $k,\sigma$ when $n_{j\sigma}>0$. The product $B^\dagger_{k\sigma}B_{k\sigma}$ there has value $n_{j\sigma}/s_j$ using final counts, and vanishes on dimers. Spin-summing gives the single projector $N_k$. Summing for a fixed spin over singles with $j$ dimers to their left gives the run count, independent of any phase of $F_\pm$. Reverse deletion reaches the paired vacuum at $2M$ with nonzero amplitude. The zero-length vacuum is included for the ferromagnet. Inserting in either order with the appropriate shift of the later slot gives identical products by cancellation of the same run factorials. The ordered slots $k_i=2j_i+i$ have half-spacing shifts, and there are $1+(L-\sum s_j)/2$ bare orbitals.

As in #3576, with $f(k)=((k-1/2)(L-k+1/2)+1/4)/2$,
$$
 H_L=-\frac{J\pi^2(L^2+5)}{24L} I+\frac{J\pi^2}{L^2}\sum_k f(k) N_k .
$$
This follows from $f(m)+f(m+1)=m(L-m)$, $\sum f=L(L^2+2)/12$ and the ferromagnetic energy $J\pi^2(L^2-1)/(24L)$. The latter follows by differentiating the cotangent multiplication formula. This slot algebra and energy identity are prior results. The added constraint is on the actual spin frames used to transport the algebra to the lattice.

## Reproduction

Run `python -I -B -X utf8 check.py` with NumPy. The script solves highest-line conditions for six sample motifs, extends by cyclic words for both signs and checks intertwining, energies, polar equality, inverse duality and the two equal-run condition numbers. See [output.txt](output.txt). These tests probe conventions. The all-length input is the cited Yangian theorem.
