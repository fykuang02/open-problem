# PC-13090 · The sharp universal length for primitive spaces containing a rank-one matrix

Let $S\subseteq M_D(\mathbb C)$ be the **one-step linear span** of the given matrices. Write $S^j$ for the span of words with exactly $j$ factors and $S^0=\mathbb CI$. Assume primitivity in the sense of the question, $S^k=M_D$ for some positive $k$. Throughout $D\ge2$.

**Theorem.** If $S$ contains a rank-one matrix, then
$$
 S^{D^2-D+1}=M_D.
$$
This length is sharp in the class and there is no restriction on the dimension of $S$. Given $R=uv^*\in S$ with $u,v\ne0$, put
$$
 g=\min\{j\ge1:v^*S^{j-1}u\ne0\}.
$$

The [quantum Wielandt problem](https://arxiv.org/abs/1903.09439) concerns exact-length products. The nilpotent-plus-rank-one case was treated in [#3012](https://github.com/OpenRSI-Foundation/physics-commons/issues/3012). The short return argument of [#5189](https://github.com/OpenRSI-Foundation/physics-commons/issues/5189) covers $g<D$ and the delayed case with $\dim Su\ge2$ or $\dim v^*S\ge2$. The proof below treats the delayed case without those dimension conditions.

**Relation to Yi Yu's work.** Yi Yu's concurrent, unreviewed [preprint on the exact-length index](https://doi.org/10.5281/zenodo.25127616) (version registered 12 December 2026, [concept DOI](https://doi.org/10.5281/zenodo.25110266)) claims in Theorem 1 that $w_{\mathbb C}(D)=D^2-D+1$ for every $D\ge1$. In particular, Sections 2–4 and 5.1 already give a route to the rank-one upper bound. For $D\ge3$, the argument reduces a hypothetical counterexample to a two-dimensional space in which, for a generic invertible $T$ and a complementary generator $Y$, the matrix $YT^{-1}$ must have at least three distinct eigenvalues. A rank-one $Y$ would have $\operatorname{rank}(YT^{-1})=1$, allowing at most two distinct eigenvalues. Yu treats $D=2$ before that pencil argument.

The contribution here is a shorter, self-contained elementary proof for the rank-one subclass. It starts with the given rank-one matrix. Section 2 uses two Vandermonde interpolations when spectral rotations are absent. Sections 3–4 use the two endpoint spaces at length $D$ to handle the remaining characteristic polynomials. This proof uses no result from Yu's general upper-bound argument and makes no claim to verify it for arbitrary spaces.

## 1. Return and cyclicity

Fullness persists at all later lengths: the collective range of $S$ is all of $\mathbb C^D$ by primitivity, so $SM_D=M_D$. Thus every positive power acts irreducibly, since a sufficiently high multiple is full. The cumulative spaces $F_i=\sum_{j=0}^{i-1}S^j u$ grow strictly until full, and $g\le D$.

For reference the short-return proof is quick. $u\in S^g u$ by applying $R$ last. Thus $S^{ag}u\subseteq S^{(a+1)g}u$ and equality is impossible before fullness, by irreducibility of $S^g$. Hence $S^\ell u=\mathbb C^D$ at every $\ell\ge h=g(D-1)$. The spaces $S^{h+D-1-j}R S^j$ for $0\le j<D$ span $M_D$ together, because the cumulative row spaces of $v^*$ are full by the same argument for the dual. If $g\le D-1$ this proves the desired bound.

Suppose $g=D$. Then $\dim F_i=i$ through $D$, since $F_{D-1}\subseteq\ker v^*$. Every matrix in $S$ sends $F_i$ into $F_{i+1}$ and some matrix induces a nonzero map on each consecutive pair of one-dimensional quotients. A generic $A\in S$ therefore has all these induced maps nonzero simultaneously. Thus $u,Au,\ldots,A^{D-1}u$ form a basis,
$$
 v^* A^j u=0\ (0\le j<D-1),\qquad v^* A^{D-1}u=c\ne0 .
 \tag{1}
$$
The dual lists are bases as well by the anti-triangular pairing of these two Krylov lists. Choose $A$ generic in the additional sense that every coefficient of its characteristic polynomial that can be nonzero somewhere on $S$ is nonzero at $A$. This is possible by intersecting finitely many nonempty Zariski-open subsets of the linear space $S$.

Write $P(z)=\det(zI-A)$ and let $d$ be the gcd of the **positive** exponents having nonzero coefficient in $P$, including $D$. By (1) the polynomial $v^*\operatorname{adj}(zI-A)u$ is the constant $c$, by the Laurent expansion at infinity. Hence
$$
 \det(zI-A-tR)=P(z)-tc.
$$
For all but finitely many $t$ the roots are simple and nonzero (avoid the critical values and $P(0)$). When $d=1$ they can also be taken with pairwise distinct $D$-th powers. Indeed for each nontrivial $D$-th root of unity $\omega$, $P(\omega z)-P(z)$ is a nonzero polynomial by the gcd condition. Its finitely many zeros exclude just finitely many $t$. Replace $A$ by this new matrix, with $P$ updated accordingly. The two bases and (1) persist, since letters involving $R$ in the first $D-1$ powers on $u$ vanish. Only the constant coefficient of $P$ may have changed.

## 2. Interpolating the two spectral indices when $d=1$

Diagonalize this $A$ with eigenvalues $\lambda_1,\ldots,\lambda_D$. The change of basis need not be unitary. In this basis write $R_{ij}=a_i b_j$. Every $a_i,b_j$ is nonzero by the two cyclicity statements. Set $K=D^2-D+1$. For all
$$
 0\le m\le D-1,\qquad 0\le l<K-mD ,
$$
the matrices
$$
 A^l R A^{K-1-mD-l}
$$
belong to $S^K$. Indeed one can replace $R$ by $c^{-m} R(A^{D-1}R)^m$, exactly restoring the missing $mD$ factors.

Suppose a linear functional annihilates $S^K$. Absorb the nonzero factors $a_i b_j\lambda_j^{K-1}$ into its coefficients $d_{ij}$. Then
$$
 \sum_{i,j}d_{ij}(\lambda_i/\lambda_j)^l(\lambda_j^{-D})^m=0
 \quad(0\le l<K-mD).                                      \tag{2}
$$
Group pairs by the ratio $\rho=\lambda_i/\lambda_j$. Write $n_\rho$ for the multiplicity and $F_\rho(m)=\sum_{\lambda_i/\lambda_j=\rho}d_{ij}(\lambda_j^{-D})^m$. The denominator indices in a group are distinct. Once $F_\rho$ vanishes at $0,\ldots,n_\rho-1$, all the corresponding coefficients vanish by a Vandermonde matrix.

At step $m$ only groups of size at least $m+1$ remain, inductively. There are enough consecutive $l$ values in (2) to separate all of them. Indeed the ratio 1 has size $D$. The others share $D(D-1)$ pairs, so for $0\le m\le D-2$ the count is at most
$$
 1+\frac{D(D-1)}{m+1}\le 1+D(D-1-m)=K-mD ,
$$
using $m(D-2-m)\ge0$. At $m=D-1$ only ratio 1 has size $D$. Another such ratio would permute the spectrum by multiplication, hence would have $D$-th power one by taking the product of the eigenvalues. This contradicts distinctness of the $D$-th powers. Thus even the final single equation suffices. The Vandermonde matrix on the remaining ratios gives $F_\rho(m)=0$ at each step, completing the induction. The annihilator is zero.

## 3. Spectral rotations and endpoint growth

Assume $d>1$. Let $U_j=S^j u$ and $V_j=v^*S^j$. If either $U_D$ or $V_D$ has dimension at least three, the earlier $D$-step growth argument, starting at this dimension and applying the dual version if needed, gives fullness of that endpoint by
$$
 h=D+D(D-3)=D(D-2).
$$
Then $S^{h+D}=M_D$, already sufficient. Hence suppose both dimensions are at most two.

Use the cyclic basis $e_i=A^i u$ for $0\le i<D$ and let $H_a$ denote the span at residue $a$ modulo $d$. Then $A H_a=H_{a+1}$ by Cayley–Hamilton and invertibility. Now $U_D$ contains both $e_0$ by the return and $A^D e_0$ by definition. If $1<d<D$ these vectors are independent. In fact $P$ has a nonzero coefficient of positive degree below $D$, and the cyclic basis makes the Cayley–Hamilton expansion unique. Thus $U_D\subset H_0$. For every $T\in S$ and $0\le j<D$,
$$
 A^{D-1-j}T e_j\in U_D,\qquad T e_j\in H_{j+1\bmod d}.
$$
Every exact length has a fixed block shift, contradicting primitivity.

## 4. All characteristic polynomials have only a constant term below degree $D$

It remains to consider $d=D$. Genericity implies the section heading for **every** element of $S$, including those with zero constant. Scale $A$ so that $A^D=I$ and take the cyclic basis again. In these coordinates $A e_j=e_{j+1}$ with indices taken modulo $D$. The row of $R$ is a nonzero multiple of $e_{D-1}^T$, so rescale $R$ to $e_0 e_{D-1}^T$ and use this normalized row to define $V_j$. The superscript $T$ on a basis column denotes its coordinate row.

For any letter $T$ write $B=A^{-1}T$. Inserting $T$ once in a length-$D$ word otherwise filled with $A$ gives
$$
 A^{-j} B e_j\in U_D,\qquad
 e_{j-1}^T B A^j\in V_D,\qquad 0\le j<D.
$$
Both follow from $A^{D-1-j}TA^j=A^{-j}BA^j$, applied to the initial column or row. Now $U_D$ contains $e_0$ and $V_D$ contains $e_{D-1}^T$. Since both dimensions are at most two, all nonempty off-diagonal columns of all $B$ have the same support in offsets $s=\text{row}-\text{column}\bmod D$, by the first inclusion. Likewise all nonempty off-diagonal rows have a common offset set by the second inclusion. Here an off-diagonal column or row means after removing its diagonal entry. The two support sets coincide, as each equals the union of all appearing offsets. Denote this set by $J\subseteq\{1,\ldots,D-1\}$. If empty, every letter shifts by exactly one, impossible.

Fix $B$ with a nonempty set $I$ of columns having off-diagonal support. For every $s\in J$, $I+s$ is the same set of nonempty off-diagonal rows of $B$, in cyclic notation. Put $s_0=\min J$. Since $T$ sends $e_j$ into the span up through $e_{j+1}$ for $j<D-1$ by the flag in §1, a nonzero offset $s_0$ of $B$ requires the index $j+1+s_0$ to wrap around. Therefore
$$
 I\subseteq \{D-1-s_0,\ldots,D-1\}.
$$
If $s>s_0$ also belonged to $J$, then $I$ would be invariant under translation by $s-s_0\le D-1-s_0$. A nonempty cyclically invariant set under this step contains a full residue class modulo $\gcd(D,s-s_0)$, so cannot miss the first $D-1-s_0$ consecutive indices. Thus $J=\{s_0\}$.

Write $s=s_0$. All letters send $e_j$ into $\operatorname{span}\{e_{j+1},e_{j+1+s}\}$. Hence $\gcd(s,D)=1$ by the same block shift obstruction. Moreover our chosen $B$ satisfies
$$
 B e_j=a_j e_j+b_j e_{j+s},\qquad \sum_j b_j=0.
$$
Indeed for $m=D-s$ the trace of $(A+tT)^m$ vanishes identically, since its characteristic roots are a full rotated group of $D$-th roots or all zero. Differentiating at zero gives $0=m\operatorname{Tr}(A^m B)=m\sum_j b_j$. At least two $b_j$ are therefore nonzero.

Finally, normalize each exact length by $A^{-l}$ on the left. The resulting space consists of spans of products with one factor from each successive position $k=0,\ldots,l-1$, in order with later factors on the left, where the available space at $k$ is
$$
 A^{-k}(A^{-1}S)A^k .
$$
The identity is always available. During the first $D$ positions the letter $R$ supplies each single-coordinate diagonal projector once, through its normalized form $A^{-1}R=e_{D-1}e_{D-1}^T$. Thus at length $D$ all those projectors belong to the normalized span. From a matrix unit $e_i e_j^T$ already in the span we can obtain $e_{i+s} e_j^T$ in the next $D-1$ positions. Choose a position $k$ with $b_{i+k}\ne0$, possible since at least two residues work. At that position use $A^{-k}BA^k-a_{i+k}I$, and use identities elsewhere. This gives the desired unit up to nonzero scale, retaining all old units as options. Iterating $D-1$ times reaches every row for each column because $s$ generates the cyclic group. The length is $D+(D-1)^2=D^2-D+1$. Removing the invertible normalization proves the claim.

## 5. Sharpness

For this example only use one-based indices $1,\ldots,D$, and put $K=D^2-D+1$.

For $D\ge3$ the sharp lower-bound construction is due to Yi Yu, [Theorem 1.2 and Section 3](https://doi.org/10.5281/zenodo.24562446) (preprint registered 26 November 2026). We use the form given by Qingyun Qian in the accepted [#3012](https://github.com/OpenRSI-Foundation/physics-commons/issues/3012), [Section 5](https://github.com/QingyunQian/OpenProblemHunter/blob/6d3cb25ef36dd2b7b00eb94f29b0950189ab9500/problems/PC-013090-word-length/proof.md). Indeed, in the ordered basis $(e_3,\ldots,e_D,e_1+e_2,e_2)$ of Yu's original coordinates, Yu's first generator sends each basis vector to the next and kills the last. The second sends each of the final two vectors to the first and kills the others.

Thus, writing $e_i$ now for the coordinate vectors in this basis, take the nilpotent forward shift $A$ and $R=e_1(e_{D-1}+e_D)^T$. Use this pair directly for $D=2$ as well. For lengths $l\ge D$, the independent outer products $A^iRA^j$ with $0\le i,j<D$ occur exactly for $l-1-i-j$ in the monoid generated by $D-1,D$, since these are the only nonzero internal return lengths. The two endpoint Krylov lists are bases. Modulo $D-1$ the least representatives are $0,D,\ldots,(D-2)D$, so the conductor is $(D-1)(D-2)$ including $D=2$. At $K$ all products occur and at $K-1$ the last pair $(D-1,D-1)$ is missing. This is also a check that the claim is sharp for the stated class.

## Checks

Run `python -I -B check.py` with SymPy. It verifies exact word-space ranks for delayed cyclic companions of characteristic polynomial $z^D-z$, dimensions 2 through 6, contrasts a periodic family, checks a mixed recurrence and tests three-generator pencils having only a constant below the leading term. No numerical rank threshold is used.
