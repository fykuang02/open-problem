# Open kicked Ising moments from the symplectic group on binary bracelets

For [PC-14083](https://openrsi.foundation/openrsi-physics/commons/p/PC-014083/), let $t\ge3$ be odd, and define
$$
 d=\frac{1}{2t}\left(\sum_{j=0}^{t-1} 2^{\gcd(t,j)}
                        +t\,2^{(t+1)/2}\right).
$$
Then for every $n\ge1$,
$$
 M_{2n}(t)=\frac{2^{tn}\,n!}{d(d+1)\cdots(d+n-1)},\qquad
 \frac{M_{2n}(t)}{n! M_2(t)^n}
       =\prod_{a=0}^{n-1}\frac{d}{d+a}.
$$
The ratio is strictly less than one at fixed $t$ for $n\ge2$, and tends to one at fixed $n$ as odd $t\to\infty$. Same-sign pairings of the stated type are orthogonal to **both** boundaries. The full moment argument does not assume any pairing basis for the transfer eigenspace.

[Generalized Spectral Statistics in the Kicked Ising model](https://arxiv.org/pdf/2506.15816) introduces the open boundary question and the self-pairings. For background on the periodic higher moments see [Statistics of the Spectral Form Factor in the Self-Dual Kicked Ising Model](https://arxiv.org/abs/2009.03199). The one external algebraic input used below is the odd-time dihedral commutant theorem. The additional step is identifying the whole connected group on just the part accessed by the open boundaries.

## 1. Reduction to a single matrix entry

On the temporal ring write $M_a=\sum_j \sigma^a_j$ and put
$$
 R=e^{\mathrm i\pi M_x/4},\quad
 D=\exp\left(\frac{\mathrm i\pi}{4}\sum_j(Z_j Z_{j+1}-I)\right),\quad
 g(h)=RD e^{-\mathrm i hM_z},\qquad v=|+x\rangle^{\otimes t}.
$$
Here $D$ has entries $(-1)^{\#\mathrm{walls}/2}$, so $D^2=I$. The dual unitary is $g(h)$ up to phase. Since the all-ones vector is $2^{t/2}v$ and $\langle v|R$ is proportional to $\langle v|$, the boundary $B(h)$ of the question is $2^{-t/2}R^\dagger g(h)$ up to phase. The open duality formula gives at each $L$
$$
 \mathbb E|\operatorname{Tr}U_L^t|^{2n}
     =2^{tn}\mathbb E|\langle v|g(h_L)\cdots g(h_1)|v\rangle|^{2n}.        \tag{1}
$$
Both the vector and the orbit lie in $S$, the subspace fixed by the temporal dihedral group. Its normalized binary orbit sums form a basis. Orbit counting gives $\dim S=d$, since a rotation fixes $2^{\gcd(t,j)}$ words and a reflection at odd length has one fixed site and $(t-1)/2$ transpositions. In particular $d\ge2^t/(2t)$.

## 2. The connected group acts irreducibly

Let $G$ be the closed group generated **on $S$** by all $g(h)$. The Gaussian has full support. Taking $g(0)^{-1}g(h)$ gives all collective $z$ rotations in the identity component $G^0$. Conjugating by $g(0)$ gives all collective $y$ rotations because $R Z R^\dagger=Y$ at one site and $D$ is diagonal. Thus the entire collective $\mathrm{SU}(2)$ lies in $G^0$, and $D\in G$.

By [Bertini, Kos and Prosen, Theorem 1, Eq. (23)](https://arxiv.org/pdf/1805.00931), for odd $t$ the commutant of the temporal Ising layer and $M_x,M_y,M_z$ on the full ring is spanned by the translations and reflections. The normalized layer is $D$, unchanged by the opposite sign in the exponent since $D^2=I$. Scalar phases have no effect. An operator on $S$ commuting with $G$ extends by zero on $S^\perp$ and therefore belongs to that commutant. Every permutation in the stated span acts trivially on $S$, so the extended operator restricts to a scalar. This proves irreducibility of $G$.

To pass to the identity component take $u=|\uparrow\rangle^{\otimes t}$. The span of $G^0u$ is invariant under $D$, since $D$ normalizes $G^0$ and fixes $u$. Hence it is all of $S$. A projection commuting with $G^0$ commutes with $M_z$, whose highest weight is simple. It either kills or fixes $u$, hence kills or fixes all of $S$. Thus $G^0$ is irreducible as well.

## 3. A full-length Pauli word gives a rank-one Lie generator

Let $\mathcal J=(\mathrm i Y)^{\otimes t}\mathcal K$, with $\mathcal K$ complex conjugation in the computational basis. This antiunitary preserves $S$, squares to $-I$, and commutes with collective spin rotations. It commutes with $D$ since the wall count is unchanged by the global flip. Thus $G$ lies in the compact symplectic group of $S$, the unitaries commuting with $\mathcal J$. Put $\omega(x,y)=\langle\mathcal J x,y\rangle$, with inner product linear in the second slot. This is a nondegenerate skew bilinear form.

The complexified Lie algebra $\mathfrak g$ of $G^0$ contains $M_z$ and its conjugates by $g(0)^k$, using normality. The conjugation rule on the ring is
$$
 Z_j\longmapsto Y_j,\qquad
 Y_j\longmapsto Y_{j-1} Z_j Y_{j+1}.
$$
The two incident Ising gates first send $Y_j$ to $-Z_{j-1}Y_j Z_{j+1}$ and $R$ gives the displayed sign. Starting with $Z_j$, after $k$ steps for $1\le k\le(t+1)/2$ the result is the alternating word $YZY\cdots ZY$ of length $2k-1$, centered at $j$. In the induction every internal site between two old $Y$'s gets three $Y$ factors whose product is $Y$, and the old $Y$ sites become $Z$. All sites of the enlarged word are distinct up to and including the last step. Apply the rule to the sum before restricting to $S$.

At the last step each translated word occupies the entire ring. Rotate collectively around $y$ to turn $Z$ into $X$. The matrix element from the all-down to the all-up state is now $t(-\mathrm i)^{(t+1)/2}$, because each word has the same number of $Y$ letters. In particular it is nonzero on $S$. Project onto eigenvalue $2t$ of $[M_z,\cdot]$ by polynomial interpolation. This operation preserves $\mathfrak g$, and only the matrix unit between those extremal vectors survives. It follows that
$$
                     T_u=u\,\omega(u,\cdot)\in\mathfrak g .
$$

## 4. Closing the algebra

Conjugation gives $T_x$ for every $x\in G^0u$. For $x,y$ on this orbit,
$$
 [T_x,T_y]=\omega(x,y)\big(x\,\omega(y,\cdot)+y\,\omega(x,\cdot)\big).
$$
Pairs with nonzero pairing are dense. Indeed for fixed $x$ the real analytic function $g\mapsto\omega(x,gu)$ cannot vanish identically since the orbit spans $S$. Connectedness gives the density. Therefore the symmetric expression in parentheses belongs to $\mathfrak g$ even for zero pairing, by continuity. These expressions span the complex symplectic Lie algebra since the orbit spans $S$ and lowering an index with $\omega$ identifies infinitesimal symplectic transformations with symmetric forms. Hence the inclusion in the symplectic algebra is equality.

The real Lie algebra consequently has the full dimension of the compact symplectic group. That group is connected and transitive on the unit sphere. For instance one can extend any unit vector to an orthonormal basis of pairs $x_j,\mathcal J x_j$ by induction, giving transitivity. For connectedness, diagonalize a commuting unitary in such pairs with conjugate eigenvalues, pairing also within the real eigenspaces. Taking the two eigenphases continuously to zero with opposite signs gives a path to identity. We conclude that $G^0=G$ is the entire compact symplectic group on $S$.

## 5. Limit of the random product

On the balanced tensor representation $\rho(g)=(g\otimes\bar g)^{\otimes n}$ restricted to these spaces, write $T=\mathbb E_h\rho(g(h))$. If $Tw=\lambda w$ with $|\lambda|=1$, averaging the squared distances to $\lambda w$ gives $\rho(g(h))w=\lambda w$ for every $h$, by continuity and full support. The line is invariant under $G$ and defines a continuous character. There is no nontrivial character here. For example each diagonal pair rotation is a commutator, obtained by taking half-angles and conjugating by the symplectic interchange of each pair $(x,\mathcal J x)\mapsto(\mathcal J x,-x)$, which inverts the half-angle rotation. The paired diagonalization above covers every group element. Thus the vector is fixed and $\lambda=1$.

The fixed space reduces $T$, since all individual factors are unitary and act as identity there. Its complement has spectral radius strictly below one. Therefore $T^L$ tends to the invariant projector, equivalently the group Haar average. By transitivity a Haar image of $v$ is uniform on the complex unit sphere of dimension $d$. The squared overlap with $v$ has beta law with parameters $1,d-1$ by normalizing independent complex Gaussian coordinates. Its $n$th moment in (1) proves the formula. This order of limits keeps $n,t$ fixed until after $L\to\infty$.

## 6. The self-pairing boundary test

In the pairing convention of Claim 3 of the source paper, a forward-forward pair has matrix $A Q X^{\otimes t}$, with $Q=Z^{\otimes t}$ and $X^{\otimes t}$ implementing the index flip. Thus the last two factors together give $(\mathrm iY)^{\otimes t}$. For the conjugate pairing the corresponding reversed placement yields the same antisymmetric form up to sign and conjugation. Here $A$ is a unimodular mode of the single balanced transfer. Its compression to $S$ is scalar: the projection onto $S$ commutes with all factors, and the single-copy argument of Section 5 gives either zero upon compression or a commuting operator, necessarily scalar by irreducibility. The projection is real in the computational basis and commutes with the flip and $Q$.

Consequently a same-sign pair, projected onto the two boundary sectors, is an antisymmetric tensor or zero. Contracting it with two identical vectors kills it. At the input all forward factors are identical and so are the conjugate ones. At the output the same is true for each field value **before** the boundary average. This proves the assertion for any placement of the indicated pairings and their linear span. It does not require declaring those vectors linearly independent or assigning an orthogonal decomposition to a redundant pairing list.

In particular, eliminating the same-sign pairings does not license counting the surviving vectors as an orthonormal basis. A projector built from spanning columns $V$ uses $V(V^\dagger V)^+ V^\dagger$ with the Gram pseudoinverse. The group integral above evaluates the projector without a pairing count.

## Independent checks

Run `python -I -B -X utf8 check.py` with NumPy. For $t=3,5,7$ the [checks](output.txt) compare the open trace and the boundary amplitude at fixed fields and verify the full-length Pauli sum. They compute Lie ranks modulo 101 on the integer orbit-sum basis from collective raising and lowering and their $D$ conjugates. Reduction gives lower bounds in characteristic zero. The computed dimensions $10,36,171$ equal $d(d+1)/2$. The general proof uses no numerical closure test.
