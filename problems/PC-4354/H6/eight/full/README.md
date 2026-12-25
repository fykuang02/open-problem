# Integer certificate for a joint eight-site operator

From this directory run the applicable command with Python 3.10 or later.

~~~text
python -B verify8.py --all
python -B verify8.py --baseline --all
python -B audit8.py
~~~

The first reads the integer data in `../full_data.py`. The second is a regression test that lifts the previous four-orbital inequality in `../../next/walk_data.py` to all eight sites. The third is an optional cross-check using NumPy and SciPy. The proof checker itself uses Python integers and rational numbers from the standard library, with the existing matrix routines in `../../next/walk_local.py` and `../../submission/verify_six.py`. In particular it makes no use of an eigensolver or SDP solver.

## Statement checked

Let $a,b$ be adjacent centers. Set $C_s=\sum_{j\in L}c_{js}$ and $D_s=\sum_{j\in R}c_{js}$, where $L,R$ are the three remaining neighbors of $a,b$ respectively. In each of two orientations, use $U_a=b+C$, $U_b=a+D$, with $a_s=c_{as}$ etc. Write $B(A,B')=\sum_s (A_s^\dagger B'_s + B_s'{}^\dagger A_s)$, $q_{is}=1-2n_{is}$, $P_i=q_{i\uparrow}q_{i\downarrow}$. The physical generator values are

$$
K=B(a,U_a)/2,\quad H=B(a,b),\quad Q=P_a,\quad X=P_b,\quad
R_a=\sum_{j\in L}P_j,\quad V_a=X+R_a,\quad Y=2 B(U_a,D).
$$

The letters R and V in a word mean $R_a,V_a$. For skew words $w$ let $G_w=-4 B(b,D)$ if V occurs, and $G_w=B(C/3-b,D)$ otherwise. Set $\mathcal H(w)=(w+w^\dagger)/2$, $\mathcal A(w)=(w-w^\dagger)/2$. Products use the literal word order.

For $t$ opposite to $s$, define the spinor fields

$$
Z_{a,s}=2 a_s (U_{a,t}^\dagger a_t-a_t^\dagger U_{a,t})+U_{a,s}q_{at},
\qquad
\widetilde U_{a,s}=\sum_{j\sim a} q_{jt}c_{js}.
$$

Use the same definitions at $b$. Define
$\Delta(A,B')=\sum_s (A_s^\dagger B'_s-B'_s A_s^\dagger)$,
and $\mathcal D(A,B')=\Delta(A,B')+\Delta(A,B')^\dagger$.
For integer coefficients as stored, the tested operator bound is

$$
\begin{aligned}
E_{a,b}={}&\sum_i C_i\,\mathcal H(w_i)
 -\sum_i SC_i\, [G_{v_i},\mathcal A(v_i)]
 +T\,\mathcal D(Z_a,Z_b)\\
 &+\mathrm{MIXED}\,\mathcal D(\widetilde U_a,Z_b)
 +\mathrm{DRESSED}\,\mathcal D(\widetilde U_a,\widetilde U_b),\\
\mathrm{BOUND8}\,I &\succ \tfrac12(E_{a,b}+E_{b,a}).
\end{aligned}
$$

Here $w_i$ comes from WORDS and $v_i$ from SKEW. Division by the common positive coefficient scale is performed outside this test. The bound holds against any positive, unit-trace eight-site density operator, including all joint extensions of star marginals. Its role in a lattice estimate requires the separate marginal and moment identities used to combine it with the other certificates.

Two short identities reduce the number of explicit fermion products. For $O_1=\Delta((q_{bt}b_s)_s,Z_b)$, $O_2=\Delta(C,Z_b)$,

$$
\mathcal D(\widetilde U_a,Z_b)
=O_1+O_1^\dagger-[R_a,O_2-O_2^\dagger]/2.
$$

Indeed $[P_j,c_{js}^\dagger]=-2q_{jt}c_{js}^\dagger$ and $R_a$ commutes with $Z_b$. The two neighbor sets are disjoint. Odd fields on the two sets anticommute, so
$\mathcal D(\widetilde U_a,\widetilde U_b)=2 B(\widetilde U_a,\widetilde U_b)$.
Using $[P_j,c_{js}]=2q_{jt}c_{js}$ as well, this equals
$-[V_a,[V_b,J]]/8$, where $J=4B(U_a,U_b)=8K+2Y$.

## Complete integer basis

Every term preserves both particle counts and commutes with simultaneous permutations of up and down modes on each of the two triples independently. Work first with one triple. In each spin use the orthogonal one-particle vectors

$$
v=(1,1,1),\qquad p=(1,1,-2),\qquad m=(1,-1,0).
$$

Let $e$ denote the empty state and $h=p\wedge m/2$ the integral two-particle vector in the span of $p,m$. A pair of entries $x y$ means $x$ in the up sector tensored with $y$ in the down sector. Before prepending $v$ independently in each spin, the retained vectors are

| index | type | vectors |
|---|---|---|
| 0 | trivial | $ee,hh,pp+3mm$ |
| 1 | sign | $he,eh,pm-mp$ |
| 2 | transposition-even part of standard | $ep,pe,hm,mh,pp-3mm$ |

Prepending $v$ in either spin multiplies squared norms by 3. All vectors are expanded as exterior products in physical determinant order. Each permutation of a triple is implemented with the fermion permutation sign in each spin. For $P=(01)$, $U=(012)$, the function `check_basis` verifies that indices 0 and 1 have $U=1$, $P=+1,-1$ respectively, and that index 2 has $P=+1$, $1+U+U^{-1}=0$. For each vector $x$ in type 2 it appends $(U-U^{-1})x$, with $P=-1$ and squared norm $3\|x\|^2$. All 64 resulting vectors are checked nonzero and mutually orthogonal. A commuting operator preserves the simultaneous subspaces of $P$ and $1+U+U^{-1}$. It acts on the second standard component through the invertible intertwiner $U-U^{-1}$ with exactly the same matrix. Thus checking the 44 retained columns suffices, with multiplicities $(1,1,2)$. Applying the argument on both sides gives 30,976 retained columns in 597 nonempty blocks, with total multiplicity 65,536. The largest block has size 524.

In each spin the active modes are ordered $a,b,v_L,v_R$, followed by the remaining $L$ modes and then the remaining $R$ modes. In the physical leaf grouping the right active mode must cross the remaining left modes. The sign relating the two conventions is
$(-1)^{\sum_s n_{v_R,s} n_{\mathrm{remaining}\ L,s}}$.
For an operator built from active modes only, the matrix is independent of those remaining modes. For the unnormalized leaf sum the creator has coefficient 1 and the annihilator 3 in these coordinates. Every active term has even degree in each spin, so the spin-order parity factors cancel. For $R_a$ use the diagonal leaf value
$3-2\,\mathrm{popcount}(i\mathbin{\mathrm{xor}}j)$ on physical leaf occupation masks $i,j$. Transform it by the exact orthogonal basis above and the row and column signs. The checker verifies the action on every retained leaf vector. In particular the construction permits changes to the occupations of $p,m$ induced by $R_a$.

The primary check with `--all` uses every block. The default faster check uses spin exchange, center reflection including an exchange of the triples, and the particle-hole unitary
$c_{js}\mapsto\epsilon_j c_{js}^\dagger$, $\epsilon_a=\epsilon_D=+1$, $\epsilon_b=\epsilon_C=-1$.
It commutes with each triple permutation, as is seen on the fields and on the vacuum, which maps to the fully occupied vector fixed by simultaneous permutations. The generators, $G_w$ and the Hermitian bilinears in the bound are invariant. In fact $Z_{i,s}$ and $\widetilde U_{i,s}$ both map to $\epsilon_i$ times their adjoint, so each displayed $\Delta$ in $E_{a,b}$ maps to its adjoint. Reflection interchanges the two orientations. These symmetries give 120 representatives with 7,696 pivots.

## Integer arithmetic and positivity

Columns of a retained block form a real matrix $S$, with $\Lambda=S^\top S$ positive diagonal. If $A S=S[A]$, the matrix of the quadratic form is $\Lambda[A]$. Only the latter is used for testing positivity. The stored generators K,H,Q,X,Y have factor 2, R,V have factor $2d$ with $d=9$ clearing the leaf change-of-basis denominators, and G,G2 have factor 3. The matrices diff, O1, O2 are unscaled. Let $f$ be the lcm of $32d^2$, all ordinary word scales $2^{|w|}d^{\#R+\#V}$ and three times all skew word scales. The checker constructs

$$
4f S^\top\left(\mathrm{BOUND8}\,I-\tfrac12(E_{a,b}+E_{b,a})\right)S
$$

by adding each orientation and its transpose after the row multiplication by $\Lambda$. The factor 4 includes the two averages. In particular $\mathcal H([G,w])=[G,\mathcal A(w)]$.

The function `check_block` first multiplies by $10^{10}$. After each positive pivot $p$, the trailing lower triangle of dimension $n$ is updated by subtracting $\lfloor x_i x_j/p\rfloor$ and then $nI$, where $x$ is the remaining pivot column. Relative to the exact Schur complement of the current integer matrix, the symmetric error equals $F-nI$ with $0\le F_{ij}<1$. Hence the new matrix is a lower bound in positive-semidefinite order, by the absolute row-sum bound. Induction backwards from the final positive pivot proves strict positivity of the original block. All arithmetic for this test is unbounded integer arithmetic.

As a separate implementation check, `audit8.py` constructs annihilators with the determinant sign on the original 16 bits and verifies $AS=S[A]$ directly for every primitive matrix and for both compound identities, in both orientations and all 81 particle-count sectors. It uses signed 64-bit sparse arithmetic with checked row-norm product bounds and is independent of the proof of positivity.
