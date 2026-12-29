# A one-sided double-occupancy bound for number-projected pair states

## 1. Statement and scope

Use the $2V$ spin orbitals on $V$ sites. Write $a^\dagger(u)$ for
creation in the normalized one-particle vector $u$. Let
$$
 G_{\alpha\beta}=\langle c_\beta^\dagger c_\alpha\rangle,\qquad
 G_x=G|_{x\times x},\qquad
 D=\sum_x n_{x\uparrow}n_{x\downarrow},\qquad
 R=\operatorname{Tr}G(I-G).
$$
Here $G_x$ is the $2\times2$ compression to the two spin orbitals
of site $x$, and $D$ is **total** double occupancy.

An antisymmetrized geminal power (AGP) is a normalized nonzero
$(B^\dagger)^r|0\rangle$ with
$$
 B^\dagger=\tfrac12\sum_{\alpha,\beta}M_{\alpha\beta}
 c_\alpha^\dagger c_\beta^\dagger,\qquad M^T=-M .
$$
The coefficients may be complex and mix spin and position. We allow
a product of $m$ such powers acting in mutually orthogonal one-particle
subspaces, with independent choices of $M_b,r_b$ in the different
blocks. One may also fill a fixed set of additional orthogonal
orbitals. At even total number the latter set has even size. Vacant
orbitals are allowed. Neither the blocks nor the orbitals need to be
localized on disjoint sets of sites.

**Theorem.** For these pure states at even total number, let
$R_b=\operatorname{Tr}G_b(I-G_b)$ on block $b$. Then $R=\sum_b R_b$ and
$$
 \boxed{\quad
 \sum_x\det G_x-\langle D\rangle
 \ \le\ \frac12\sum_{b=1}^m\min\{1,\sqrt{R_b}\}
 \ \le\ \frac12\min\{m,\sqrt{mR}\}.\quad}                       \tag{1}
$$
The first inequality controls the deficit only. Its coefficient is sharp
even for one block at the H2 particle count. The bounds extend by
continuity to norm limits with the specified blocks. For a fixed upper
bound on the block count the last bound extends even when the blocks
vary along the sequence. In finite dimension one may also pass to a
subsequence of constant block dimensions and convergent orthogonal
projections to interpret the first bound in that case.

The canonical AGP expansion and its elementary-symmetric-polynomial
density matrices are standard. See [Khamoshi, Henderson and Scuseria](https://arxiv.org/pdf/1909.06345).
For the distinction between AGP and additional correlation treatments
see [Henderson and Scuseria](https://arxiv.org/pdf/2007.03671).
The estimate (1) below uses the relation of the pair-transfer amplitude
to the joint occupation probabilities, followed by a sitewise
determinant inequality. It does not assume that the AGP is a spin
singlet or has translation symmetry.

## 2. Canonical pair coordinates

For completeness let $J u=M\overline u$, an antilinear map.
Then $J^2=-MM^\dagger$ and
$\langle u,Jw\rangle=-\langle w,Ju\rangle$, with the inner product
linear in its second entry. Choose a unit eigenvector $u$ of
$MM^\dagger$ of eigenvalue $\lambda^2>0$ and set $v=-Ju/\lambda$.
The skew relation gives $\|Ju\|^2=-\langle u,J^2u\rangle=\lambda^2$,
$\langle u,v\rangle=0$, and $Jv=\lambda u$.
The orthogonal complement of this pair is invariant under $J$ by
the same relation. Iteration gives
$M=\sum_i\lambda_i(u_i v_i^T-v_i u_i^T)$ with orthonormal pairs and
positive $\lambda_i$. The kernel is left vacant. This also applies
separately in each orthogonal block.

Let $P_i^\dagger=a^\dagger(u_i)a^\dagger(v_i)$. Distinct pair
operators commute and $(P_i^\dagger)^2=0$. In a block with $d$
positive coefficients the normalized power is
$$
 |\psi_r\rangle=Z_r^{-1/2}
       \sum_{|S|=r}\prod_{i\in S}\lambda_i P_i^\dagger|0\rangle,
 \qquad Z_j=\sum_{|S|=j}\prod_{i\in S}\lambda_i^2 .
$$
Empty and full blocks are deterministic. Pair the fixed filled orbitals
among themselves and pair all remaining vacant orbitals arbitrarily,
to complete the orthonormal basis by a total of $V$ pairs.
A fixed even core can also be included as a limit of an AGP in an
enlarged block by letting its pair coefficients tend to infinity
together and increasing the total number of pairs by the number of
core pairs. The terms containing every core pair then dominate.

In particular this covers a single total-number projection of a pure
fermionic Gaussian state, when the projected vector is nonzero.
Here a pure Gaussian state means a vacuum of a full canonical family
of linear Bogoliubov annihilators. To see the assertion directly, its
space of annihilating linear combinations of $c,c^\dagger$ has dimension
$2V$ because all quasiparticle annihilators kill the vacuum and
the single-quasiparticle vectors are orthonormal. The pure creators in
this space correspond to a subspace of certainly filled orbitals since
$\|a^\dagger(u)\psi\|^2=1-\langle n_u\rangle$ for a unit $u$.
Choose a basis adapted to them, factor off the filled core and subtract
their creation terms from every other annihilator. There are no core
annihilation terms because the annihilators mutually anticommute, as
is seen by applying each scalar anticommutator to the nonzero state.
On the remaining orbitals the projection of the reduced annihilator
space onto the annihilation coefficients is injective, hence bijective
by the dimension count. The remaining equations can thus be written
$(c_i-\sum_j M_{ij}c_j^\dagger)\psi'=0$ with $M$ antisymmetric by
the anticommutators. Since $[c_i,B^\dagger]=\sum_j M_{ij}c_j^\dagger$,
$e^{-B^\dagger}\psi'$ is the ordinary vacuum up to scale. Total-number
projection picks the corresponding power of $B^\dagger$.

A geminal pairing only up with down already has balanced spin counts
after total-number projection, in the absence of an unbalanced core.
Projecting a general spin-mixing state a second time to fix spin
populations can leave the class. No general claim about this extra
projection, coherent sums, or arbitrary Jastrow or Gutzwiller factors
is made here.

## 3. A pair-distribution inequality

In a nondeterministic block, $1\le r\le d-1$, use the probability
distribution of $j$-subsets with weights $\prod_{i\in S}\lambda_i^2/Z_j$.
Write $p_i^j$ for the inclusion probability of $i$, and put
$$
 p_i=p_i^r,\qquad q_i=1-p_i,\qquad
 t_i=\sqrt{p_i q_i},\qquad
 \Delta_i^-=p_i-p_i^{r-1},\qquad
 \Delta_i^+=p_i^{r+1}-p_i,\qquad
 \delta_i=\Delta_i^-+\Delta_i^+ .
$$
Both increments are nonnegative and $\sum_i\delta_i=2$ in the block.
Indeed the odds $p_i^j/(1-p_i^j)$ equal
$\lambda_i^2 Z_{j-1}^{(i)}/Z_j^{(i)}$ in the interior, where $(i)$
denotes omission of $i$. Elementary symmetric polynomials in positive
variables are log-concave in the order. One proof builds their
generating function by multiplying by $1+uz$, $u>0$. For coefficients
$b_j=a_j+u a_{j-1}$, expand
$$
 b_j^2-b_{j-1}b_{j+1}
 =(a_j^2-a_{j-1}a_{j+1})
 +u(a_j a_{j-1}-a_{j-2}a_{j+1})
 +u^2(a_{j-1}^2-a_{j-2}a_j).
$$
All three terms are nonnegative for a log-concave sequence positive
on an interval and zero outside, by monotonicity of consecutive ratios.
This proves the claim by induction. The endpoint probabilities are
zero and one. Finally $\sum_i p_i^j=j$.

For $i\ne k$ in the same block set
$c_{ik}^j=p_i^j p_k^j-\mathbb P_j(i,k)$ and $c=c_{ik}^r$.
With negative or impossible orders interpreted as zero,
$$
 c_{ik}^j=\lambda_i^2\lambda_k^2
 \frac{(Z_{j-1}^{(ik)})^2-Z_j^{(ik)}Z_{j-2}^{(ik)}}{Z_j^2}\ge0.
$$
Conditioning at size $r$ on $i$ present leaves the same law on the
other indices as conditioning at size $r-1$ on $i$ absent. The latter
condition raises the inclusion probability of $k$ relative to
$p_k^{r-1}$ by nonpositive covariance. Similarly conditioning at
size $r$ on $i$ absent leaves the size $r+1$ law conditioned on
$i$ present. This can only lower $p_k^{r+1}$. Consequently
$$
 c\le p_i\Delta_k^-,\qquad c\le q_i\Delta_k^+,\qquad
 c\le t_i^2\delta_k .
$$
The last inequality multiplies the first by $q_i$ and the second
by $p_i$ and adds them. With $a_i=t_i\sqrt{\delta_i}$, reversal of
the indices and a geometric mean give
$$
                       \sqrt c\le\sqrt{a_i a_k}.                \tag{2}
$$

The pair-transfer expectation in the chosen phase convention is
$g_{ik}=\langle P_i^\dagger P_k\rangle
=\lambda_i\lambda_k Z_{r-1}^{(ik)}/Z_r$. In fact the two exclusive
occupation probabilities are $p_i q_k+c$ and $q_i p_k+c$, each
obtained from the same omitted polynomial. Thus
$$
 g_{ik}^2=(p_i q_k+c)(q_i p_k+c).
$$
For $h_{ik}=g_{ik}-t_i t_k$ this implies
$$
                c\le h_{ik},\qquad c+h_{ik}\le\sqrt c .         \tag{3}
$$
For the first inequality use $p_i q_k+q_i p_k\ge2t_i t_k$.
For the second, $c\le\min(p_i p_k,q_i q_k)\le t_i t_k$ by
nonnegativity of the probabilities of both present and both absent.
Direct subtraction now gives
$$
 (\sqrt c+t_i t_k-c)^2-g_{ik}^2
 =c(\sqrt{p_i p_k}-\sqrt{q_i q_k})^2
     +2\sqrt c(t_i t_k-c)\ge0.
$$
Here the square root on the left can be taken without a sign ambiguity.

There is a second bound that uses the increments separately. Set
$X_i=\sqrt{\Delta_i^-}$, $Y_i=\sqrt{\Delta_i^+}$ and, for the
two labels in question, write $a=p_iq_k$ and $b=p_kq_i$.
Both are positive in a nondeterministic block. Taking geometric
means of $c\le p_k\Delta_i^-$ and $c\le q_i\Delta_k^+$, and then
interchanging the labels, yields
$$
 c\le\sqrt b\,X_iY_k,\qquad c\le\sqrt a\,X_kY_i .
$$
The tangent inequality for the geometric mean at $(a,b)$ gives
$$
 h_{ik}=\sqrt{(a+c)(b+c)}-\sqrt{ab}
 \le\frac c2\left(\sqrt{a/b}+\sqrt{b/a}\right)
 \le\frac12(\sqrt a\,X_iY_k+\sqrt b\,X_kY_i).
$$
Indeed the first estimate follows by the arithmetic-geometric
mean inequality on $(a+c)\sqrt{b/a}$ and $(b+c)\sqrt{a/b}$.
Adding the average of the two bounds on $c$ gives
$$
 c+h_{ik}\le \tfrac12(\sqrt a+\sqrt b)(X_iY_k+X_kY_i)
           \le \tfrac12\sqrt{\delta_i\delta_k}.                 \tag{3a}
$$
Here $\sqrt a+\sqrt b\le 1$ follows from Cauchy-Schwarz on
$(\sqrt{p_i},\sqrt{q_i})$ and $(\sqrt{q_k},\sqrt{p_k})$.
The other factor is the inner product of $(X_i,Y_i)$ and
$(Y_k,X_k)$.

## 4. Local determinants and the sign of the deficit

The one-particle density matrix is diagonal in the canonical orbital
basis, with each $p_i$ repeated twice. A one-body move between distinct
orbitals cannot map one paired configuration to another. Thus
$F=\sum_i p_i(1-p_i)=R/2$ and $R_b=2\sum_{i\in b}t_i^2$.

Let $U_{xi}$ be the $2\times2$ matrix with columns the restrictions
of $u_i,v_i$ to the spin modes at $x$. Define
$$
 B_{xi}=U_{xi}U_{xi}^\dagger,\qquad d_{xi}=\det U_{xi},\qquad
 T_{x,ik}=\operatorname{Tr}B_{xi}\operatorname{Tr}B_{xk}
                   -\operatorname{Tr}(B_{xi}B_{xk}),
$$
$$
 W_{ik}=\tfrac12\sum_x T_{x,ik},\qquad
 L_{ik}=\operatorname{Re}\sum_x\overline{d_{xi}}d_{xk}.
$$
Then $\sum_i B_{xi}=I_2$ and $G_x=\sum_i p_i B_{xi}$.
The matrix $L$ is real symmetric positive semidefinite. We have
$$
 W_{ik}\ge |L_{ik}|,\qquad W_{ii}=L_{ii},\qquad
 W=W^T,\qquad \sum_k W_{ik}=1 .                               \tag{4}
$$
Indeed $T_{x,ik}$ is the trace of the positive semidefinite matrix
$B_{xk}^{1/2}\operatorname{adj}(B_{xi})B_{xk}^{1/2}$, where the
adjugate of a $2\times2$ positive semidefinite matrix is positive
semidefinite. Its trace is at least $2|d_{xi}d_{xk}|$ by the
arithmetic-geometric mean inequality on its eigenvalues, with
equality for $i=k$. Moreover $\sum_k T_{x,ik}=\operatorname{Tr}B_{xi}$
and $\sum_x\operatorname{Tr}B_{xi}=2$.

Expand the local annihilator $c_{x\downarrow}c_{x\uparrow}$ in
the canonical orbitals. Removing a complete pair $i$ gives the
term $d_{xi}P_i$. For two distinct pairs $i,k$, the four choices
of removed orbitals have squared minors summing to $T_{x,ik}$
by Cauchy-Binet applied to the four columns of $[U_{xi},U_{xk}]$,
after subtracting the two complete-pair minors. These four
outputs are mutually orthogonal because the two remaining single
orbitals identify both removed orbitals. They are also orthogonal
to outputs from different label pairs and to complete-pair
removals. The diagonal probabilities for distinct pairs are
$\mathbb P(i,k)$, and the complete-pair outputs have Gram entries
$g_{ik}$ with diagonal $p_i$. For labels in different blocks
$\mathbb P(i,k)=p_i p_k$ by independence and $g_{ik}=0$ by the
separate number constraints. Deterministic pairs have no
off-diagonal transfer and no occupation covariance.

On the other hand
$\det G_x=\sum_i p_i^2 |d_{xi}|^2+\sum_{i<k}p_i p_k T_{x,ik}$.
Subtracting, the contribution to $\sum_x\det G_x-\langle D\rangle$
from each nondeterministic block $b$ is
$$
 -t_b^T L_b t_b+
 \sum_{\substack{i,k\in b\\i\ne k}}
       (W_{ik}c_{ik}^r-L_{ik}h_{ik}),                          \tag{5}
$$
where $t_b$ is the vector of $t_i$ in the block, and a subscript
$b$ on a matrix indicates the principal submatrix. The sum in
(5) uses **ordered** indices, accounting for the factor one half
in $W$. There are no terms left between different blocks.

Use either $y_i=\sqrt{a_i}$ throughout a block, or
$y_i=\sqrt{\delta_i/2}$ throughout that block. By (2), (3) and
(3a), both choices give $c+h_{ik}\le y_i y_k$. By (4), for
each off-diagonal entry,
$$
 W_{ik}c-L_{ik}h_{ik}
 =\tfrac12(W_{ik}-L_{ik})(c+h_{ik})
  +\tfrac12(W_{ik}+L_{ik})(c-h_{ik})
 \le \tfrac12(W_{ik}-L_{ik})y_i y_k.
$$
The right side vanishes on the diagonal. Dropping the nonpositive
first term of (5), its full expression is bounded above by
$$
 \tfrac12 y_b^T(W_b-L_b)y_b
 \le\tfrac12 y_b^T W_b y_b
 \le\tfrac12\sum_{i\in b}y_i^2.
$$
The last step uses $2y_i y_k\le y_i^2+y_k^2$ and the nonnegative
entries and row and column sums at most one in $W_b$. The first
choice gives
$$
 \sum_{i\in b}y_i^2=\sum_{i\in b}t_i\sqrt{\delta_i}
 \le\sqrt{\sum_{i\in b}t_i^2\sum_{i\in b}\delta_i}=\sqrt{R_b}.
$$
The second gives $\sum_{i\in b}y_i^2=1$. Taking the better bound
in each block, summing, and using Cauchy-Schwarz on $\sum_b\sqrt{R_b}$
proves (1). In particular a single block has deficit at most
$\min\{1/2,\sqrt{F/2}\}$.

## 5. Sharpness and convex mixtures

On two sites $x,y$ choose
$$
 u_\pm=(|x\uparrow\rangle\pm|y\uparrow\rangle)/\sqrt2,\qquad
 v_\pm=\pm(|x\downarrow\rangle\pm|y\downarrow\rangle)/\sqrt2.
$$
Take one pair with coefficients $\sqrt p,\sqrt{1-p}$ in the
two canonical pairs, $0\le p\le 1$. Direct expansion gives
$G_x=G_y=I_2/2$ and the same amplitude
$(\sqrt p-\sqrt{1-p})/2$ for each on-site pair. Hence
$$
 \langle D\rangle=\tfrac12-\sqrt{p(1-p)},\qquad
 R=4p(1-p),\qquad
 \sum_z\det G_z-\langle D\rangle=\tfrac12\sqrt R .
$$
This saturates (1) for every $R$ from zero to one. At $p=1/2$
the two on-site terms cancel and the deficit reaches $1/2$. On 256 sites
one may add 111 doubly occupied spectator sites and leave all
others empty, preserving the deficit and giving 112 particles
of each spin. Repetition on disjoint site pairs also saturates
both bounds for multiple blocks with equal $R_b$ whenever the
dimensions and counts permit. These equality examples pertain
to double occupancy. They do not saturate the energy bound.

The opposite sign can give an extensive excess. Take all canonical
pairs to be on-site pairs with equal coefficients and take power
$r$. Then $\langle D\rangle=r$ and $G_x=(r/V)I_2$ for every $x$,
so the excess $\langle D\rangle-\sum_x\det G_x=r(1-r/V)$ grows
linearly at any fixed filling strictly between zero and full.

A linear energy bound valid for every component survives convex
mixtures of such states. In using (1) for that purpose apply it to
each pure component separately. For example, fill 224 distinct sites
with 112 up and 112 down spins, then take an equal mixture of that
Slater determinant and its spin flip. Both are single-block AGPs.
The averaged $G$ has compression $I_2/2$ at each occupied site,
so the mixture has $\sum_x\det G_x=56$ and $\langle D\rangle=0$.
This violates (1) if one applies the single-block inequality
directly to the mixture.
