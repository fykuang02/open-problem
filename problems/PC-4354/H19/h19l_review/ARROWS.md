# Arrow identities, residuals and finite checks

This is the algebraic companion to the [position-weight argument](README.md). It concerns the H19L branch of [#10485](https://github.com/OpenRSI-Foundation/physics-commons/issues/10485), specifically the [proof](https://github.com/wwwbxy123/physics-commons-solutions/blob/44d100182c536de03935a934a8840cd61bbde49a/pc-4354-h19/PROOF.md), [common algebra](https://github.com/wwwbxy123/physics-commons-solutions/blob/44d100182c536de03935a934a8840cd61bbde49a/pc-4354-h19/h19_common.hpp) and [local verifier](https://github.com/wwwbxy123/physics-commons-solutions/blob/44d100182c536de03935a934a8840cd61bbde49a/pc-4354-h19/verify_loc.cpp). We inspected these sources as text. Neither the upstream program nor its floating-point interval implementation was executed in this audit.

## 1. Conventions and signs

For a list of arrows $A=((u_i,v_i))_{i=1}^k$ let $W(A)$ sum over independent spin labels the word with creators at the $u_i$ in list order and annihilators at the $v_i$ in **reverse** list order. The two modes in one arrow share a spin. Use $W(\varnothing)=I$. Spin rotations cancel in every contracted arrow. Permuting the list has sign $+1$, since there are two permutations. The adjoint reverses each individual arrow, with the same list order. Any triple occurrence among sources or among targets kills the entire word by Pauli exclusion. In particular
$$
 W((x,x))=n_x,\qquad W((x,x),(x,x))=2 D_x.
$$
For three arrow positions the sum over the six permutations of their targets with sources fixed is zero. For a fixed assignment of spins two labels coincide. Pair the permutations by interchanging the corresponding annihilators. Terms with coincident modes vanish individually. Thus equal-source sorting and the signed six-term elimination used in the reference preserve the operator. Repeated target permutations must be counted with multiplicity. A rewrite dividing by the multiplicity of its own word is valid whenever this multiplicity is positive. Strict lexicographic decrease suffices for termination. Linear independence of the terminal words is unnecessary.

In the product $W(A)W(B)$ contract any partial matching from targets of $A$ to sources of $B$ at identical sites. Replace each matched pair $(u,v),(v,w)$ by $(u,w)$. Retain all unmatched arrows. Each matching has coefficient $+1$ even when it yields a duplicate list. One way to see the sign is to commute the outermost annihilator of the first word through the second. An uncontracted annihilator crosses an even number of modes. On contraction with the $j$th creator, bringing that creator's partner annihilator to the end incurs the same sign $(-1)^{j-1}$ as moving to the creator. Apply the argument to the remaining first word.

For odd fields use $O_\tau(y,A)=W(A)c_{y\tau}$. Write $B^{\rm rev}$ for the list with reversed arrows. The direct product $\sum_\tau O_\tau(y,A)^\dagger O_\tau(z,B)$ uses $W(A^{\rm rev})W(B)$ with the extra arrow $(y,z)$ appended after contraction. For the reversed product the following operator identity avoids any convention about orientation of a free spin line,
$$
 \sum_\tau O_\tau(y,A)O_\tau(z,B)^\dagger
 =2\mathbf1_{y=z}W(A)W(B^{\rm rev})
 -W(A) W((z,y)) W(B^{\rm rev}).
\tag{1}
$$
It follows immediately from $\{c_{y\tau},c_{z\tau}^\dagger\}=\mathbf1_{y=z}$. In the second term the two ends of the middle arrow may each remain free or contract to the adjacent list. In particular the doubly connected term has coefficient $-1$. In the first term the two external labels have been summed out, giving $+2$. These rules agree with the branches of the upstream emission routines. Cancellation of the uncontracted parts between direct and reversed products holds in a real expectation as they are negative adjoints. No such cancellation is needed to evaluate (1).

For a one-dimensional character $\chi\colon G\to\{1,-1\}$ of a point subgroup $G$, the tested operators are $\widetilde O=|G|^{-1}\sum_{g\in G}\chi(g)\,gO$. In a point-group invariant functional the two group sums in a quadratic product reduce to a single $|G|^{-1}\sum_g\chi(g)$ applied to the product with only the right argument transformed. This factor follows by fixing $g_1^{-1}g_2$. It is the same for the two Gram forms and the commutator forms. The Hamiltonian and total number commute with the transformations. Let $P_0,P_1$ denote the direct and reversed spin sums respectively, $HO_j=[H,O_j]$ and $G_p,G_h$ the two Gram matrices. With the group averages understood the two energy matrices are
$$
 (K_p)_{ij}=P_0(O_i,HO_j)+\mu(G_p)_{ij},\qquad
 (K_h)_{ij}=-P_1(O_i,HO_j)-\mu(G_h)_{ij}.
$$
Indeed $[N,O_j]=-O_j$ and $[H,O_j^\dagger]=-[H,O_j]^\dagger$. Both Gram matrices are real symmetric in the symmetrized state. The contraction convention for a real multiplier is $\sum_{ij}Z_{ij}K_{ij}$. Thus the upper-triangular Gram terms get factor two off the diagonal, and the commutator terms need the full matrix if skew multipliers are present. An upper-triangular skew entry $s$ contributes $s(K_{ij}-K_{ji})$, which is controlled by the averaged stationarity argument. The chemical terms use only the symmetric part of $Z$.

## 2. Positive costs and anchoring

For the source and target multisets $S,T$ define $A_\sigma,B_\sigma$ as their strings of annihilators, taken in reverse order. For positive $w_S,w_T$ with $4w_Sw_T=1$ the Cauchy and arithmetic-geometric mean inequalities give
$$
 |\omega(W)|\le
 \sum_\sigma\left[w_S\omega(A_\sigma^\dagger A_\sigma)+
                   w_T\omega(B_\sigma^\dagger B_\sigma)\right].
$$
For either multiset the sum of diagonal products factors into $n_x$ for a site occurring once and $2D_x$ for a site occurring twice. Identical spins at a repeated site vanish. With $d$ distinct sites and a repeated site $y$ this gives the upper operator $2^d D_y$. Without repetitions use the diagonal inequality
$$
 \prod_{j=0}^{d-1} n_{x_j}
 \le\prod_{j=0}^{d-1}(1+D_{x_j})
 \le 1+\sum_{j=0}^{d-1}2^j D_{x_j}.
$$
The last step is the telescoping expansion in the chosen order. The ordering only affects the individual site costs. The reference weights for a repeated and a nonrepeated side are $(2,1/8)$ through three arrows and $(1,1/4)$ thereafter. When the two types agree it uses $(1/2,1/2)$. All satisfy the required product.

At node $i$, subtract a common anchored polynomial $\Theta$ from the expansion of $s_i n_0$ plus the two positive Gram contributions and the signed tests. Any fixed choice of $\Theta$ works with a newly charged residual. Assign the exact constant plus the constant part of the residual bound to $C_i$. Sum double-occupancy costs at each spatial orbit about the fixed origin to get $d_{iy}\ge0$. In this stage only point symmetries and adjoint symmetry of the real expectation may be used alongside operator identities. Translating an arrow list within the packet before averaging can change its expectation. The reference distinguishes this step by its zero-period convention. Its stabilizer averaging and target straightening leave the expectation unchanged, including when the adjoint swaps the two site multisets.

Taking $d_y=\max_i d_{iy}$ before selecting the local node allows an arbitrary selection at each origin. After spatial averaging, the contribution of all these costs is $(\sum_y d_y)\bar D$, with $\bar D=\operatorname{av}_x\omega(D_x)$. Only now can one reduce by translations. Let $h_0$ be normalized to satisfy $\bar\omega(h_0)=\omega(H_L)/V$. Its averaged arrow form is $-4W((0,e_1))+(U/2)W((0,0),(0,0))$ by square symmetry and reality. The coefficient four counts two axes and the two directions of each hop, with both spin labels already included. The translation-invariant residual $\Theta-\lambda h_0-\nu n_0$ has an upper bound of the form
$$
 c_{\rm id}+r_{\rm const}+(2c_{\rm pair}+r_{\rm double})\bar D.
$$
Here $c_{\rm pair}$ is the signed coefficient of the onsite two-arrow word, and the $r$ terms are nonnegative costs for all remaining words. Consequently in (7) of [the main note](README.md) one can take
$$
 d=2c_{\rm pair}+r_{\rm double}+\sum_y d_y,\qquad
 B_0=c_{\rm id}+r_{\rm const}+\nu\rho+\max(0,d)\rho/2 .
$$
The last term uses $0\le\bar D\le \rho/2+o(1)$. A negative value of $d$ can be discarded only as an upper bound. The independent field interpolation uses the algebraic inequalities at this stage, before replacing any signed test by its ground-state estimate.

## 3. Optional tighter bounds on the double occupancy

Write $\kappa=V^{-1}\sum_{i,j\sim i}\sum_\tau\omega(c_{i\tau}^\dagger c_{j\tau})$, summing **directed** bonds. Then $e(\rho)+o(1)=8\bar D-\kappa$. Suppose $e(\rho)\le E$. Every momentum occupation for each spin lies in $[0,1]$. Summing the positive part of $2(\cos k_x+\cos k_y)$ over the torus gives $\kappa\le16/\pi^2+o(1)$ including both spins. Indeed the substitution $k_x=u+v,\ k_y=u-v$ preserves Haar measure, and the integral of the positive part is half the absolute integral. This yields
$$
 \bar D\le (E+16/\pi^2)/8+o(1).
$$

For a lower estimate decompose the directed spin-summed hop from $j$ to $i$ by the local initial and final occupancies. The channel moving a single particle to an empty site is a partial isometry, with absolute expectation bounded by the average of the two vacancy probabilities. The channel moving a particle from a double to a single has the same bound with the two double probabilities. This follows by Cauchy applied to the initial and final projections of each channel. The remaining pair-creation channel takes two singles to a double at $i$ and a hole at $j$. Its norm is $\sqrt2$, since the two opposite-spin basis vectors map with unit modulus to the same state. Thus its expectation is bounded in modulus by $\sqrt{2\omega(D_i)}$. The pair-destruction channel is the adjoint of the corresponding reverse hop, with bound $\sqrt{2\omega(D_j)}$. Averaging the first two channels over directed bonds costs at most $4(1-\rho+2\bar D)+o(1)$, since the mean vacancy probability is $1-\rho+\bar D+o(1)$. Concavity of the square root bounds the last two by $8\sqrt{2\bar D}$. It follows that
$$
 e(\rho)\ge -4(1-\rho)-8\sqrt{2\bar D}-o(1),\qquad
 \bar D\ge\frac{[-E-4(1-\rho)]_+^2}{128}-o(1).
$$
Both refinements are bounds in the spatial average. Use the upper endpoint for $d>0$ and the lower endpoint for $d<0$. The resulting dependence on the field must be included when verifying any scalar envelope.

## 4. Independent finite checks

Run with the Python standard library from this directory. The second command takes the directory containing the three pinned [loc files](https://github.com/wwwbxy123/physics-commons-solutions/tree/44d100182c536de03935a934a8840cd61bbde49a/pc-4354-h19/certs).

~~~console
python -IBS arrows.py
python -IBS operators.py PATH_TO_CERTS
~~~

* [arrows.py](arrows.py) constructs sparse Fock matrices and compares them to both position-labelled matching formulas on 900 pairs over two sites and 4,950 pairs over three sites. It also verifies 100 six-term identities and 879 diagonal inequalities through five arrows. [Output](arrows.txt).
* [operators.py](operators.py) reads only the headers through the last local commutator polynomial in each input. It checks the groups, their characters and the exact commutators in both spins. Its derivation expands each letter of the original word, including the opposite-spin density term, then normal-orders the resulting products using adjacent CAR swaps with the contraction term. The comparison uses arbitrary-precision integers in common scale $2^{20}$. The three headers give 118, 226 and 118 identities counting both spins and repeated blocks in different files. The maximal coordinate radius is five and the largest input term contains two arrows. Coordinates including one-hop extensions are distinct modulo $L$ for $L\ge13$ whenever distinct before periodization. [Output](operators.txt) includes the hashes of the consumed header bytes.

The tests leave the PSD payload, the large residual contractions and the angular maximization for separate verification. The written arguments cover arbitrary supports and the limits in volume.
