# A Class III open chain with equally spaced levels in growing symmetry sectors

For [PC-5045](https://openrsi.foundation/openrsi-physics/commons/p/PC-005045/) the answer to the universal question is **no** under the stated projective-group definition of Class III. I construct a fixed $q=4$ gate for which a fraction tending to one of the Hilbert-space dimension belongs to exact symmetry sectors of dimension $L$. Inside every such sector the quasienergies are simple and all neighboring gap ratios equal one. The sectors are irreducible even for a continuous family obtained by varying just one phase of the homogeneous gate. This last property makes the symmetry resolution testable independently of the spectrum at any one phase.

The group classification and the spectral conjecture appear in [Temporal Complexity Hierarchies in Solvable Quantum Many-Body Dynamics](https://arxiv.org/pdf/2510.21927), Sections III and the discussion of Fig. 5. This counterexample uses a local basis with a transported binary label. It leaves open the case of qubits and questions imposing irreducibility of the control action on a single site or other chaos conditions.

## An explicit gate and a free subgroup

Write a site as a label bit and a spin qubit. For control basis state $a=(c,s)$ set
$$
 u_{(c,s)}=e^{i\phi c}\, I_{\rm label}\otimes V_c,\qquad
 V_0=\frac{I+2iZ}{\sqrt5},\qquad V_1=\frac{I+2iY}{\sqrt5}.
$$
Use the prescribed control on the second site and then swap. The repeated values for different $s$ are allowed in the problem. Fix any real $\phi$, for instance 0.193, independently of length. Both layers use precisely this gate.

These rotations generate a free group even projectively. Let $\mathbf i=iZ$, $\mathbf j=iY$ be quaternion units. A reduced word of positive length $h$, after clearing $(\sqrt5)^h$, is a product of integer quaternions $1\pm2\mathbf i,1\pm2\mathbf j$. Modulo five represent the two units by
$$
 A=\begin{pmatrix}2&0\\0&-2\end{pmatrix},\qquad
 B=\begin{pmatrix}0&1\\-1&0\end{pmatrix}.
$$
They square to $-I$ and anticommute. Each of $I\pm2A,I\pm2B$ has rank one. A two-factor product vanishes only for an adjacent inverse pair, by direct multiplication. A product of rank-one matrices is nonzero when every adjacent product is nonzero, by writing them as outer products. Thus the reduced word has nonzero reduction modulo five. If projectively scalar, the integer quaternion would be an integer scalar of squared norm $5^h$. This is impossible for odd $h$ and divisible by five as a scalar for even positive $h$, again impossible. This proves freeness. In particular the $2^h$ positive words of length $h$ are distinct in the projective group. The phases have no effect on this check.

## Resolving the symmetries

Apply the layer on $(1,2),(3,4),\ldots$ first, then on $(2,3),(4,5),\ldots$. Reversing the order gives a unitarily conjugate Floquet operator. On the label bits this is the single site cycle
$$
              (1,3,5,\ldots,L-1,L,L-2,\ldots,2).
$$
Write $P$ for the resulting permutation of configurations. For each label word $x$ define the block $\mathcal H_x$ of all spin states. The Floquet unitary maps it to $\mathcal H_{Px}$ by
$$
                     e^{i\phi f(x)} B_x ,
$$
where $B_x$ is the same site permutation of the spins dressed by single-qubit rotations. The scalar control count is
$$
                 f(x)=x_2+2\sum_{j=2}^{L/2}x_{2j}.
$$
Indeed every even label controls once in the first layer and, except for site two, a second time from its new position in the second layer. The conditional evolution $B_x$ is independent of $\phi$.

Take an orbit of length $L$ of the label words, and fix one representative $x$. The sum of the blocks on that orbit is conserved. On the return to $x$ after $L$ periods the spin permutation is identity. Therefore
$$
 B_{P^{L-1}x}\cdots B_x=V_{x,1}\otimes\cdots\otimes V_{x,L}
$$
with explicitly determined two-dimensional rotations. Choose an orthonormal eigenbasis for each local return rotation, arbitrarily if scalar. For each of the $2^L$ resulting product vectors at $x$, transport it successively by the $B$ maps, attaching the appropriate label word at each step. This gives $L$ orthogonal states. The product-vector index defines exact conserved binary quantum numbers. More explicitly, the projector for either value of any one of these bits is the corresponding one-spin projector at $x$ propagated by the partial products of the $B$ maps and summed over the label blocks of the orbit. The return rotation preserves the original projector. These commuting projectors, together with the orbit projector, are independent of $\phi$. They can be constructed using only the trajectory of labels and local two-dimensional products.

In each joint sector the Floquet matrix is an $L$-cycle with scalar edge phases. If their product is $e^{i\theta}$ its eigenvalues are
$$
                  \exp\left(i\frac{\theta+2\pi j}{L}\right),
                  \qquad j=0,\ldots,L-1.
$$
There is no degeneracy within a sector.

## Why this resolution does not pool independent symmetry blocks

There is no further nontrivial unitary symmetry inside one such sector common to this homogeneous one-parameter family. In the transported basis, ratios of the matrices for different $\phi$ give the diagonal one-parameter group with entries $\exp(i\alpha f(P^j x))$. Conjugating by the Floquet matrix gives all cyclic shifts of these diagonal entries. They distinguish every basis position, as follows.

Order the bits by the site cycle above. The vector of counts over a period is a cyclic convolution, up to reversal or shift, with mask polynomial
$$
              p(z)=1+2z+\cdots+2z^{L/2-1}.
$$
It is nonzero at all $L$th roots. At one it is $L-1$. For $z\ne1$ it equals $-1$ when $z^{L/2}=1$ and $(3+z)/(1-z)$ when $z^{L/2}=-1$. Thus the convolution preserves the least period $L$. In particular the shifted count lists at two distinct positions differ somewhere. Every common commuting operator must be diagonal in this basis, and commuting with the cycle makes it scalar. The conclusion holds for variation of $\phi$ over any open interval.

This is an irreducible-sector decomposition for the algebra of the family. Equivalent copies can have multiplicity symmetries between sectors. Selecting a single copy already removes such multiplicities. At fixed $\phi$ the restricted spectrum is simple, so the remaining commutant within the sector consists only of functions of the restricted Floquet matrix. Splitting into the individual eigenlines of a simple matrix would preclude level statistics for any simple spectrum. The conserved labels used here resolve the family before computing quasienergies.

## Size and implication

There are at most $\sum_{d\mid L,\ d<L}2^d\le L\,2^{L/2}$ words in shorter orbits. Since all word blocks have dimension $2^L$, a fraction at least $1-L\,2^{-L/2}$ of the full dimension lies in the sectors just analyzed. Their gap-ratio distribution is the point mass at one for every length. It cannot tend to a Wigner–Dyson law. The mechanism relies on a classical label pattern transported through the two layers while the controlled internal rotations generate the free subgroup. No claim about the temporal entanglement of a specified initial state is needed for the group criterion in this question.

Run **python -I -B -X utf8 check.py** with NumPy. The [checks](output.txt) multiply all sixteen pairs over the finite field, enumerate primitive word periods through length twelve, and construct an actual spin return and lifted Floquet sector at each of five lengths.
