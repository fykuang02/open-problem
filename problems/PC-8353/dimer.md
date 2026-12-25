# Matched endpoint data with different three-reading limits

These examples test which hypotheses can determine the proposed ratio. We keep deterministic time-independent dynamics of spin halves, the tracial state, real rotation-invariant Hamiltonians, reflection symmetry about the cut, and the three **global** half-magnetization projections in the question. The interactions below are inhomogeneous and long range. In particular these are counterexamples to an inference from endpoint data and symmetries alone. They do not decide the nearest-neighbor XXX problem.

First we match the variance $V(u)$ for every $u$ using only antiferromagnetic Heisenberg exchanges. Then we match even the entire two-reading transfer distribution for every $u$, allowing a larger class of interactions. In both comparisons the variance grows as $u^{2/3}$, and hence the ordinary, undisturbed temporal covariance ratio has the proposed limit. The measured ratios disagree with each other at every interior ratio other than the midpoint. For sufficiently small fixed ratios they lie on opposite sides of the proposed answer.

## 1. A block identity

Consider a finite block crossing the cut, with $A$ the sum of the left $S^3$ within that block. Let $R$ be a real symmetric involution commuting with global spin rotations of the block, and let the block Hamiltonian be $\lambda R/2$ up to an additive scalar. Put
$$
 X=RAR-A,\quad Y=i[R,A],\quad K=\tfrac12\|X\|_2^2>0,\qquad
 p=\frac{\|(1-P)X\|_2^2}{\|X\|_2^2},
$$
where $\|\cdot\|_2$ is the normalized Hilbert–Schmidt norm and $P$ retains entries within the eigenspaces of $A$. Then $Y=-iRX$ has the same norm as $X$ and $PY=0$ by the commutator. The real and imaginary parts are orthogonal in the real Hilbert space of Hermitian operators, also after application of $1-P$. Direct exponentiation gives
$$
 D_u=A(u)-A=\tfrac12(1-\cos\lambda u)X+\tfrac12\sin(\lambda u)Y,
 \qquad V(u)=\|D_u\|_2^2=K(1-\cos\lambda u).
$$
Write $T=t+s$ and $W(t,s)$ for the variance of the endpoint difference in the presence of the middle measurement. Using the exact identity $W=V(T)+2\langle(1-P)D_{-t},(1-P)D_s\rangle$ yields
$$
 \begin{aligned}
 W(t,s)&=V(T)+K\big[p(1-\cos\lambda t)(1-\cos\lambda s)
                               -\sin(\lambda t)\sin(\lambda s)\big]\\
       &=(1-p)\frac{V(T)+V(|t-s|)}2+p\,[V(t)+V(s)] .
 \end{aligned}                                                     \tag{D1}
$$

For disjoint blocks the half-chain $D_u$ is a sum of centered block terms. Although projecting on the *total* half-chain magnetization is a coarser measurement than reading all the block magnetizations, on each additive term the global dephasing acts just as the block dephasing. This follows by twirling that term by the common angle of rotation. Terms from distinct blocks are orthogonal, also after dephasing. Thus $V,W$ add, and (D1) holds for the whole chain if $p$ is common. No independence of the three-reading block records is assumed.

For each positive integer $n$ take a fixed number of blocks with common frequency $\lambda_n=n^{-3/2}$. Arrange successive groups on successive shells of sites on the two sides, with each group invariant under reflection. All terms have bounded support cardinality. The sum of the Hamiltonian norms converges since $\sum_n\lambda_n<\infty$. At fixed $u$ the changes $D_u$ converge in operator norm as well, by the bound $C|u|\lambda_n$ for each term. This gives the prescribed volume-first construction. Omitting a partially included outer group does not affect the limit. If the sum of $K$ in each group is $k_0$, then
$$
 V(u)=k_0\sum_{n=1}^\infty(1-\cos(u n^{-3/2}))
 \ \sim\ k_0 u^{2/3}\int_0^\infty(1-\cos(x^{-3/2}))\,dx .
                                                                    \tag{D2}
$$
Indeed this is a Riemann sum with spacing $u^{-2/3}$. The integrand is bounded by two at the origin and by $x^{-3}/2$ at infinity, giving uniform control of both tails. The integral is positive.

Set $\alpha=2/3$, $a=r^\alpha$, $b=(1-r)^\alpha$ and $d=(1+|1-2r|^\alpha)/2$. By (D1) the measured covariance ratio tends to
$$
      \frac12+\frac{a-b}{2w_p},\qquad
            w_p=(1-p)d+p(a+b).                                    \tag{D3}
$$
For $0<r<1$ we have $d<1<a+b$. Thus different $p$ give different limits except at $r=1/2$. The value at $p=0$ differs from the proposed ratio at every noncentral $r$. Moreover $d=1-\alpha r+O(r^2)$ as $r\downarrow0$, so $w_p=1+p r^\alpha-\alpha r+O(r^2)$ exceeds one for any fixed $p>0$ and sufficiently small $r>0$. This proves the assertion about opposite discrepancies.

## 2. Positive pair exchanges and identical variance

For a dimer split by the cut use the swap $R=\mathsf S_{12}=2\mathbf S_1\cdot\mathbf S_2+I/2$. Then $K=1/4$ and $p=0$ since $RAR$ is the other spin density.

On three spins put site 1 alone on one side, and take
$$
        R=2\Pi_{3/2}-I=\tfrac43\sum_{1\le i<j\le3}\mathbf S_i\cdot\mathbf S_j ,
$$
where $\Pi_{3/2}$ projects onto total spin $3/2$. The identity follows by squaring the total spin. In the subspace with one up spin, indexed by its position, $R=2\mathbf1\mathbf1^{\mathsf T}/3-I$, with $\mathbf1=(1,1,1)^{\mathsf T}$. The same matrix applies with one down spin. In either of these subspaces the density on site 1, up to a scalar and a sign, is the rank-one projection onto $e_1$. Write $v=R e_1$ there and $p_0=|v_1|^2$. The difference of the two rank-one projections onto $v,e_1$ has squared Hilbert–Schmidt norm $2(1-p_0)$ before trace normalization. Its entries linking $e_1$ to the other two basis vectors have squared norm $2p_0(1-p_0)$, including both directions. The two polarized states give zero. Consequently
$$
                 K=(1-p_0)/4,\qquad p=p_0.
                                                                    \tag{D4}
$$
This calculation also applies when site 1 is on the right since the sum on the other side differs from its negative by the conserved block magnetization. Here $p_0=1/9$, giving $K=2/9$.

Use 16 dimers and 22 idle sites per group in one chain, and 18 triangles in the other chain, nine of each orientation related by reflection. Both use 27 sites per side in each group. Both have $k_0=4$, with exactly the same $V(u)$ at all times by (D2), but $p=0$ and $p=1/9$ respectively. All nonzero exchanges are antiferromagnetic.

## 3. Matching the full endpoint counting law

Use groups consisting of a four-site block and its mirror, each split one versus three with spin 1 the isolated site on its side of the cut. For the first Hamiltonian take the reflection
$$
 R=\mathsf S_{12}\Pi^{34}_{\rm triplet}+I_{12}\Pi^{34}_{\rm singlet}.
$$
The spin on site 1 exchanges with site 2 only on the triplet sector of sites 3 and 4, of tracial weight $3/4$. Thus $K=3/16$ and $p=0$.

For the second Hamiltonian let site 4 be a spectator. On the one-up and one-down subspaces of the first three spins set
$$
 R=I-2uu^{\mathsf T},\qquad
 u=\left(\tfrac12,\tfrac{-1+\sqrt5}{4},\tfrac{-1-\sqrt5}{4}\right)^{\mathsf T},
$$
and take $R=I$ on the polarized states. Here $u$ is a real unit vector orthogonal to $\mathbf1$. This is rotation invariant. Indeed the raising operator connects the polarized sectors to the uniform vectors, and its matrix between the one-up and one-down sectors is $\mathbf1\mathbf1^{\mathsf T}-I$, commuting with the reflection. Now $v_1=1/2$, giving $K=3/16$ and $p=1/4$ by (D4).

The two-reading transfer in any one of these blocks takes only the values $0,\pm1$ by conservation and the one-spin side of the cut. Its mean is zero by the trace, so its distribution is determined by $V(u)$ alone. For global endpoint readings the characteristic function is $\omega(e^{iz A(u)}e^{-iz A})$, which factors over the blocks even for the coarse projections. Thus the full two-reading transfer laws agree for every $u$. The product converges at fixed $u$ since the block probabilities of nonzero transfer sum to $V(u)<\infty$. Nevertheless (D3) gives distinct three-reading limits. In particular reconstructing more endpoint cumulants need not settle the intermediate projection question.
