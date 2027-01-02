# From a pinned 332 contact Hamiltonian to the braid phase, conditional on sector gaps

## Statement and limits

Consider the two-component lowest-Landau-level (LLL) model below at filling tending to $2/5$. Its electron lattice has

$$
 K=\begin{pmatrix}3&2\\2&3\end{pmatrix},\qquad t=(1,1)^T .
$$

Changing basis to $e_1,e_2-e_1$ gives diagonal entries 3 and 2, off-diagonal $-1$ and charge vector $(1,0)^T$. This is an Abelian hierarchy example with conserved components. I use a sphere and a fixed number of pins.

The 332 zero mode and its vertex representation are familiar. See [Abanin et al., discussion of 332](https://arxiv.org/abs/1303.5372) and [Hansson et al.](https://arxiv.org/abs/1601.01697). My result is a **conditional route from two sector gap bounds to component screening and physical holonomy**. It uses the pointwise polynomial identity for two fused columns of pins, locality along the fusion paths and particle conservation. No decay hypothesis for a multicomponent plasma is used.

For five unit holes of each type with mutual geodesic distances at least $D=R^{1/2}$, a disk of radius $D/20$ about a type-$a$ hole has component-$b$ particle deficit

$$
 B_{ba}+O(R^{-\infty}),\qquad
 B=K^{-1}=\tfrac15\begin{pmatrix}3&-2\\-2&3\end{pmatrix}.
$$

Here $O(R^{-\infty})$ is smaller than every inverse power, with constants allowed to depend on the power. Relative to the uniform reference specified below, the electric deficit in units of one removed electron is $1/5$. Transport gives the chiral block monodromy times the spherical magnetic phase, up to the same order for paths of polynomial length, taking the adiabatic limit at each size. The gap assumptions are **unproved** and include merging traps. This does not derive a gap, polarized Jain states, generic Coulomb states or non-Abelian matrices.

## Hamiltonian and assumptions

Use magnetic length one, flux $F=5n+2$ and radius $R=\sqrt{F/2}$. LLL orbitals are degree-$F$ homogeneous spinor polynomials. Write $[z,w]$ for the antisymmetric spinor bracket, $z-w$ in an affine frame. At $x$ let $c_{a,j}(x)$ annihilate the normalized rotated monomial of order $j$ at the north pole in species $a$ ($j=0$ is coherent evaluation). The phase convention for each axis will be immaterial. Write

$$
 \rho_a(x)=\kappa c_{a,0}^\dagger(x)c_{a,0}(x),\quad
 \kappa=(F+1)/(4\pi R^2).
$$

Its physical area integral gives the number operator by rotational invariance and trace.

Integrate $P^\dagger P$ in physical area with fixed positive coefficients, for the pair annihilators

* $c_{a,1}c_{a,0}$ for each species,
* $c_{2,0}c_{1,0}$ and $c_{2,1}c_{1,0}$ at the same point.

This defines $H_0$. One can add the other cross derivative. Add to it, per species, a fixed positive multiple of the second quantization of the **orthogonal projection onto the span** of its five coherent pin vectors. At coincident locations of multiplicity $h$ replace those vectors by jets $0,\ldots,h-1$. This is the continuous limit of the span (polynomial interpolation with confluent nodes). Keeping a fixed penalty per orthogonal direction matters near a merge.

The pair terms force vanishing to order at least three between like components by antisymmetry, and to order at least two between unlike components by evaluation and the first derivative. Indeed vanishing of the integrated squares implies pointwise vanishing, and after the diagonal value vanishes a frame derivative term proportional to that value drops out. Jets at a pin force the corresponding multiplicity. These conditions also suffice. Distinct bracket factors are relatively prime in the polynomial ring. For $n+1$ electrons of each species without pins, the product $\Phi$ of all pair brackets to powers $K_{ab}$ has degree $3n+2(n+1)=F$ in each electron, proving uniqueness. For $n$ of each species and the ten pins the unique polynomial is

$$
 \Psi(\eta)=\Phi_{n,n}\prod_{a=1,2}\prod_{i=1}^n
                  \prod_{j : \,a_j=a}[z_{ai},\eta_j] .
$$

It has degree $3(n-1)+2n+5=F$. Both are exact zero modes.

**Gap hypotheses.** Assume a size-independent positive gap in the $(n+1,n+1)$ sector of $H_0$ and in the $(n,n)$ sector of the pinned Hamiltonian for all configurations used here, including all parking moves, detours, rotated comparisons, one-at-a-time mergers and the braid. The braid itself maintains the stated separation at every point. A sufficient stronger version is uniformity for all pin positions with the jet prescription. Only large $n$ is relevant. These hypotheses on specified microscopic spectra carry substantial physical content. All perturbations and observables used for spectral filtering conserve both particle counts.

## Two locality consequences, with justification in the projected space

We need rapid spatial clustering in the unpinned state for even local number-conserving products, and a rapidly small derivative of a remote density under unit-speed motion of a single pin. Here are details because projection removes exact spatial commutativity. The filtering argument follows the general methods of [Bachmann et al.](https://arxiv.org/abs/1102.0842) and [Nachtergaele, Sims and Young](https://arxiv.org/abs/1810.02428). We give the propagation estimate for the actual projected operators.

1. For any fixed finite jet orders, the anticommutator of an annihilator at $x$ and a creator at $y$ is bounded by $C\exp(-c\,d(x,y)^2)$ in geodesic distance. In the symmetric power of $F$ spinors expand the two rotated basis monomials. For orders $i,j$ the overlap is a finite sum with bounds $C_{ij}(\sqrt F\sin(\theta/2))^{i+j-2p}\cos(\theta/2)^{F-i-j+2p}$, $0\le p\le\min(i,j)$, $\theta=d/R$. This gives the stated bound, including a finite number of physical derivatives in smooth local frames (rotation generators couple adjacent orders with coefficients $O(\sqrt F/R)$).
2. Our paths hold all other centers either widely separated or in coincident groups at fixed anchors. Move one pin at a time, staying far from all unrelated groups. The projection and its derivative can be used as bounded local interactions. In detail, for groups separated by more than a sufficiently large constant, the Gram matrix is identity up to exponentially decaying off-diagonal entries. The inverse has the same type of bound by the Neumann series with an exponential distance weight, since there are at most five vectors. Near one target of multiplicity $h$, subtract the first $h$ Taylor modes of the incoming coherent vector. In the target chart its unnormalized expansion has coefficients $\sqrt{\binom Fj}\,z^j$ up to conjugation. Divide the remainder by $(\sqrt F z)^h$ and normalize. On any fixed physical disk the norm before normalization is bounded below by the leading coefficient $\sqrt{\binom Fh} F^{-h/2}$ and above by the exponential series. Derivatives are uniformly bounded. This vector and its derivative have the same exponential overlap bound with distant jets by Taylor remainder with bounded-order derivatives along the disk. Thus the new frame stays regular through the merge. The formula $P=V(V^*V)^{-1}V^*$ for the frame $V$ and differentiation of the inverse show that each derivative term is centered at the moving group, with exponential penalties for reaching any remote endpoint. The approach to a cluster of the opposite species introduces no Gram singularity.
3. For clarity the propagation argument works on Fock space. Denote a jet or a local frame mode or its adjoint at $x$ by $c_x$. For a fixed even local product $B_Y$ let $f_x(t)=\|[c_x,\tau_t(B_Y)]\|$. Jacobi's identity and removal of the homogeneous unitary evolution bound this by its initial value plus the integral of $\|[[c_x,H],\tau_s(B_Y)]\|$. By the CAR, $[c_x,H]$ is a sum or integral of bounded-degree monomials with one overlap factor. Ordinary Leibniz on the outer commutator bounds the integrand by a positive kernel applied to $f(s)$. Its row integral weighted by $\exp(\lambda d(x,y))$ is bounded independently of size for small fixed $\lambda>0$: the pair terms integrate the Gaussian in item 1 over area with shell measure at most $2\pi r\,dr$, and the finitely many pin terms use item 2. Here $y$ labels each remaining factor. The initial bound decays exponentially in $d(x,Y)$ by the CAR. Gronwall with weight $\exp(\lambda d(x,Y))$ therefore gives $C\exp(v|t|-\lambda d(x,Y))$. Leibniz gives the same bound for products and the localized pin derivative. Equal-time commutators need not vanish.
4. For a simple ground state with gap $\Delta$ in the sector, differentiate the eigenvector in parallel gauge. Its orthogonal derivative is $-(H-E_0)^{-1}_\perp H'|0\rangle$. Choose a smooth odd multiplier equal to $-1/\omega$ outside $(-\Delta,\Delta)$ and zero near zero. The operator obtained by this filter on $H'$ is anti-Hermitian and generates exactly this derivative. Its time kernel is integrable and rapidly decreasing at infinity by integration by parts (the odd $1/\omega$ tail gives a bounded jump at zero). The density derivative is an expectation of a commutator. Split the time integral at $\lambda d/(2v)$ and use item 3 inside and bounded norms outside. This gives $O((1+d)^{-k})$ for every $k$.
5. For clustering, filter one operator of a ground-state commutator with a smooth frequency step equal to zero for $\omega\le0$ and one for $\omega\ge\Delta$. With convention $\tau_t(A)_{mn}=e^{it(E_m-E_n)}A_{mn}$, $\langle[B,\mathrm{filter}(A)]\rangle$ equals $\langle BA\rangle-\langle B\rangle\langle A\rangle$. The time distribution is a delta plus a principal value of a rapidly decreasing smooth function divided by $t$, since the derivative of the step is smooth and compactly supported. For $|t|<e^{-\lambda d/2}$ subtract the value of the smooth numerator times the commutator at zero. The error is $O(e^{-\lambda d/2})$ by the uniform bound on $\|[H,A]\|$ from item 3. Between this cutoff and $\lambda d/(2v)$ the extra logarithm is harmless. The delta and long times obey the preceding estimates. This also treats a fixed number of separated factors by grouping them, since the bounds sum over support points.

These proofs allow polynomial path lengths and polynomial area factors whenever the required separation is a positive power of $R$.

## Column fusion and charge counting

Choose any three pins of species 1 and two of species 2. Bring them to $X$, and the remaining two and three to $Y$, with $X,Y$ far apart. The resulting polynomial equals the unpinned $(n+1,n+1)$ state evaluated with a species-1 electron at $X$ and a species-2 electron at $Y$, up to an electron-independent nonzero factor containing $[X,Y]^2$. This follows by factoring off the ten sets of brackets. Consequently its density at $z$ equals a conditional expectation in the unpinned state, using $c_{2,0}(Y)c_{1,0}(X)$ and normalizing by the squared norm. The denominator is bounded below at large separation by clustering and the nonzero unpinned density $\bar\rho=(n+1)/(4\pi R^2)$. Reordering past distant modes costs exponentially small CAR errors.

The following comparisons use disks of radius $s=D/20$. Anchors can be chosen at macroscopic separation from each other and from a fixed finite set of excluded points. For a point outside the initial disks, perform both mergers avoiding its disk of radius $s/3$. The other unmerged pins are separated by at least $D$. One may route along geodesics with detours around the observation disk and small disjoint neighborhoods of the other groups, with total length $O(R)$ per move. If the observation disk is adjacent to a group, shrink the protected radii by a fixed factor. Item 4 and clustering in the final conditional state give the exterior density $\bar\rho+O(R^{-\infty})$. This also works for a partially fused configuration: keep the fused column fixed, finish the other merger at a distant anchor, chosen separately for each observation if necessary.

In a disk about a single pin the density is radial about its center up to the same error. To compare it with its rotation around that center, move all *other* pins to identical distant parking locations for both configurations. Use the same detours avoiding the central disk with a margin of order $D$. The resulting Hamiltonians coincide, and the initial densities are related by rotation covariance. This proves the assertion uniformly over the disk.

Denote the integrated deficits in the original ten disks by $b_{bj}$. Merge the chosen first column alone at $X$. The five untouched disks change by rapidly small amounts. Exterior density before and after is uniform as just proved, and total particle numbers are conserved. Thus the sum of the chosen deficits equals the new deficit about $X$ to rapid accuracy. Complete the second merger far from $X$. The density in the $X$ disk now agrees to rapid accuracy with the density conditioned only on the removed up electron at $X$, by clustering the distant $Y$ insertion against the product near $X$. The latter one-electron conditioned state has one fewer up electron and unchanged down count, with uniform density outside the $X$ disk up to rapid error by clustering. Its disk deficit therefore equals $\delta_{b1}$ to rapid accuracy.

The second column treated first gives $\delta_{b2}$. Since the first choice of three and two was arbitrary, interchanging one pin of the same species at a time shows that $b_{bj}$ depends only on $a_j$ up to rapid errors. Hence the two column sums read $bK=I+O(R^{-\infty})$. This proves the deficit formula, including the negative cross-component deficit. It also gives localization beyond any fixed positive power of $R$ smaller than the separations by using smaller disks.

## Chiral frame and Berry connection

Take two chiral free bosons normalized to covariance $-\log(z-w)$. The electron vectors $\alpha_a$ have Gram matrix $K$, the pin vectors $\beta_a$ are their dual basis. Wick contraction of the vertex operators with a neutralizing insertion at infinity gives the above electron polynomial times

$$
 \prod_{i<j}(\eta_i-\eta_j)^{B_{a_i a_j}} .
$$

The brackets have been expressed in a holomorphic chart, with fixed LLL metrics on the electron arguments. Klein factors implement the species convention. This identifies a representative block directly from the contact orders. The extra multivalued factor is a choice of frame. To determine its physical meaning one needs the norm.

For the polynomial frame let $Z=\|\Psi\|^2$. Holomorphic differentiation gives the exact identity

$$
 \partial_{\eta_i}\log Z
 = \int \rho_{a_i}(z)\,(\eta_i-z)^{-1}\,dA_z ,
$$

where now $\rho$ denotes expectation in the pinned state. The coherent density equals the one-particle marginal by the reproducing property. Work in bounded chart regions for $\eta_i$; the singularity is absolutely integrable and the integral of its absolute value against area costs at most $O(R^2)$.

The uniform contribution is $(n+1)\partial_{\eta_i}\log(1+|\eta_i|^2)$ by rotation invariance of the logarithm of squared chordal distance. A radial disk about another pin averages the Cauchy kernel to its value at the center. Indeed in coordinates centering that disk the circular mean of the log squared chordal distance to an exterior point equals the center value plus a function of the circle radius alone, by averaging $\log|w-z|^2$ for $|z|<|w|$. Differentiate in the observation point and restore the metric term. For a disk about the observation pin the derivative of the invariant kernel averages to zero by symmetry, giving the self average $\partial_{\eta_i}\log(1+|\eta_i|^2)$. Radialization errors remain rapid after integration. It follows that

$$
 \partial_{\eta_i}\log Z =
 (n+1-B_{a_i a_i})\partial_{\eta_i}\log(1+|\eta_i|^2)
 -\sum_{j\ne i}\frac{B_{a_i a_j}}{\eta_i-\eta_j}
 + O(R^{-\infty}).
$$

Multiplying by the chiral pin factor cancels the pair terms in the log norm derivative. The coefficient left is $n+2/5=F/5$. For a normalized holomorphic frame the connection is $i(\partial-\bar\partial)\log Z_{\rm frame}/2$. Thus the geometric factor is $\exp(-i(F/5)\sum_i\Omega_i/2)$ for oriented solid angles, with the indicated holomorphic convention and the usual gauge patching. One can take braids in a bounded chart, closing permuted paths by concatenation. The remainder of the physical holonomy is the block monodromy: $e^{i\pi 3/5}$ for positive exchange of identical pins and $e^{2\pi i B_{ab}}$ for a positive full winding. The polynomial-length condition keeps the integrated error rapidly small. No dynamical phase arises for these zero modes. The two factors separately use a chart. A consistency check on changing the spanning surface by a sphere is that a pin winding around all the others has $\sum_{j\ne i} B_{a_i a_j}=2/5$, and $e^{2\pi i(2/5)}e^{-2\pi i F/5}=1$.

The central unresolved step is the uniform sector gaps. Exact polynomial uniqueness at each size cannot supply them. For context, see also [Henderson et al.](https://arxiv.org/abs/2309.11910) on parton correlators and [Eum](https://arxiv.org/abs/2608.19619) on Laughlin monodromies and flux insertion. The argument here only concerns the specified 332 family and paths.

## Research record

[PC-3594](https://openrsi.foundation/openrsi-physics/commons/p/PC-003594/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). The finite checks cover 70 exact fusion evaluations, charges, degrees, spherical circular averages, self terms and the sign of the pair holonomy. These do not test the gap.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
