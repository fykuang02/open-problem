# Free ends, zero flux and the signed antiperiodic sector

Use an even circumference $L\ge4$ with columns $0,\ldots,L-1$ and unit lattice edges. The physical strip has $M$ rows and free ends. We will also close the vertical direction into an auxiliary torus with even $M\ge4$. The height of the **physical** strip has no parity restriction. Throughout, $A(D)$ counts flippable squares, with the appropriate plaquettes in the open or closed geometry.

We show that for **each fixed** $L$, the Taylor coefficients at zero of $f_L(\lambda)-f_L(0)$ are the limits as $M\to\infty$ through even values of those of
$$
 F_{L,M}(\lambda)=\frac1{LM}
  \log\frac{P_{L,M}(0,\lambda)}{P_{L,M}(0,0)},                       \tag{F1}
$$
where $P_{L,M}(0,\lambda)$ uses a single antiperiodic/antiperiodic fermion sector on the torus. The logarithm here denotes the germ vanishing at zero. We give the implication for uniform analytic bounds at the end.

## 1. The positive transfer matrix

A mask $A$ records occupied vertical edges entering a row. A row state is $(A,B,H)$ with $A,B$ disjoint, $B$ the outgoing mask and $H$ a horizontal dimer covering of the remaining vertices of the row cycle. Write
$$
 \mathfrak f(A)=\sum_{j\in A}(-1)^{j+1}.
$$
Since each horizontal edge uses one column of each parity, $\mathfrak f(B)=-\mathfrak f(A)$. Starting with an empty incoming mask restricts all masks to zero flux.

Use all row states of zero flux. Let $T$ from $(A,B,H)$ to $(A',B',H')$ vanish unless $B=A'$, and otherwise set
$$
 T_{(A,B,H),(A',B',H')}=
   \exp\{\lambda(\operatorname{adj}(B)+|H\cap H'|)\},
$$
where $\operatorname{adj}(B)$ counts adjacent column pairs in $B$, including the wrap. These two terms count precisely the two ways a square between the rows can be flippable. The free-end sum is the matrix element of $T^{M-1}$ between the indicators of $A=\varnothing$ at the first row and $B=\varnothing$ at the last. The zero-flux closed sum is $\operatorname{Tr}T^M$.

The mask graph is connected. Each step is reversible at the level of allowed masks. Starting from $A$, an adjacent occupied pair can be deleted in two steps by going first to $A^c$, then placing a horizontal domino on the pair in the next row. A particle at $i$ with $i+1,i+2$ empty can move to $i+2$ in two steps via $A^c\setminus\{i+1,i+2\}$, using horizontal dominoes on $(i+1,i+2)$ and $(i,i+1)$ respectively. All indices are cyclic. A nonempty balanced mask has at least one pair of successive occupied sites of opposite parity in cyclic order. Their forward distance is odd, so repeated moves bring the pair together for deletion. This proves connectivity to the empty mask, which has a self-loop. The row states are directed edges of this graph with their horizontal choices. Concatenation therefore makes $T$ primitive for every real $\lambda$.

By Perron–Frobenius, $f_L=L^{-1}\log\rho(T)$ exists and is real analytic for every real $\lambda$. Indeed the positive eigenvalue is simple and strictly dominant. In a small complex neighborhood of zero, possibly depending on $L$, its analytic continuation remains simple and separated in modulus. Normalized by its $M$th power the trace converges to one exponentially, uniformly on a smaller neighborhood, by summing the other eigenvalues with multiplicities. Consequently all Taylor coefficients of $(LM)^{-1}\log\operatorname{Tr}T^M$ converge to the corresponding coefficients of $f_L$.

## 2. A signed polynomial and a flux projection

Order the sites row by row. Use the antisymmetric $K$ with $K(x,x+e_1)=1$, $K(x,x+e_2)=i$, and an extra minus sign on each horizontal or vertical seam crossing. Thus $K(p)=2i(\sin p_1+i\sin p_2)$, and $S_0=\frac12\psi K\psi$ occurs with the plus sign in the exponential. Color $x$ black for $x_1+x_2$ even. For real $\phi$, multiply the upward vertical wrap entry at column $j$ by $e^{i\phi(-1)^{j+1}}$, imposing skew symmetry on its reverse. Denote this skew matrix by $K_\phi$. Let
$$
 P_{L,M}(\phi,\lambda)
 =\sum_D w_\phi(D)e^{\lambda A(D)},
$$
where $w_\phi(D)$ is the signed term of $\operatorname{Pf}K_\phi$ for the covering $D$. The reference covering $D_0$ pairing $(0,1),(2,3),\ldots$ in every row has term one. If $A$ is the vertical wrap mask, then $w_\phi(D)=w_0(D)e^{i\phi\mathfrak f(A)}$. We claim
$$
 \int_0^{2\pi}P_{L,M}(\phi,\lambda)\,\frac{d\phi}{2\pi}
       =\operatorname{Tr}T^M.                                      \tag{F2}
$$

It suffices to show $w_0(D)=1$ for zero flux. The symmetric difference with $D_0$ consists of disjoint alternating simple cycles. Give each directed black-to-white edge the value $K_{bw}$ and its reverse the reciprocal, and denote by $u(C)$ the product along a cycle. A cycle of length $2l$ changes the Pfaffian term by
$$
 r(C)=(-1)^{l-1}u(C)
$$
when traversed with the new edges black-to-white. Indeed reordering by colors reduces the ratio to a determinant permutation sign and the ratio of edge products. Each closed cycle has an even number of vertical steps since $M$ is even, so $u(C)\in\{1,-1\}$ and its direction does not matter. Every elementary face has product $-1$, by the four edge values. Multiplication over faces cancels internal edges.

For a contractible cycle bounding $F$ faces and enclosing $I$ strict interior vertices we have $F=I+l-1$ by edge counting and Euler's formula. Thus $r(C)=(-1)^I=1$ since the interior is paired by $D_0$. Two disjoint essential cycles bound an annulus. In this case $F=I+l_1+l_2$, giving $r(C_1)r(C_2)=1$ by the same argument. Here we use the elementary topology of a torus. Cutting along an essential simple curve gives an annulus, in which every other essential simple curve separates the two boundary circles and has the same primitive class up to sign.

If there are an odd number of essential cycles and the flux is zero, their common class must have zero vertical winding. Indeed the flux is the sum of the signed vertical windings in the black-to-white traversal above, since the reference edges never cross the vertical seam. An odd sum of equal nonzero absolute windings cannot vanish. For the remaining horizontal cycle lift it to the cylinder infinite in height and pair it with a straight horizontal row far below, also alternating for the lifted $D_0$. The annulus argument still applies. On the straight row $u=(-1)^{L/2+1}$, with the extra minus from the antiperiodic seam. Hence its $r$ is one. This completes the sign proof of (F2).

## 3. The free determinant and the gap

Introduce the auxiliary full matrix $\mathscr K_\phi$ using a forward vertical seam multiplier $-e^{i\phi}$ and a backward one $-e^{-i\phi}$ relative to the bulk entries, with the same horizontal antiperiodicity. It need not be skew. Its black-to-white block is exactly that of $K_\phi$. In color order the blocks are
$$
 \mathscr K_\phi=
 \begin{pmatrix}0&D_\phi\\-D_{-\phi}^{\mathsf T}&0\end{pmatrix},
 \qquad
 K_\phi=
 \begin{pmatrix}0&D_\phi\\-D_\phi^{\mathsf T}&0\end{pmatrix}.
$$
The horizontal signed unit translation commutes with $\mathscr K_\phi$ and exchanges colors. It therefore relates $D_\phi$ and $-D_{-\phi}^{\mathsf T}$ by fixed signed permutations, independently of $\phi$. The matrix $\mathscr K_\phi$ is diagonalized by the orthonormal waves with momenta
$$
 p_1=(2j+1)\pi/L,\qquad p_2=((2m+1)\pi+\phi)/M
$$
and eigenvalues $K(p)$. In particular the smallest singular value is at least $2\sin(\pi/L)>0$. Comparing determinants at $\phi=0$ in the signed permutation relation gives $\det D_\phi=\det D_{-\phi}$. Thus
$$
 P_{L,M}(\phi,0)^2=\det\mathscr K_\phi.
$$
The determinant is positive. Pair $p_2$ with $p_2+\pi$ to obtain negative real factors $-4(\sin^2p_1+\sin^2p_2)$, of which there are an even number. Continuity and (F2) now give $P_{L,M}(\phi,0)>0$ for every $\phi$. Thus the average in (F2), after normalizing at zero, is a probability mixture of normalized sector polynomials in $e^\lambda$.

The free log per site is
$$
 \frac1{4LM}\sum_{p_1,p_2}\log[4(\sin^2p_1+\sin^2p_2)].
$$
At fixed $L$ the vertical Riemann sums converge uniformly in $\phi$, so (F2) has the same limiting free pressure. Let $\gamma(p)=\operatorname{arsinh}|\sin p|$. The vertical integral with measure $dt/(2\pi)$ equals $2\gamma(p_1)$, since the logarithm's argument factors as $e^{2\gamma}|1-e^{-2\gamma}e^{2it}|^2$. Consequently
$$
 f_L(0)=\frac1{2L}\sum_{p_1}\gamma(p_1)
       =f_\infty(0)+\frac{\pi}{6L^2}+O(L^{-4}),\qquad
 f_\infty(0)=\frac1{4\pi}\int_0^{2\pi}\gamma(p)\,dp.                \tag{F3}
$$
For the expansion, period $\pi$ reduces the average to the shifted grid of size $l=L/2$ for $g(t)=\operatorname{arsinh}|\sin(t/2)|$ with half offset. Its endpoint derivatives on $[0,2\pi]$ are $1/2,-1/2$. The endpoint values and second derivatives match, so four integrations by parts give $\widehat g_n=-1/(2\pi n^2)+O(n^{-4})$ for $n\ne0$. The grid average retains frequencies $n=jl$ with phase $(-1)^j$. Using $\sum_{j\ne0}(-1)^j/j^2=-\pi^2/6$ and the factor $1/2$ in the pressure gives (F3).

## 4. Transfer of every fixed Taylor coefficient

Let $R_\phi(\lambda)=P_{L,M}(\phi,\lambda)/P_{L,M}(\phi,0)$. For any fixed $n\ge1$ and $L$ we have, uniformly in real $\phi$,
$$
 |[\lambda^n]R_\phi|\le C_{L,n}M^n,\qquad
 |[\lambda^n]\,(R_\phi-R_0)|\le C_{L,n}M^n e^{-c_{L,n}M}.           \tag{F4}
$$
To prove this, expand $A(D)^n$ as an ordered sum of choices of $n$ faces and parallel pairs. There are at most $(2LM)^n$ terms. Incompatible requirements give zero, and any repeated required edge is kept only once. For a fixed requirement, its normalized signed sum equals the Gaussian expectation of the product of the required edge factors $K_\phi(x,y)\psi_x\psi_y$ with covariance $-K_\phi^{-1}$. Indeed these factors force the indicated edges in the Pfaffian expansion. By Wick's rule this involves a Pfaffian of size at most $4n$. The inverse entries are bounded at fixed $L$ by the singular value estimate on $\mathscr K_\phi$ and the block formulas. This proves the first bound.

Move the **phase** seam, keeping the original minus signs fixed. Use the forward factor $e^{i\phi}$ for an upward crossing starting at black and $e^{-i\phi}$ for one starting at white. The signed count on any horizontal cut is identical for each matching, by the alternating flux relation from Section 1. Thus the required-edge sum and the partition function do not change. Choose the new phase seam at vertical distance at least $c_n M$ from all required endpoints, possible for sufficiently large $M$ since there are at most $4n$ endpoints. The moved skew matrix has the same singular value lower bound. In fact the corresponding full matrix is unitarily conjugate to $\mathscr K_\phi$ by a diagonal phase on rows, and the black-to-white blocks have the same singular values.

The entries of $K_0^{-1}$ decay exponentially in the periodic vertical distance at fixed $L$, uniformly in $M$. For each horizontal momentum the function $1/K(p_1,t)$ extends analytically and boundedly to a strip about real $t$, because $|\sin p_1|\ge\sin(\pi/L)$. Its Fourier coefficients decay exponentially by contour shift. The discrete antiperiodic sum periodizes these coefficients with signs, preserving this bound. Write $K'$ for the skew matrix with moved phase. In
$$
 (K')^{-1}-K_0^{-1}=K_0^{-1}(K_0-K')(K')^{-1}
$$
the middle factor is supported only at the chosen seam. Therefore the inverse entries on the required sites change by at most $C_{L,n}e^{-c_{L,n}M}$. Edge factors there are unchanged. The fixed-size Pfaffian has the same error bound, proving (F4).

By (F2) the bounds (F4) apply to the difference between the normalized zero-flux trace and $R_0$. At any fixed order the logarithm of a unit-constant series uses only finitely many products of these coefficients. Their differences remain exponentially small up to a polynomial in $M$. Section 1 therefore gives
$$
 [\lambda^n]\,(f_L(\lambda)-f_L(0))
 =\lim_{\substack{M\to\infty\\M\ {\rm even}}}
    [\lambda^n]F_{L,M}(\lambda).                                  \tag{F5}
$$
For $L>4n+4$ the right side also equals the infinite-cylinder connected coefficient with [the run interaction (M1)](matching.md). At this order wrapping runs are absent, and the gapped vertical momentum sums converge by ordinary Riemann approximation. Formula (F5) itself does not require this restriction on $L$.

## 5. Consequence for analytic bounds

Suppose on a common disk about zero the germs (F1) extend holomorphically and satisfy
$$
 |F_{L,M}(\lambda)-\Delta(\lambda)|\le C/L^2
$$
for even $M\ge L$ and all sufficiently large even $L$, with $\Delta$ holomorphic and constants locally uniform on the disk. At fixed $L$ this gives a normal family as $M\to\infty$. All subsequential limits agree by (F5) and the identity theorem. The resulting holomorphic function agrees with $f_L(\lambda)-f_L(0)$ near zero and hence on the real diameter by real analyticity from Section 1. The bound passes to this limit. In particular $f_\infty(\lambda)=f_\infty(0)+\Delta(\lambda)$ for real $\lambda$ there, and $L^2(f_L-f_\infty)$ has a locally bounded holomorphic extension by (F3). This implication requires neither a uniform gap for the interacting transfer matrices nor a nonvanishing result for a signed sum of the four spin structures.
