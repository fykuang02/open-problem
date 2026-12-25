# A transfer calculation for the numerical test

We want independent samples with no equilibration parameter. We use long windows in the stationary dimer process on a cylinder. The circumference is finite, so the estimates have a separate geometric error in comparison with full-plane statistics. The window length need not tend to infinity to obtain a stationary sample at that circumference.

## Coordinates and the transfer

Use integer coordinates $(x,t)$, horizontal period $W$ divisible by three, with basis vectors $(1,0)$ and $(-1/2,\sqrt3/2)$. A black vertex at $(x,t)$ has three white neighbors indexed by $(x,t),(x,t+1),(x+1,t+1)$. The physical position of a white vertex carries the additional oblique-coordinate offset $(-1/3,-2/3)$. Thus every edge has length $1/\sqrt3$ and each fundamental cell contains exactly one hexagonal face.

Let $X_t$ be the columns where the white vertex is matched from the previous row. The black vertices in the complement must use the edge in their cell. Those at $X_t$ move upward by choosing jumps $0,1$, with distinct arrival sites $X_{t+1}$ on the cyclic row. Take $N=2W/3$ particles. This gives the symmetric slope in expectation, as the two jump directions are reflection partners. Each injective move between specified sets is unique. Indeed an unoccupied starting site breaks the cycle and on each line segment the particle ordering fixes the matching.

Let $S$ shift the argument of a row function forward one, with a minus sign across the seam. The row transfer matrix on sorted $N$-subsets is $T=\bigwedge^N(I+S)$. In a nonzero minor the possible crossing of the seam is a cyclic shift of the sorted outputs with sign $(-1)^{N-1}=-1$, which cancels the seam sign. Thus every allowed move has weight one.

Use the $W\times N$ real orthonormal matrix $V$ of cosines and sines at the positive frequencies
$$
           k_j=2\pi(j+1/2)/W,\qquad 0\le j<N/2 ,
$$
normalized by $\sqrt{2/W}$. With a common choice of sign all $h(X)=\det V_X$ are positive. Indeed in the complex basis the exponents are consecutive and symmetric, and factoring the Vandermonde gives a common phase times
$$
                \prod_{i<j} 2\sin\left(\pi(x_j-x_i)/W\right).
$$
As this subspace is invariant under $I+S$ and its transpose, $h$ is a left and right eigenvector with eigenvalue $\Lambda=\prod_j |1+e^{ik_j}|^2$. Cauchy–Binet gives $\sum_X h(X)^2=1$. Thus the stationary initial and transition probabilities are
$$
          \pi(X)=h(X)^2,\qquad
          p(X,Y)=\frac{T(X,Y)h(Y)}{\Lambda h(X)} .
$$
A window conditioned on its two endpoint sets assigns equal probability to all intermediate matchings by telescoping. The chain is irreducible since a single particle can move forward into an empty site and these moves transfer holes cyclically among the gaps, with overall rotations possible. More explicitly, the undirected graph of single jumps is connected by adjacent swaps. The strictly positive stationary law implies that no directed edge goes between distinct communicating classes. The stay-put move gives aperiodicity. This is the infinite-length limit at fixed occupancy in the periodic-height ensemble by the transfer matrix.

## Sampling the two distributions

In [honeycomb.py](honeycomb.py) the initial distribution is sampled by successively choosing a row with probability its squared length divided by the current number of columns, and restricting the column space to vectors vanishing at that row. The restriction uses a Householder rotation before dropping the last column. The product of the selected squared lengths is the squared determinant by Gram–Schmidt. Dividing by $N!$ and summing over orders gives $\pi$.

For a transition write $A,B$ for the rows of $V$ at the starting sites and at their forward shifts respectively, retaining the seam sign. The denominator is $\det(A+B)=\Lambda\det A$. By multilinearity, choosing row $i$ of $A$ or $B$ with weight proportional to the resulting determinant has precisely the desired law. Forbidden collisions give zero. Right multiply both by $(A+B)^{-1}$ and put $Q=B(A+B)^{-1}$. Undecided rows sum to identity rows. The chance of a jump at the first site is therefore $Q_{11}$. After deciding, pass to the trailing block by subtracting the outer product of the off-diagonal column and row divided by $Q_{11}$ on a jump or $Q_{11}-1$ on a stay. This follows by expansion in the chosen row and Schur complementation. It preserves the identity for the sum of the two choices. This sampler uses exact probability identities but floating-point linear algebra and pseudorandom uniforms in the implementation.

## Loop measurement

Delete the chosen edges. For the observation strip discard components touching a missing retained edge. At the cuts each such component is an open path. Trace the remaining cycles on the horizontal lift and exclude those of nonzero winding. A contractible loop encloses an integer number of faces given by its shoelace area in the oblique coordinates. The program uses coordinates multiplied by three and checks divisibility by eighteen.

Let $D$ be the larger of the two Cartesian spans on the lift. For a bin $[r,2r)$ count loops whose minimum integer row index lies between $0$ and $U-1$, with
$$
              U=T-\lceil 4r/\sqrt3\rceil-3
$$
for $T$ rows. This leaves room to see the entirety of any such loop, including the white offsets, above the lowest row. The observation cuts require no guess about exterior connectivity. By stationarity the expected total area divided by $WU$ is exactly the expected number in this size bin surrounding a specified face in the infinite-height cylinder. This is a mass-transport identity obtained by sending one unit to each enclosed face and averaging over translations of the lowest row and around the cylinder. In particular the normalizer is the number of **faces**. There is no factor of two for the two vertex colors.

## Returning to the full plane

Write $\mathbb E_W$ for the stationary cylinder expectation. We prove that the kernel tends to the one of [the planar law](winding.md), and in particular
$$
  \lim_{W\to\infty,\ 3\mid W}\mathbb E_W N_r
                     =\mathbb E_{\rm pl} N_r                    \tag{S1}
$$
for each fixed size bin. We also give a sufficient simultaneous limit, much slower than the bin growth in some of the simulations.

Temporarily close the rows into a cycle of length $m$. Use the matrix $K$ from black rows to white columns, with diagonal blocks $D_t$ for same-cell edges and upper blocks $U_t$ for jumps, with the horizontal shift signed as above. Use $-U_{m-1}$ at the final wrap. Allow edge variables near weight one in finitely many rows. Block elimination gives
$$
 \det K=\prod_t\det D_t\,
      \det\left(I+(-1)^m\prod_{t=0}^{m-1}D_t^{-1}U_t\right).
$$
Use even $m$. By expansion in exterior powers this is a sum of traces of products of minors times the prefactor. At particle number $N$ it is exactly the weighted transfer trace by the seam sign calculation, with $\det D_t$ supplying precisely the weights on the unused starting sites after the selected row factors are canceled. Other particle numbers may carry signs.

At all-unit weights each transfer power is normal. Among **all** exterior powers the unique eigenvalue of largest modulus is obtained by occupying every frequency with $|1+e^{ik}|>1$ and none with modulus below one. On the signed grid the two breakpoints $k=\pm2\pi/3$ are never sampled and these selected modes are exactly the $N$ modes above. Eigenvalues are products of distinct mode factors, by diagonalizing the shift. Thus, at fixed $W$, the normalized determinant after a fixed finite change of weights tends as $m\to\infty$ to the corresponding expectation in the stationary chain. This follows by inserting the spectral projection in the long unmodified product, with exponentially smaller contributions from all other eigenvalues. It holds coefficient by coefficient in the finitely many weight changes, which can be placed away from both seams.

For a specified list of distinct edges the coefficient of the product of their weight increments in this normalized determinant is the minor with entries $K^{-1}(w_i,b_j)$, with the signed edge coefficients included if a seam is crossed. This is the finite-rank determinant identity, also giving zero for incompatible edges. At unit weights first take the vertical limit of the Fourier inverse. The resulting entries at offsets $(l,q)=w_i-b_j$ are
$$
 Q_W(l,q)=\frac1W\sum_{k=(2j+1)\pi/W}
        \int_0^{2\pi}
        \frac{e^{i(l k+q u)}}{1+(1+e^{ik})e^{iu}}
                                            \frac{du}{2\pi},    \tag{S2}
$$
using one period of the horizontal grid. Replacing the horizontal sum by the normalized integral gives exactly the honeycomb inverse in (W3), up to transposition and a change of lattice coordinates. Indeed the two jump vectors $(0,1),(1,1)$ form an integer basis. In (W3) the displacements are taken from white to black, so use their negatives as the basis there and transpose the list matrix.

For $a=1+e^{ik}$, the inner integral without $e^{ilk}$ is $(-a)^{-q}$ for $|a|<1,q\le0$ and $(-1)^{q-1}a^{-q}$ for $|a|>1,q\ge1$, and zero in the other two cases. Every resulting function is bounded by one. On each smooth piece its second derivative after restoring the horizontal phase is bounded by $C(1+|l|+|q|)^2$. The two breakpoints are on **cell boundaries** for the midpoint rule since $3\mid W$. Consequently
$$
             |Q_W(l,q)-Q_\infty(l,q)|
                  \le C(1+|l|+|q|)^2/W^2 .                    \tag{S3}
$$
For any fixed window this gives convergence of all joint inclusion probabilities, hence all event probabilities. A loop with $D<2r$ surrounding the reference face is contained in a fixed box of radius $2r+O(1)$ about it. This proves (S1) by staying away from the seam.

Here is an improvement on a direct enumeration of all interior edge choices. For $W\ge C_0(r+1)$ with a sufficiently large universal $C_0$,
$$
   \left|\mathbb E_W N_r-\mathbb E_{\rm pl}N_r\right|
                         \le C \exp(C r) W^{-2},\qquad r\ge1.  \tag{S4}
$$
Choose a parallelogram of cells of side $O(r+1)$ containing the required box with a margin, and condition only on the matching status of the $O(r+1)$ edges leaving it. Given these values both measures are uniform on the feasible internal matchings. This is the Gibbs property for the plane. On the cylinder it follows by conditioning first on all exterior edges and using the transfer representation. A finite internal change preserves the particle number at every level by conservation and agreement outside the modified rows. Hence the conditional expectations are the same function of the boundary assignment wherever feasible, with absolute bound $C(r+1)^2$ by the vertex count.

To bound the total variation of these boundary data, all minors of the inverse matrices of order $j$ are bounded by $C^j$. In fact each kernel factors as a Gram pairing by splitting its inverse symbol into two square roots of the modulus with the phase assigned to one. Their squared norms are bounded by the integral of the absolute reciprocal symbol (the sum-integral on the cylinder). The integral is uniformly bounded. Near each zero the absolute reciprocal is bounded by a constant times reciprocal distance, and integrating in $u$ first costs at most $C(1+|\log\operatorname{dist}(k,\{\pm2\pi/3\})|)$. The horizontal midpoint sums of the latter are bounded since the nearest sample lies $\pi/W$ from either singularity. The same Gram argument works for convex combinations of the two matrices by taking direct sums of the Hilbert spaces. Expanding along the interpolation by one cofactor and using (S3), a $j$-edge inclusion probability changes by at most $C^j j^2(1+r)^2/W^2$. Summing over patterns by inclusion-exclusion on $m_0=O(r+1)$ edges uses at most $3^{m_0}$ terms. Absorbing polynomial factors into the exponential proves (S4).

In particular [the necessary bound (I1)](intensity.md) applies to these expectations along any sequence $r\to\infty$ with $r=o(\log W)$ if the stated convergence to CLE holds. Bound (S4) does not control windows at a fixed fraction of the circumference.
