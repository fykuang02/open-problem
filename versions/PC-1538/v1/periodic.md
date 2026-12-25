# Why the periodic limit is independent of the torus

Use [the even expansion and (4)](signs.md) and [the symbol (6)](solution.md). The claim is convergence of every local correlation as the shortest nonzero period tends to infinity. It includes rectangles of unrestricted aspect ratio. We give the argument also for skew period lattices. Only periodic spin measures are considered. This does not assert uniqueness with other boundary conditions.

## 1. Homology signs for general periods

Take a period lattice $\Lambda$ in the triangular lattice. Choose a shortest nonzero period $u$ and extend it to a basis $u,v$ of $\Lambda$, possible because it is primitive in $\Lambda$. Adjust $v$ by a multiple of $u$ so that $|u\cdot v|\le |u|^2/2$ in the Euclidean metric with unit nearest-neighbor distance. Put $s=|u|$, $t=|v|\ge s$, and $A$ equal to the number of sites in the quotient. Then
$$
 A\asymp st,\quad |ku+lv|\ge (|k|s+|l|t)/2.                       \tag{11}
$$
Indeed the absolute cosine is at most $1/2$. We use the two winding parities relative to this basis. Choose one lift of each site and label each edge by the coefficients of the translation needed to reach its actual neighbor from the chosen lift, reduced modulo two. Summing around a cycle gives its winding parities.

For completeness, (4) still holds with the same three positive signs and one negative sign. The face calculation and dimension count in [signs.md](signs.md) are unchanged. We check $Q=1$ on representatives of the three nonzero classes. For $p=u,v,u+v$ the spacing between distinct lines parallel to $p$ through period points is $\operatorname{area}(u,v)/|p|\ge\sqrt3\,s/4$ since each $p$ is primitive. Write $p=be_i+ce_{i+1}$ for two consecutive lattice directions with nonnegative integer coefficients and indices modulo six. With $n=b+c$ take the path
$$
 p_j=(j-\lfloor jc/n\rfloor)e_i+\lfloor jc/n\rfloor e_{i+1},
 \qquad 0\le j\le n.
$$
These points have distance less than one from $jp/n$. If two project to the same vertex, the difference is a period within distance two of the line through $p$, hence a multiple of $p$ for large $s$. The sum of the two coordinates in this basis is $j$, so only the endpoints coincide. These three simple cycles have the required winding classes.

Order their vertex blocks one cycle at a time in traversal order. For a cycle with successive step labels $d_j$ and incoming legs $a_j=(d_{j-1}+3)\bmod 6$, the parity of the forward edges in the sign definition is $1+\sum_j [d_j<3]$. The closing edge accounts for the extra one. Only consecutive edges can interleave, and they do so exactly when the outgoing leg precedes the incoming one at the shared vertex. This also holds at the two ends of the linear order by a cyclic rotation of the chord diagram. Thus
$$
 Q=1+\sum_j [d_j<3]+\sum_j [d_j<a_j]\pmod2 .
$$
With two consecutive directions the last indicator equals $[d_{j-1}<3]$ except on a transition between 5 and 0, where it is the opposite. Such transitions occur an even number of times on a cyclic word in those two letters. This proves $Q=1$ as claimed.

## 2. A local ratio

For twist $i,j\in\{0,1\}$ on periods $u,v$ respectively let $P_{ij}=\operatorname{Pf}K_{ij}$. The matrix is the restriction of the uniform convolution to vectors with those two sign boundary conditions. Ordinary characters with
$$
 e^{i\theta\cdot u}=(-1)^i,\qquad e^{i\theta\cdot v}=(-1)^j
$$
diagonalize it in six-by-six blocks. Here the dot in the exponential pairs reciprocal coordinates with integer lattice coordinates, and the $i$ in the exponent is the imaginary unit. Indeed the characters are a common phase times the characters of the finite quotient. The determinant (6) stays positive on the real Fourier torus along the coupling segment from zero. Therefore all $P_{ij}>0$, since they start at one, and
$$
 \log P_{ij}=\tfrac12\sum_{\theta}\log D(e^{i\theta_1},e^{i\theta_2};x).
$$

For a spin monomial on a fixed even number of sites choose a finite edge set $F_0$ with that boundary, by pairing the sites and taking paths modulo two. Its spin product is $\prod_{ab\in F_0}\sigma_a\sigma_b$. On each such edge,
$$
 \sigma_a\sigma_b(1+x\sigma_a\sigma_b)=x(1+x^{-1}\sigma_a\sigma_b).
$$
Take lifts in a fixed neighborhood of this finite set so that none of its edges crosses a seam. Replace $x$ there by $1/x$ to obtain $\widetilde K_{ij}$ and put
$$
 R_{ij}=x^{|F_0|}\frac{\operatorname{Pf}\widetilde K_{ij}}{P_{ij}} .
$$
The expected monomial is $\sum c_{ij}P_{ij}R_{ij}/\sum c_{ij}P_{ij}$ by (4), which permits distinct edge weights. Odd spin products vanish by symmetry.

Each $R_{ij}$ is the same fixed polynomial of a finite set of entries of $K_{ij}^{-1}$, independently of the volume and twists. For instance, if $U$ selects the perturbed legs in a fixed order and $C$ is their skew perturbation matrix, then
$$
 \frac{\operatorname{Pf}(K+UCU^T)}{\operatorname{Pf}K}
   =\sum_{I\ \mathrm{even}}(-1)^{|I|/2}\operatorname{Pf}(C_I)
       \operatorname{Pf}((U^TK^{-1}U)_I).                          \tag{12}
$$
Here subscripts denote principal submatrices and an empty Pfaffian is one. In the matching expansion choose the added pairs on $I$ and reorder the corresponding legs to the end, preserving their specified order. The complementary principal Pfaffian divided by the reordered full Pfaffian equals the reciprocal Pfaffian of the Schur complement by triangular congruence. The inverse on the chosen legs is the inverse Schur complement, and $\operatorname{Pf}(B^{-1})=(-1)^{|I|/2}/\operatorname{Pf}B$ by the Pfaffian congruence rule. This proves (12) when the complementary block is invertible, and then by continuity. The reorderings in numerator and denominator cancel.

## 3. Pairing the long-direction twists

The entries of the inverse used in (12) are grid averages of the inverse symbol times fixed Fourier characters. These functions and $\log D$ are periodic and bounded analytic in a common complex strip, by positivity on the compact real torus. Their Fourier coefficients at displacement $p$ are bounded by $C e^{-c|p|}$ by shifting the two integration lines. The average of a character over a twisted grid vanishes unless its displacement is $ku+lv$, in which case it is $(-1)^{ki+lj}$. By (11) the grid averages tend to the zero Fourier coefficients, and changing only the long twist requires $l\ne0$ in the difference. Consequently, for fixed observables,
$$
 \begin{split}
 R_{ij}&=R_\infty+O(e^{-cs}),\qquad R_{i0}-R_{i1}=O(e^{-ct}),\\
 |\log P_{i0}-\log P_{i1}|&\le C A e^{-ct},\qquad
 |\log P_{0j}-\log P_{1j}|\le C A e^{-cs}.
 \end{split}                                                       \tag{13}
$$
The limit $R_\infty$ is evaluated on the infinite-lattice inverse symbol integrals. It is independent of the shapes.

The factor $A$ prevents using the second log bound alone to compare all four Pfaffians relatively. Instead $P_{11}/P_{10}\to1$, and
$$
 \max(P_{00},P_{01})/P_{10}
       \le\exp(C A(e^{-cs}+e^{-ct}))=\exp(o(t)).
$$
Thus $P_{01}-P_{00}=o(P_{10})$ and $P_{01}R_{01}-P_{00}R_{00}=o(P_{10})$ by the long-twist estimates. The denominator is $P_{10}(1+o(1))$ and the numerator is $P_{10}(R_\infty+o(1))$. This proves the local limit without an aspect-ratio condition. Spin monomials determine every finite marginal by expanding the spin indicators. In particular the limit inherits all lattice symmetries, for example by taking square coordinate tori with equal periods, which preserve the lattice rotations.
