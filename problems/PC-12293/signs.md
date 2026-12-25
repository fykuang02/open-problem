# Square-lattice Pfaffian signs

Let the rectangular torus have horizontal and vertical periods $\ell,L\ge3$, with no parity restriction. Write $V=\ell L$. Give each undirected nearest-neighbor edge $e$ a variable $y_e$, and orient the edges east or north. For $F$ an edge subset, write $\partial F$ for its odd-degree vertices and $h(F)=(h_1,h_2)$ for the parities of its crossings of the horizontal and vertical period seams, respectively. The first seam is crossed by eastward steps from column $\ell-1$ to column $0$.

## Matrix convention and identity

Use consecutive blocks of four legs in any vertex order, with legs $0,1,2,3$ pointing east, north, west, south. The real skew matrix $K_{\alpha\beta}$ (extended polynomially to complex weights) has all upper entries within a block equal to one. For an oriented edge $e=(a,a+e_j)$ in direction $j=0,1$, set
$$
(K_{\alpha\beta})_{(a,j),(a+e_j,j+2)}
 =+y_e\,\alpha^{h_1(e)}\beta^{h_2(e)},\qquad \alpha,\beta\in\{+1,-1\}.
$$
Here $e_0=(1,0)$ and $e_1=(0,1)$. The remaining entries follow by skew symmetry or are zero. Write $P_{\alpha\beta}=\operatorname{Pf}K_{\alpha\beta}$, with the indicated block order. We prove the polynomial identities
$$
 P_{\alpha\beta}
 =\sum_{\partial F=\varnothing}(-1)^{h_1+h_2+h_1h_2}
       \alpha^{h_1}\beta^{h_2}\prod_{e\in F}y_e,\qquad
 \sum_{\partial F=\varnothing}\prod_{e\in F}y_e
 =\frac{-P_{++}+P_{+-}+P_{-+}+P_{--}}2.                 \tag{S1}
$$
The second identity follows from the first by evaluating the four characters. For spin weight $\exp(\sum_e\kappa_e\sigma_a\sigma_b)$ with $e=\{a,b\}$, the spin partition function equals the last expression times $2^V\prod_e\cosh\kappa_e$ at $y_e=\tanh\kappa_e$. Indeed expansion of the factors $1+y_e\sigma_a\sigma_b$ and the sum over spins select exactly the even sets.

## Crossing calculation

Use parity arithmetic. In the Pfaffian expansion, choosing the external edges $F$ leaves even-sized principal blocks at all sites precisely for $\partial F=\varnothing$. Each such block has Pfaffian one by alternating expansion along its first row, with the empty Pfaffian also one. Moving all selected legs to the front, preserving their order, gives the parity
$$
 \sum_{\text{selected legs}}\operatorname{index}
          -\binom{2|F|}{2}\equiv |F|.
$$
Indices start at zero, and each edge joins two legs of the same parity. Another minus sign occurs for each oriented edge whose tail is later than its head. Together these count the edges whose tail is earlier. The pairing of selected legs contributes one minus sign per pair of interleaved chords, since nesting gives two inversions and interleaving gives one.

For any edge set let $Q(F)$ count the forward edges (tail earlier) plus these interleavings modulo two. The preceding calculation gives the coefficient sign $(-1)^{Q(F)}$ before the seam factors for every even $F$. A permutation of the vertex blocks leaves $Q$ unchanged on even sets since it permutes both full blocks and selected subblocks of even size. For symmetric difference denoted by $+$, the polar form $B(F,C)=Q(F+C)+Q(F)+Q(C)$ counts crossings between distinct chords from the two sets. In particular it is bilinear. For even $C$ it equals
$$
 B(F,C)=|F\cap C|+
 \sum_{(a,d)\text{ leg of }F}
   \#\{i<d:(a,i)\text{ leg of }C\}.                       \tag{S2}
$$
For each chord of $F$ count the endpoints of $C$ strictly between its endpoints. Adding the two counts of preceding endpoints includes the first endpoint once too often for a shared chord. Earlier complete site blocks contribute evenly, proving (S2).

For a face boundary $C$, the pairs of legs at its lower left, lower right, upper right and upper left vertices are $(0,1),(1,2),(2,3),(0,3)$. The sum in (S2) selects legs $1,2,3$ at the first three sites and legs $1,2,3$ together at the last site. For even $F$ the latter is equivalent to selecting leg $0$ there. This counts each shared edge once, so $B(F,C)=0$. In the indicated site order there are three forward edges and three interleavings, giving $Q(C)=0$. Thus adding face boundaries preserves $Q$ on even sets.

The space of even sets has dimension $2V-V+1$ by a spanning tree. The $V$ faces have exactly one relation, since any combination with empty boundary has equal coefficients on adjacent faces and the dual is connected. The quotient therefore has dimension two. A straight horizontal and a straight vertical circuit give independent seam parities. In traversal order a circuit of length $n$ has $n-1$ forward edges and $n$ interleavings, precisely the cyclically consecutive pairs of edges. Each circuit has $Q=1$. Their polar pairing is one by (S2) at their unique common vertex. This gives $Q(F)=h_1+h_2+h_1h_2$ on even sets and proves (S1), including for odd periods.

## Uniform weights and the sign across criticality

Put $y_e=y$ and $x=\sqrt2-1$. With $+$ periodic and $-$ antiperiodic, the Fourier momenta are
$$
 k=2\pi(j+\delta_\alpha)/\ell,\qquad
 p=2\pi(l+\delta_\beta)/L,\qquad
 \delta_+=0,\quad\delta_-=\tfrac12,
$$
where $0\le j<\ell$, $0\le l<L$ are integers. Acting on plane waves $e^{i(ka_1+pa_2)}$ gives the symbol
$$
 K_y(k,p)=
 \begin{pmatrix}
 0&1&1+ye^{ik}&1\\
 -1&0&1&1+ye^{ip}\\
 -1-ye^{-ik}&-1&0&1\\
 -1&-1-ye^{-ip}&-1&0
 \end{pmatrix}.
$$
Direct expansion gives, with $m(y)=1-2y-y^2$,
$$
 D_y(k,p)=\det K_y(k,p)
 =m(y)^2+2y(1-y^2)(2-\cos k-\cos p).                        \tag{S3}
$$
Fourier transformation by similarity gives $P_{\alpha\beta}^2=\prod_{k,p}D_y(k,p)$. No choice of a Fourier basis orientation enters this equation. Each sector starts at $P_{\alpha\beta}(0)=1$. For $0\le y<1$ every factor is strictly positive except at $y=x$ and $(k,p)=(0,0)$, occurring only for $++$. Thus the other three Pfaffians equal the positive root throughout. For the periodic-periodic sector put
$$
 P^\circ(y)=\prod_{(k,p)\ne(0,0)}D_y(k,p)^{1/2}
 \quad\text{on the periodic grid}.
$$
This function is positive and real analytic for $0\le y<1$. The identity
$$
 P_{++}(y)=m(y)P^\circ(y)                                      \tag{S4}
$$
holds below $x$ by positivity and extends across $x$ by analyticity. In particular $P_{++}$ has a simple zero, with sign positive below and negative above. The argument counts all momenta, including self-inverse ones exactly once, for either parity of the periods. The normalization after deleting just the two real null modes is given in [the free calculation](free.md).
