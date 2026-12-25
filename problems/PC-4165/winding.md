# Two-sided winding and quantitative mixing of the spin lift

Let $D$ have the symmetric periodic-limit law on the honeycomb lattice, and let $\omega$ consist of all the other edges. Give the faces spins $\sigma\in\{-1,+1\}$ with equal spins across $D$ and opposite spins across $\omega$. The rule is consistent since every elementary dual triangle crosses two edges of $\omega$. Simple connectivity then handles any closed dual walk. There are two possible assignments. Choose between them with a fair global sign. The centers of the faces and their nearest-neighbor segments form the triangular lattice.

We use [Glazman and Rey, Theorem 1.4 and Remark 3.5](https://arxiv.org/pdf/2412.11708#page=3). Their Theorem A.4 and Corollary A.6 identify this law as translation ergodic and non-frozen. The law is also invariant under a rotation through $2\pi/3$ and a reflection about a lattice axis by symmetry of the equal-weight tori. Almost surely either there are infinitely many finite loops around every face or there is a unique bi-infinite path. We prove necessary geometric conditions for the second alternative and an independent mixing estimate. We do not assume that either alternative has been proved to occur.

## 1. Winding of every tail

**Claim.** Almost surely, for each tail of a bi-infinite path of $\omega$, and for every infinite simple monochromatic nearest-neighbor path of $\sigma$, the following holds. Use the polygonal embedding, orient the ray toward infinity, fix any point $o$ of the plane and take a continuous lift $\Theta$ of $\arg(z-o)$ on a sufficiently late tail. Then
$$
 \liminf_{t\to\infty}\Theta(t)=-\infty,\qquad
 \limsup_{t\to\infty}\Theta(t)=+\infty.                         \tag{W1}
$$
In particular, no such ray can eventually stay in a sector of opening strictly less than $2\pi$, even with the vertex and direction chosen from the configuration. Indeed any such sector cuts out an interval of angles and traps the continuous lift in a bounded interval.

All these simple rays are proper since the lattices are locally finite with finitely many edges meeting each compact set. Changing the center does not affect boundedness of the lift on either side. On a sufficiently late tail the ratio $(z-o')/(z-o)$ tends to one and has a continuous argument tending to zero. Thus the lifts for two centers differ by a fixed multiple of $2\pi$ plus a term tending to zero. In particular, a finite lower or upper limit taken modulo $2\pi$ is independent of the center.

**Separation observation.** For two proper simple rays with disjoint tails, having an angular lift bounded below is the same for both. The same is true for boundedness above.

To prove the observation discard initial portions until the rays are disjoint, then choose a disk about $o$ containing their two new starting points in its interior. Take the tails from their respective last visits to the circle. In the logarithmic covering of the closed exterior of the disk use coordinates
$$
       (u,\theta)=(\log(|z-o|/R),\arg(z-o))\in[0,\infty)\times\mathbb R,
$$
where $R$ is the disk radius. Each lifted tail starts on the boundary, is otherwise in the interior and goes to $u=+\infty$. Compactify this half-plane by one point at infinity, obtaining a closed disk. The first lifted ray with its endpoint at infinity is a simple crosscut. By Jordan separation it separates the two open boundary arcs, which correspond to the portions of the line $u=0$ above and below its starting point. Suppose the first lift is bounded below by $m$. Choose the second lift to start above the first. It stays in the component adjacent to the upper boundary arc because the projections are disjoint. Every point with $\theta<m$ can be joined horizontally to the lower boundary arc without meeting the first lift. Thus the second lift is bounded below as well. Interchange the rays for the converse, and reverse the angle for the upper bound.

Suppose now the unique-path alternative holds. The two tails are disjoint after removing a finite segment. Thus they have the same lower-boundedness status and the same upper-boundedness status. Each status is translation invariant, hence deterministic by ergodicity. Reflection interchanges the two statuses, so they are the same. These events are measurable, for example by enumerating the lattice, detecting the first vertex on an infinite component by finite-radius tests and following its two outgoing paths. Removing or adding a finite initial segment has no effect.

If both bounds held, take the unordered set of the two finite lower limits of the angular lifts modulo $2\pi$. This set is nonempty with at most two elements. It is translation invariant by the change-of-center observation, hence almost surely a deterministic set. Here ergodicity applies also to a finite-set-valued variable by using a countable base for the space of compact subsets of the circle. Rotation invariance would make this deterministic set invariant under addition of $2\pi/3$. Every orbit has three elements, a contradiction. Consequently both bounds fail on each tail, giving (W1).

A monochromatic nearest-neighbor ray uses dual edges only across dimers, so it is disjoint from $\omega$. In the unique-path case the separation observation transfers (W1) to every such ray at once. In the other case a surrounding loop prevents any such ray from escaping its starting face. This proves the claim, including its simultaneous quantifiers, without needing a choice of spin sign. An infinite monochromatic component in the graph induced by a proper sector would contain a simple ray by local finiteness. Its polygonal interpolation would eventually stay in a slightly larger proper sector since the angular variation along one edge tends to zero. Such components are therefore absent as well.

**Spiral intersections.** Fix any deterministic continuous real function $f$ on $[1,\infty)$ such that for each $0<a<\infty$
$$
         \sup_{|s|\le a}|f(r+s)-f(r)|\longrightarrow0
                                \quad(r\to\infty).
$$
Almost surely every ray considered in (W1) meets each curve
$$
      o+r\exp(i(f(r)+\theta_0)),\qquad r\ge1,
$$
at arbitrarily large radii, simultaneously for all $o,\theta_0$ for this fixed $f$. Examples include logarithmic spirals and $f(r)=r^b$ for $0<b<1$.

Indeed apply the separation observation with angular coordinate $\theta-f(R e^u)$. This is a homeomorphism of the covering half-plane, commuting with deck translations. Boundedness on both sides of this modified lift is unchanged by a change of center, by the hypothesis on $f$. If the modified lift on one ray were eventually bounded on both sides, it would be so on both tails of the unique path. That event is translation invariant. If it had positive probability, the two finite modified lower limits modulo $2\pi$ would again give a deterministic rotation-invariant set of size at most two. Thus it has probability zero. A continuous real lift unbounded on at least one side on every late tail must take values congruent to every $\theta_0$ on every such tail, proving the assertion.

## 2. A quantitative estimate for arbitrary fixed local tests

We now give a separate estimate for the joint spin and matching law. It concerns fixed supports, without conditioning on the outside of a growing region. Let $e$ be a nearest-neighbor direction of the triangular lattice, and write $\tau_{ne}$ for translation of observables by $ne$. For any two fixed local functions $F,H$ of the spins and matching, and every $\epsilon>0$,
$$
 |\operatorname{Cov}(F,\tau_{ne}H)|\le C_{F,H,\epsilon}\,
                       n^{-1/2+\epsilon}.                       \tag{W2}
$$
For the parts even under global spin reversal we have $O_{F,H}(n^{-2})$. In particular the spin lift is mixing under each such translation. The extension from local tests to mixing of events follows by approximation in $L^2$ by functions of finitely many variables and stationarity.

### The row projection

Use the determinant formula in [Kenyon, Okounkov and Sheffield, Theorem 4.3](https://arxiv.org/pdf/math-ph/0311005#page=19), specialized in [Glazman and Rey, Theorem A.4, equation (13)](https://arxiv.org/pdf/2412.11708#page=21). Index white and black vertices by cells in $\mathbb Z^2$, taking one vertical edge in each cell. Choose the basis so that white $x$ is joined to black $x,x+(1,0),x+(0,1)$. The difference of the two basis vectors translates a vertical edge to the next one on the same horizontal line. By rotation we can take this as $e$. All Kasteleyn weights are one. For distinct edges $b_iw_i$ the joint inclusion probability is the determinant of the matrix with entries
$$
 Q(b_i,w_j)=\int_{[0,2\pi]^2}
 \frac{\exp(i((b_i-w_j)_1 t+(b_i-w_j)_2 s))}
      {1+e^{it}+e^{is}}\,\frac{dt\,ds}{(2\pi)^2},                \tag{W3}
$$
where the differences use cell indices. The denominator has only simple isolated zeros as a map into the complex plane, making this integral absolutely convergent. Shared white or black endpoints give the required zero determinant.

For the $n$ consecutive edges crossed on the straight dual segment from $0$ to $ne$, the matrix in (W3) is the compression $P_n$ to $n$ successive integers of an orthogonal Fourier projection. Indeed, set $\xi=t-s$. The integral in $s$ of the reciprocal of $1+(1+e^{i\xi})e^{is}$ with normalized measure is one if $|1+e^{i\xi}|<1$ and zero if it exceeds one. Thus
$$
 (P_n)_{jk}=\int_{2\pi/3}^{4\pi/3} e^{i(j-k)\xi}\frac{d\xi}{2\pi},
 \qquad 0\le P_n\le I.                                         \tag{W4}
$$
In particular its diagonal equals $1/3$. More generally, for fixed offsets relative to cells on this line, an entry in (W3) at horizontal displacement $l$ is $O((1+|l|)^{-1})$. After the same substitution its inner integral has a fixed extra factor $e^{ims}$ for some integer $m$. With $a=1+e^{i\xi}$, on $|a|<1$ the value is $(-a)^{-m}$ for $m\le0$ and zero otherwise, by the geometric series. On $|a|>1$ it is $(-1)^{m-1}a^{-m}$ for $m\ge1$ and zero otherwise. The resulting piecewise smooth function of $\xi$, including any fixed phase factor, has bounded variation. This gives the asserted Fourier coefficient estimate.

### Local insertions in a parity string

Even local observables are functions of finitely many edge occupations $\eta_f=\mathbf1_{\{f\in D\}}$. This follows by expressing spin products in pairs along fixed dual paths. Each odd observable can be written as one spin at a fixed anchor times such an even function. Take the two anchors to be $0$ and $ne$. Mixed even-odd expectations vanish by symmetry. For an even-even covariance expand the local functions into monomials in occupations. In the joint determinant, terms surviving subtraction of the product have at least two entries between opposite supports, giving $O(n^{-2})$ by (W3).

For the odd-odd case, write $S$ for the straight row segment of $n$ crossed edges. The anchor spins contribute
$$
           \sigma_0\sigma_{ne}=(-1)^n\prod_{f\in S}(1-2\eta_f).
$$
We must bound expectations of this product with insertions $\prod_{f\in J}\eta_f$ for boundedly many edges in fixed neighborhoods of the two anchors. Drop repetitions within $J$. On $J\cap S$ the parity factors can be removed at the price of a fixed sign. Put $I=S\setminus J$. Expanding the remaining product and using (W3) gives the determinant, up to sign, of
$$
 \mathcal A=
 \begin{pmatrix}
       I_{\rm id}-2 Q_{I,I}&-2Q_{I,J}\\
       Q_{J,I}& Q_{J,J}
 \end{pmatrix}.                                                \tag{W5}
$$
Here $I_{\rm id}$ is the identity on the row indices in $I$ and the two indices of $Q$ select edges as in (W3). The formula follows by multilinearity in the first block of rows. All off-diagonal blocks have bounded operator norm because they consist of a bounded number of rows or columns with bounded square sums by the displacement estimate. The lower right block has bounded size and entries. Thus $\|\mathcal A\|\le C_{F,H}$.

Let $s_1\ge\cdots\ge s_n$ be the singular values of $I_n-2P_n$. There is a fixed $k$ depending only on the local supports such that, for large $n$,
$$
                  |\det\mathcal A|\le C_{F,H}\prod_{j=1}^{n-k}s_j .
                                                                    \tag{W6}
$$
Indeed, setting the rows and columns of $J$ to zero is a perturbation of rank at most $2|J|$. The remaining block is a compression of $I_n-2P_n$. By the singular value min-max principle the singular value at index $j+2|J|$ of $\mathcal A$ is at most $s_j$. The first $2|J|$ factors are bounded by the operator norm, and the number of remaining factors is $n-O(1)$. All $s_j\le1$, yielding (W6).

For an elementary decay bound, the projection identity gives
$$
 \operatorname{Tr}P_n(1-P_n)
 =\frac{2}{\pi^2}\sum_{l\ge1}\frac{\min(l,n)}{l^2}
                      \sin^2(\pi l/3)
 =\frac{\log n}{\pi^2}+O(1).
$$
The first equality sums squared entries from the interval to its complement. The second uses periodicity with mean $1/2$. For each eigenvalue $p\in[0,1]$ we have $|1-2p|\le \exp(-2p(1-p))$, so even after discarding $k$ factors we get $O(n^{-2/\pi^2})$. This already proves mixing.

For (W2), fix $0<\beta<\pi$. For $0\le p\le1$,
$$
 |1-2p|\le |1+(e^{i\beta}-1)p|,\qquad
 |1+(e^{i\beta}-1)p|\ge\cos(\beta/2)>0.
$$
The product in (W6) is consequently at most
$$
 \cos(\beta/2)^{-k}\left|\det(I_n+(e^{i\beta}-1)P_n)\right|.
$$
This Toeplitz symbol equals $e^{i\beta}$ on the arc in (W4) and one off the arc. Apply [Ehrhardt's theorem as stated in Deift, Its and Krasovsky, Theorem 1.1, equation (1.12)](https://arxiv.org/pdf/0905.0443#page=3). There are two pure jumps with opposite real parameters $\pm\beta/(2\pi)$ and no root singularities. Their spread is $\beta/\pi<1$, the remaining smooth factor is a constant of modulus one, and the excluded negative integer values do not occur. The modulus is therefore $O_\beta(n^{-\beta^2/(2\pi^2)})$. Taking $\beta$ fixed sufficiently close to $\pi$ proves (W2).

## 3. Parity cannot be read from a few adaptively chosen edges

There is a uniform version allowing observations arbitrarily far from the anchors. Let $\mathcal T$ be the transcript of at most $m$ queries of individual dimer occupations. Each queried edge may depend on the preceding answers and an independent random seed. Include the seed in the transcript if used. For each $0<\epsilon<1/2$ there exists $C_\epsilon>1$ independent of the query locations and strategy such that
$$
 \mathbb E\left|\mathbb E[\sigma_0\sigma_{ne}\mid\mathcal T]\right|
                 \le C_\epsilon^{m+1}n^{-1/2+\epsilon}.          \tag{W7}
$$
In particular, for a sufficiently small fixed $c>0$, even with $\lfloor c\log n\rfloor$ adaptive queries the best prediction probability for the spin product tends to $1/2$.

To see this, first take a deterministic set $J$ of $j\le m$ arbitrary edges and use (W5) with the same convention for $I$. Assume $2m\le n$, the other case following from the trivial bound one by increasing $C_\epsilon$. The Fourier multipliers obtained by the inner integral after (W4) have modulus at most one **uniformly** in the integer offset in the exponent of $e^{is}$. Thus by Parseval each column of $Q_{I,J}$ and row of $Q_{J,I}$ has squared norm at most one. Each block has rank at most $j$ and Hilbert-Schmidt norm at most $\sqrt j$, hence trace norm at most $j$. Also $Q_{J,J}$ has trace norm at most $Cj$. Indeed factor the integrand in (W3) into the square root of the absolute reciprocal and the same square root times its phase, distributing the two vertex characters to opposite factors. This factors the matrix through $L^2$ of the Fourier torus by operators of Hilbert-Schmidt norm at most $C\sqrt j$, since the absolute reciprocal is integrable.

It follows that the rank-$\le 2j$ perturbation in (W6) has trace norm $O(j)$. By the triangle inequality for the sum of the largest $2j$ singular values, these values of $\mathcal A$ have sum $O(j)$, so their product is at most $C^{2j}$ by the arithmetic-geometric mean inequality. For $j=0$ take the empty product. The number of remaining singular values is $n-|J\cap S|-j\ge n-2j$. Thus the proof of (W6) and the comparison at fixed $\beta<\pi$ bound the absolute expectation of the parity string times $\prod_{f\in J}\eta_f$ by $C_\epsilon^{j+1}n^{-1/2+\epsilon}$, independently of the locations.

Condition on the independent seed. Each leaf of the resulting decision tree prescribes the answers to at most $m$ specified queries. Its indicator is either zero or a product of occupations and their complements and expands into at most $2^m$ monomials. The expected absolute conditional mean in (W7) is the sum over the at most $2^m$ leaves of the absolute expectations of the spin product times the respective indicators. Absorb the resulting $4^m$ into the constant and average over the seed. This proves (W7).

The winding conclusion and the parity estimates leave open a path which keeps winding back and forth at successively larger scales. They give neither a uniform crossing estimate for growing annuli nor convergence of the loop collection.
