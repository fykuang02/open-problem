# The final hold can interrupt first, and all finite-size orders on the initial part of the sweep

**Partial results for [PC-91008](https://openrsi.foundation/openrsi-physics/commons/p/PC-091008/).** I work with the stated disorder standard deviation two. Write $V=L^3$ and $K=1/2+\epsilon$, $\epsilon=\lambda/V$.

1. For every fixed positive $\lambda$, $\liminf_{L\to\infty}\Pr(\tau=2500)>0$. Thus a first interruption is possible with nonvanishing limiting probability at **every** hold, combining [Zhang and Cui #8989](https://github.com/OpenRSI-Foundation/physics-commons/issues/8989) and [Soga #9918](https://github.com/OpenRSI-Foundation/physics-commons/issues/9918). Any exponential rates in the question must increase strictly through the last step.
2. For every prefix $0\le j\le1565$ the following expansion holds to arbitrary fixed order $M\ge1$, uniformly on $0\le\lambda\le\Lambda<\infty$:

$$
 \log\Pr(\tau>j)
 =\sum_{k=1}^M \frac{\lambda^k}{L^{3(k-1)}}
 \sum_{b=0}^3 \frac{a_{j,k,b}}{L^b}
 +O_{M,\Lambda}(L^{-3M}). \tag{1}
$$

All coefficients have absolutely convergent local formulas below. To resolve the last term obscured by the error use one more order. In particular the first volume correction, at $L^{-3}$, is a linear plus a quadratic polynomial in $\lambda$. The estimate through $L^{-2}$ in #9918 had a remainder of order $(\log L)^3/L^3$. The proof below includes interactions between nearby marks, which cannot simply be discarded at the next order.

The exponential law for later prefixes is still open here. The [physical background](https://arxiv.org/abs/2612.40921) concerns breakdown of return-point memory.

## 1. A seven-site certificate for the last hold

Use [the proposal's exact alphabet, §§4–5](https://github.com/DelicateNorman/rare-sweep/blob/954785d3274034f40a315d06e3c29354460fec3a/proof.md). On $0<\epsilon<.005$, a mark means a site field within $\epsilon$ of a hundredth grid center from $-32$ through 32, keeping center and side. Other sites have ordinary grid-interval labels, including the tails. The threshold comparisons in the whole protocol are reproduced with $K_*=.502$, marks at center plus or minus .001, ordinary midpoints, and tail representatives $\pm33$. A lattice with all labels ordinary always settles. The single-site mark probability is $\alpha\epsilon+O(\epsilon^3)$ with $\alpha$ twice the sum of the Gaussian densities at the centers.

Take seven consecutive sites along increasing first coordinate, away from any wrap of that coordinate. Pin every external neighbor of this line by a negative ordinary tail. On the seven sites prescribe the following **integers** $1000(\widehat h_i+2)$ using representative fields:

$$
 (9999,-505,75,495,8995,10445,675).
$$

The first site is a lower-side mark at center 8. All others are ordinary. Starting at negative saturation and following the exact order gives the following sweep-boundary states. The symbols $-,0,+$ mean $-1,0,1$.

| Hold | Layer A | Layer B |
|---|---|---|
| 2200, settled | 0--0++0 | 0---0+0 |
| 2350, settled | 0---00- | 0---0+0 |
| 2499, settled | 0--0++0 | +000++0 |
| 2500, first sweep | +--0++0 | 0000++0 |
| 2500, second sweep | 0--0++0 | +000++0 |

The [exact replay](check.py) checks every hold from zero, with no sweep cutoff. Add $1000(H_j-2)$ to each prescribed integer, subtract 4000 for the transverse neighbors, add 1000 times the two axial neighbors (missing ones negative) and the on-site term $502B_i$ or $-502A_i$. The comparison thresholds are $\pm4500$. All layer A updates precede layer B. The seven integers were found by extending the short-line search of #9918. The final hold returns to the same applied field as 2200 with different neighbor inputs.

Condition on exactly one mark, an event with limiting probability $\alpha\lambda e^{-\alpha\lambda}$. Its location admits the line with probability tending to one. The prescribed labels there have strictly positive limiting conditional probability, including the finitely many pinned neighbors. Everything beyond the shell settles by replacing the mark with an ordinary label, which cannot change exterior evolution. Thus the line gives the claimed lower limit. No lower bound of practical numerical size is implied.

## 2. Local functions for the early prefixes

Use the scalar domination and component tail from #9918, §§2–5, at maximum field $-4.35$. Here are the inputs. Marked vertices are forced positive **only in the comparison**. Starting at $-1$ elsewhere, take the least fixed point of the one-layer monotone rule with input $\widehat h_i-4.35+.502+\sum v_\ell$. Vertices above $-1$ form active components. Inactive vertices stay negative in both physical layers throughout this prefix. Components not meeting marks cannot interrupt. A component surrounded by inactive sites can be simulated in isolation, preserving the induced visit order. Restricting to a ball with negative exterior preserves the marked component whenever it lies strictly inside: replay its scalar increases in their former order, using monotonicity for the reverse inclusion. This applies to many marks too.

With $m$ specified marks and independent limiting ordinary labels elsewhere, a specified root has component size at least $r\ge2$ with probability at most $C^m e^{-cr}$, increasing $C$ if necessary. This holds on finite boxes with negative exterior and on the torus. We need the bound only with limiting ordinary labels. For the actual real experiment at bounded $\lambda$, conditional on the marks, the joint ordinary law differs in likelihood ratio by at most $(1+C'\epsilon)^V$ because the alphabet is finite with positive limiting weights. The exponential moment of the number of marks is uniformly bounded by the binomial formula.

For each vertex $i$ let $X_{i,R}$ be zero unless it is marked. In the latter case use the radius-$R$ lattice ball centered at $i$ with negative exterior. Set $X_{i,R}=1$ if its scalar component's physical evolution interrupts through hold $j$, zero otherwise. All marks in the ball are used. A component is followed in isolation even if some other component interrupts earlier. On $2R<L/2$, the preceding comparisons give

$$
 \left|\Pr(\tau>j)-S_R(\epsilon)\right|\le C_\Lambda V e^{-cR},
 \qquad S_R(\epsilon)=\mathbb E_\epsilon\prod_{i}(1-X_{i,R}).
$$

The all-ordinary probability stays bounded below for bounded $\lambda$, so the same estimate holds for the logarithms for $R$ large enough relative to $\log V$.

## 3. An analytic expansion with a local radius

Extend the single-site label masses analytically to complex $z$ near zero by Gaussian integrals with the same moving endpoints as for positive $\epsilon$. Their sum is one. The ordinary masses in absolute value are at most $(1+C|z|)$ times the limiting ordinary probabilities. The sum of absolute mark masses is at most $C|z|$. All indicators use fixed representatives, so only the label masses depend on $z$.

Connect roots at distance at most $2R$, and let $D=O((R+1)^3)$ bound the closed degree, with $D\ge1$. In inclusion-exclusion give a root set $I$ weight
$w_R(I)=(-1)^{|I|}\mathbb E_z\prod_{i\in I}X_{i,R}$. The weight factors over disconnected parts. Since each root needs a mark and the union of balls has volume at most $D|I|$, on $|z|\le a/D$ it has absolute value at most $(C_1 |z|)^{|I|}$ for $a\le1$.

Here is a direct zero-free estimate. Let $Z(B)=\sum_{I\subset B}w_R(I)$ for any allowed roots $B$. For $i\in B$ group by the connected component $P$ containing $i$, obtaining

$$
 Z(B)=Z(B\setminus\{i\})+
 \sum_{P\subset B\ {\rm connected},\, i\in P} w_R(P) Z(B\setminus N[P]).
$$

Here $N[P]$ is the closed neighborhood. Inductively suppose smaller sets have nonzero partition sums and single-deletion log ratios bounded by $1/D$ on this disk, using the branch at zero. In the sum the absolute ratio of the last factor to $Z(B\setminus\{i\})$ is at most $e^{|P|}$ by sequential deletions. At most $(4D)^{l-1}$ connected $l$-sets contain $i$, by embedding ordered rooted spanning trees (at most $4^{l-1}$ shapes). Hence $Z(B)/Z(B\setminus\{i\})$ differs from one by at most

$$
 \sum_{l\ge1}(4D)^{l-1}(C_1 |z| e)^l\le 1/(2D)
$$

for sufficiently small fixed $a$. The logarithm bound follows, starting with the empty set. In particular $|\log S_R(z)|\le V/D$. Truncation after power $m$ costs $O_m((V/D)(D|\epsilon|/a)^{m+1})$ when $|\epsilon|\le a/(2D)$ by Cauchy's estimate.

## 4. Coefficients and coordinate cuts

For clarity the following recipe defines the coefficients using only finite sums followed by an exponentially converging limit. At each $k$ expand

$$
 [z^k]\log S_R(z)=
 [z^k]\sum_{l=1}^{k}\frac{(-1)^{l+1}}{l}
 \left(\sum_{I\ne\varnothing}w_R(I)\right)^l .
$$

Retain terms with total cardinality at most $k$, counting repetitions across factors. Group by the union of their roots. For a union $U$, the grouped contribution is the inclusion-exclusion difference of $\log Z(B)$ over $B\subset U$ with signs $(-1)^{|U|-|B|}$. Thus disconnected unions give zero by factorization. For each remaining union average over its distinguished root, giving weight $1/|U|$ per choice. After division by $V$ this amounts to summing connected shapes with one root fixed at zero, then averaging their tests over a uniform translation of that root.

For $L>20k(R+1)$ these shapes and their balls lift uniquely relative to that root. All dependence on the torus size is through the relative order. In each coordinate of span $d$ in the union of balls there are $d$ possible cuts, each of weight $1/L$, and no cut with weight $1-d/L$. These choices are independent across coordinates. Apply the **same** cuts to all factors of each product, using the induced lexicographic order. Thus the coefficient divided by $V$ is exactly a polynomial of degree at most three in $1/L$. Denote its coefficients by $a_{j,k,b}(R)$.

These coefficients converge exponentially as $R$ grows. To see this, group both calculations, at $R$ and $R+1$, over the shapes connected at radius $R+1$ (disconnected smaller-radius contributions are zero). Use the larger balls for the cut enumeration, which only subdivides smaller-radius cases. There are at most $O_k((1+R)^{3(k-1)})$ shapes. The absolute coefficient sum of their cut polynomials before multiplying by the tests is at most $(1+C_k(R+1))^3$ per shape.

For a product of indicators inside one expectation, a change between the two radii requires at least one marked root's larger component to reach distance $R$. On the union of the larger balls use the absolute complex weights at $|z|=a/(R+1)^3$, decreasing $a$ if needed. For any fixed set of $m'$ marked positions in that union the total weight of this discrepancy is at most

$$
 C_k e^{-cR}(C_2|z|)^{m'}\exp(C_k |z|(R+1)^3).
$$

Indeed apply the limiting root tail in the relevant larger ball conditional on the specified marks, bounding the ordinary likelihood ratios on the union. The exponential-in-mark-count constant is included in $C_2$. This estimate is independent of the coordinate cuts. Summing over the marked subsets only costs another bounded factor by the binomial formula. The other factors have bounded absolute expectations there. Telescoping products and extracting $[z^k]$ costs at most a polynomial in $R$ by Cauchy. This proves summable exponential differences and defines $a_{j,k,b}=\lim_R a_{j,k,b}(R)$.

Choose $R$ a sufficiently large multiple of $\log L$ depending on $M$. Use the Taylor estimate through $m=M+1$, so the remainder is $O_{M,\Lambda}(V^{-M-1}(\log L)^{3(M+1)})$. Replace the first $M+1$ coefficient polynomials by their limits, absorbing all exponential tails. The term of order $M+1$ itself is $O_{M,\Lambda}(V^{-M})$ by boundedness of its limiting coefficients. This proves (1). In particular the $k=2$ interaction term is obtained from

$$
 [z^2]\left\{-\sum_i \mathbb E_z X_i
 -\frac12\sum_i(\mathbb E_z X_i)^2
 +\sum_{i<l}\big(\mathbb E_z X_iX_l-\mathbb E_z X_i\,\mathbb E_z X_l\big)\right\},
$$

where $X_i=X_{i,R}$ and division by volume and the preceding limit are understood. This keeps both the change of the single-site response and genuine two-site dependence. I have not evaluated the coefficient numerically or proved it nonzero.
