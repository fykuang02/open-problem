# Low-temperature order at the inverse-square Nishimori endpoint

**[Updated version · 2027-01-02](review-18812/README.md)** · [Revision log](review-18812/log.md)

The earlier version follows for reference.


**Claim for [PC-15449](https://openrsi.foundation/openrsi-physics/commons/p/PC-015449/).** For every finite interval with free boundaries and every two sites $x,y$ in it, at $\beta\ge20$ in the normalization of the question,
$$
 \mathbb E\langle\sigma_x\sigma_y\rangle > 1/2 .
$$
This implies a positive answer for the squared magnetization with the indicated order of limits. The numerical temperature bound is deliberately loose.

[Okuyama and Ohzeki](https://arxiv.org/pdf/2604.07130) obtain order for decay exponents strictly between 1 and $3/2$. The geometric idea here is related to [Cassandro, Ferrari, Merola and Presutti](https://arxiv.org/abs/math-ph/0211062) on one-dimensional Peierls bounds. See also [Pei, Chapter 14](https://peabrane.github.io/files/pei-2026-dancing-with-frustration.pdf) for Nishimori identities and random contours. I give the estimates below directly, including the treatment of the free ends. A key feature is to compare **disorder-averaged Gibbs probabilities** of configurations by integrating across a cut. A quenched comparison using absolute values of the random couplings would have a much longer tail.

## 1. An integrated cut inequality

Work on sites $1,\ldots,n$. Put $K_{ij}=\beta J_{ij}$. These are independent Gaussians with both mean and variance $t_{ij}=4\beta^2/|i-j|^2$. Write $\mu(\sigma)=\mathbb E\langle{\bf1}_\sigma\rangle$ for the probability of one particular spin configuration. For a set $F$ let $\sigma^F$ flip those sites and let $\partial F$ contain all pairs with exactly one endpoint in $F$. Split this cut into $A$ where the original two spins agree and $B$ where they disagree. Use $t(S)=\sum_{e\in S}t_e$. Then
$$
 \mu(\sigma)\ \le\ \exp\left[4t(A)-\tfrac12 t(B)\right]\mu(\sigma^F). \tag{1}
$$

Indeed, write the law of each $K_e$ as its centered Gaussian law times $\exp(K_e-t_e/2)$. Fix all off-cut couplings. The two averaged Gibbs weights now have the same off-cut factors. The respective integrals over the cut are $I(A),I(B)$, with
$$
 I(S)=\int\frac{\exp(2\sum_{e\in S}k_e)}{Z(k)}\,d\gamma(k),
$$
where $\gamma$ is the centered product Gaussian on the cut, $Z$ the full partition function at the fixed off-cut values. Changing all cut signs can be undone in $Z$ by flipping the spins in $F$. Thus $Z(-k)=Z(k)$. Also
$$
 e^{-\|h\|_1} Z(k)\le Z(k+h)\le e^{\|h\|_1}Z(k).
$$
Changing variables to $k=x+2t{\bf1}_S$, with coordinate shift $2t_e$ inside $S$, gives $I(S)\le e^{4t(S)}I(\varnothing)$. For a lower bound shift by just $t{\bf1}_S$. Completing the square gives
$$
 I(S)=e^{3t(S)/2}\int
 \frac{e^{\sum_{e\in S} x_e}}{Z(x+t{\bf1}_S)}\,d\gamma(x)
 \ \ge\ e^{t(S)/2}I(\varnothing).
$$
The last step uses symmetry to replace the remaining exponential by a hyperbolic cosine after bounding the denominator. This proves (1) after integrating the other bonds. The bound does not require any sign condition on those bonds.

In the rest of the proof write $w(S)=\sum_{\{i,j\}\in S}|i-j|^{-2}$. In particular if $w(A)\le w(\partial F)/18$ then
$$
 \mu(\sigma)\le e^{-\beta^2 w(\partial F)}\mu(\sigma^F). \tag{2}
$$

## 2. Intervals and the cost of any subfamily

Represent the configuration by its real walls at the bonds $i$ with $\sigma_i\ne\sigma_{i+1}$. Add permanent boundary markers $0,n$. While there is a real wall, take a shortest gap between consecutive markers or walls, resolving ties from the left. Record its interval $T=(a,b]\cap\mathbb Z$ of length $\ell_T=b-a$ and erase the real walls at its ends. Every interval has one or two real ends and all real walls are used exactly once. Flipping these intervals in succession leaves a constant configuration because each flip toggles just its real ends.

For any nonempty subfamily $C$ put
$$
 F_C=\mathop{\triangle}_{T\in C} T,\quad
 d_C=\sum_{T\in C}\ell_T,\quad
 W_C=\sum_{T\in C}(1+\log\ell_T),\quad
 E_C=w(\partial F_C).
$$
Here $\triangle$ denotes symmetric difference. The real walls of $F_C$ are exactly the collected real ends. I claim
$$
 E_C\ge W_C/3. \tag{3}
$$
Consider the field with these walls and erase the selected intervals in their original order. When erasing $T$, it is constant inside. At each real end the adjacent $\ell_T$ sites outside are present and of the opposite sign. This follows from the shortest-gap rule, since the other remaining real ends are a subset of the ones present when $T$ was recorded. Boundary markers have never been removed.

At each real end the decrease in inverse-square disagreement cost is at least
$$
 \sum_{r=1}^{\ell_T}\frac1r-\ell_T\sum_{r>\ell_T}r^{-2}
 \ \ge\ \log\ell_T-1 .
$$
For $r\le\ell_T$ there are $r$ crossing pairs at that end and all disagree. At larger distances we charged every possible pair adversely. The first expression is nonnegative. Hence $E_C\ge\sum_T\log\ell_T-|C|$, summing over $C$. Also $E_C\ge |C|$ from the distinct real walls at distance one. Combining proves (3).

## 3. Forming contours with little interference

Fix $M=100000$. Start with singleton subfamilies and merge any two current groups $C,D$ if the minimum distance between their **real** ends is at most
$$
 M\min(d_C,d_D)^2 .
$$
Use a deterministic tie rule. Call the final groups contours. Only their separation and binary merge histories will be needed. Each real end is a bond index and distances from sites to bond indices use those integer coordinates.

For a final contour $C$ apply (1) to $F_C$ in the original spin configuration. Across any edge of $\partial F_C$ the spins would disagree from this contour alone. To agree, the edge must cross at least one other contour. We show
$$
 w(A)\le \frac{1154}{M} W_C\le E_C/18 . \tag{4}
$$

First, an edge crossing both $F_C$ and a contour $F_D$ with $d_D\ge d_C$ spans a real wall of each. Its length exceeds $M d_C^2$. All such edges have total weight at most $2d_C/(M d_C^2)$ by summing the two tails from sites of $F_C$, whose number is at most $d_C$.

For the remaining contours set $U=\bigcup_{D:d_D<d_C} F_D$. For every real wall $a$ of $C$ and every $R\ge1$,
$$
 |\{x\in U: |x-a|\le R\}|\le24 R/M . \tag{5}
$$
To see this, group their masses in $s\le d_D<2s$ for dyadic $s=1,2,4,\ldots$. Every site of $F_D$ is within $2s$ of a real wall of $D$, even for intervals meeting the boundary. Each contributing $D$ therefore has a representative wall within $R+2s$ of $a$. Such representatives are more than $Ms^2$ apart and more than $Ms^2$ from $a$. If any occur then $R\ge Ms^2/2$, so there are at most $1+2(R+2s)/(Ms^2)\le6R/(Ms^2)$ representatives. Each contributes at most $2s$ sites. Summing the dyadic bounds proves (5).

Every edge crossing $F_C$ crosses at least one interval $T\in C$. For an edge crossing $T$ designate its endpoint inside $T$ as the inner endpoint. At distances $r\le |x-y|<2r$, with dyadic $r\ge1$, fix the real end of $T$ crossed by the edge. There are at most $b=\min(\ell_T,2r)$ inner choices and $2r$ outer choices, within these respective distances of that wall. If the edge crosses a smaller contour, at least one endpoint lies in $U$. By (5) the number of pairs for this end is at most
$$
 (24b/M)2r+b(48r/M)=96br/M .
$$
Accounting for at most two ends and the weight $r^{-2}$ gives at most $384\min(1,\ell_T/r)/M$ per shell. The sum of the minima over dyadic $r$ is at most $3+\log_2\ell_T\le3(1+\log\ell_T)$. Adding the earlier long-edge tail proves (4), using (3).

## 4. Counting flip sets

We only need to count distinct sets $F_C$ that can occur in some configuration, contain a fixed site $x$ and have $s\le W_C<s+1$ for an integer $s\ge1$. There are at most
$$
 \exp(49(s+1)) \tag{6}
$$
such sets, uniformly in volume.

For a given realization connect the two real ends of each two-ended interval. At every merger join a closest pair of real ends across the two children. This constructs a tree on the $h$ real walls of $C$. Its total log edge length is at most
$$
 \sum_{T\in C}\log\ell_T+|C|\log M
       +2\sum_{\rm mergers}\log\min(d_{\rm left},d_{\rm right}).
$$
For each merger let $m$ be the smaller child mass, choosing one in a tie. Distribute $\log m$ to the intervals in this child in proportion to length. A given interval of length $\ell$ is charged at masses increasing at least by doubling, starting at $m\ge\ell$. Since $(1+\log m)/m$ is decreasing for $m\ge1$, the total charge to this interval is bounded by
$$
 \sum_{j\ge0} 2^{-j}(1+\log\ell+j\log 2)
 =2(1+\log\ell)+2\log2 .
$$
Consequently the tree cost is at most $(5+\log M+4\log 2)W_C<20 W_C$. The consecutive gaps $g_1,\ldots,g_{h-1}$ of the ordered real walls have at most this log cost. Indeed at any length threshold the gaps exceeding it separate components which every tree must connect by at least as many edges exceeding the threshold. Thus $\sum\log g_i\le20W_C$.

Put $b=s+1$. There are at most $2b$ walls. Since $x\in F_C$, some real wall is within $d_C\le e^{W_C}$ of $x$. Choose $h$, that wall's index in the ordered list, its position and one bit specifying the field at the left boundary. For fixed $h$ the number of possible ordered gaps is at most
$$
 e^{40b}\left(\sum_{j\ge1}j^{-2}\right)^{h-1}\le e^{40b}2^{2b}
$$
by weighting gap lists with $\prod g_i^{-2}$. The other choices cost at most $2(2b)^2(2e^b+1)$. These bounds imply (6). There is no need to encode interval pairings or merge choices.

## 5. Free-boundary order

For fixed $x,s$ and one fixed possible set $F$ counted by (6), take all original configurations having such a contour with $F_C=F$ and $s\le W_C<s+1$. The map $\sigma\mapsto\sigma^F$ is injective regardless of the decomposition of its image. Equations (2)–(4) bound the total probability of this event by $e^{-\beta^2 s/3}$. Thus the event that some contour covers $x$ in its symmetric difference has probability bounded by
$$
 p_\beta=\sum_{s\ge1}\exp[49(s+1)-\beta^2 s/3]<1/8
 \quad(\beta\ge20).
$$
If $\sigma_x\ne\sigma_y$ then some contour covers exactly one of the two sites. Therefore $\mathbb E\langle\sigma_x\sigma_y\rangle\ge1-4p_\beta>1/2$.

For clarity the volume limit for fixed sites exists by the following information argument. Take iid uniform hidden signs $\theta_i$ and independent standard Gaussian noises $Z_{ij}$. Observe $Y_{ij}=\sqrt{t_{ij}}\theta_i\theta_j+Z_{ij}$. The posterior is the Ising law at couplings $\sqrt{t_{ij}}Y_{ij}$. Gauging by the true signs gives precisely the stated independent laws of $K$. Hence
$$
 \mathbb E\langle\sigma_x\sigma_y\rangle
 =\mathbb E[\theta_x\theta_y\,\mathbb E(\theta_x\theta_y\mid Y)]
 =\mathbb E[\mathbb E(\theta_x\theta_y\mid Y)^2] .
$$
Adding sites and observations increases this squared projection norm. The bound therefore passes to the fixed-block limit and then to the lower limit of squared block magnetizations, by averaging over pairs. It also applies to the overlap by the same identity. No estimate of the actual critical temperature is intended.

## Reproduction

Run `python -I -B -X utf8 check.py` in this directory. The standard-library [script](check.py) checks the interval and counting bounds on finite configurations and tests the interference estimates with separated contours. See [output](output.txt). The all-size proof is analytic.
