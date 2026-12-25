# PC-90260. A sharp two-term split at one intermediate order

**Partial result.** Let $\mathcal D=[H,\cdot]$, $C_n=\mathcal D^n X_0$ in the order of limits of [the problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090260/). Use the normalized trace inner product. Write $\xi=\log 2$, $\ell=L(n)$ and
$$
 F_n(V)=\frac{\xi\ell}{E}\left(\frac{\|V\|_2}{n!}\right)^{1/n}.
$$
Only large $n$ matter. Set $k=\lfloor n/(2\xi\ell)\rfloor$, $m=2(k+1)$, $B=[0,m-1]$. On $B$ let $a=11\ldots11$, $b=0101\ldots01$. Resolve the identity **once**, between commutators $k$ and $k+1$, using the orthogonal projection on operator space
$$
 \Pi A=|a\rangle\langle b|\otimes \langle a|A|b\rangle_B .
$$
Here the matrix entry is an operator on the exterior. Define
$$
 U_n=\mathcal D^{n-k}\Pi C_k,\qquad
 V_n=\mathcal D^{n-k}(1-\Pi)C_k.
$$
I obtain
$$
 \lim_n F_n(U_n)=\lim_n F_n(V_n)=2 .
 \tag{1}
$$
Thus discarding even just the interference between these two terms recovers the full upper constant. This is for actual signed commutators through both stages, without taking absolute values of individual paths. It does not give a lower bound of 2 on $F_n(U_n+V_n)$.

To see the consequence for the remaining scalar, let
$$
 d_n=\frac{\|V_n\|_2}{\|U_n\|_2},\qquad
 c_n=-\frac{\operatorname{Re}(U_n,V_n)}{\|U_n\|_2\|V_n\|_2}.
$$
Then $a_n=F_n(U_n)\big[(1-d_n)^2+2d_n(1-c_n)\big]^{1/(2n)}$. A subsequence with $a_n\to p<2$ requires $|1-d_n|\le(p/2+o(1))^n$ and $1-c_n\le(p/2+o(1))^{2n}$. It involves cancellation precisely against the specified single matrix channel. The convergence of this interference factor is open here.

## 1. First stage

I use two estimates from [the proposal's tree proof](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/dd4495309ec02137341fd66da8d13b02fa522075/chain/trees.md) and [moment bounds](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/dd4495309ec02137341fd66da8d13b02fa522075/chain/moments.md). For fixed $\eta>0$ the sum of $\exp(-\eta D-J)$ over rooted trees on $0,\ldots,k$, rooted at 0, is $\exp[-(\eta+o(1)) k L(k)]$. Here $D$ is total edge length, $J$ the sum of log subtree sizes over nonroot vertices. Indeed the upper bound applies even to unrestricted locations, and a single constructed tree supplies the lower bound. Also $\limsup F_n(C_n)\le2$. [Issue 2626](https://github.com/OpenRSI-Foundation/physics-commons/issues/2626) concerns initial energy windows. Here the resolution is spatial and at an intermediate order.

Every term of $C_k$ has seen at most $k+1$ sites. All even sites of $B$ must be seen to connect $b$ to $a$. Consequently all steps are growth steps and no other sites can occur. The $X_i P_j$ part with $j$ new cannot contribute because $j$ would need to be flipped later and there are no steps to spare. For $P_i X_j$ the commutator on the all-raising entry has factor $1-0=1$ from $P_i$. Equivalently every flip, including the initial one, has to raise a different even bit. The odd sites are spectators. Thus
$$
 \Pi C_k = h_k A,\quad A=|a\rangle\langle b|\otimes I,\quad
 h_k=k!\sum_{\text{trees on }0,\ldots,k} e^{-2\xi D-J}.
$$
The length cost doubles because the sites have spacing two. In particular $\log(h_k/k!)=-n+o(n)$ as $\ell-1\le L(k)\le\ell$ eventually. Both the occupied bra and the occupied ket are now available, despite only one copy having grown.

## 2. A fixed-time comparison at the boundary

For clarity, the following estimates are uniform in every finite interval containing $B$. Cut all interactions crossing between $B$ and its complement to obtain $H_0$, and put $W=H-H_0$. For every fixed $\tau>0$ there is a finite $K_\tau$ independent of both lengths such that
$$
 K_\tau^{-1}\|e^{\tau H_0} A e^{-\tau H_0}\|_2
 \le \|e^{\tau H} A e^{-\tau H}\|_2
 \le K_\tau\|e^{\tau H_0} A e^{-\tau H_0}\|_2 . \tag{2}
$$
The same proof works at negative time. Here it matters that the comparison time can be arbitrarily large but fixed.

To justify uniformity, any one-site matrix of norm at most one evolved by $H_0$ at complex time of modulus at most $\tau$ has bounded operator norm $M_\tau$. Indeed group the Taylor series by the number $r$ of first visits after the root. Internal steps on a set $S$ sum to the commutator with the restricted Hamiltonian, of norm at most $2E|S|$ by nonnegative entry comparison after compression. Removing bonds cannot increase this bound. Growth steps cost at most $2\sqrt2$ times the edge weight. Ordering the tree and summing internal steps bounds the series by
$$
 \sum_{r\ge0}(2\sqrt2\tau)^r e^{2E(r+1)\tau}
 \sum_{\text{embedded rooted trees}} e^{-\xi D-J}<\infty
$$
using the unrestricted tree estimate. The same applies to $H$. This is the entire-time regime discussed in [Scandi and Alhambra](https://arxiv.org/abs/2612.13803). Products transform multiplicatively. Across two ends there are at most $2d$ crossing bonds of length $d$, so $\|e^{sH_0}We^{-sH_0}\|_{\rm op}\le4M_\tau^2\sum_d d e^{-\xi d}$ for $|s|\le\tau$. The differential equation for $e^{sH}e^{-sH_0}$ is right multiplication by this evolved $W$. Apply Gronwall to it and its inverse, then use the two-sided ideal inequality to obtain (2). Fixed-order limits with $A$ local exist by the same single-site expansion and Leibniz's rule.

## 3. Both spectral edges at the correct exponential cost

Let $\nu$ be the spectral measure of $\mathcal D$ on $A/\|A\|_2$ in finite volume. Its moment generating function $M(t)$ is the squared norm ratio from evolution at time $t/2$. From (2), for fixed $t>0$,
$$
 M(\pm t)\le K_{t/2}^2 e^{2Emt},\qquad
 M(t)\ge K_{t/2}^{-2}
 \langle a|e^{tH_B}|a\rangle\langle b|e^{-tH_B}|b\rangle.
$$
The second diagonal equals $\langle b|e^{tH_B}|b\rangle$ by bit parity. Fix even $s\ge2$ and divide $B$ into $q=\lfloor m/s\rfloor$ whole blocks and a remainder. Drop all but the whole-block interactions in both positive series. Each block has a nonnegative top vector with eigenvalue $s e_s=\|H_{[1,s]}\|$. It has nonzero overlap with both block patterns, since every nonempty bitset connects to the full one. Calling the product of the two squared overlaps $p_s>0$ gives
$$
 M(t)\ge K_{t/2}^{-2}p_s^q e^{2tq s e_s}.
$$
For any $0<\delta<E$, first take $s$ so $2e_s>2E-\delta/4$, then $t$ so $|\log p_s|/s<t\delta/4$. At large $m$, $M(t)>2 e^{(2E-\delta)mt}$. Cauchy–Schwarz on the portion above $(2E-\delta)m$, using $M(2t)$, yields mass at least $e^{-C_\delta m}$ there. This is uniform in the exterior. With $r=n-k$,
$$
 \|\mathcal D^r A\|_2\ge 2^{-m/2} e^{-C_\delta m/2}[(2E-\delta)m]^r .
$$
For the reverse bound use the two tails $\nu(|x|>2Em+y)\le2K_{t/2}^2 e^{-ty}$. To control order $2r$ with $r/m\to\infty$ a fixed-time tail alone would be insufficient. Instead use the **global bound** below.

## 4. A marked growth forest for the upper bound

After $\Pi$ all $m$ sites are considered seen. Group the remaining $r$ steps by the number $j$ of new sites and sum internal steps as above. For the line outside a consecutive interval, contract the whole interval to a single root. Each edge from the interval to the exterior has total weight over its possible parents at most $e^{-\xi d}/(1-e^{-\xi})$, where $d$ is its length after contraction. Edges between exterior sites only shorten. The order count remains $j!e^{-J}$ because the initial roots carried no order constraint. The descendant counts below the nonroot vertices are unchanged by contraction. For fixed $j$, after division by $r!$, the norm contribution is bounded by
$$
 C^j\left(\sum_{\text{embedded trees}}e^{-\xi D-J}\right)
 \frac{[2E(m+j)]^{r-j}}{(r-j)!}
$$
by the $\binom rj$ choices of growth times. Thus for any fixed $0<\varepsilon<1$ and $z=(1-\varepsilon)\xi\ell/(2E)$,
$$
 \frac{\|\mathcal D^r A\|_2}{r!}
 \le z^{-r}e^{2Emz}
 \sum_{j=0}^r (Cz)^j e^{2Ejz}
 \sum_{\text{trees on }j+1\text{ sites}} e^{-\xi D-J}.
$$
The last sum is for all embeddings. The sum over $j\le\sqrt n$ is $e^{o(n)}$ by the elementary exponential tree count (sum displacements independently on plane trees). The remaining terms are exponentially small in $j\ell$ by $L(j)\ge\ell-1$ and the tree estimate. Since $2Emz=(1-\varepsilon)n+o(n)$, multiplying by $h_k r!/n!$ and taking $n$th roots gives $\limsup F_n(U_n)\le 2e^{-\varepsilon}/(1-\varepsilon)$. Here $\log\binom nk=o(n)$ and $k\log\ell=o(n)$. Send $\varepsilon$ to zero.

For the lower bound combine Sections 1 and 3 and use Stirling with $m\sim n/(\xi\ell)$ and $k=o(n)$. This gives $\liminf F_n(U_n)\ge(2E-\delta)/E$. Send $\delta$ to zero. Finally the triangle inequality gives $\limsup F_n(V_n)\le2$. For the lower bound on $V_n$ use reflection $\mathcal R$ through 0 in symmetric volumes. Since $\mathcal R C_n=C_n$,
$$
 2\|V_n\|_2\ge\|U_n-\mathcal R U_n\|_2
 =h_k\|\mathcal D^r(A-\mathcal RA)\|_2 .
$$
Apply Section 2 cutting instead around $[1,m-1]$, its reflection, and the singleton 0. This costs a bounded number of cuts and the same estimate with a changed constant. Under the cut evolution the two images remain orthogonal. They are traceless on their own respective arms and identity on the opposite arm. Both share the central raising factor. The cut generating function for their normalized difference is therefore the single-arm one, with length $m-1$ and the alternating pattern now starting at 1. Every whole even block still contains a seed. Section 3 applies with $m-1$ in place of $m$ and gives the same lower limit. This completes (1).

## Check

Run `python -IB check.py` with NumPy. The small-chain test compares the projected matrix element with an independent sum over visit permutations, verifies its exterior identity, and tests the exact reflection inequality for the signed iterates. No finite-size fit is used.
