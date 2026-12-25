# Counting crossings with a time bias

Consider a line from time zero to time $t$ on the periodic nearest-neighbor chain. There are $k$ bond events and $k+1$ vertical segments of lengths $\ell_0,\ldots,\ell_k$ and signs $\sigma_i=\pm1$, starting and ending upward. Time may reverse at events. Let $\tau_i={\bf1}_{\sigma_i\ne\sigma_{i-1}}$. Use mark weight $w^k r^{\sum_i\tau_i}$ with $w>0,r\ge1$ and time weight $e^{-\gamma\sum_i\ell_i}$. The same-site vertical interiors must be disjoint before we enlarge the domain. The quantity to bound is the sum of these integrals over all such paths, with Lebesgue measure in the event times, allowing any starting site.

The two-step exclusions and three-state count at zero bias are due to [Titov, issue 4251, Section 2](https://github.com/DTitovAI/physics-commons-research/blob/7d4680a01c0878e8107f5ec1f7d69f772cc8a64a/pc-90471-marked-returns/proof.md) for a different boundary condition and damping rate. Here we keep a signed time bias and add exclusions at distance four.

## C1. Two-step returns

Extract $e^{-at}$ with $0\le a<\gamma$. The remaining rates are $\lambda_\sigma=\gamma-a\sigma$ since $\sum_i\sigma_i\ell_i=t$. For $k=0$ use the bound $L e^{-at}$. For $k\ge1$ let $b_i$ record reversal between spatial steps $i,i+1$ for $1\le i<k$, with $b_0=0$. Given an initial direction there is one walk per word. Call vertex $i$ selected if $b_i=1$, and free otherwise. A selected vertex requires
$$
 \ell_i\ge\tau_i\ell_{i-1}+\tau_{i+1}\ell_{i+1}.
$$
Indeed the preceding and succeeding visits are at the same site. Measured in the direction of the intervening segment, their legs extend toward one another exactly for the indicated turns. Drop the final segment's exponential and its term in this constraint. Keep the possible last turn weight. Extend the first $k$ lengths to positive variables without the time box or endpoint condition. Their Jacobian for event times at fixed directions has absolute value one, by triangularity.

Call a link flagged when it is a time turn. Two adjacent selected vertices joined by a flag have zero weight since they would require equal lengths. Otherwise put $E_i=\ell_i$ on free vertices and subtract the displayed lower bound to define $E_i$ on selected vertices. The region becomes an orthant with unit Jacobian. The residual lengths are independent exponentials upon normalization, with rates
$$
 d_i=\lambda_{\sigma_i}\quad\text{on a selected vertex},\qquad
 d_i=\lambda_{\sigma_i}+j\lambda_{-\sigma_i}\quad\text{on a free vertex}
$$
where $j$ counts flagged selected neighbors. Thus the integrated factors are $1/d_i$.

Use six states $S_\sigma,F_{0,\sigma},F_{1,\sigma}$, selected or free with zero or one flagged selected neighbor on the **left**. Define two matrices $D_0,D_1$ by the following entries, assigning each entry to $D_\tau$ according to whether the direction changes. Others are zero.

* From $S_\sigma$ go to $S_\sigma,F_{0,\sigma},F_{1,-\sigma}$ at respective costs $(w/\lambda_\sigma)(1,1,r)$.
* From $F_{j,\sigma}$ put $d=\lambda_\sigma+j\lambda_{-\sigma}$. Go to $S_\sigma,S_{-\sigma},F_{0,\sigma},F_{0,-\sigma}$ at respective costs $w/d,wr/(d+\lambda_{-\sigma}),w/d,wr/d$.

Set $D=D_0+D_1$. Start with the unit row $e$ at $F_{0,+}$. For the terminal column $b$ use $w r^{{\bf1}_{\sigma=-}}$ divided by $\lambda_\sigma$ on selected states and by $d$ on free ones. Then the $k$-event contribution is at most $2Le^{-at}eD^{k-1}b$. The two choices of initial spatial direction give the factor two.

## C2. Returns at distance four

Take blocks of five successive matrix transitions. In a block write the local vertex numbers as $0,\ldots,5$. Two return words of interest have $b_1b_2b_3=010$ and $101$. Their first four spatial steps up to reflection are respectively $++--$ and $+--+$. The fifth transition ensures that all rates in positions zero through four have been computed. For the following geometric test only, reverse the local time axis if necessary so $\sigma_2=+1$. Actual rates retain the original signs.

Set $H=\sigma_1\ell_1+\ell_2+\sigma_3\ell_3$ in those geometric coordinates. At the common site of segments zero and four the two intervals have endpoints $(-\sigma_0\ell_0,0)$ and $(H,H+\sigma_4\ell_4)$. Their interiors are disjoint only if
$$
 H\ge {\bf1}_{\sigma_0=-}\ell_0+{\bf1}_{\sigma_4=-}\ell_4
 \quad\text{or}\quad
 -H\ge {\bf1}_{\sigma_0=+}\ell_0+{\bf1}_{\sigma_4=+}\ell_4.
$$

For $010$,
$$
 H=E_2+(1-\tau_2)E_1+(1-\tau_3)E_3>0 .
$$
Only the first test is possible. Replace endpoint lengths on the right by their residuals. There are $m=3-\tau_2-\tau_3$ exponentials on the left, of rates at least $l=\gamma-a$. On the right there are $h={\bf1}_{\tau_1\ne\tau_2}+{\bf1}_{\tau_3\ne\tau_4}$ exponentials of rates at most $2u$, $u=\gamma+a$, since vertices one and three are free. The probability excluded is at least
$$
 q_A=\begin{cases}
 0&h=0,\\
 z^m&h=1,\\
 (1+m(1-z))z^m&h=2,
 \end{cases}\qquad z=\frac l{l+2u}.
$$
Compare the left with a sum of $m$ rate-$l$ exponentials and the right with $h$ rate-$2u$ exponentials. The formulas follow by integrating the survival function of the latter at the former.

For $101$ use a test only when $\tau_2\ne\tau_3$. When the two flags are $1,0$ we have $H=E_3-E_1-\tau_1\ell_0+\tau_4\ell_4$, and when they are $0,1$ its negative. In either case we require
$$
 E_3-E_1\ge\ell_0\quad\text{or}\quad E_1-E_3\ge\ell_4 .
$$
Use $E_0,E_4$ in place of the endpoint lengths. Their rates are at most $(2+\tau_1)u,(2+\tau_4)u$. The tails at $x\ge0$ of the two differences are $d_1 e^{-d_3 x}/(d_1+d_3)$ and $d_3 e^{-d_1 x}/(d_1+d_3)$. Thus one may exclude at least
$$
 q_B=\frac{d_1}{d_1+d_3}\frac{l}{l+(2+\tau_1)u}
       +\frac{d_3}{d_1+d_3}\frac{l}{l+(2+\tau_4)u}
$$
when the flags differ, and use zero otherwise.

## C3. Criterion

Define $K$ by summing all length-five walks of the six-state matrix between each pair of states, multiplying each product of entries by $1-q_A$ for pattern $010$ or $1-q_B$ for pattern $101$ and otherwise by one. The patterns use the middle selection bits at vertices one through three. The tests involve only $E_0,\ldots,E_4$ after relaxation, so distinct blocks are independent conditional on the full state word. Ignoring a possible incomplete last block, we obtain the single-line estimate
$$
 B(w,r;a)=L e^{-at}\left[1+2e(I-K)^{-1}
       (I+D+D^2+D^3+D^4)b\right],\qquad \rho(K)<1 . \tag{C}
$$
At zero bias the two signs can be merged because all row sums to a fixed unsigned target agree. The unsigned block matrix has the same spectral radius, for instance by comparing maximum row sums of all powers. It scales as $(w/\gamma)^5$. Consequently if $\gamma>w\rho(K_{\rm unsigned}(1,r;0,\gamma=1))^{1/5}$, continuity permits a strictly positive $a$ in (C). One can also test any explicit $a$ using the full signed matrix.
