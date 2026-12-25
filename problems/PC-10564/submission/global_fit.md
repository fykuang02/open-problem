# Where the nearest integrable exchange is farthest away

This appendix uses the definitions and ordering lemma in [Sections 1–2](solution.md). Let $C_n(\alpha)=E_{\alpha-2}(\kappa_n(\alpha))$ be the cost of matching distance $n$. All distances are positive integers counted once.

**Computer-assisted theorem.** The maximum of $\epsilon_*(\alpha)$ over $\alpha>2$ is attained at exactly one exponent $\alpha_{\rm max}$. It satisfies

$$
\frac{2485250474752}{2^{40}}<\alpha_{\rm max}<\frac{2485250474880}{2^{40}},
\qquad
0.098527389616169653<\epsilon_*(\alpha_{\rm max})<0.098527389616711999 .
$$

At that exponent there are exactly **two** optimal parameters, $\kappa_4$ and $\kappa_5$. They are distinct since $\kappa_n$ strictly decreases with $n$. On the left of the switch in the interval $I$ below, distance five is optimal. On the right, distance four is optimal. Hence a choice of exact optimizers jumps even though the optimal cost is continuous. In fact the reverse triangle inequality gives
$|\epsilon_*(\alpha)-\epsilon_*(\beta)|\le|\zeta(\alpha)-\zeta(\beta)|$.

The proof combines the analytical crossing and order results with [check_global.py](check_global.py), which uses only integers and rational numbers. See the [saved output](../check_output.txt). All interval bounds below are outward. This is a certificate for one aspect of PC-10564, independent of the spin dynamics.

## A. Enclosing a full distance sum

Write $D=10^{18}$, $S=2^{40}$, $M=160$, $N=32$ and $x=e^{-2\kappa}$. Powers at $\alpha=2,3$ are enclosed by rounding $D r^{-\alpha}$ down and up. At any dyadic midpoint between two exponents, the value is the geometric mean of the endpoint values. Taking the floor of the integer square root of the product of the two lower endpoints and adding one to the floor for the two upper endpoints encloses it. Monotonicity then gives enclosures over a whole cell. Each quantity in the exchange calculation is also scaled by $D$. For $x\in[l/D,u/D]$ the program recursively bounds $x^{r-1}$ and $1+\cdots+x^{r-1}$, then divides to enclose $f_r=x^{r-1}/(1+\cdots+x^{r-1})^2$. The distance between two intervals bounds the absolute difference from below, and the farthest endpoint pair bounds it from above.

Let $T_M=\sum_{r>M}r^{-\alpha}$ and $B=M/(\alpha-1)-1/2+\alpha/(12M)$. The program uses

$$
M^{-\alpha}\left[B-\frac{\alpha(\alpha+1)(\alpha+2)}{720 M^3}\right]
\le T_M\le M^{-\alpha}B .
$$

Indeed $T_M=\Gamma(\alpha)^{-1}\int_0^\infty t^{\alpha-1}e^{-Mt}/(e^t-1)\,dt$ by the gamma integral and positivity. Bound $1/(e^t-1)$ from above by $1/t-1/2+t/12$ and from below by the same expression minus $t^3/720$. To check these inequalities multiply the proposed bounds by $t(e^t-1)$ and subtract $t$. In the series in $t^j/j!$, the upper coefficients for $j\ge3$ are $(j-3)(j-4)/12$. The lower ones for $j\ge5$ are $-(j-3)(j-5)(j-6)(j+8)/720$. Earlier coefficients vanish. Integrating proves the bracket. Both bracket factors multiplying $M^{-\alpha}$ are positive on $[2,3]$. The tail itself decreases with $\alpha$, so using opposite endpoints of a cell suffices. The tail of the absolute residual differs from $T_M$ by at most $\sum_{r>M} f_r\le x^M/(1-x)$.

## B. Covering all exponents

Put $L_0=0.0985273895$, $U_0=0.0985273897$ and

$$
I=[2485242560512/S,\ 2485259337728/S].
$$

For each cell in a bisection of $[2,3]$, the code chooses a trial $x$ using a rounded midpoint target at one distance. The only purpose of this heuristic is to find a witness. That **same** rational $x$ must pass an upper bound over the entire cell using A. Otherwise the cell is split in half. The threshold is $U_0$ on cells contained in $I$, $L_0$ on every other cell. The finite run ends with 1,741 leaves. The largest accepted upper bound is $0.098527389699534921$ and outside $I$ it is at most $0.098527389422904267$. For $\alpha\ge3$, matching distance two costs at most $\sum_{r\ge3}r^{-3}\le 1/27+\int_3^\infty y^{-3}dy=5/54<L_0$ by the single crossing property. The covering argument uses no numerical optimization assumption.

At $\alpha=2485250475449/S$ and at each endpoint of $I$ the program tests all crossings $2\le n\le32$. For each $n$, the routine cusp finds by exact integer bisection the last mesh point with $f_n$ below or equal to the supplied target. Use the rounded-down and rounded-up targets separately and extend the upper result by one mesh unit. This brackets the exact $x_n$ by monotonicity. For $x\ge x_{32}$ the signed prefix $\sum_{r=2}^{32}(f_r-p_r)$ already exceeds $U_0$ and is increasing. This excludes larger crossing indices. By Section 1.2 these checks exhaust the candidates. They prove the following facts.

* At the interior witness, $\epsilon_*\ge 0.098527389614281512>L_0$.
* The left endpoint has the unique winner $n=5$, the right endpoint $n=4$.

Consequently every global maximizer lies inside $I$. By Section 1.4 only $n=4,5$ can minimize there.

## C. Certifying the switch

Along branch $n$, put $G_r=2(r\coth(r\kappa)-\coth\kappa)$ and $w_r=f_rG_r$. Logarithmic differentiation at $f_n=p_n$ gives $\kappa_n'=(\log n)/G_n$. The term at $n$ vanishes identically, and the others have fixed signs. On $I$ the two branches stay away from zero, so the exponentially decaying exchange derivatives and the summable $p_r\log r$ permit termwise differentiation. Thus

$$
C_n'=\left(\sum_{r<n}-\sum_{r>n}\right)p_r\log r
+\frac{\log n}{G_n}\left(\sum_{r>n}-\sum_{r<n}\right)w_r .
$$

In these sums omit distance one. Bracket $x_n$ at the two endpoints of $I$, using its decrease with exponent. Both $f_r$ and $\coth(r\kappa)=(1+x^r)/(1-x^r)$ increase with $x$. Bound the two terms of $G_r$ separately. For $j=\lfloor\log_2 r\rfloor$, expand $\log r=2j\,\mathrm{atanh}(1/3)+2\,\mathrm{atanh}((r-2^j)/(r+2^j))$ through degree 47. The remainder is at most $2(j+1)3^{-49}/(1-1/9)<1/D$ for $r\le M$.

The tail of $p_r\log r$ lies between $J-p_M\log M$ and $J$ with
$J=M p_M (\log M+1/(\alpha-1))/(\alpha-1)$, by comparison with the integral of a decreasing function from $M$ onward. Use the right exponent for the lower bound and the left for the upper bound. The $w_r$ tail is nonnegative and at most
$2(1+x)(M+1)x^M/(1-x)^3$ at the upper $x$ endpoint by summing $2r x^{r-1}(1+x)/(1-x)$. Products with a signed factor are bounded by all four corners.

The interval computations give

$$
10^6 C'_4(I)\subset[-3730,-3564],\qquad
10^6 C'_5(I)\subset[48502,48677].
$$

Thus $C_4-C_5$ decreases strictly through zero exactly once. The lower envelope increases and then decreases there. Bisection only updates an endpoint if the two cost intervals are disjoint. The resulting interval $(a_*,b_*)$ in the theorem has width $2^{-33}$. The coarse bracket in B can now be tightened. Since $C_4$ is strictly decreasing, evaluating the lower endpoint of the cost enclosure for $C_4(b_*)$ and the upper endpoint for $C_4(a_*)$ gives the claimed bracket for the height.

## D. A discontinuity in the predicted autocorrelation

Let $C^{(n)}(\tau)$ be the tracial on-site correlation $\langle\sigma_0^z,\sigma_0^z(\tau)\rangle$ for the exchange matching distance $n$ at a given $\alpha$, and let $C^{(p)}$ denote the power-law correlation. The following bounds hold throughout $I$.

$$
C^{(4)}(1/200)-C^{(5)}(1/200)>9\times10^{-9},\qquad
C^{(p)}(1/100)-C^{(n)}(1/100)>1.4\times10^{-7}\quad(n=4,5).
$$

For either exchange $f$, the finite-box energy representation with nonnegative weights and paired frequencies gives

$$
C(\tau)=1-\frac{\tau^2}{2}\sum_{r\ge1} f_r^2+R,\qquad 0\le R\le500\,\tau^4/24
$$

after taking the bulk limit. To check the quadratic term, each bond incident to zero contributes $4f_r^2/8$ to the squared norm of the derivative, with two bonds per distance. The remainder follows from $0\le\cos y-1+y^2/2\le y^4/24$ and the squared norm of the double commutator. The unweighted bond has spectral diameter one, so its commutator is a contraction in operator norm after centering the bond by a scalar. At the first step the sum of strengths is at most $2\zeta(2)$, and at the second it is at most $4\zeta(2)$. Squaring their product gives $64\zeta(2)^4<500$. The normalized Hilbert–Schmidt norm is bounded by the operator norm.

The routine check_observable compares rational powers at the enclosing exponents $2.260$ and $2.261$ by raising to the 1000th power. It gives $0.57<x_4<0.58<0.62<x_5$ for $x_n=e^{-2\kappa_n}$. By monotonicity, the difference of the sums of squares is bounded below by the distance-two difference $f_2(0.62)^2-f_2(0.58)^2>0.0018$, with $f_r$ here written as a function of $x$. Also $\sum_{r=2}^4 f_r(0.57)^2>0.063$ whereas
$\sum_{r\ge2}p_r^2\le\sum_{r=2}^4r^{-9/2}+\int_4^\infty y^{-9/2}dy<0.056$.
The stated correlation gaps follow by subtracting only one remainder bound because both remainders are nonnegative.

By [fixed-time continuity](critical_window.md), the physical correlation is continuous in $\alpha$, whereas the optimal reference prediction has different one-sided limits at the switch at $\tau=1/200$. More generally the set of real times at which the two limiting reference correlations agree is discrete. Indeed the $m$-fold commutator of the local spin has operator norm at most $(2\zeta(2))^m m!$ since each successive bond must meet at most $m$ previously reached sites at step $m$. The same bound on real-time derivatives follows by isometry. Equivalently the finite-box Taylor series at zero are uniformly bounded on closed substrips $|\operatorname{Im}\tau|<1/(2\zeta(2))$ by expanding about the real part. Their fixed-time limits are real analytic by local normal-family compactness and uniqueness on the real line. The two analytic functions differ at the exhibited time, so the identity theorem applies. This establishes a defect in selecting a predictor using the exchange loss alone. It gives no lower bound of experimental size at late times and no claim about different scaling exponents.
