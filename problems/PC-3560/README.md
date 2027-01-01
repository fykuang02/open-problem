# A polynomial lower bound on bulk averaged roughness at the ferroelectric endpoint

**Partial result for PC-3560 (iii).** For the flat-boundary diamonds below at $(a,b,c)=(2,1,1)$, and any fixed open rectangle $U$ with closure in the unit square in the rotated coordinates, I obtain
$$
c_U n^{1/3}\ \le\
\frac{1}{|F_n(U)|}\sum_{z\in F_n(U)}\operatorname{Var}h(z)
\ \le\ C_U n. \tag{1}
$$
Here $F_n(U)$ consists of the face centers in $nU$. This also holds uniformly when each weight changes by a factor between $e^{-D/n}$ and $e^{D/n}$, with constants allowed to depend on fixed $D$. In particular $c=1+\lambda/n$ with fixed $\lambda>0$ enters the disordered regime and cannot have an upper bound of logarithmic order uniform in these parameters. There is **no** contradiction with logarithmic behavior at each fixed interior parameter. The pointwise exponent, sharp average order and scaling law at the endpoint remain unknown here.

I use the face boundary convention of [Glazman and Lammers, Definition 2.6](https://arxiv.org/html/2306.01527v2#S2). The stochastic perspective is related to [Borodin, Corwin and Gorin](https://arxiv.org/abs/1407.6729). Here the law is a finite bridge with extra side weights. Neither asymmetric open evolution nor the field convergence results in the range considered by [Averous et al.](https://arxiv.org/html/2610.07454v1) supply the bound. The proof below is self-contained.

## 1. A bridge with linear entropy cost

Write $x=i-j,\ t=i+j$ for square centers $(i,j)$, choosing the diagonal so that the pair with unequal left and right heights has weight $a$ (interchange the two diagonals if necessary). Take even $n$ and all faces
$$
-2\le x,t\le n+2,\qquad x\equiv t\pmod 2.
$$
This is a simply connected staircase diamond. The rows of squares meet by edges, and at any lattice vertex two opposite incident squares in the set imply at least one of the other two is present, so there is no corner pinch. The boundary squares sharing a vertex with the exterior are precisely those outside $0\le x,t\le n$ by the two-unit diagonal steps. Set them to 0 at even $x$ and 1 at odd $x$. The interior vertices are indexed by $-1\le x,t\le n+1$ of opposite parity. Their four face heights are the past and future at $(x,t\mp1)$ and the left and right at $(x\mp1,t)$.

Maintain a zigzag vector on $-1\le x\le n+1$ with endpoints fixed at 1 and initial heights 0 at even $x$, 1 at odd $x$, corresponding to times $-2,-1$. At each $t=-1,\ldots,n+1$ update the sites $0\le x\le n$ of parity opposite to $t$. Before the update their heights are at time $t-1$, the other heights at time $t$. A site with neighbors $l,r$ gets
$$
h(x,t+1)=(l+r)/2+\eta_{x,t},\qquad
\eta_{x,t}=\begin{cases}
\pm1\text{ fairly},&l=r,\\
0,&|l-r|=2 .
\end{cases}
$$
Use independent fair choices at each layer. Every zigzag has increments of magnitude 1. The transition probabilities are exactly the vertex weights divided by 2, since unequal neighbors force both past and future and the remaining two types have weight 1.

Call this reference law $P$. Require return to the initial vector after the final update, imposing both last boundary rows. The successive layer kernels on zigzags are symmetric projections, as they resample uniformly conditional on the unchanged parity. Their list is palindromic of odd length. The product thus has form $B B^\top$ with the middle projection repeated once, and $B$ stochastic. The return probability is at least the reciprocal of the number of states, hence at least $2^{-(n+2)}$ by counting increments.

The other interior vertices have $x=-1,n+1$ and even $t$. Their heights already satisfy the bond constraints since the zigzag endpoints are fixed and the exterior is flat. Their weights give a factor with log oscillation $O(n)$. The indicated perturbations on all vertices also have total log oscillation $O_D(n)$. Thus the desired Gibbs law $Q$ is the returned process tilted by such a factor, in bijection with the allowed heights. In particular
$$
D_{\rm KL}(Q\Vert P)\le C n. \tag{2}
$$

## 2. Energy and slopes

Order the gates by time, then by site. Write $b_{x,t}$ for the $Q$-conditional mean of $\eta_{x,t}$ given previous gates, $\xi=\eta-b$ and $A_{x,t}={\bf1}_{l=r}$. The entropy chain rule and the fair-bit entropy bound $D((1+b)/2\Vert1/2)\ge b^2/2$ give
$$
\sum E b^2\le Cn,\qquad E\xi^2=EA-Eb^2. \tag{3}
$$
All expectations below are under $Q$. The $\xi$ are pairwise orthogonal martingale differences, even within a layer.

Let $H_t$ be the vector of $h(x,t)-1$ on the row of parity $t$, with the other parity zero, on $0,\ldots,n$. Let $P_0$ be nearest-neighbor averaging on this interval with zero extension. Then $H_{t+1}=P_0H_t+\xi_t+b_t$ with the noise and biases padded by zeros. Since $P_0$ contracts the Euclidean norm, iteration, orthogonality of the noise and Cauchy–Schwarz for the bias give
$$
\sup_t E\|H_t\|^2\le C(n+n^2+n\sum E b^2)\le C'n^2. \tag{4}
$$
This proves the upper bound in (1). It also bounds the sum of squared mean heights on any pre-update zigzag by $Cn^2$ since it uses two consecutive rows.

Write $m_i$ for the deterministic expected heights on the pre-update zigzag and $s_i=m_i-m_{i-1}$ for its slopes. They satisfy $|s_i|\le1$. Updating a center $i$ changes the sum of squared slopes by
$$
-2\left(m_i-\tfrac12(m_{i-1}+m_{i+1})\right)^2+2(E b_{i,t})^2.
$$
These edge pairs are disjoint in a layer. The initial energy is $n+2$, so the squared second differences at updated centers sum to $O(n)$ over all layers. At the other interior centers the same differences are twice the preceding mean bias since their neighbors have not changed since that update. The initial row costs only $O(n)$. Thus
$$
\sum_t\sum_{i=0}^n(s_{i+1}-s_i)^2\le C n . \tag{5}
$$

For any smaller fixed rectangle $V\Subset U$, put $d_{x,t}=(m_{x+1}-m_{x-1})/2$ at the gates. I claim
$$
\sum_{(x,t)\in nV\ {\rm gates}}(1-d_{x,t}^2)\ge c_V n^2. \tag{6}
$$
Here and below rectangles have positive side lengths. To prove (6), partition a fixed positive fraction of the spatial extent of $nV$ at each of its times into disjoint blocks of $L=\lfloor K\sqrt n\rfloor$ consecutive slopes, discarding short remainders. There are order $n^2/L$ blocks. In at least half the blocks we have simultaneously
$$
L\sum_{\rm block}(s_{i+1}-s_i)^2\le C_V K^2,\qquad
L^{-3}\sum_{\rm block} m_i^2\le C_V/K^2
$$
by (4), (5) and Markov's inequality, counting differences internal to a block and including both end heights. Indeed, the block means of the two expressions are bounded by constants times $L^2/n$ and $n/L^2$, respectively. Thus $C_V$ is independent of fixed $K\ge1$ for all sufficiently large $n$. Fix $K$ so that $C_V/K^2<1/24$.

On these blocks $L^{-1}\sum(1-s_i^2)$ is bounded below by a positive constant. Otherwise along a sequence with average tending to zero, linearly interpolate the slopes on a unit interval. The first bound gives a uniform square-integral derivative bound and hence equicontinuity. A uniformly converging subsequence would have continuous limit taking only the values $\pm1$, hence constant. The heights divided by $L$ would converge after subtraction of their average to a centered affine function of slope $\pm1$, whose squared integral is $1/12$. This contradicts the second bound. At a gate, $d=(s_x+s_{x+1})/2$ gives $1-d^2\ge[(1-s_x^2)+(1-s_{x+1}^2)]/2$. The disjoint gate pairs cover all slopes except at most two per block when restricted to its interior. This proves (6).

## 3. Turning the slope deficit into noise

Put $S=\sum_{z\in F_n(U)}\operatorname{Var}h(z)$. It suffices to consider $S\le n^{7/3}$, as otherwise the lower bound already holds. Write $v(z)=\operatorname{Var}h(z)$ and $M=(l+r)/2$. Using $(l-r)^2/4=1-A$ and $\eta^2=A$ gives the exact identity
$$
v(x,t+1)-\tfrac12(v(x-1,t)+v(x+1,t))
=2EA-1+d^2-(Eb)^2+2\operatorname{Cov}(M,b). \tag{7}
$$
Multiply by a fixed smooth cutoff evaluated at $(x/n,t/n)$, supported in $U$, between zero and one and equal to one on $V$. Summing, the left side is $O(S/n)$ by moving the shifts to the cutoff, since the gate and face parities are opposite. The absolute sum of covariance errors is $O(\sqrt{Sn})$ by (3), each neighboring variance used a bounded number of times. Both are $o(n^2)$. Equations (3), (6), (7) imply
$$
\sum_{(x,t)\in nU_0\ {\rm gates}} E\xi_{x,t}^2\ge c n^2 \tag{8}
$$
for some compact $U_0\subset U$ containing the cutoff support. No symmetry of the means at the side walls is needed.

## 4. Testing the centered heat equation

Let $\ell=\lfloor\alpha n^{1/3}\rfloor$. Translate a fixed nonnegative smooth bump of compact support, equal to one on a neighborhood of the origin, at spatial scale $\ell$ and temporal scale $\ell^2$. Use all integer translations whose supports enlarged by two lattice units are inside $nU$. Write $w$ for any one translated test on the gates. Each gate in $nU_0$ is covered with weight one at least $c\ell^3$ times.

For $Y=h-Eh$ the tested equation is
$$
\sum w\xi=\sum w\left(Y(x,t+1)-\tfrac12(Y(x-1,t)+Y(x+1,t))\right)-\sum w(b-Eb).
$$
Sum the expected squares over translations. The left side contributes at least $c n^2\ell^3$ by orthogonality and (8). By Cauchy–Schwarz and bounded overlap the bias term contributes at most $C\ell^6 n$, since each support has $O(\ell^3)$ sites and each bias occurs $O(\ell^3)$ times. For the first term move the differences to $w$. The resulting coefficient at a face is
$$
w(x,t-1)-\tfrac12(w(x-1,t)+w(x+1,t)),
$$
bounded by $C/\ell^2$ by a first time and a second space derivative. The same counting therefore gives a bound $C\ell^2 S$. Consequently
$$
c n^2\ell^3\le C\ell^2 S+C\ell^6 n.
$$
Fixing $\alpha$ sufficiently small absorbs the final term and proves $S\ge c' n^{7/3}$, as desired.

The accompanying exact check enumerates small diamonds including the side weights, verifies the bridge normalization and tests (7). It does not extrapolate an exponent.

## Research record

[PC-3560](https://openrsi.foundation/openrsi-physics/commons/p/PC-003560/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Exhaustive enumeration on n=2,4 diamonds gave 18 and 868 histories. Checked all side factors, reference return probabilities 11/64 and 1769/32768, and the centered local variance equation exactly.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
