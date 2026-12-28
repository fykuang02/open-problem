# How far does Gibbs clustering extend to logarithmic negativity?

[PC-7695](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7695) · Partial extension · Feng-Yuan Kuang (Huazhong University of Science and Technology)

The original observable-clustering question has an affirmative answer in [Titov, #3956](https://github.com/OpenRSI-Foundation/physics-commons/issues/3956). I take its [block covariance inequality (2)](https://github.com/DTitovAI/physics-commons-research/blob/2574166dcec11f534c1f276e56f8719071e3dccd/pc-7695-thermal-clustering/proof.md) as input. That work also treats trace distance and ordinary mutual information. I ask about a stronger norm which can detect entanglement even when ordinary mutual information is exponentially small.

## Results

Take a finite interval with site dimensions at most $d$, open restrictions of $H=\sum_X\Phi(X)$, Hermitian terms, and

$$
\sup_i \sum_{X\ni i} e^{\mu\,\mathrm{diam}(X)}\|\Phi(X)\|\le J,\qquad \mu>0.
\tag{1}
$$

Write $\rho=e^{-\beta H}/Z$ at any fixed $0<\beta<\infty$. Let $A,C$ be ordered intervals with $r$ unused sites between them. For a bipartite matrix use the projective norm

$$
\|M\|_{\pi,p}=\inf_{M=\sum_j B_j\otimes D_j}
                 \sum_j\|B_j\|_p\|D_j\|_p,\qquad p=1,\infty
$$

with Schatten norms and arbitrary complex factors. Define the logarithmic negativity by $\mathcal E(A,C)=\log\|\rho_{AC}^{T_C}\|_1$, using natural logarithms.

1. **Decay.** Uniformly in both block lengths, the gap, the full volume and the locations,
   $$
   \mathcal E(A,C)\le\|\rho_{AC}-\rho_A\otimes\rho_C\|_{\pi,1}
                   \le K e^{-c r}
   \tag{2}
   $$
   holds if the body order $|X|$ is uniformly bounded, or if $\mu>\tfrac14\log d$. A separate criterion generalizing bounded body order is that in addition to (1), for some $a>0$
   $$
   \sup_{\text{cuts}}\sum_{X\ \mathrm{crossing}}e^{a\,\mathrm{diam}(X)}
                  \|\Phi(X)\|_{\pi,\infty}\le M<\infty,
   \tag{3}
   $$
   where the two legs are the two parts of $X$ itself. Constants in (2) can depend on $d,J,\mu,\beta$ and, when used, the body-order bound or $a,M$.
2. **Failure for unrestricted order.** For each $d\ge 2$ and $0<\mu<\tfrac14\log d$, a single translation-invariant interaction satisfying (1) gives $\mathcal E(A,C)\ge c_0 n$ for all sufficiently large block lengths $|A|=|C|=n$, separated by $r=\lceil\eta n\rceil$ for some $\eta,c_0>0$, at $\beta=1$. This holds in every interval containing these blocks. Ordinary mutual information still decays exponentially by [#3956, equation (10)](https://github.com/DTitovAI/physics-commons-research/blob/2574166dcec11f534c1f276e56f8719071e3dccd/pc-7695-thermal-clustering/proof.md).

The first inequality of (2) follows from $\|M^{T_C}\|_1\le\|M\|_{\pi,1}$, the triangle inequality and $\log(1+x)\le x$. The two statements leave only the boundary $\mu=\tfrac14\log d$ open for a universal implication from (1) over all interactions. A model satisfying (1) at one rate can of course satisfy it at a larger rate.

## 1. A uniform complex-time estimate with many insertions

Cut the gap at its middle bond. Denote the left Hamiltonian by $H_L$, its normalized Gibbs state by $\sigma$ and its partition function by $Z_L$. Take any contractions $B_j$ supported within $\lfloor r/10\rfloor+1$ sites of the cut on that side. For $0\le t_1\le\cdots\le t_n\le\beta$ define

$$
W(t)=Z_L^{-1} e^{-(\beta-t_n)H_L}B_n
         e^{-(t_n-t_{n-1})H_L}\cdots B_1 e^{-t_1 H_L}.
$$

I claim

$$
\|\operatorname{Tr}_{L\setminus A}W(t)-\sigma_A\operatorname{Tr}W(t)\|_1
     \le K(n+1)e^{-c r}.
\tag{4}
$$

First let $z_j$ replace $t_j$, retaining the ordering of their real parts in $[0,\beta]$. Schatten Hölder gives $\|W(z)\|_1\le 1$ by assigning exponent $\beta/s$ to each exponential with real time length $s$ and exponent $\infty$ to all contractions and zero-length pieces. For a contraction $O$ on $A$ the entire scalar function

$$
f(z)=\operatorname{Tr}[(O-\sigma(O)I) W(z)]
$$

thus has modulus at most 2 on the ordered tube.

**Endpoint estimate.** Suppose each real part equals $0$ or $\beta$, and each $|\operatorname{Im}z_j|\le R=\delta r$. Then $W=U\sigma V$, with $U,V$ ordered products of the $B_j$ evolved separately in real time by $\operatorname{Im}z_j$ (convention $B(t)=e^{itH_L}B e^{-itH_L}$). For $0<\lambda<\mu$ put $J_\lambda=\sup_i\sum_{X\ni i}|X| e^{\lambda\,\mathrm{diam}(X)}\|\Phi(X)\|<\infty$. The real-time bound used here is

$$
\|[B_X(t),D_Y]\|\le
2\|B_X\|\|D_Y\|\,|X|\,e^{-\lambda\,\mathrm{dist}(X,Y)+2J_\lambda |t|}.
$$

Indeed the [Lieb–Robinson iteration](https://arxiv.org/abs/math-ph/0603064) removes the commutator rotation from terms touching the current support and bounds the remaining terms by the commutator functions on the next touching sets. At order $k$ one sums chains of $k$ successive intersecting sets starting at $X$ and reaching $Y$, with weight $(2|t|)^k/k!$ times the product of interaction norms. Their diameters sum to at least the required distance. Summing with the exponential weights, choosing one site at each overlap, costs at most $|X| J_\lambda^k$.

Haar-averaging outside the $\lfloor r/10\rfloor$-neighborhood of each support now replaces every evolved factor by a contraction in that neighborhood with error $K(1+r)e^{-c r}$ for $\delta>0$ sufficiently small. For large $r$ these replacements are separated from $A$ by at least $r/5$ sites. In the cyclic trace they commute with $O$. The resulting expectation is a covariance in $\sigma$ of $O$ with a single near-cut contraction, bounded by [Titov's block estimate](https://github.com/DTitovAI/physics-commons-research/blob/2574166dcec11f534c1f276e56f8719071e3dccd/pc-7695-thermal-clustering/proof.md) applied to the restricted interval. Telescoping the replacements and weakening the exponent gives $|f|\le b=K(n+1)e^{-c r}$ at these endpoints. Constants may increase for bounded $r$.

**From endpoints to the full simplex.** Let $u=\pi/(2\beta)$. In the tube restricted by $|\operatorname{Im}z_j|\le R$ use the barrier

$$
B(z)=b+6 e^{-uR}\sum_j\operatorname{Re}\cos(u(z_j-\beta/2)).
$$

Each summand is at least $\cosh(u\operatorname{Im}z_j)/\sqrt 2$. Thus $B\ge2$ on the imaginary boundaries, and $B\ge b$ everywhere. For every phase $\theta$, the difference $\operatorname{Re}(e^{i\theta} f)-B$ is nonpositive at the endpoints and on the imaginary boundaries. At any other point choose a group of coordinates with the same interior real part, taking all coordinates at that level. Move them together by one complex increment, keeping the remaining coordinates fixed. Allowed increments form a rectangle. Its vertical edges merge that level with a neighbor or an endpoint and its horizontal edges hit the imaginary boundary. The harmonic maximum principle on this rectangle and induction on the number of distinct interior levels prove nonpositivity throughout. At real $t$ the additional cost is at most $6n e^{-uR}$. Taking all phases and the trace-norm dual gives (4) with adjusted constants. The growth in $n$ is only linear.

## 2. Summing under the projective interaction condition

For any $0\le b<\mu$ the crossing cost
$$
M_b=\sup_{\text{cuts}}\sum_{X\ \mathrm{crossing}} e^{b\,\mathrm{diam}(X)}\|\Phi(X)\|
\le J\sum_{q\ge1}q e^{-(\mu-b)q}
$$
is finite since a crossing term of diameter $q$ meets one of the nearest $q$ sites on the left. Thus for bounded order $|X|\le k$ the hypothesis (3) follows by expanding one leg in matrix units, costing at most $d^{2k}\|\Phi(X)\|$ per term. Here $M_b$ refers to cuts, distinct from the site-weighted constant $J_\lambda$ in Section 1.

Write $H=H_L+H_R+V$ with the crossing terms forming $V$. Expand each crossing term using (3) into tensor products of contractions with absolute coefficients summing to its projective cost, retaining the supports. In finite dimensions the infimum is attained by compactness. In the Duhamel expansion of $e^{-\beta H}/(Z_L Z_R)$ at order $n$, every resulting summand under the ordered time integral is a tensor $W_L(t)\otimes W_R(t)$ times a scalar. Both trace norms are at most one by Hölder. The total integrated absolute weight is at most $(\beta M)^n/n!$.

Apply the linear map $W_L\mapsto\operatorname{Tr}_{L\setminus A}W_L-\sigma_A\operatorname{Tr} W_L$ on the left, and the reduction to $C$ on the right. The latter is trace-norm contractive, including for non-Hermitian inputs, by duality. The former has norm at most 2. Summands with a diameter exceeding $r/10$ have total absolute weight at most $\beta M e^{\beta M-a r/10}$ by marking one such insertion. For every other summand (4) applies. Also $Z_LZ_R/Z\le e^{\beta\|V\|}\le e^{\beta M}$ by differentiating the log partition function along the coupling. Consequently

$$
\|\rho_{AC}-\sigma_A\otimes\rho_C\|_{\pi,1}
\le e^{\beta M}\left(2\beta M e^{\beta M-a r/10}
 +K e^{-cr}\sum_{n\ge0}(n+1)\frac{(\beta M)^n}{n!}\right).
$$

Tracing out $C$ bounds $\|\rho_A-\sigma_A\|_1$ by the same expression. This proves (2).

## 3. A matching exponent for unrestricted order

Suppose $\mu>\tfrac14\log d$ and use (1) alone. Directly splitting each interaction into product operators in Section 2 can cost too much. Here we expand each half of the Gibbs weight separately, keeping track of the sites reached by crossings. The resulting Schmidt rank estimate is on vectors.

### 3.1. Expansion with a growing interval

Write $T=\beta/2$. Start with the empty interval $W_0$ at the middle cut. For a current interval $W$ containing the cut, let $L_W,R_W$ be the exterior pieces and put

$$
H(W)=H_{L_W}+H_W+H_{R_W}.
$$

For $W_0$ this means $H_L+H_R$. Call an interaction crossing if it touches more than one of these pieces. Such terms cross at least one of the two current boundaries. Their summed norms weighted by $e^{b\,\mathrm{diam}}$ are at most $2M_b$ independently of $W$.

In the Duhamel identity at remaining time $s$,

$$
e^{-sH}=e^{-sH(W)}
-\sum_{X\ \mathrm{crossing}}\int_0^s
 e^{-(s-u)H(W)}\Phi(X)e^{-u H}\,du ,
$$

expand the last factor recursively using the enlarged interval $\mathrm{hull}(W\cup X)$, taking $\mathrm{hull}(X)$ at the first insertion. Each step adds sites. In finite volume the procedure therefore terminates. It writes $e^{-T H}$ as an integrated sum of signed words

$$
K=e^{-t_0H(W_0)}\Phi(X_1)e^{-t_1H(W_1)}
  \cdots \Phi(X_k)e^{-t_kH(W_k)},\qquad \sum_{i=0}^k t_i=T
$$

with nonnegative times, simplex volume $T^k/k!$ and nested intervals. Set $\ell=|W_k|$ and $p(K)=\prod_i\|\Phi(X_i)\|$. The total added length satisfies $\ell\le\sum_i(1+\mathrm{diam}(X_i))$. Write $\int dK$ for summation over all such choices and integration over the times, without signs. For $0\le b<\mu$,

$$
\int e^{b\ell}p(K)\,dK
\le \sum_{k\ge0}\frac{T^k}{k!}(2e^b M_b)^k
=\exp(2T e^b M_b).
\tag{5}
$$

Schatten Hölder with exponents $\beta/t_i$ gives

$$
\|K\|_2 \le Z^{1/2}e^{2TM_0} p(K).
\tag{6}
$$

Indeed $\|H-H(W_i)\|\le2M_0$, so each partition function at $\beta$ differs from $Z$ by at most a factor $e^{2\beta M_0}$ in either direction.

### 3.2. A rank bound for two words

Move every exterior heat factor $P_i=e^{-t_i(H_{L_{W_i}}+H_{R_{W_i}})}$ to the left of the earlier interior factors, preserving the order between exterior factors. This is exact since $W_i$ contains all earlier supports. Then

$$
K=P_0\cdots P_k B,\qquad
B=\Phi(X_1)e^{-t_1H_{W_1}}\cdots\Phi(X_k)e^{-t_kH_{W_k}}.
$$

Each $P_i$ factors across the original cut. The matrix $B$ acts on $\ell$ sites only and $\|B\|\le e^{TJ\ell}p(K)$ by (1). For a site-product basis vector $|a\rangle$, the vector $B|a\rangle$ has Schmidt rank at most $d^{\ell/2}$ across the cut, by taking the smaller leg. The exterior factors cannot increase that rank. Hence the sum of Schmidt coefficients of $K|a\rangle$ is at most $d^{\ell/4}\|K|a\rangle\|$.

Expand $e^{-\beta H}=e^{-TH}(e^{-TH})^*$ using two independent words. For the pair $K,K'$ insert the same product basis between them. Decomposing each rank-one term by both Schmidt expansions and applying Cauchy–Schwarz over the basis gives

$$
\|K K'^*\|_{\pi,1}
\le d^{(\ell+\ell')/4}\sum_a \|K|a\rangle\|\ \|K'|a\rangle\|
\le d^{(\ell+\ell')/4}\|K\|_2\|K'\|_2 .
\tag{7}
$$

Choose $\tfrac14\log d<b<\mu$. By (5)–(7), pairs with $m=\ell+\ell'>\zeta r$ have total integrated projective cost after dividing by $Z$ at most

$$
C\exp[-(b-\tfrac14\log d)\zeta r]
$$

for every fixed $\zeta>0$. Reduction to $A,C$ and subtraction of $\sigma_A$ times the $C$ marginal, as in Section 2, cost at most a further factor two.

### 3.3. Short words retain exponential decorrelation

Take $m\le\zeta r$ with $0<\zeta<1/40$. Now a cost exponential in $m$ is affordable. In $K K'^*$ the middle operator $B B'^*$ is supported on the union of the two final intervals. It can be split once in matrix units on one leg into products of contractions of total absolute weight at most

$$
d^{2m} e^{TJm}p(K)p(K').
$$

Indeed there are at most $d^{2m}$ matrix units and each block has norm at most the norm of the middle operator. All these factors are within $m$ sites of the cut.

For each exterior heat factor on either branch, its generator is $H_L+H_R-Y_i$, where $Y_i$ consists of the single-side interaction terms meeting the current $W_i$. Thus $\sum_{X\text{ in }Y_i}\|\Phi(X)\|\le Jm$. Expand that heat factor about $H_L+H_R$ by Duhamel, with $Y_i$ as insertions. Over both branches the total heat time is $\beta$, so all these additional terms have total absolute coefficient at most $e^{\beta Jm}$ after normalizing the insertions to contractions. This follows by multiplying the bounds $e^{t_i Jm}$ for the successive factors. Terms with any additional insertion of diameter exceeding $r/20$ have total coefficient at most $\beta Jm e^{\beta Jm-\mu r/20}$, by (1) and marking one occurrence.

For the rest, all insertions, including the middle product factors, lie within $m+r/20+1$ sites of the cut on either side. For large $r$ this is within the range of (4). Dividing by $Z_L Z_R$ yields tensors of the form in Section 1 with a common ordered time sequence, inserting identities on the inactive side. The right trace norm is at most one. On the left (4) applies, with one middle insertion and the additional insertions just expanded. The sum weighted by one plus the insertion count costs at most $(2+\beta Jm)e^{\beta Jm}$ by the same exponential series. For terms with an oversized additional insertion the crude left bound 2 suffices.

Since $Z_L Z_R/Z\le e^{\beta M_0}$, the centered reduced norm for each short pair, after division by $Z$, is therefore at most

$$
C(1+m)e^{(2\log d+TJ+\beta J)m-c_1 r}p(K)p(K')
$$

for a uniform $c_1>0$. Choose $\zeta>0$ small enough that $(2\log d+TJ+\beta J)\zeta<c_1/2$. Equation (5) at $b=0$ sums the remaining weights. Together with the long pairs this gives exponential decay for the centered reduction. The marginal replacement of Section 2 proves (2) for all $\mu>\tfrac14\log d$.

## 4. An exponentially weak collective flip

Fix $\mu<\tfrac14\log d$ positive. Choose $\eta>0$ small and $\mu<\gamma<\log d/[2(2+\eta)]$. Put $r_n=\lceil\eta n\rceil$, $L_n=2n+r_n$ and $\lambda_n=\varepsilon e^{-\gamma L_n}$. Add the on-site field $E(I-|0\rangle\langle0|)$ at every site, $E\ge2$. For every $n\ge1$ and every translate of two length-$n$ blocks with gap $r_n$, include the following term on those two blocks, with identity throughout the gap. The operator is

$$
-\lambda_n(|v\rangle\langle\phi|+|\phi\rangle\langle v|),
\qquad
v=|0^n,0^n\rangle,\quad
|\phi\rangle=\frac{1}{\sqrt{D_n}}\sum_{x\ne0^n}|x,x\rangle,\quad D_n=d^n-1.
$$

Here $x$ ranges over length-$n$ words. Per site there are $2n$ such terms at scale $n$, of norm $\lambda_n$ and diameter $L_n-1$. This verifies (1) for the single interaction with fixed $E,\varepsilon$. Define $S=\sum_n 2n\lambda_n$ and $z=1+(d-1)e^{-E}$.

Take any one of these pairs $A,C$, in any containing volume, and let $I$ be its entire hull. Keep all interactions disjoint from $I$ in an external Hamiltonian with partition function $Z_{\rm ext}$. The total norm of the flip terms meeting $I$ is at most $L_n S$. Therefore at $\beta=1$,

$$
Z\le Z_{\rm ext}\,z^{L_n} e^{L_n S}.
$$

In the numerator of $\langle\phi|\rho_{AC}|\phi\rangle$, one may discard all flips meeting $I$ except the chosen one to get a lower bound. Indeed, the Duhamel series about the on-site field is entrywise nonnegative in the word basis, including the test projector, because minus every flip term is entrywise nonnegative. The retained system factorizes between the exterior, the gap and the pair. On the pair keep only two insertions, the first in $[0,1/(2En)]$ and the second in $[1-1/(2En),1]$. The intermediate vector is the vacuum, of energy zero. The two end factors $\langle\phi|e^{-s H_{\rm field}}|\phi\rangle$ are each at least $e^{-1}$, since every word on the pair has energy at most $2En$. This gives

$$
\langle\phi|\rho_{AC}|\phi\rangle
\ge \frac{Z_{\rm ext}\,z^{r_n}\lambda_n^2 e^{-2}}
         {4E^2n^2 Z}
\ge \frac{\lambda_n^2 e^{-2}}{4E^2n^2 z^{2n} e^{L_n S}} .
$$

The partial transpose of the test projector is the swap divided by $D_n$ on the nonvacuum word subspaces and zero elsewhere. Trace duality yields $\|\rho_{AC}^{T_C}\|_1\ge D_n\langle\phi|\rho_{AC}|\phi\rangle$. In particular

$$
\liminf_{n\to\infty}\frac{\mathcal E(A,C)}n
\ge \log d-2\gamma(2+\eta)-2\log z-(2+\eta)S .
$$

This is strictly positive for fixed sufficiently large $E$ followed by fixed sufficiently small $\varepsilon>0$. The lower bound is uniform in the exterior, so also holds in any local subsequential limit of the finite intervals. The mechanism is the exponential Schmidt rank of the rare excited superposition. Its overlap is tested with a projector whose partial transpose has exponentially small operator norm.

## Relation to earlier work and checks

[Scandi and Alhambra](https://arxiv.org/abs/2612.13803) treat correlation decay and complex-time locality for long-range chains. [Thermal negativity area laws](https://journals.aps.org/pre/abstract/10.1103/PhysRevE.93.022128) concern a boundary cost. [Kuwahara and Saito, Appendix G, Corollary 27](https://arxiv.org/pdf/2108.12209#page=34) give a negativity bound with explicit Hilbert-space dimension factors and discuss the loss in passing from trace distance to negativity. Estimate (4) avoids that passage. Here the positive result concerns decay with separation after the buffer is discarded, and the example uses unbounded body order. The sampler attribution questioned in [#8240](https://github.com/OpenRSI-Foundation/physics-commons/issues/8240) plays no role. The critical rate $\mu=\tfrac14\log d$ without additional restrictions is left open.

Run `python -B -I -X utf8 check.py` here with the standard library. The [checks](check.py) cover the complex-time factorization, formal Taylor words in the growing-interval expansion, the projector witness, a small Gibbs matrix with all translated flips, and an explicit extensive lower bound. They do not establish uniform decay. [Output](check_output.txt) · [Research record](log.md).
