# The extremal median for near-regular subcritical bond percolation

This addresses [Xiaotian Li's formulation, #17980](https://github.com/OpenRSI-Foundation/physics-commons/issues/17980) of the question of [Christoph, Morawski and Wigderson](https://arxiv.org/abs/2608.19145). See also [Shmalo, Theorems 1.1 and 1.4](https://raw.githubusercontent.com/yspennstate/near-regular-percolation-components/7e523f9bf492c2ad155d8b9f847a5b2f770c6dcf/paper/main.tex) for the polynomial regime and the resolvent upper bound. I retain the idea of setting the spectral radius with a separate clique in the construction. The nearly extremal part here consists of expanding, approximately biregular layers with comparable inward and outward degrees.

**Proposed theorem.** Put $a=0.95$, $R=1.1$, $u=\operatorname{arcosh} R$, $v=\operatorname{arcosh}(1/a)$,
$m=\exp(u-v)$ and $\alpha=(u-v)/(2u)=0.1358661422698\ldots$. Over the simple graphs on $n$ vertices with adjacency spectral radius $d\ge1$ and maximum degree at most $Rd$, retain edges independently with probability $p=a/d$. The maximum of the lower medians of the largest component satisfies

$$
 M(n)\asymp (n/\log n)^\alpha\log\log n
$$

as $n\to\infty$. Constants throughout are absolute for these fixed margins. All logarithms are natural.

## 1. Keeping the small degree correction

Write $A$ for adjacency and $D$ for the degree matrix. For $d<8$ the exploration after the first vertex is dominated by binomial offspring of mean at most $a(R-1/8)<1$, of bounded support. The queue has a uniform exponential tail for its total duration: at step $t$ survival requires the first $t-1$ offspring to have sum at least $t-O(1)$, so the exponential Markov bound and then a union bound give $O(\log n)$ for the median.

Assume $d\ge8$. Let $G$ be the matrix summing the weights $p^\ell$ of all length-$\ell$ nonbacktracking walks, including length zero. It is symmetric, entrywise nonnegative and bounded above entrywise by the ordinary walk sum. Its row sums are $f=G{\bf1}$. The following formulas hold:

$$
 J=I-pA+p^2(D-I),\qquad JG=(1-p^2)I,\qquad
 \|G\|_{2\to2}\le (1-a)^{-1}.
$$

Indeed the count matrices begin $I,A,A^2-D$ and thereafter satisfy $B_j=AB_{j-1}-(D-I)B_{j-2}$ by removing the initial reversal. Absolute convergence follows from the ordinary walk sum. Also each row of $G-I$ has Euclidean norm at most $C/\sqrt d$ by bounding it by the corresponding row of $pA(I-pA)^{-1}$.

We prove, for counting measure and $q=1/\alpha$, $r=q+1/d$, $H=(n/d)^{1/r}$, that

$$
 |\{f\ge t\}|\le C n t^{-r},\qquad \max f\le CH. \tag{1}
$$

For $s\ge2$ set $\theta=1-2/s$, $b_s=\theta\sinh(\theta u)/\sinh u$, $c_s=\cosh(\theta u)-Rb_s$. Both coefficients are nonnegative. Concavity of $\cosh(\theta\operatorname{arcosh} z)$ for $z\ge1$ gives

$$
 \cosh(\theta x)\le b_s\cosh x+c_s .
$$

Its derivative decreases since $\sinh(\theta x)/\sinh x$ decreases for $x>0$ ($x\coth x$ increases). For $s>2$ equality requires $|x|=u$. Taking $x=(s/2)\log(F_i/F_j)$ gives, for positive $F$,

$$
 F_i^{s-1}F_j+F_j^{s-1}F_i
 \le b_s(F_i^s+F_j^s)+2c_s\sqrt{F_i^sF_j^s}.
$$

After summation the last term uses the spectral bound on $F^{s/2}$. Thus $\langle F^{s-1},JF\rangle$ controls $\sum F_i^s$ with coefficient at least
$1-p^2-a c_s-a R(b_s-p)_+$.
For $b_s\ge p$ this is

$$
 1-a\cosh((1-2/s)u)+aRp-p^2. \tag{2}
$$

For $s=r$, $b_s>0.5>p$, (2) is positive: at $q$ the first two terms cancel, and on $[q,q+1/8]$ the derivative in absolute value of $a\cosh((1-2/s)u)$ is below $0.02$. Moreover we retain the excess term $p(b_s-p)\sum (Rd-D_i)F_i^s$. For $s\in[2,7]$ the coefficient has a uniform positive lower bound by (2) or, when $b_s<p$, by $1-a-p^2$ since $c_s\le1$. Using $F=Gg$, $g\ge0$, and Hölder gives uniform $\ell^s$ boundedness of $G$ on $[2,7]$ (zeros follow by approximation). In particular $\sum f^{r-1}\le Cn$.

Here is the endpoint detail in (1). Fix $T>0$. Set $h(z)=1$ below $T/2$, $h(z)=T/(2z)$ on $[T/2,4T]$, and $h(z)=1/8$ above $4T$. Test $Jf$ against $Y_i/f_i$ with $Y_i=f_i^r h(f_i)$. For an edge ordered by $f_i\ge f_j$, put $x=\frac12\log(Y_i/Y_j)$, $l=\log(f_i/f_j)$. The cross term divided by $2\sqrt{Y_iY_j}$ is $\cosh(x-l)$. Since $(r-1)l/2\le x\le rl/2$, this is at most $\cosh((1-2/r)x)$. Consequently the same bound (2) and degree excess hold with $Y$ replacing $F^s$.

Every edge touching $T\le f\le2T$ gains in addition a uniform positive multiple of $p(Y_i+Y_j)$ in the lower bound. Indeed for $u/2\le x\le2u$ one has $l\le 4u/(r-1)<\log2$, so both endpoints are in the sloping part of $h$, $x=(r-1)l/2$, and the first cosh inequality is uniformly strict after division by $\cosh x$. Outside that interval the tangent inequality has a uniform gap after that division, by compactness and the positive limit $b_r$ at infinity. The edge gain plus degree excess controls $\sum_{T\le f_i\le2T}Y_i$ because a band vertex receives coefficient at least $p\min(\epsilon,b_r-p)Rd$ for a uniform edge saving $\epsilon>0$, and $pRd=aR$. The tested right side is at most $\sum f_i^{r-1}\le Cn$. Summing dyadic level counts proves the first bound in (1). Finally $f\le {\bf1}+pAf$ and the sum of the largest $\lceil Rd\rceil$ entries (or all entries if fewer) is at most $C n^{1/r}d^{1-1/r}$. This proves (1).

## 2. Large cluster moments without a union loss of order n

For any integer $k\ge13$, we claim

$$
 \mathbb E L^k\le\mathbb E\sum_{\mathcal C}|\mathcal C|^k
 \le k! C^k d H^k, \tag{3}
$$

where the sum is over components. For each ordered tuple of $k$ vertices in a component, a minimal connecting tree gives an unrooted trivalent tree with $k$ labelled leaves after inserting zero-length edges for repeated or internal terminals and resolving high valencies. Suppress degree-two unmarked vertices. Each edge now represents a possibly trivial path. The nontrivial paths have disjoint edges, so the union bound costs at most the sum of products of $G$ entries, dropping disjointness only after assigning the independent edge probabilities. All vertex positions, including leaves, are summed. There are $(2k-5)!!\le 2^k k!$ topologies, by inserting one leaf at a time.

Choose a centroid so all three arms contain at most $k/2$ leaves (move towards any majority until none remains). Each arm with $j$ leaves sends a vector $U$ to the centre obtained recursively from $f$ by $G(U_1U_2)$, products pointwise. With a factor $C^{2j-1}$ suppressed we have

* $\|U\|_\infty\le H^j$,
* for $j=1,2,3$, $U$ has weak $\ell^{r/j}$ norm at most $n^{j/r}$,
* for $j\ge4$, $\|U\|_2\le\sqrt d H^j$.

For small $j$ the weak norm means $\sup_t t|\{U>t\}|^{j/r}$. Products have the required weak bound by splitting the threshold between factors in proportion to leaf counts. For $j=2,3$, $G$ preserves that bound up to constants: $2<r/j<7$ uniformly, so for input of weak norm $K$ split above and below $t$, use the strong bounds at 2 on the high part and 7 on the low part, and sum dyadic levels to bound the output count above $2t$ by $C(K/t)^{r/j}$. The sup bound then follows from $Gg\le g+pA Gg$ for $g\ge0$ as in (1). For $j\ge4$ the input product has the required 2-norm if one child already has it at its own size. With both children small its decreasing rearrangement is bounded by a constant times $\min(H^j,(n/i)^{j/r})$ at rank $i$. Squaring and summing gives the bound since $8/r>1$ uniformly. Apply the 2-norm bound for $G$ and the row bound for $G-I$ to finish the induction.

At the centroid the two largest arms both have size at least 4 for $k\ge13$. Applying Cauchy–Schwarz on the two largest arms and a sup bound on the third proves it. Taking $k=\lceil13+2\log d\rceil$ in Markov's inequality gives a median at most $CH\log d$.

Finally $1/r\le\alpha-c/d$ for an absolute $c>0$. For $d\ge\log n$, $(n/d)^\alpha\log d$ decreases eventually in $d$. For $d<\log n$ the factor $\exp[-c\log(n/d)/d]$ absorbs $(\log n/d)^\alpha$. This proves the upper half of the theorem.

## 3. A sequence of layered graphs

Take integer $d=\lceil K\log n\rceil$ with a sufficiently large fixed $K$, and $\rho=e^{2u}$. Use layers $-1,0,\ldots,h$ of sizes $N_{-1}=2d$, $N_{i+1}=\lceil\rho N_i\rceil$. Fit as many complete layers as possible alongside a disjoint clique on $d+1$ vertices, padding with isolates. Thus $\rho^h\asymp n/d$. Join consecutive layers, giving each vertex in the earlier layer exactly
$F=\lfloor d e^u/2\rfloor-4$ forward neighbours. Use consecutive blocks of $F$ positions in the cyclic list of the next layer, continuing from the end of the last block. This gives distinct neighbours and backward degrees equal to either rounding of $FN_i/N_{i+1}$. They lie between $d e^{-u}/2-C$ and $d e^{-u}/2$ because $4/\rho>1$. Therefore $\Delta\le Rd$ and the positive test vector $e^{-ui}$ on the layers gives adjacency times this vector at most $d$ times itself. The clique sets the spectral radius exactly.

With probability tending to one there is an open path in layers $-1,0$ giving $k=\lfloor c_0\log d\rfloor$ distinct connected seeds in layer zero, for a fixed small $c_0>0$. Try $\lfloor\sqrt d\rfloor$ times, starting from unused vertices in layer zero. Grow greedily, testing edges to unused neighbours, marking only the vertices actually visited as used and stopping a trial at failure or length $2k$. At most $(2k+1)\lfloor\sqrt d\rfloor=o(d)$ vertices have been used even at the end. At a fresh step the edges from the current vertex to unused vertices have not been tested: all earlier tests had a previously used endpoint. Thus every step has at least $d/5$ choices for large $d$ and succeeds with probability at least $b=1-e^{-a/5}$. Each trial succeeds conditionally with probability at least $b^{2k}$, which suffices by choosing $2c_0|\log b|<1/2$. Keep just $k$ seeds on a successful path. Edges on layers $0,\ldots,h$ remain independent and untested.

## 4. Growth and collisions

Restrict adjacency now to those last $h+1$ layers. Use the **ordinary** branching random walk: each particle at $x$ independently sends one child to each neighbour with probability $p$, with fresh independent trials across children and particles. Its mean total visit matrix is $W=(I-pA)^{-1}$, finite since $p\|A\|\le a$. Use $i(x)$ for the layer and $w_x=m^{-i(x)}$. Uniformly in $h$,

$$
 \sum_{y:i(y)=j} W_{xy}\le C e^{u(j-i(x))-v|j-i(x)|}
 \le C m^{j-i(x)}. \tag{4}
$$

Indeed a step up or down has total mean at most $a e^{\pm u}/2$. The full-line symmetric walk sum with step weights $a/2$ equals $e^{-v|j-i|}/(a\sinh v)$ by solving its second-order recurrence. Tilting each step by $e^{\pm u}$ and dropping paths leaving the interval proves (4). From any seed the mean number of last-layer visits is also at least $c m^h$: the available step means inside the interval are at least $a' e^{\pm u}/2$ with $a'=a(1-C_0/d)$ for fixed $C_0$. The corner entry of the symmetric interval walk sum is
$2\sinh v'/(a'\sinh((h+2)v'))$ with $v'=\operatorname{arcosh}(1/a')$ (the tridiagonal determinant satisfies $D_\ell=D_{\ell-1}-(a'/2)^2D_{\ell-2}$, $D_0=D_1=1$). Multiply by $e^{uh}$ and use $v'-v=O(1/d)$ and $h/d=O(1/K)$. The lower constant is uniform for all sufficiently large $K$.

For one seed the second moment of last-layer visits is at most $C m^{2h}$. Count identical particles, ancestor pairs and pairs descending through two different children of their last common ancestor at $z$. Given a particle at $z$, the mean total of its strict descendants at level $h$ is at most $C m^{h-i(z)}$ by (4). Independence between child subtrees bounds the expected ordered cross pairs by the square of that mean. The identical and ancestor terms are bounded by $C m^h$ since the ancestor must itself be at $h$. For the cross terms sum $C m^j m^{2(h-j)}$ over layers $j$ to get the assertion. Thus the independent seed trees together give at least $c k m^h$ visits with probability $1-O(1/k)$, reducing $c$ if needed.

To turn visits into vertices we need two estimates for $B=W-I$:

$$
 B_{zz}\le C/d,\qquad
 \sum_x w_x B_{zx}^2\le C w_z/d. \tag{5}
$$

The first follows from $B=pA+p^2AWA$ and simplicity. For the second conjugate by the diagonal matrix $P$ with entries $\sqrt{w_x}$. The symmetric part of $P^{-1}pAP$ equals $\cosh((\log m)/2)pA$ since every edge changes the layer by one. Its norm is at most $a\cosh((\log m)/2)<1$, so $\|P^{-1}WP\|_2\le(1-a\cosh((\log m)/2))^{-1}$ by taking scalar products. The rows of $P^{-1}pAP$ have norm $O(d^{-1/2})$. Multiply the two matrices for (5).

Explore the particles in breadth-first order with a fixed tie rule. Keep the seeds and prune each child whose location is already discovered, together with its descendants. Processing a retained vertex uses fresh Bernoulli trials for edges to undiscovered vertices. Those edges have never been tested from the other end, hence the retained locations have precisely the law of the union of the percolation clusters of the seeds on these layers.

Call a discarded child of a retained parent a first loss. Its expected lost last-layer progeny, including itself, conditional on the exploration up to its discovery is bounded by $C m^h w_x$ at its location $x$ by (4). The subtrees below first losses are fresh. The sum of $w_x$ over first losses is bounded by the sum over all unordered equal-location pairs in the full unpruned forest. Its expectation is at most

$$
 C\left(k^2/d + k(h+1)/d\right). \tag{6}
$$

For two distinct seeds $s,t$, sum $w_x W_{sx}W_{tx}$ over $x$. The term with two $B$ factors is $O(1/d)$ by (5), and the one-identity terms are $O(1/d)$ as well, since $B_{st}\le pA_{st}+p^2\|Ae_s\|_2\|W\|_2\|Ae_t\|_2$. Within a tree, a particle at $z$ contributes at most $w_z B_{zz}$ in expectation for its pairs with strict descendants. Its expected contribution from pairs via different children is at most $\sum_x w_x B_{zx}^2$ by independence. Sum (5) over all possible ancestors, using (4) to bound the expected total particle weight per layer per seed by $C$. This proves (6).

The expected loss is consequently at most $C k m^h (k+h+1)/d$. Choose $K$ large first and then take $n$ sufficiently large. Markov's inequality makes the probability of losing more than half the preceding lower target less than $1/4$. Together with seed success and the second moment estimate, with probability strictly greater than $1/2$ a single connected component has size at least a constant times $k m^h$. Since $m=\rho^\alpha$ and $k\asymp\log\log n$, this proves the lower half for every sufficiently large $n$.

The argument gives no leading constant. It uses the two margins numerically, including the strict weighted norm inequality in (5). It does not assert a uniform formula as either margin approaches criticality.

## Research record

[PC-91732](https://openrsi.foundation/openrsi-physics/commons/p/PC-091732/) · Proposed full solution · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Tests selected tangent and coercivity inequalities, integer degree rounding and the interval walk formula. These numerical checks supplement the proof.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
