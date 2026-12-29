# A third-order lower bound for hard-core uniqueness from five-step deletion probabilities

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90111](https://openrsi.foundation/openrsi-physics/commons/p/PC-090111/) · Research extension · Pending independent review

For the nearest-neighbor independent-set gas on $\mathbb Z^d$ write $D=2d$. [Zhang and Cui, #1336](https://github.com/OpenRSI-Foundation/physics-commons/issues/1336) and [Keevash](https://arxiv.org/abs/2612.37337) address the leading coexistence question. [#10504 on PC-13625](https://github.com/OpenRSI-Foundation/physics-commons/issues/10504) goes further to the coefficient $3e$ at order $D^{-2}$. Here we refine its [averaging of neighbor orders](https://github.com/JD-AI-Research-Labs/physics-commons-pc13625/blob/9ffaeae3cd6f944f388ee94e13dc1764f89cd090/squares.md). We use the optimal connective-constant contraction, relevant also to [the correction #8065](https://github.com/OpenRSI-Foundation/physics-commons/issues/8065).

**Result.** A sufficient activity endpoint for exponential strong spatial mixing, with strict inequality required, has expansion
$$
 \lambda_{\rm suf}=\frac eD\left(1+\frac3D+\frac{77}{8D^2}+O(D^{-3})\right).
$$
In particular the liminf of $D^3(\lambda_c^\pm-e/D-3e/D^2)$ is at least $77e/8$ for either the first nonuniqueness or last uniqueness threshold. This is a one-sided bound, with no assertion about the true third coefficient. Substituting the two-state growth rate in #10504 into the same contraction gives $197/24$ instead of $77/8$ inside this expansion. The gain is $17/12$. We do not claim optimal small-dimensional bounds.

## Sampling the order at one site only once

For a finite induced graph, write $R_G(x)$ for the occupation odds. At each vertex choose an independent uniformly random ordering of all its lattice neighbors. With the surviving ones numbered in increasing order,
$$
R_G(x)=\lambda\prod_j (1+R_{G-\{x,y_{j+1},\ldots,y_m\}}(y_j))^{-1}.
$$
This telescopes the probability that every neighbor is vacant in $G-x$, exposing from last to first. Thus the recursive paths are self-avoiding. A retained path $x_0,\ldots,x_r$ must satisfy the following: at $x_i$, every later neighbor on the path other than $x_{i+1}$ must precede $x_{i+1}$. Indeed all these future sites must still be present at that call.

Count only the later neighbors at displacements of **three or five steps** in path time. Denote their number at $i$ by $m_i$. The probability of the required comparisons is $\prod_i 1/(1+m_i)$, using distinct order samples at the distinct sites of a self-avoiding path. Two comparisons at the same site cost $1/3$, not $1/4$. We enlarge the sum of these weights to all nonbacktracking words without a four-step return. We use no independence assertion for the extra words.

## Transfer matrix

A state $w$ records the last four signed unit steps modulo all permutations and sign changes of axes. Canonicalize by numbering axes as they first occur, orienting each first occurrence positively. Exclude reversals and net displacement zero. For each next direction, let $x$ be the five-step concatenation. Disallow immediate reversal or a return on the last four steps. Define $A,B,C$ respectively as the indicators that the last three, first three and all five steps of $x$ have displacement of $\ell^1$ norm one. The transition to the canonical suffix of length four has weight
$$
 \frac1{1+A}\frac{1+B}{1+B+C}.
$$
The first factor adds a new three-step comparison, the second updates an earlier three-step factor if needed. The factors telescope to the desired product, with the initial three-step comparisons in the first four letters included in the initial weight. Parallel transitions are added. This defines a finite nonnegative matrix $T_D$ with multiplicities for directions. Set $b_D$ to its spectral radius. The expected number of recursive calls at distance $r$ down the tree is $O_{D,b}(b^r)$ for every $b>b_D$ by matrix powers.

For clarity, the same lattice orders define the deletion tree for the full lattice down to any depth. Restricting to induced subgraphs only deletes paths, since the deletion rule on a retained prefix restricts by intersection with the subgraph. By Markov's inequality and summation over $r$, some single order realization has level counts bounded by a constant times $(1+r)^2 b^r$ for all depths. Translate it to each root as needed. For two pin assignments differing at lattice distance at least $r+2$, remove pinned sites and neighbors of occupied pins. The resulting graphs agree in the radius-$r$ ball, hence have identical recursive prefixes through that depth for a surviving root. A root deleted by a common pin or fixed itself needs no comparison.

We invoke [Sinclair, Srivastava, Štefankovič and Yin, Lemmas 3.3, 4.1 and 4.3](https://arxiv.org/abs/1410.2595), as used in §5 of #10504. In the message $\operatorname{arsinh}\sqrt R$, for $\lambda=L(\Delta)=\Delta^\Delta/(\Delta-1)^{\Delta+1}$ and $\Delta>1$, some finite $q>1$ bounds the $q$-th power of the parent difference by $1/\Delta$ times the sum of the child difference powers. Take $\lambda<L(b_D)$ when $b_D>1$, or any certified upper bound on $b_D$ above one in its place. Choose $b_D<b<\Delta$ using strict decrease of $L$. Iterating gives an exponentially decreasing bound on the root discrepancy by the level count and the bounded terminal messages. Occupation is Lipschitz in this message. This implies uniqueness by factoring finite-set vacancy probabilities through common pins, then using inclusion-exclusion. Thus $\lambda_{\rm suf}=L(b_D)$ suffices at large $D$.

## Expansion of the rate

For $d\ge5$ there are 23 states. Write $T_D=DP+H$: the map $P$ appends one fresh axis and forgets the first step. In a row with $k$ occupied axes the fresh multiplicity is $D-2k$ and the other $2k$ possibilities are individual directions. Thus $H$ is constant in $D$. Applying the shift four times always reaches $o=(1,2,3,4)$. The eigenvalue one of $P$ is simple with right vector $\mathbf1$, left evaluation at $o$, and all other eigenvalues zero. Apply ordinary simple-eigenvalue perturbation at $P$ with perturbation $H/D$. The eigenvector remains strictly positive and hence yields the spectral radius. With $c_0=(H\mathbf1)_o=-3/2$ and $r=H\mathbf1-c_0\mathbf1$, the expansion is
$$
 b_D=D+c_0+D^{-1}(H u)_o+O(D^{-2}),\qquad
 u=(I+P+P^2+P^3)r .
$$
Indeed $(I-P)u=r$ and $u_o=0$, so this is the first eigenvector correction in the normalization with root value one.

Here is the entire arithmetic needed for the second correction. The middle column is the transition after subtracting the fresh multiplicity $D$ at the canonical root. The last columns are obtained by summing the allowed next-direction weights at the indicated state and its fresh shifts, subtracting $D-3/2$ each time.

| Last symbol in the successor $(1,2,3,j)$ | $H_{o,w}$ | $r_w$ | $(Pr)_w$ | $(P^2r)_w$ | $(P^3r)_w$ |
|---|---:|---:|---:|---:|---:|
| $-2$ | $1/2$ | $-1$ | $-1/3$ | 0 | 0 |
| $-1$ | 1 | $-3/4$ | 0 | 0 | 0 |
| $4$ | $-6$ | 0 | 0 | 0 | 0 |
| $1$ | 1 | 0 | 0 | 0 | 0 |
| $2$ | 1 | 0 | 0 | 0 | 0 |
| $3$ | 1 | $1/2$ | 0 | 0 | 0 |

Consequently $(Hu)_o=-11/12$. The earlier two-state rate was $D-3/2+1/(2D)+O(D^{-2})$. Finally
$$
 L(b)=\frac e b\left(1+\frac{3}{2b}+\frac{47}{24 b^2}+O(b^{-3})\right),
$$
which gives the result.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. The standard-library calculation enumerates the quotient, checks the first correction equation exactly and evaluates the table. For several dimensions it also bounds the spectral radius using rational ratios of successive positive vectors for the matrix scaled by 12. Divide the reported upper numerators by $10^8$. The activity values are floating point illustrations. See [output](check_output.txt) and [research record](log.md). OpenAI Codex assisted with derivation, checks and writing. This note has no assigned grade.
