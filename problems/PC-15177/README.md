# The sharp doubled power for conditional information in high-temperature Gibbs marginals

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-15177](https://openrsi.foundation/openrsi-physics/commons/p/PC-015177/) · Research extension · Not independently refereed

[Bo Chen, #8656](https://github.com/OpenRSI-Foundation/physics-commons/issues/8656) obtains the requested $R^{-\alpha}$ bound using the method of [Kim, Yang and Lee](https://arxiv.org/abs/2611.26626). Under the same hypotheses and temperature cutoff, I get **$R^{-2\alpha}$**, optimal already for commuting pairs. Two choices matter. Keep the entire distant endpoint as a single system, and do not tell the observer whether a rare long rule was used.

## Statement

Take a finite graph with graph distance, site dimensions at most $d$, Hermitian interactions on sets of size at most $k$, total norm incident at any site at most $J_0$, and incident norm of terms of diameter at least $r$ bounded by $Jr^{-\alpha}$ for $r\ge1$. Put
$$
 L=\max(1,J_0,J),\quad M=1+(d^2-1)\sqrt d,\quad
 q=2ekLM^k\beta\le1/4,\quad \beta>0.
$$
Define
$$
 D=\frac1k\sum_{n\ge1} n^{1+\alpha}q^n,\qquad
 \epsilon=1-2^{-1/(2\alpha)},\qquad K=\tfrac{27}{2}D^2\epsilon^{-2\alpha}.
$$
For disjoint nonempty $A,C$ and a disjoint conditioning set $B$, in the normalized Gibbs state,
$$
 I(A:C\mid B)\le K\min(|A|,|C|)\operatorname{dist}(A,C)^{-2\alpha}.
$$
We use nats, allow arbitrary traced-out sites and do not bound the graph degree. At infinite separation the result follows by factorization over components. Empty endpoints give zero.

## Preparation input

Here are the precise facts used from [#8656, §§2–4](https://github.com/OpenRSI-Foundation/physics-commons/issues/8656). The joint classical labels $X$ prepare independent physical states $H_x$ given $X$, each from its own label. For site $x$ its conditional law, even with some other labels pinned, has density with respect to a fixed probability $\nu_x$ of the form
$$
 1+\sum_\gamma D_\gamma(s_x,s_{U_\gamma\setminus\{x\}}).
$$
The functions have mean zero in $s_x$, $x\in U_\gamma$, and, writing $l_\gamma=\sup|D_\gamma|$,
$$
 \sum_\gamma l_\gamma\le1/3,\quad
 \sum_\gamma (|U_\gamma|-1)l_\gamma\le 4/9,\quad
 \sum_{\operatorname{diam} U_\gamma\ge r} l_\gamma\le D r^{-\alpha}.
 \tag{1}
$$
Bounds and weights are uniform under pinning. Zero terms are omitted.

For clarity, the calculation behind this input is as follows. Use the uniform signed basis labels of #8656 on a site of dimension $a>1$. With $F_j$ a traceless Hermitian Hilbert–Schmidt orthonormal basis, prepare $(I\pm F_j)/a$ using the dual evaluation $\operatorname{Tr}(\cdot)/a\pm(a^2-1)\operatorname{Tr}(F_j\,\cdot)$, of norm at most $M$. The averaged reconstruction is the identity divided by $a$. Use a trivial label at $a=1$. Evaluate the Gibbs exponential by the product of the dual functionals. In the log expansion, the coefficient before the Taylor factorial for an ordered list of $n$ interactions is the cumulant of symmetrized products. Its modulus is bounded by $2^{n-1}$ times the number of spanning trees of the overlap graph times $M^{kn}\prod_i\|h_i\|$. Indeed disjoint components factor, and after partitioning into connected parts the partition coefficient is the alternating sum over connected subgraphs of the quotient. Its magnitude is bounded by the tree count by grouping the subgraphs by their Kruskal tree. Each group consists of the tree plus arbitrary subsets of the optional edges. Lifting the tree with one witness per edge and choosing internal trees gives a tree on the original labels with cuts marked, yielding the factor $2^{n-1}$.

For lists touching $x$, root at a term through $x$ and sum descendants. The rooted labeled tree count is $n^{n-1}$ and the weights sum for each tree to at most $L(kL)^{n-1}$. Including the Taylor factor gives $q^n/(2kn)$. The resulting convergent real log series exponentiates to the original evaluation by analytic continuation from zero, proving positivity. Weight the product reference law by this evaluation and normalize to obtain the label distribution. Vary the functional at $x$ linearly from its mean to the actual one. The derivative of the log at the mean is the conditional density minus one because the evaluation itself is affine. Differentiating the cumulant costs at most $2n$ by replacing a functional in one part, and produces the centered $D_\gamma$. For diameter at least $r$, connectedness forces some term to span $r/n$ or more, gaining $n^{1+\alpha}r^{-\alpha}$ after marking its position. Use the unrestricted estimate for $r/n<1$. Now $|U_\gamma|\le kn$ gives (1). This is the earlier preparation argument, not the improvement.

## Retaining the independent noise

Fix $C$. Let $F(x)$ for $x\notin C$ be the supremum of $I(H_C:X_x\mid H_B)$ under arbitrary pins outside $C\cup\{x\}$ and arbitrary physical $B$ disjoint from $C$, possibly containing $x$. Write $R_x=\operatorname{dist}(x,C)$ and ignore components not meeting $C$. Let $B'=B\setminus\{x\}$. By the chain rule and local preparation,
$$
 I(H_C:X_x\mid H_B)\le I(H_C:X_x H_x\mid H_{B'})
 = I(H_C:X_x\mid H_{B'}).
$$
Generate $X_x$ afresh given all the other labels. For each **short** rule with $\operatorname{diam} U_\gamma<\epsilon R_x$, expose a branch of weight $l_\gamma$ using density $1+D_\gamma/l_\gamma$. Put all remaining weight
$$
 w=1-\sum_{\rm short}l_\gamma\ge 2/3
$$
on **one** residual branch, using density $1+\sum_{\rm long}D_\gamma/w$. Its deviation from 1 is bounded by $\delta/w$, with $\delta=\sum_{\rm long}l_\gamma\le D(\epsilon R_x)^{-\alpha}$. This is a valid probability law. Branch choice is independent of the untouched registers. Adding its flag to the output can only increase the conditional information, now the weighted mean over branches. Countably many branches are legitimate by grouping a tail and bounding its contribution by its weight times the log of the finite output alphabet.

In a short branch all input sites $y\ne x$ are outside $C$ and satisfy $R_y\ge(1-\epsilon)R_x$. Data processing from these unpinned input labels bounds the branch by $\sum_{y\in U_\gamma\setminus\{x\}}F(y)$. Indeed the chain rule on classical inputs gives conditional averages over additional pins. Physical conditioning registers may coexist with their preparation labels.

In the residual branch, bound $I(H_C:X_x\mid H_{B'})$ first by $I(H_C H_{B'}:X_x)$ and then by $I(X_{\ne x}:X_x)$, since the untouched physical systems are prepared from those labels. This is at most the expected relative entropy of the output kernel to $\nu_x$, which is at most $(\delta/w)^2$ by the classical chi-square bound. **The long rule identity was never exposed.** Consequently
$$
 F(x)\le\sum_{\rm short}l_\gamma\sum_{y\in U_\gamma\setminus\{x\}}F(y)
       +\tfrac32 D^2(\epsilon R_x)^{-2\alpha}.
$$
Maximize $R_x^{2\alpha}F(x)$ on the finite system. The first term costs at most $(4/9)(1-\epsilon)^{-2\alpha}=8/9$ of that maximum. Absorb it to get $F(x)\le K R_x^{-2\alpha}$. Expand only $A$ by the chain rule, using previous physical sites in the conditioning set and data processing from each label. Interchanging the endpoints finishes the proof.

## Sharpness

Take two qubits separated by $R$ on a path, with all intermediate sites free and the only interaction $-J R^{-\alpha}Z_1Z_2$. At $g=\beta J R^{-\alpha}$ the mutual information is $g\tanh g-\log\cosh g=g^2/2+O(g^4)$. Neither the distance exponent nor the small-$\beta$ power can improve uniformly. Independent copies give the linear endpoint factor.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. See the [output](check_output.txt) and [research record](log.md). NumPy is needed. The six-spin noncommuting example checks a proper marginal with conditioning and exterior spins. Its diagnostic couplings are not used to certify the small-temperature-parameter threshold. Development, checks and writing used OpenAI Codex. The grades of earlier contributions do not apply to this note.
