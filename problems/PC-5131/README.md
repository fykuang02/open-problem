# A reset representation and logarithmic-range Gibbs approximation of the full noisy state

**PC-5131, partial result.** On an open line at every positive depth $d$ and fixed $0<p<1$, the full quantum state has a Gibbs approximation of trace norm error $\epsilon$ and range $O_p(1+\log(n/\epsilon))$. On rectangular boxes of any fixed dimension $D$ this holds once $d$ exceeds a constant depending only on $D,p$. The construction uses actual local quantum marginals, with no dephasing, spatial homogeneity or commutativity required. The bounds below specify an interaction strength as well.

This uses the blocking and two hypercontractive intervals of [Nelson et al., especially Section 5](https://arxiv.org/abs/2610.00548). I take a dual operator bound and use a noncommutative deletion recurrence to **invert** strong noise on whole output blocks while keeping positivity. An information estimate then gives the Gibbs approximation. Compare [Kato and Brandão](https://arxiv.org/abs/1609.06636) for the approximate Markov to Gibbs principle. [Qian #3141](https://github.com/OpenRSI-Foundation/physics-commons/issues/3141) gives an obstruction for uniformly local interactions in two dimensions at small depth. Here the range may grow with size and we give a high-depth result in higher dimensions.

## 1. Quantitative statement

Use natural logarithms and $0<\epsilon<1$. The operations in each layer are unital trace-preserving channels on a matching, followed by independent site depolarizations with reset probability $p$. Split each coordinate into consecutive groups of $2d$ sites (last group possibly shorter). Join distinct blocks at index sup distance one. Write $m$ for the number of blocks, $\Delta=3^D-1$, $b=(2d)^D$, $B=(4d)^D$, $q=1-p$, $s=\lceil \log B/(-2\log q)\rceil$. In the high-depth case require
$$
 d\ge2s,\qquad a=8q^{(d-2s)/2^D},\qquad
 z=\sqrt a,\qquad z\,2^{\Delta+1}(\Delta+1)^2\le1/8.
 \tag{1}
$$
These hold eventually, and $z$ decays exponentially in depth. Set
$$
 u=\Delta z,\qquad h=4a\,2^{\Delta+1}(\Delta+1)^2.
$$
For the line when (1) fails instead use $u=1-p^{2d}$ and $h=2d\max\{\log(1/p),2\log2\}$. Choose an integer $r\ge1$ with
$$
 8 n m\,u^r\le \epsilon^2 .
$$
There is a dimensionless Gibbs exponent $K=\sum_i K_i$ with one term per block supported on its graph ball of radius $r$, each of norm at most $h$, such that
$$
 \|\rho-e^{-K}/\operatorname{Tr}e^{-K}\|_1\le\epsilon .
$$
Thus the maximum site sum of norms is at most $(2r+1)^D h$, and the support diameters are at most $2Dd(2r+1)$. At unit maximum site sum for the Hamiltonian this gives an upper bound on the inverse temperature of this representation. In particular (1) permits $r=O_{D,p}(1+\log(n/\epsilon)/d)$, with an exponentially decreasing prefactor in the strength bound. If $mh\le\epsilon^2/2$ take $K=0$ as shown below. This handles $d$ larger than a suitable multiple of $1+\log(n/\epsilon)$ and proves the claimed range. The remaining depths outside (1) on a line form a fixed finite set. These are guarantees, without a claim of strict monotonicity of a fitted temperature or bounded strength uniformly in $n$.

## 2. Small operator activities

For a set $S$ of blocks write $R_S=2^{|S|_{\rm sites}}\rho_S$ and embed with identities on omitted factors. Let $E_i$ be normalized partial trace on block $i$ with identity reinsertion, and put
$$
 W_S=\prod_{i\in S}(1-E_i)R_S .
$$
Disconnected sets factor over graph components because their depth-$d$ backward cones are disjoint, starting on a product input. All $R_S$ are sums over $T\subseteq S$ of $W_T$ by expansion, including $W_\varnothing=I$.

We show $\|W_S\|\le a^{|S|}$ under (1). Work in normalized Schatten norms, so normalized trace is the trace functional. For $k=|S|$, take an arbitrary unit vector on these blocks and apply $\prod(1-E_i)$ to its rank-one projector times the block-space dimension. The resulting operator has normalized trace norm at most $2^k$ by triangle inequality and contractivity. Its expectation in the output is the quadratic form of $W_S$. Evolve this operator backwards by the adjoint circuit, trimming to the reverse cones, containing at most $N=B k$ qubits. Identity spectators can be kept throughout.

By [King, Corollary 2](https://arxiv.org/abs/1210.8412), a noise layer contracts normalized Schatten $v$ to $w$ when $1<v\le w$ and $q^2\le(v-1)/(w-1)$. Adjoint gates contract at equal exponents by bistochasticity. Thus the first $s$ backwards steps contract $1+1/B$ to 2, and the last $s$ steps contract 2 to $1+B$ by iterating the bound. The initial conversion from 1 to $1+1/B$ and final conversion to infinity together cost at most $2^{2N/(1+B)}\le4^k$.

In each middle step all Pauli terms have weight at least $k/2^D$. Indeed, choose the largest common block-index parity class, of size at least $k/2^D$. Each selected block initially has zero partial trace. Its expanding cone retains zero partial trace since each layer of disjoint gates meeting that cone preserves trace on the enlarged factors. These selected cones stay disjoint even at the last layer. Thus each middle depolarization contracts the normalized 2-norm by at least the factor $q^{k/2^D}$ in the sense of an upper bound. Multiplication and taking the supremum over unit vectors gives the assertion.

## 3. Positive inversion by deleting a block

Rescale each activity to $\widetilde W_T=z^{-|T|}W_T$. In the sum for $R_S$ this formally inverts the product of block channels $z\,{\rm id}+(1-z)E_i$. We prove that the resulting matrices $P_S$ are positive definite. They are Hermitian and consistent under normalized traces. For a connected activity of size $k$ the bound is $z^k$. The same proof for the unscaled matrices uses $a^k$. Write $w=z$ or $a$, and $M=2^{\Delta+1}(\Delta+1)^2$.

For $i\in S$, with $N[T]$ denoting a closed neighborhood, the exact identity is
$$
 P_S=P_{S-i}+
 \sum_{i\in T\subseteq S,\ T\ {\rm connected}}\widetilde W_T P_{S\setminus N[T]} .
$$
It partitions active sets by the component of $i$. Induct from $P_\varnothing=I$, maintaining $\|P_{S-i}P_S^{-1}\|\le 2$. In each term of the sum, right multiplication by $P_{S-i}^{-1}$ costs at most $2^{(\Delta+1)|T|}$ by telescoping successive vertex deletions in $S-i$, in their proper matrix order. The number of connected $k$-sets containing $i$ is at most $(\Delta+1)^{2k}$ by encoding with a rooted spanning tree traversal of length $2(k-1)$. Hence
$$
 \|P_S P_{S-i}^{-1}-I\|\le \sum_{k\ge1}(Mw)^k\le2Mw\le1/4 .
$$
The inverse ratio has norm at most 2. The ratio is similar to the Hermitian matrix $P_{S-i}^{-1/2}P_S P_{S-i}^{-1/2}$. Its eigenvalues lie in $[1-2Mw,1+2Mw]$, proving positivity and the corresponding two-sided operator inequalities. For $w=a$ operator monotonicity of logarithm gives
$$
 \|\log R_S-\log R_{S-i}\|\le4Ma=h.                   \tag{2}
$$
For $w=z$ we conclude that $\rho$ is produced from a genuine state by independent block resets with probability $1-z$. This new input still factors over disconnected sets since inversion acts blockwise.

On a line at low depth simply use the actual final site noises. Each block can be fully reset with common probability $p^{2d}$ by thinning the event of all resets there. The residual channel is local to the block, and can be absorbed into the input to these independent block resets. This input again factors on disconnected sets. Inequality (2) follows in this case from
$p^{2d} R_{S-i}\le R_S\le 4^{2d}R_{S-i}$.
The upper bound uses $\rho_{XY}\le\dim(X)I_X\otimes\rho_Y$, by pinching in a basis on $X$ and bounding each diagonal block by $\rho_Y$.

## 4. Crossing a buffer without knowing the resets

Write the block survival probability as $z_0=z$ at high depth or $z_0=1-p^{2d}$ in the exceptional line case. For any block $C=\{i\}$, let $A$ be any subset farther than $r$ from it, and $F$ any subset in the punctured ball of radius $r$. In the marginal on $A,F,C$,
$$
 I(A:C\mid F)\le 4n\,u^r .                          \tag{3}
$$
Indeed start with connected reached set $C$. Pick a remaining $x\in F$ adjacent to it. With $F'=F-x$, the chain rule bounds the current quantity by $I(A:Cx\mid F')$. Split off the final independent reset at $x$. All other channels stay unchanged. This latter conditional mutual information is convex in that split because the $AF'$ marginal is fixed and conditional entropy is concave. In the reset branch $x$ can be discarded, and in the survival branch absorb it into $C$. Recurse, leaving each unexplored reset channel in place until it is tested. The product structure on disconnected induced components persists under this procedure, including after tracing discarded sites.

Stop upon adjacency to $A$, paying at most $2n\log 2$. If there are no remaining neighbors and no adjacency to $A$, the cost is zero by factorization. Thus the price is paid only if there exists a path with at least $r$ consecutive surviving distinct vertices starting just outside $i$. A union bound gives $\Delta^r z_0^r$, or $2 z_0^r$ on the line with its two directions. This proves (3) without conditioning on a revealed noise record in the original state.

## 5. Local exponents

Order the blocks arbitrarily. For block $i$ let $F_i$ consist of previous blocks in its radius-$r$ ball. Use
$$
 K_i=\log R_{F_i}-\log R_{F_i+i}.
$$
The norm bound follows from (2). Dropping scalar shifts for the partition estimate, write $G=\sum_i(\log\rho_{F_i+i}-\log\rho_{F_i})$. Then $\log\operatorname{Tr}e^G\le0$. Indeed for any trial density matrix $\sigma$ the expectation of each increment is bounded above by $-S_\sigma(i\mid F_i)$ by monotonicity of relative entropy under tracing out $i$. The sum plus $S(\sigma)$ is nonpositive by strong subadditivity and the entropy chain rule. Apply the Gibbs variational formula.

Consequently the relative entropy of $\rho$ to the proposed Gibbs state is at most $\sum_i S_\rho(i\mid F_i)-S(\rho)$, a sum of terms bounded by (3). Pinsker proves the claim. For the optional zero exponent, telescope (2) over full prefixes to obtain $\|\log R_{\rm all}\|\le mh$, bounding relative entropy to the tracial state. Global approximation at uniformly bounded interaction strength and range is left open here on the line. No efficient marginal algorithm in higher dimensions is assumed.

Run `python -I -B check.py` with NumPy for a noncommuting block inversion and a direct test of the conditional-information recursion and Gibbs estimate.
