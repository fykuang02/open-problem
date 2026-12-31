# A hierarchy of sharp coherence costs from the first unequal energy moment

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-1727](https://openrsi.foundation/openrsi-physics/commons/p/PC-001727/) · [Work summary](log.md) · [Local check](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with source comparison, derivation, drafting and verification. This work awaits review.

## Result

I use [Titov's net-work model, §1](https://github.com/DTitovAI/physics-commons-research/blob/318b2d1dcc10affd70a59cd8a459e09b86529f9b/pc-1727/proof.md) of [#343](https://github.com/OpenRSI-Foundation/physics-commons/issues/343), including direct-sum input and output ports, and full diamond error. The question after [#2109](https://github.com/OpenRSI-Foundation/physics-commons/issues/2109) concerns the optimal attainable rate. [#14813](https://github.com/OpenRSI-Foundation/physics-commons/issues/14813) obtains a square-root error exponent in a variance example and asks about higher discrepancies. I use its [§3 two-branch converse idea](https://github.com/xiaohuang-6/pc-1727-thermal-channel-coherence/blob/78e462613b798580b5ccda2f33b1c2406e067d56/proof.md), keeping **complex** characteristic functions, and give an exact finite energy-sector construction.

Take two distinct strictly positive probability laws $p_0,p_1$ on $\{0,\ldots,d\}$ with common mean $\mu$. Write $k$ for the first order where the raw moments differ. Then $2\le k\le d$. Use a degenerate qubit input of energy zero and the isometric channel

$$
 V|b\rangle=\sum_{j=0}^d\sqrt{p_b(j)}\,|b,j\rangle,\qquad
 H'|b,j\rangle=j|b,j\rangle.
$$

The optimal net rate is $\mu$ because entropy is preserved and $V^*H'V=\mu I$. For all $n\ge1$ and all sufficiently small $\epsilon>0$ the required initial SLD quantum Fisher information has order

$$
 \boxed{\max\{n,(n^2/\epsilon)^{1/k}\}}.
$$

Constants depend on the laws. The lower bound allows any work debit. The upper construction debits at most $n\mu+\beta^{-1}\log(n+1)$, hence attains the rate even for very rapidly decreasing error. For every $k\ge2$ take $d=k$ and $p_b(j)=2^{-k}\binom{k}j(1+(-1)^{b+j}/2)$. The difference polynomial is $2^{-k}(1-z)^k$. These channels have constant complement and vanishing energy discrepancy up to scalar at order one. For $k\ge3$ the second moment also agrees. The classification here concerns these labelled isometries, leaving general noisy channels open.

## Converse

As in #14813, purify the initial bath and resources to an input with auxiliary energy variance $v=\mathcal F/4$. For clarity, the bath purification uses opposite energies. For a resource with eigenvalues $r_i$ in its eigenbasis, add the negative of the matrix with entries $2\sqrt{r_ir_j}H_{ji}/(r_i+r_j)$ on the copy, taking zero for a zero denominator. On $\sum_i\sqrt{r_i}|ii\rangle$ the joint mean vanishes and direct expansion gives four times the variance equal to $2\sum_{ij}(r_i-r_j)^2|H_{ij}|^2/(r_i+r_j)$, the SLD convention. Copies are untouched, so total energy is still conserved.

Apply the simulator to an equal superposition of the two constant words tagged by orthogonal reference bits. The ideal joint output on signal and reference is pure. Its projector has probability at least $1-\epsilon/2$. Projecting the actual purification onto this line and normalizing gives the ideal state times a common environment vector within norm $\sqrt\epsilon$. Consequently each branch is within norm $\sqrt{2\epsilon}$ of its ideal product with this same vector. Let $f$ be the initial auxiliary energy characteristic function, $g$ that of the common final vector and $\phi_b$ that of $p_b$. Testing the total-energy unitary gives
$$
 |f(t)-g(t)\phi_b(t)^n|\le2\sqrt{2\epsilon},\qquad
 |f(t)|\ge1-vt^2/2.
$$

For some fixed small $a>0$, $|\phi_0(t)|\le e^{-c t^2}$ on $[0,a]$ by positive variance. At $t=a/\sqrt n$ this gives $v\ge c' n$ for sufficiently small error. Now set $t=a/\sqrt{v+n}$. Reducing $a$ if needed, $|g|\ge1/2$ and $|\phi_0|^n\ge c''>0$. The local logarithm $h=\log(\phi_1/\phi_0)$ has nonzero leading term of order $k$. Since $nt^k\le a^k$, we can ensure $|nh|\le1/2$ and $|e^{nh}-1|\ge |nh|/2$ by the exponential series. Subtracting the two comparisons yields $nt^k\le C\sqrt\epsilon$, proving the other bound. In particular a skew third moment is visible even when the moduli agree.

## A finite smoothing lemma

Write $B_m$ for the fair binomial law and $d_H(p,q)=\|\sqrt p-\sqrt q\|_2$. Then
$$
 d_H(p_0*B_m,p_1*B_m)^2\le C(m+1)^{-k}.
$$
Use $m+d$ fair independent bits and their total $S$. The likelihood of the convolved law relative to $B_{m+d}$ is the conditional expectation given $S$ of $p_b(J)/B_d(J)$, where $J$ is the sum of the first $d$ bits. Both likelihoods have a common strictly positive lower bound. Expand the difference of the two functions of $J$ in products of distinct centered signs. The coefficient for any $r$ signs is the difference under $p_0,p_1$ of the expected sign product conditional on $J$. This conditional expectation is a polynomial of degree at most $r$ by sampling without replacement. Thus all coefficients below $k$ vanish.

Given $S$, each order-$r$ product averages to the sum of all order-$r$ products divided by $\binom{m+d}r$. Its squared norm is $1/\binom{m+d}r$ and distinct orders are orthogonal. This proves the asserted rate for the squared likelihood difference, then for the squared root difference. This is the symmetric-product representation of [Krawtchouk polynomials](https://www.mdpi.com/2073-8994/8/5/33).

## Exact sector matching

Use one ladder with energies from zero to $2nd+m$. For a law $p$ let $|p\rangle$ denote its positive square-root vector on this ladder. Prepare
$$
 P=p_0^{*n}*p_1^{*n}*B_m,\qquad
 Q_j=p_0^{*j}*p_1^{*(n-j)}*B_m.
$$
For a word $x$ with $j$ ones, the vector $V^{\otimes n}|x\rangle\otimes |Q_j\rangle$ has total energy law **exactly** $P$. Within every sector of nonzero probability its normalized component is orthogonal to those for other words by the output labels. Therefore a sector unitary sends each input word with that ladder energy to the prescribed normalized component. Extend orthonormal systems to bases on the full direct-sum carrier. This achieves the desired map with initial ladder $|P\rangle$, no bath needed. Its QFI is $4\operatorname{Var}P=O(n+m)$. The returned ladder marginal is a mixture of at most $n+1$ pure states, each having mean energy smaller by $n\mu$. This gives the work bound.

By contraction under convolution (Cauchy–Schwarz on each fiber) and the triangle inequality,
$$
 \delta=\max_j\||Q_j\rangle-|Q_0\rangle\|\le C n(m+1)^{-k/2}.
$$
Tracing the ladder multiplies each word coherence by the overlap of the corresponding vectors. Write $|Q_j\rangle=|Q_0\rangle+e_j$. Each of the two linear terms acts by left or right diagonal multiplication with norm at most $\delta^2/2$, since the vectors are real and normalized. The quadratic term is the completely positive multiplier with Gram matrix of $e_j$, of diamond norm at most $\delta^2$ by the dilation sending word $x$ to $|x\rangle e_{|x|}$. Choosing $m=\lceil C'(n^2/\epsilon)^{1/k}\rceil$ suffices.

The Python check verifies the moment cancellations, the exact likelihood identity for the examples and total-energy matching on small blocks.
