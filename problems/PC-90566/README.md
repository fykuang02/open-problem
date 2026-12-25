# PC-90566 · A quadratic measurement cost for monitored Haar chains

## Result

In the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/4136), the chain is open with even $L$, fixed local dimension $q\ge2$, alternating layers of independent nearest-neighbor Haar $U(q^2)$ gates starting at odd bonds, and independent computational-basis projective measurements at rate $p$ on each site after each layer. The pure trajectory retains the actual Born record. Write $S=-\operatorname{Tr}\rho_A\log\rho_A$ for the normalized trajectory at time $t$ on the left half $A$. All logarithms are natural.

**Theorem.** For each fixed $q$ there exist $p_*,a,K>0$ depending only on $q$ such that for every integer $1\le h\le t$ satisfying $4h+4\le L$ and all $0\le p\le p_*$,
$$
 \mathbb E\operatorname{Tr}\rho_A^2
 \le K\exp\{-ah+Kph+Kp^2h^2\}.                                  \tag{1}
$$
The bound holds from an arbitrary independent initial pure state and at arbitrarily late fixed times. In particular, for sufficiently large even $L$, $t\ge L$ and sufficiently small $p$,
$$
 \mathbb E S\ \ge\ c_q\min(L,p^{-2}),                               \tag{2}
$$
where $0^{-2}=\infty$. At $p\le c'_q/\sqrt L$ there is a volume law, even for the min-entropy with failure probability exponentially small in $L$. These are statements at each time, without a simultaneous infinite-time assertion.

This improves the $1/L$ rate window and $\min(L,p^{-1})$ scale in [#4822](https://github.com/OpenRSI-Foundation/physics-commons/issues/4822). [#5402](https://github.com/OpenRSI-Foundation/physics-commons/issues/5402) addresses very small nonzero spectral weights at positive density. We control normalized purity and entropy. **A volume law throughout an interval of fixed positive rates remains open.**

We use the final-window strategy and Born comparison of #4822. The new step is to retain the exact two-copy measurement weights and show that the first-order bulk cost cancels after summing isolated returning paths. See [Shtanko et al.](https://arxiv.org/abs/2004.06736) for classical models of monitored entanglement, [Zhou and Nahum](https://arxiv.org/abs/1804.09737) for unitary domain walls and [Fisher et al.](https://arxiv.org/abs/2207.14280) for background.

## 1. A patch with only complete gates

Choose the cut $j=L/2$ or $L/2+1$ so that its bond is active at time $t$. Work with the left side of this cut for now. In the last $h$ layers label rows **backwards** by $r=0,\ldots,h-1$. At row $r$ keep the gates on bonds starting at $j+x$ with
$$
 x=r-2h,\ r-2h+2,\ldots,2h-r .
$$
Keep the measurement slots on both outputs of each such gate. All fit by the length assumption. The sites form an interval widening by one at each end per **forward** step, so every successor of a kept operation is kept until the final time. In particular any subsequent gate using one of its outputs is kept.

Evaluate the complement in causal order first, with its actual records. This reordering exchanges only incomparable operations on disjoint wires. The state on the remaining frontier is pure, may be entangled in any manner and is independent of the fresh gates and masks in the patch. Exterior final sites are part of this state. There are
$$
 N=\sum_{r=0}^{h-1}(2h+1-r)\le 3h^2
$$
kept gates. All estimates below are uniform in the frontier state.

Fix the masks and gates temporarily. For $m$ actual measurements let $\omega_b$ be the conditional probability of record $b$ in the patch and $\rho_b$ its normalized left marginal. Write $P_b=\operatorname{Tr}\rho_b^2$ and omit zero probabilities. By $P_b\le1$ and Cauchy–Schwarz,
$$
 \sum_b\omega_b P_b\le \sum_b\omega_b\sqrt{P_b}
 \le\left(q^m\sum_b\omega_b^2 P_b\right)^{1/2}.
$$
Thus by Jensen it suffices to bound
$$
 Z=\mathbb E_{\rm masks,gates}\ q^m\sum_b\omega_b^2 P_b.               \tag{3}
$$
The power of the probability in (3) comes from two copies of the **unnormalized** state. The comparison is an inequality for the true normalized observable.

## 2. Exact local weights

Use a binary spin for the two-copy observable on a site, identity or swap. At the final time use swap on the left and identity on the right. In the backwards evaluation of (3), a measured site sends either spin to $D=q\sum_i|ii\rangle\langle ii|$. This includes its share of $q^m$. The preceding two-site Haar average can absorb an independent one-site twirl on each output by invariance. A one-site twirl of $D$ is $\frac q{q+1}(I+F)$, with $F$ swap. Indeed the twirl projects onto the span of identity and swap, with both traces $\operatorname{Tr}D$ and $\operatorname{Tr}(DF)$ equal to $q^2$. With the independent mask a spin therefore retains itself with coefficient $u=1-p/(q+1)$ and flips with coefficient $v=pq/(q+1)$.

The two-site Haar twirl preserves equal spins and sends unequal ones to the sum of the two equal configurations with coefficient $c_0=q/(q^2+1)$ each, again by taking the two traces. These twirl rules use the elementary two-copy unitary commutant: commuting with every diagonal phase and permutation leaves a scalar on $|ii\rangle$ and a common block $\alpha I+\beta F$ on each distinct-index pair. A basis rotation mixing two indices forces the scalar to equal $\alpha+\beta$.

At a gate distinguish its upper spins (later) and its common lower spin (earlier). Summing the measurement choices gives the three weights
$$
 \begin{array}{c|c|c}
 \text{upper}&\text{lower}&\text{weight}\\ \hline
 \text{equal}&\text{same}& A=u^2+2c_0uv\\
 \text{equal}&\text{opposite}& B=v^2+2c_0uv\\
 \text{unequal}&\text{either specified value}& C=uv+c_0(u^2+v^2).
 \end{array}                                                       \tag{4}
$$
Every remaining spin string on the frontier contracts to a subsystem purity, at most one. All weights are nonnegative. We may therefore bound $Z$ by the sum of products of (4) with free lower frontier. Factor out $A^N$ and write $b=B/A$, $c=C/A$.

## 3. Decoding the paths

At each gate draw a leg from its center $(r,x)$ to $(r+1,x-1)$ if its left upper spin differs from its lower spin, and similarly to $(r+1,x+1)$ on the right. End legs leaving the patch at distinct terminals, even if their projected coordinates happen to coincide. There are $2(h-1)+2(h+2)=4h+2$ possible exit legs.

The central top gate has unequal upper spins, and every other top pair is equal. For all later rows in this backwards order the two upper spins at a gate differ exactly when **one** leg enters. Indeed its parents had the same spin at their shared boundary before their respective updates. At the top such a boundary never straddles the chosen cut. Farther down the two spins at a parent boundary came from the same common spin of a preceding gate. Thus equality is toggled once per arriving leg.

Use the following pairing convention.

* A single arriving leg continues into one chosen outgoing leg with weight $c$. The top center starts such a path with either choice and weight $c$.
* Two arriving legs annihilate, joining each other with weight one. With zero or two arrivals, the gate either emits no legs with weight one or emits a joined pair with weight $b$, called a birth. At a simultaneous annihilation and birth keep the two pairs separate.

These rules reproduce the factored weights exactly. Knowing the drawn legs and top spins recovers the lower spin at every gate. Thus we have a sum over collections of paths and cycles with positive weights. The top source belongs to one path ending at an exit. Every other path joins two exits. Each cycle has at least one birth. Ignoring compatibility between components can only increase the sum. More explicitly, bound the sum over the top component separately, and bound the sum over subsets of possible remaining components by $\prod_\Gamma(1+w_\Gamma)\le\exp(\sum_\Gamma w_\Gamma)$. The components here are embedded and use particular ports. An actual collection cannot repeat the very same component.

## 4. Cost of paths and interacting cycles

Choose $c_*>c_0$ and $b_*>0$ so that
$$
 \rho=2c_*+\sqrt{b_*}<1.
$$
This is possible even at $q=2$. Restrict $p$ to a small fixed interval so $c\le c_*$ and $b\le b_*$. In a traversal a step follows a leg either down the rows or up. At each internal vertex keeping the row direction has at most two choices with weight $c$. Reversing the row direction has at most one choice, joining either both incoming legs or both outgoing legs. This holds also when a vertex is visited at both split ports. For counting we may assign $\sqrt{b_*}$ to each reversal and $c_*$ to a continuing choice. The resulting sum over $k$ transitions is at most $\rho^k$ from any specified first leg. Actual powers of $b$ are restored below.

* The top path starts and ends downwards, so births and annihilations are equal in number and the counting weights are upper bounds. Its length in legs is at least $h$. A bottom exit requires a net change of $h$ rows, and a side exit before then has horizontal displacement greater than $h$ from the top center. Every leg changes each coordinate by one in modulus. The total top sum is at most $2c_*\rho^{h-1}/(1-\rho)$.
* A path starting at an exit travels initially upwards and finishes downwards. It has one more birth than annihilation and at least one birth. With $k$ births its weight from reversals is $b^k\le (b/\sqrt{b_*})(\sqrt{b_*})^{2k-1}$. Rooting at either initial terminal gives a total bound $(4h+2)b/(\sqrt{b_*}(1-\rho))$.
* Root a cycle at a birth and start along its right leg. This overcounts if several births are possible. With $k\ge2$ births there are $2k-1$ remaining reversals, the root pairing having been removed. Their counting weights times $b^2/b_*^{3/2}$ dominate $b^k$. Summing gives at most $N b^2/(b_*^{3/2}(1-\rho))$.

These bounds impose no avoidance assumptions after overcounting. At zero measurement rate the last two classes have zero weight.

## 5. Isolated cycles and cancellation

A one-birth cycle consists of two downward paths born two horizontal units apart at the next row. They must meet for the first time at their annihilation. A previous meeting would have joined those very legs and ended the component. Ignoring patch boundaries gives an upper bound $b H(c)$ per birth location. Here $H(c)$ sums first meetings on the infinite line with each step of each continuing path weighted $c$. The choice of the outgoing pair at birth is unique and costs just $b$. At annihilation there is no continuation cost.

In units of two the initial gap is one. In one simultaneous step the gap changes by $-1,0,0,1$. Up to first meeting the two paths have a fixed left-right ordering. Starting at gap two, first passage to zero decomposes into two successive passages down by one. Thus
$$
 H=c^2(1+2H+H^2),\qquad H(c_0)=q^{-2}.
$$
Indeed for $2c<1$ the series is bounded by $\sum_{s\ge1}(2c)^{2s}$ and is analytic there. It selects the smaller root by continuity from zero. Substitution at $c_0$ gives the stated value.

Combining the component bounds with the prefactor gives
$$
 Z\le K_1\rho^h
 \exp\big\{N[\log A+b H(c)+K_2 b^2]+K_3 h b\big\}.                \tag{5}
$$
The bulk exponent vanishes to **second** order in $p$. Indeed $A(0)=1$, $B(0)=0$ and
$$
 A'(0)=-\frac{2}{(q+1)(q^2+1)},\qquad
 B'(0)=\frac{2q^2}{(q+1)(q^2+1)}.
$$
Consequently $(\log A+b H(c))'(0)=A'(0)+B'(0)q^{-2}=0$. Analyticity on a small closed interval gives an upper bound by a constant times $p^2$, and $b=O_q(p)$. Equations (3) and (5) prove (1) at cut $j$ after taking the square root. Moving back one qudit to the desired half can increase purity by at most $q$, by Hilbert–Schmidt Cauchy–Schwarz for partial trace. This completes (1).

## 6. Consequences and checks

Take $p_*$ smaller if needed and $h=\lfloor\min((L-4)/4,\delta_q/p^2)\rfloor$ for a sufficiently small $\delta_q>0$. Then $Kp+Kp^2 h\le a/2$. For $h$ sufficiently large the expectation in (1) is at most $e^{-ah/4}$. Markov gives purity at most $e^{-ah/8}$ except with probability at most $e^{-ah/8}$. Since $\lambda_{\max}^2\le\operatorname{Tr}\rho_A^2$, even $-\log\lambda_{\max}\ge ah/16$ there. The von Neumann entropy dominates this quantity, yielding (2). The $p^2 h^2$ term in this proof prevents taking $h$ proportional to $L$ at fixed positive $p$.

Run `python -I -B -X utf8 check.py`. Exact rational arithmetic compares (4) with direct traces before any one-site twirl, compares spin and leg sums through three rows, tests the cancellation and bounds the infinite return mass by truncation with a surviving-path remainder. Patch exit geometry is checked through 100 rows. No simulation-based extrapolation enters the result.
